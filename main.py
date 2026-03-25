import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")

import argparse
import math
import os

import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger
from rdkit.Chem.rdRGroupDecomposition import RGroupDecompose

RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_compounds(path: str) -> pd.DataFrame:
    """
    Requires columns: compound_name, smiles, pic50.
    Skips rows with invalid/empty SMILES or missing/non-numeric pic50.
    Returns df with columns: compound_name, smiles, pic50, mol.
    """
    df = pd.read_csv(path)

    for col in ("compound_name", "smiles", "pic50"):
        if col not in df.columns:
            print(f"ERROR: CSV missing required column: {col}")
            sys.exit(1)

    n_total = len(df)

    # Coerce pic50
    df["pic50"] = pd.to_numeric(df["pic50"], errors="coerce")
    missing_pic50 = df["pic50"].isna().sum()

    # Parse SMILES -> mol
    def _parse(row):
        smi = str(row["smiles"]) if pd.notna(row["smiles"]) else ""
        return Chem.MolFromSmiles(smi) if smi.strip() else None

    df["mol"] = df.apply(_parse, axis=1)
    invalid_smiles = df["mol"].isna().sum()

    for _, row in df[df["mol"].isna()].iterrows():
        reason = "empty/blank SMILES" if (not str(row["smiles"]).strip() or pd.isna(row["smiles"])) else "invalid SMILES"
        print(f"  [SKIP] '{row['compound_name']}': {reason}")

    # Drop rows missing mol or pic50
    df = df[df["mol"].notna() & df["pic50"].notna()].reset_index(drop=True)
    n_valid = len(df)

    print(
        f"Loaded {n_total} rows — {n_valid} valid, "
        f"{invalid_smiles} invalid/blank SMILES, "
        f"{missing_pic50} missing pIC50."
    )
    return df[["compound_name", "smiles", "pic50", "mol"]]


# ---------------------------------------------------------------------------
# 2. Core parsing
# ---------------------------------------------------------------------------

def parse_core(core: str) -> Chem.Mol:
    """Try SMILES first, then SMARTS. Raise ValueError if neither works."""
    mol = Chem.MolFromSmiles(core)
    if mol is not None:
        return mol
    mol = Chem.MolFromSmarts(core)
    if mol is not None:
        return mol
    raise ValueError(f"Could not parse core as SMILES or SMARTS: '{core}'")


# ---------------------------------------------------------------------------
# 3. R-group decomposition  (Phase 12 exact call pattern)
# ---------------------------------------------------------------------------

def decompose_rgroups(
    df: pd.DataFrame,
    core_mol: Chem.Mol,
) -> tuple[pd.DataFrame, list[int]]:
    """
    Uses the Phase 12 exact call pattern:
      results, unmatched_indices = RGroupDecompose([core_mol], mols, asSmiles=True)

    Returns (decomp_df, unmatched_indices).
    decomp_df columns: compound_name, pic50, Core, R1, R2, ... (dynamic).
    """
    mols = df["mol"].tolist()

    try:
        results, unmatched_indices = RGroupDecompose([core_mol], mols, asSmiles=True)
    except Exception as e:
        print(f"ERROR: RGroupDecompose failed: {e}")
        return pd.DataFrame(), list(range(len(mols)))

    unmatched_set = set(unmatched_indices)
    matched_indices = [i for i in range(len(mols)) if i not in unmatched_set]

    unmatched_names = df.iloc[list(unmatched_indices)]["compound_name"].tolist() if unmatched_indices else []
    print(f"RGroupDecompose: {len(matched_indices)} matched, {len(unmatched_indices)} unmatched.")
    if unmatched_names:
        print(f"  Unmatched: {unmatched_names}")

    if not results:
        return pd.DataFrame(), list(unmatched_indices)

    decomp_df = pd.DataFrame(results)
    matched_df = df.iloc[matched_indices].reset_index(drop=True)
    decomp_df.insert(0, "compound_name", matched_df["compound_name"].values)
    decomp_df.insert(1, "pic50", matched_df["pic50"].values)

    return decomp_df, list(unmatched_indices)


# ---------------------------------------------------------------------------
# 4. MMS detection
# ---------------------------------------------------------------------------

def find_mms_series(
    decomp_df: pd.DataFrame,
    variable_col: str,
    min_size: int,
) -> list[dict]:
    """
    Find MMS series where variable_col is the varying R-group.

    fixed_cols = all other R columns.
    Group by fixed_cols (if empty: all matched compounds form one candidate group).
    Keep groups where size >= min_size AND variable_col has >= 2 unique values.
    """
    r_cols = [c for c in decomp_df.columns if c.startswith("R")]
    if variable_col not in r_cols:
        return []

    fixed_cols = [c for c in r_cols if c != variable_col]
    series_list = []

    if fixed_cols:
        groups = decomp_df.groupby(fixed_cols, sort=False)
        group_iter = groups
    else:
        # Single R-column case: all matched compounds form one candidate group
        group_iter = [({}, decomp_df)]

    for key, group_df in group_iter:
        if len(group_df) < min_size:
            continue
        unique_vals = group_df[variable_col].dropna().unique()
        if len(unique_vals) < 2:
            continue

        if fixed_cols:
            if len(fixed_cols) == 1:
                fixed_context = {fixed_cols[0]: key}
            else:
                fixed_context = dict(zip(fixed_cols, key))
        else:
            fixed_context = {}

        series_list.append({
            "variable_col": variable_col,
            "fixed_cols": fixed_cols,
            "fixed_context": fixed_context,
            "series_df": group_df.reset_index(drop=True),
        })

    return series_list


def find_all_mms(
    decomp_df: pd.DataFrame,
    preferred_variable_col: str,
    min_size: int,
) -> list[dict]:
    """
    Search all R columns as potential variable columns.
    Preferred column is searched first.
    Deduplicate by (frozenset of compound names, variable_col, fixed_context).
    """
    if decomp_df.empty:
        return []

    r_cols = [c for c in decomp_df.columns if c.startswith("R")]
    if not r_cols:
        print("  [WARN] No R columns found in decomposition output.")
        return []

    search_order = []
    if preferred_variable_col in r_cols:
        search_order.append(preferred_variable_col)
    for c in r_cols:
        if c != preferred_variable_col:
            search_order.append(c)

    all_series = []
    seen: set = set()

    for vcol in search_order:
        for s in find_mms_series(decomp_df, vcol, min_size):
            names_key = frozenset(s["series_df"]["compound_name"])
            context_key = tuple(sorted(s["fixed_context"].items()))
            dup_key = (names_key, vcol, context_key)
            if dup_key not in seen:
                seen.add(dup_key)
                all_series.append(s)

    return all_series


# ---------------------------------------------------------------------------
# 5. Output table builder
# ---------------------------------------------------------------------------

def build_mms_results(series_list: list[dict]) -> pd.DataFrame:
    """Flatten series list into one DataFrame with series_id prepended."""
    if not series_list:
        return pd.DataFrame(columns=["series_id", "variable_col", "compound_name", "pic50", "Core"])

    chunks = []
    for i, s in enumerate(series_list, 1):
        chunk = s["series_df"].copy()
        chunk.insert(0, "series_id", i)
        chunk.insert(1, "variable_col", s["variable_col"])
        chunks.append(chunk)

    result = pd.concat(chunks, ignore_index=True)

    # Canonical column order: series_id, variable_col, compound_name, pic50, Core, R1..Rn
    r_cols = sorted(
        [c for c in result.columns if c.startswith("R")],
        key=lambda x: int(x[1:]) if x[1:].isdigit() else 999,
    )
    base = ["series_id", "variable_col", "compound_name", "pic50", "Core"]
    col_order = [c for c in base if c in result.columns] + [c for c in r_cols if c not in base]
    return result[col_order]


# ---------------------------------------------------------------------------
# 6. Plotting
# ---------------------------------------------------------------------------

def plot_mms_trends(
    series_list: list[dict],
    sort_by: str,
    output_path: str,
) -> None:
    """
    Dynamic subplot grid (max 4 per row).
    Each subplot: horizontal bar chart, y = variable_col SMILES (truncated at 30 chars),
    x = pIC50, bars colored RdYlGn by activity.
    """
    if not series_list:
        fig, ax = plt.subplots(figsize=(6, 3))
        ax.text(
            0.5, 0.5,
            "No MMS series found.\nCheck that the core matches enough compounds\n"
            "and --min-series-size is achievable.",
            ha="center", va="center", fontsize=11, transform=ax.transAxes,
        )
        ax.axis("off")
        plt.tight_layout()
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        plt.close()
        print(f"  Saved placeholder: {output_path}")
        return

    # Global colormap normalization across all series
    all_pic50 = [v for s in series_list for v in s["series_df"]["pic50"].dropna()]
    vmin = min(all_pic50)
    vmax = max(all_pic50)
    if vmin == vmax:
        vmin -= 0.5
        vmax += 0.5
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
    cmap = matplotlib.colormaps["RdYlGn"]

    n = len(series_list)
    ncols = min(4, n)
    nrows = math.ceil(n / ncols)

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(ncols * 5, nrows * 4),
        squeeze=False,
    )
    axes_flat = axes.flatten().tolist()

    for i, s in enumerate(series_list):
        ax = axes_flat[i]
        df = s["series_df"].copy()
        vcol = s["variable_col"]

        if sort_by == "pic50":
            df = df.sort_values("pic50", ascending=True)
        else:
            df = df.sort_values(vcol, ascending=True)

        raw_labels = df[vcol].fillna("(none)").astype(str)
        # Use Series.map for truncation (pandas 2.x compatible; not applymap)
        display_labels = raw_labels.map(lambda x: x[:30] + "..." if len(x) > 30 else x)

        colors = [cmap(norm(v)) for v in df["pic50"]]
        y_pos = range(len(df))

        ax.barh(y_pos, df["pic50"], color=colors, edgecolor="#333", linewidth=0.5)
        ax.set_yticks(list(y_pos))
        ax.set_yticklabels(display_labels.tolist(), fontsize=8)
        ax.set_xlabel("pIC50", fontsize=9)

        fixed_str = ""
        if s["fixed_context"]:
            fixed_str = "\n(" + ", ".join(f"{k}={v}" for k, v in s["fixed_context"].items()) + ")"
        ax.set_title(
            f"Series {i + 1} — varies at {vcol}{fixed_str}",
            fontsize=9, fontweight="bold",
        )
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", linestyle="--", alpha=0.3)

    # Hide unused axes
    for j in range(n, len(axes_flat)):
        axes_flat[j].set_visible(False)

    plt.suptitle("MMS Activity Trends", fontsize=12, fontweight="bold")
    plt.tight_layout()

    # Colorbar — added after tight_layout to avoid layout conflict
    sm = cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    fig.colorbar(sm, ax=axes_flat[:n], label="pIC50", shrink=0.6, pad=0.02)
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ---------------------------------------------------------------------------
# 7. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Matched Molecular Series (MMS) Analysis",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input",            required=True,
                        help="Path to compound CSV (compound_name, smiles, pic50)")
    parser.add_argument("--core",             required=True,
                        help="Core SMILES or SMARTS (use [*:1] for attachment point)")
    parser.add_argument("--rgroup-col",       default="R1",
                        help="Preferred R-group column to treat as variable position")
    parser.add_argument("--min-series-size",  type=int, default=3,
                        help="Minimum series size to report")
    parser.add_argument("--sort-by",          default="pic50",
                        choices=["pic50", "rgroup"],
                        help="Sort order within each series subplot")
    parser.add_argument("--output-dir",       default="output",
                        help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    csv_path  = os.path.join(args.output_dir, "mms_results.csv")
    plot_path = os.path.join(args.output_dir, "mms_activity_trend.png")

    # --- Load ---
    df = load_compounds(args.input)
    if df.empty:
        print("No valid compounds — exiting.")
        sys.exit(0)

    # --- Parse core ---
    try:
        core_mol = parse_core(args.core)
    except ValueError as e:
        print(f"ERROR: {e}")
        sys.exit(1)
    print(f"Core parsed successfully.")

    # --- Decompose ---
    decomp_df, _ = decompose_rgroups(df, core_mol)

    if decomp_df.empty:
        print("No compounds matched the core — no MMS possible.")
        pd.DataFrame(columns=["series_id", "variable_col", "compound_name", "pic50", "Core"]).to_csv(
            csv_path, index=False
        )
        plot_mms_trends([], args.sort_by, plot_path)
        sys.exit(0)

    # --- Find MMS ---
    series_list = find_all_mms(decomp_df, args.rgroup_col, args.min_series_size)

    # --- Print summary ---
    print(f"\nMMS Series found: {len(series_list)}")
    for i, s in enumerate(series_list, 1):
        n = len(s["series_df"])
        fixed_str = (
            " | fixed: " + str(s["fixed_context"]) if s["fixed_context"] else ""
        )
        print(f"  Series {i}: variable={s['variable_col']}, {n} members{fixed_str}")
        for _, row in s["series_df"].iterrows():
            rval = row.get(s["variable_col"], "?")
            print(f"    {row['compound_name']:30s}  {s['variable_col']}={rval}  pIC50={row['pic50']:.2f}")

    # --- Save CSV ---
    results_df = build_mms_results(series_list)
    results_df.to_csv(csv_path, index=False)
    print(f"\nSaved: {csv_path}")

    # --- Plot ---
    print("\nGenerating plot...")
    plot_mms_trends(series_list, args.sort_by, plot_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
