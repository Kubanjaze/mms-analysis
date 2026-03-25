# Phase 15 — Matched Molecular Series (MMS) Analysis

**Version:** 1.1 (as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib

---

## 1. Project Overview

### Goal

Given a set of compounds sharing a common scaffold and a varying substituent position,
identify Matched Molecular Series (MMS): groups of 3+ compounds that differ only at a
single R-group position. For each series, plot the activity trend (pIC50 vs R-group)
to reveal SAR patterns.

```bash
python main.py --input data/kras_g12c_inhibitors.csv --core "c1ccc2ncc(cc2c1)" --rgroup-col R1
```

Outputs:
- `output/mms_results.csv` — series table: compound_name, core_smiles, R1_smiles, pIC50
- `output/mms_activity_trend.png` — bar chart per series: x = R-group SMILES, y = pIC50

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Matched Molecular Series | 3+ compounds sharing the same core, varying at exactly one R-group position |
| MMS vs MMP | MMP = pairwise transformation; MMS = series of 3+ with same core + variable R |
| SAR trend visualization | Bar chart ordered by pIC50; x-labels = R-group SMILES; color by activity |
| R-group extraction | Reuse Phase 12 `RGroupDecompose` — already know the API |
| Series filtering | Filter decomposed table to rows where exactly one R column varies |

### Domain Context

While Phase 08 (MMP) looked at pairwise structural changes, MMS analysis reveals
multi-point SAR: "as we scan through R1 = F → Cl → Br → CF₃, does potency increase
monotonically?" This is the core of lead optimization — identifying productive
substitution trends before committing to expensive synthesis.

For KRAS G12C inhibitors, the critical back-pocket substituents drive most of the
potency variation. A well-formed MMS would show: small halogens → moderate activity,
bulky hydrophobic groups → high activity.

---

## 2. Architecture

```
mms-analysis/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv
└── output/
    ├── mms_results.csv
    └── mms_activity_trend.png
```

---

## 3. Input Format

Reuse the existing KRAS G12C inhibitors CSV from Phase 12 (rgroup-decomp):

```csv
compound_name,smiles,pic50
sotorasib,C(F)(F)(F)c1cc...,...
adagrasib,...,...
divarasib,...,...
olomorasib,...,...
```

The seed dataset only has 4 compounds — too few to form a true MMS (requires 3+ with
identical core AND varying R). To enable a real demonstration, this phase introduces a
**synthetic extension**: 6 additional hypothetical KRAS G12C analogues with the same
Murcko core as sotorasib but different R1 substituents, spanning a potency range.

Extended seed CSV: 10 compounds total (4 real + 6 synthetic analogues).

---

## 4. MMS Definitions

### Core
The Murcko scaffold (or user-supplied SMARTS/SMILES core) that all series members share.

### Series membership
After `RGroupDecompose`, compounds form a series if:
- They all matched the core (appear in the decomposed table)
- They share the same values for ALL R columns EXCEPT exactly one

### Series size filter
Only series with ≥ 3 members are reported (configurable via `--min-series-size`).

### Activity trend
For each series, sort members by R-group SMILES alphabetically (as a proxy for
structural order) or by pIC50 ascending — configurable via `--sort-by`.

---

## 5. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Read CSV with `compound_name`, `smiles`, `pic50`
- Validate required columns
- Coerce `pic50` to numeric; warn on NaN
- Parse SMILES → mol; skip invalid with warning
- Return df with columns `[compound_name, smiles, pic50, mol]`

### `decompose_rgroups(df, core_smiles)` → pd.DataFrame
- Use `RGroupDecompose([core_mol], mols, asSmiles=True)` — same API as Phase 12
- Return decomposed table with `compound_name`, `Core`, `R1`, `R2`, ... columns
- Log: N matched, N unmatched

### `find_mms(decomp_df, min_size)` → list[pd.DataFrame]
- Identify R columns: `[c for c in cols if c.startswith("R")]`
- For each R column as the "variable" column:
  - Group by all OTHER R columns (the "fixed" columns)
  - For each group with ≥ min_size members: yield a series DataFrame
- Return list of series DataFrames (each has compound_name, R columns, pic50)

### `plot_mms_trends(series_list, output_path)`
- One subplot per series (up to 4 per figure row)
- Each subplot: horizontal bar chart, y = R-group SMILES (truncated at 30 chars),
  x = pIC50, bars colored by activity (RdYlGn gradient)
- Title: "Series N — varies at R{k}" with fixed R context
- Save at 150 dpi

### `main()`
- `--input` (required)
- `--core` (required): SMILES or SMARTS string for the core
- `--min-series-size` (default: 3)
- `--sort-by` (default: `pic50`): `pic50` or `rgroup`
- `--output-dir` (default: output)
- Print: series summary to stdout

---

## 6. Seed Data Design

To guarantee at least one valid MMS, the extended CSV adds 6 synthetic sotorasib
analogues. All share sotorasib's pyrimidine-acrylamide core scaffold but vary the
trifluoromethyl/aryl back-pocket substituent (R1):

| compound_name | R1 description | pIC50 (synthetic) |
|---|---|---|
| sotorasib | CF₃ | 9.74 |
| analog_F | F | 7.20 |
| analog_Cl | Cl | 7.85 |
| analog_Me | methyl | 7.50 |
| analog_OMe | methoxy | 7.10 |
| analog_Ph | phenyl | 8.60 |
| analog_CF3Ph | CF₃-phenyl | 9.40 |

The SMILES for analogues will be constructed as minimal valid structures sharing the
decomposable core, not full drug-like molecules. This is explicitly documented as
illustrative.

---

## 7. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv --core "<core_smiles>"

# Expected:
# - At least 1 series with ≥ 3 members found
# - mms_results.csv: compound_name, Core, R1, pic50
# - mms_activity_trend.png: at least 1 subplot with bars
# - Trend: analog_CF3Ph > sotorasib > analog_Cl > analog_Me > analog_F > analog_OMe
```

---

## 8. Risks / Assumptions / Next Step

**Risks:**
- Core SMILES must be a valid substructure match for all intended series members —
  if the core is too specific, analogues won't match
- `RGroupDecompose` may split at unexpected positions if the core has ambiguous
  attachment points — need to verify decomposition manually on seed data
- With only 4 real compounds, the "real" MMS signal is weak; the synthetic extension
  is the primary demonstration vehicle

**Assumptions:**
- All compounds in a series are assumed to have numeric pIC50 (NaN rows excluded)
- Core is specified as a SMILES string (not SMARTS); converted to mol with
  `Chem.MolFromSmiles(core)` then used in `RGroupDecompose`
- Synthetic analogues are illustrative only — document clearly in README

**Next step:** Phase 16 — Free-Wilson Analysis. Decompose activity contributions of
individual R-group substituents into additive free-energy terms.

---

## 9. Actual Results (as-built)

### Run command
```bash
PYTHONUTF8=1 python main.py --input data/kras_g12c_inhibitors.csv --core "C=CC(=O)Nc1ccc([*:1])cc1"
```

### Results

- 11 rows loaded; 7 valid (4 real drugs skipped — blank SMILES/pIC50 by design)
- All 7 synthetic analogues matched the core; 0 unmatched
- 1 MMS series found (all 7 compounds vary at R1; single-R-column path exercised)
- Activity trend: analog_OMe (7.10) < analog_F (7.20) < analog_Me (7.50) < analog_Cl (7.85) < analog_Ph (8.60) < analog_CF3Ph (9.40) < sotorasib_like_CF3 (9.74)
- R1 SMILES in output use RDKit's `[*:1]` notation (e.g., `F[*:1]`, `Cl[*:1]`)

### Deviations from plan

- `cm.get_cmap()` replaced with `matplotlib.colormaps["RdYlGn"]` (deprecated in matplotlib 3.7)
- Colorbar added after `plt.tight_layout()` (not before) to avoid `UserWarning` about incompatible axes
- `--rgroup-col` flag uses `args.rgroup_col` (argparse hyphen-to-underscore conversion) — no naming conflict unlike `--lambda` in Phase 13
- Core parsing: `Chem.MolFromSmiles("C=CC(=O)Nc1ccc([*:1])cc1")` succeeds in RDKit (wildcard atom with map number is valid SMILES)
