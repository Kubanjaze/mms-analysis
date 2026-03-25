# mms-analysis

**Phase 15 — Matched Molecular Series (MMS) Analysis**
Track 1 — Cheminformatics Core

Identifies Matched Molecular Series: groups of ≥3 compounds that share the same
core scaffold and differ at exactly one R-group position. Plots the activity trend
(pIC50 vs R-group) for each series to reveal SAR patterns.

## MMS vs MMP

| | MMP | MMS |
|---|---|---|
| Scope | Pairwise | Series of 3+ |
| Question | "What happens when A→B?" | "How does activity trend across R1=F→Cl→Me→CF₃?" |
| Phase | 08 | 15 |

## Synthetic data disclaimer

> **The dataset includes synthetic, illustrative analogues.** The seven `analog_*`
> and `sotorasib_like_CF3` entries are minimal molecules designed to demonstrate
> MMS decomposition — they are NOT real KRAS G12C inhibitors. The four real drug
> names (sotorasib, adagrasib, divarasib, olomorasib) are present as placeholder
> rows with blank SMILES/pIC50 and will be skipped by the loader. To include the
> real drugs, populate their `smiles` and `pic50` columns with data from a licensed
> source (e.g., ChEMBL) and choose a core that substructure-matches all of them.

## Quickstart

```bash
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt

PYTHONUTF8=1 .venv\Scripts\python main.py \
  --input data/kras_g12c_inhibitors.csv \
  --core "C=CC(=O)Nc1ccc([*:1])cc1"
```

On Windows PowerShell:

```powershell
$env:PYTHONUTF8=1
.venv\Scripts\python main.py --input data/kras_g12c_inhibitors.csv --core "C=CC(=O)Nc1ccc([*:1])cc1"
```

## About the core string

The demo core `C=CC(=O)Nc1ccc([*:1])cc1` is an acrylamide-aniline scaffold with a
single attachment point `[*:1]` at the para position of the aniline ring. This forces
`RGroupDecompose` to produce exactly one R-group column (R1), making the MMS series
unambiguous.

**Why `[*:1]`?** RDKit's `RGroupDecompose` requires explicit attachment points
(dummy atoms with map numbers) to define where R-groups are extracted. A bare
aromatic ring without attachment points may cause RDKit to choose unexpected
fragmentation sites.

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--input` | required | Path to compound CSV |
| `--core` | required | Core SMILES/SMARTS (include `[*:1]` for attachment) |
| `--rgroup-col` | R1 | Preferred variable R-group column |
| `--min-series-size` | 3 | Minimum members per series |
| `--sort-by` | pic50 | Sort order within series: `pic50` or `rgroup` |
| `--output-dir` | output | Output directory |

## Outputs

| File | Description |
|---|---|
| `output/mms_results.csv` | Flat table of all series members: series_id, variable_col, compound_name, pic50, Core, R1... |
| `output/mms_activity_trend.png` | One horizontal bar subplot per series; bars colored by pIC50 (RdYlGn) |

## Notes

- **RDKit install:** `conda install -c conda-forge rdkit` is the recommended path;
  `pip install rdkit` works on most modern systems.
- **NaN handling:** Rows missing SMILES, invalid SMILES, or non-numeric pIC50 are
  skipped with a per-row warning and summary count.
- **Single R-column case:** When the core has one attachment point, all matched
  compounds belong to one candidate group. If ≥3 match and have ≥2 distinct R1
  values, they form a valid series.
- **Import ordering constraints** (preserved from prior phases in this track):
  - Windows UTF-8 stdout/stderr fix appears before all other imports.
  - `matplotlib.use("Agg")` is called immediately after `import matplotlib` and
    before `import matplotlib.pyplot`.
  - `RDLogger.DisableLog("rdApp.*")` suppresses RDKit C++ output.
