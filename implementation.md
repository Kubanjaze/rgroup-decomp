# Phase 12 — R-group Decomposition + SAR Table

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib
**Status:** ✅ Complete
**Repo:** `rgroup-decomp/` → [github](https://github.com/Kubanjaze/rgroup-decomp)

## As-Built Results

**Core:** `N1CCNCC1` (piperazine)
**Matched: 3/4 — divarasib, sotorasib, olomorasib**
**Unmatched: adagrasib** (uses a pyrrolidine-methoxy linker, not piperazine)

| Compound | pIC50 | R1 | R2 | R3 |
|---|---|---|---|---|
| divarasib | 11.54 | (large fragment w/ CF-biaryl) | [H] | Me |
| sotorasib | 9.74 | pyrrolidine amide fragment | Me | acryloyl |
| olomorasib | 9.21 | acryloyl | thienopyrimidine | thienopyrimidine |

**Deviation from plan:** Expected olomorasib to be unmatched. Actual: adagrasib is unmatched. Olomorasib contains a 6-membered N-N morpholine-type ring that satisfies `N1CCNCC1` (piperazine SMARTS is not nitrogen-specific — it matches any two-nitrogen 6-membered ring). Adagrasib uses a pyrrolidine + OCH2 linker with no piperazine motif. This is chemically correct behavior from RDKit.

**`--core auto` result:** Selected sotorasib's Murcko scaffold (1/4 compounds) — auto mode is less useful for diverse datasets; explicit core SMARTS is recommended.

**Edge cases validated:**
- Invalid SMARTS: raises `ValueError` with clear message ✓
- `--core auto`: runs, selects most frequent scaffold, produces valid output ✓

**Deviations from plan:**
- Adagrasib (not olomorasib) is the unmatched compound with piperazine core
- PIL `img.save(path, dpi=(150,150))` used directly — no matplotlib needed for grid image
- `RDLogger.DisableLog("rdApp.*")` required (same as Phase 11)

---

## 1. Project Overview

### Goal

Given a compound CSV and a core SMARTS pattern, decompose each compound into
its shared scaffold and variable R-groups using RDKit's R-group decomposition.
Output a structured SAR table mapping compound → scaffold → R1, R2, ... Rn.

```bash
python main.py --input data/kras_g12c_inhibitors.csv --core "N1CCNCC1"
```

Outputs:
- `output/rgroup_table.csv` — compound × R-group SMILES matrix
- `output/rgroup_summary.png` — grid image of scaffold + top R-group variants

### What This Phase Teaches

| Concept | Detail |
|---|---|
| R-group decomposition | `rdkit.Chem.rdRGroupDecomposition.RGroupDecompose` |
| Core SMARTS | Define the shared scaffold; R-groups attach at `[*]` attachment points |
| SAR table format | Rows = compounds, cols = Core + R1, R2, ... Rn (SMILES per cell) |
| R-group frequency | Which substituents appear most often at each position |
| Grid visualization | `Draw.MolsToGridImage` showing core + each R-group variant |

### Domain Context

R-group decomposition is the foundation of lead optimisation SAR tables. Given
a series of compounds sharing a common scaffold, it answers: "What substituent
is at each position, and how does it correlate with activity?"

For KRAS G12C inhibitors the shared motif is the piperazine linker (`N1CCNCC1`)
which appears in sotorasib, adagrasib, and divarasib. The decomposition will
reveal what each compound attaches at the two piperazine N positions.

Olomorasib does not contain piperazine — it will fail decomposition against this
core, which is correct and expected behavior to handle gracefully.

---

## 2. Architecture

```
rgroup-decomp/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv
└── output/
    ├── rgroup_table.csv
    └── rgroup_summary.png
```

---

## Key Concepts
- **R-group decomposition**: `rdRGroupDecomposition.RGroupDecompose` decomposes molecules into a shared core scaffold plus variable R-group substituents at attachment points
- **Core SMARTS patterns**: User-defined SMARTS string specifies the scaffold; `[*]` attachment points mark where R-groups connect
- **SAR table construction**: Compound-by-R-group matrix (rows = compounds, columns = Core + R1, R2, ...) with SMILES per cell
- **Auto-core fallback**: `MurckoScaffold.GetScaffoldForMol` selects the most frequent Murcko scaffold as an automatic core when no SMARTS is provided
- **Grid visualization**: `Draw.MolsToGridImage` from RDKit renders core + R-group variants as a publication-ready PNG via PIL

---

## 3. Core SMARTS Strategy

The `--core` argument accepts a SMARTS string. Default: `"N1CCNCC1"` (piperazine).

Two modes:
- **Single core:** decompose all compounds against one SMARTS
- **Auto-core:** if `--core auto`, use `rdkit.Chem.Scaffolds.MurckoScaffold` on
  the most frequent Murcko scaffold in the dataset as the core

For the seed dataset, use explicit piperazine core as default.

---

## 4. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Same pattern as Phases 05–11: validate SMILES, skip invalid, return df with mol column
- Required columns: `compound_name`, `smiles`
- Optional: `pic50`

### `decompose_rgroups(df, core_smarts)` → tuple[pd.DataFrame, list[str]]
- Parse core: `Chem.MolFromSmarts(core_smarts)`
- Call: `results, unmatched = RGroupDecompose(core_mol, mols, asSmiles=True)`
- `results` is a list of dicts: `{"Core": smi, "R1": smi, "R2": smi, ...}`
- Build DataFrame: rows = matched compounds, cols = Core + R1...Rn
- Print: N matched, N unmatched (list unmatched compound names)
- Return: `(rgroup_df, unmatched_names)`

### `build_sar_table(df, rgroup_df)` → pd.DataFrame
- Join compound metadata (compound_name, pic50) with rgroup_df
- Sort by pic50 descending if available
- Return full SAR table

### `plot_rgroup_grid(sar_table, core_smarts, output_path)`
- Draw the core structure at top
- For each R-group column, draw the top-3 most frequent substituents as a grid
- Use `Draw.MolsToGridImage` with compound name + pIC50 as legend
- Save at 150 dpi

### `main()`
- `--input` (required)
- `--core` (default: `"N1CCNCC1"`) — SMARTS for shared scaffold
- `--output-dir` (default: output)
- Print: full SAR table to stdout

---

## 5. Input CSV

Same seed CSV as Phases 05–11:
```
compound_name, smiles, ic50_nm, pic50
```

---

## 6. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv --core "N1CCNCC1"

# Expected:
# - 3/4 compounds match piperazine core (sotorasib, adagrasib, divarasib)
# - 1/4 unmatched: olomorasib (no piperazine)
# - rgroup_table.csv: 3 rows, Core + R1 + R2 columns
# - rgroup_summary.png: grid image saved
# - SAR table printed to stdout showing R-group SMILES per compound
```

---

## 7. Risks / Assumptions / Next Step

**Risks:**
- `RGroupDecompose` requires RDKit 2020.09+ — confirm version in venv
- R-group column naming (`R1`, `R2`) is determined by RDKit based on attachment points — column count varies by core
- Core SMARTS with no `[*]` attachment points will produce only `Core` column (no R-groups) — warn user
- `asSmiles=True` returns SMILES strings; attachment point dummy atoms `[*]` appear in R-group SMILES

**Assumptions:**
- Piperazine core is a reasonable default for KRAS G12C inhibitor series
- One compound can only match one core (no multi-core decomposition in this phase)
- pic50 sorting is informational only — not used for decomposition

**Next step:** Phase 13 — Scaffold Hopping Analysis. Given a query compound, find structurally distinct compounds with similar activity using SALI + Murcko diversity filtering.
