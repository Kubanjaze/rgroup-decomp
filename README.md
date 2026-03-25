# rgroup-decomp

**Phase 12 — R-group Decomposition + SAR Table**
Track 1 — Cheminformatics Core

Decomposes a compound set into a shared scaffold + variable R-groups using RDKit's
R-group decomposition. Outputs a SAR table and a grid visualization of R-group variants.

## Why R-group decomposition?

R-group decomposition is the foundation of lead optimisation SAR tables. Given a series
sharing a common scaffold, it answers: "What substituent is at each position, and how
does changing it affect activity?" The output maps each compound to its Core SMILES +
R1, R2, ... Rn SMILES — enabling direct comparison of substituent effects.

## Quickstart

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt

PYTHONUTF8=1 .venv/Scripts/python main.py --input data/kras_g12c_inhibitors.csv --core "N1CCNCC1"
# PowerShell:
$env:PYTHONUTF8=1; .venv\Scripts\python main.py --input data\kras_g12c_inhibitors.csv --core "N1CCNCC1"
```

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--input` | required | Path to compound CSV |
| `--core` | `N1CCNCC1` | Core SMARTS, or `auto` for most frequent Murcko scaffold |
| `--output-dir` | `output` | Output directory |

## Outputs

| File | Description |
|---|---|
| `output/rgroup_table.csv` | Compound × R-group SMILES matrix + pIC50 |
| `output/rgroup_summary.png` | Grid image: core + top-3 variants per R position |

## Core SMARTS guidance

- Best results with explicit attachment points, e.g. `"[*:1]N1CCN([*:2])CC1"` (N-substituted piperazine)
- Without attachment points, RDKit infers them — results are usually correct but less predictable
- Use `--core auto` to let the pipeline select the most frequent Murcko scaffold automatically

## Notes

- Invalid or empty SMILES are skipped; pipeline does not crash
- Compounds not matching the core are reported as unmatched (e.g., olomorasib with piperazine core)
- R-group column count (R1, R2, ...) is dynamic — depends on core and dataset
- R-group SMILES contain `[*:N]` dummy atoms at attachment points — this is expected
- RDKit recommended install: `conda install -c conda-forge rdkit`
