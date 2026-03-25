import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")

import argparse
import os

import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger
from rdkit.Chem import Draw
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.rdRGroupDecomposition import RGroupDecompose

RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_compounds(path: str) -> pd.DataFrame:
    """Load compound CSV; validate SMILES; return df with mol column."""
    df = pd.read_csv(path)
    required = {"compound_name", "smiles"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"CSV missing required columns: {missing}")

    n_total = len(df)

    def _parse(row):
        smi = str(row["smiles"]) if pd.notna(row["smiles"]) else ""
        return Chem.MolFromSmiles(smi) if smi else None

    df["mol"] = df.apply(_parse, axis=1)

    invalid = df[df["mol"].isna()]
    for _, row in invalid.iterrows():
        print(f"  [WARN] Invalid/empty SMILES for '{row['compound_name']}' — skipping")

    df = df[df["mol"].notna()].reset_index(drop=True)
    n_valid = len(df)
    print(f"Loaded: {n_total} | Valid: {n_valid} | Skipped: {n_total - n_valid}")

    if "pic50" in df.columns:
        df["pic50"] = pd.to_numeric(df["pic50"], errors="coerce")
    else:
        df["pic50"] = np.nan

    return df


# ---------------------------------------------------------------------------
# 2. Core selection
# ---------------------------------------------------------------------------

def select_core(df: pd.DataFrame, core_arg: str) -> tuple[str, Chem.Mol]:
    """Parse or auto-select the decomposition core. Returns (label, core_mol)."""
    if core_arg.lower() != "auto":
        core_mol = Chem.MolFromSmarts(core_arg)
        if core_mol is None:
            raise ValueError(f"Invalid core SMARTS: '{core_arg}'")
        print(f"Core selected: {core_arg}")
        return core_arg, core_mol

    # Auto mode — most frequent Murcko scaffold
    scaffolds = []
    for _, row in df.iterrows():
        scaf = MurckoScaffold.GetScaffoldForMol(row["mol"])
        smi = Chem.MolToSmiles(scaf, canonical=True) if scaf else ""
        scaffolds.append(smi)

    counts = pd.Series(scaffolds).value_counts()
    if counts.empty or counts.index[0] == "":
        fallback = "N1CCNCC1"
        print(f"  [WARN] No scaffolds found — falling back to default: {fallback}")
        core_mol = Chem.MolFromSmarts(fallback)
        return fallback, core_mol

    best_smiles = counts.index[0]
    core_mol = Chem.MolFromSmiles(best_smiles)
    if core_mol is None:
        raise ValueError(f"Auto-core SMILES could not be parsed: {best_smiles}")

    label = f"auto:{best_smiles}"
    print(f"Core selected (auto): {best_smiles}  [{counts.iloc[0]}/{len(df)} compounds]")
    return label, core_mol


# ---------------------------------------------------------------------------
# 3. R-group decomposition
# ---------------------------------------------------------------------------

def decompose_rgroups(
    df: pd.DataFrame,
    core_mol: Chem.Mol,
) -> tuple[pd.DataFrame, list[str]]:
    """Run RGroupDecompose; return (rgroup_df, unmatched_names)."""
    mols  = df["mol"].tolist()
    names = df["compound_name"].tolist()

    results, unmatched_indices = RGroupDecompose([core_mol], mols, asSmiles=True)

    unmatched_names = [names[i] for i in unmatched_indices]
    matched_indices = [i for i in range(len(mols)) if i not in unmatched_indices]

    print(f"Decomposition: {len(results)} matched | {len(unmatched_names)} unmatched")
    if unmatched_names:
        print(f"  Unmatched: {unmatched_names}")

    if not results:
        return pd.DataFrame(), unmatched_names

    rgroup_df = pd.DataFrame(results)
    rgroup_df.insert(0, "compound_name", [names[i] for i in matched_indices])
    return rgroup_df, unmatched_names


# ---------------------------------------------------------------------------
# 4. SAR table
# ---------------------------------------------------------------------------

def build_sar_table(
    df: pd.DataFrame,
    rgroup_df: pd.DataFrame,
    matched_names: list[str],
) -> pd.DataFrame:
    """Join metadata with decomposition results; sort by pIC50."""
    if rgroup_df.empty:
        return pd.DataFrame()

    meta = df[df["compound_name"].isin(matched_names)][["compound_name", "pic50"]]
    sar = pd.merge(meta, rgroup_df, on="compound_name", how="inner")

    # Dynamic R-column sort: R1, R2, ..., R12 in numeric order
    r_cols = sorted(
        [c for c in sar.columns if c.startswith("R") and c != "Core"],
        key=lambda x: int(x[1:]) if x[1:].isdigit() else 999,
    )

    # Reorder: compound_name, pic50, Core, R1..Rn
    ordered_cols = ["compound_name", "pic50", "Core"] + r_cols
    ordered_cols = [c for c in ordered_cols if c in sar.columns]
    sar = sar[ordered_cols]

    if "pic50" in sar.columns and sar["pic50"].notna().any():
        sar = sar.sort_values("pic50", ascending=False, na_position="last")

    return sar.reset_index(drop=True)


# ---------------------------------------------------------------------------
# 5. Grid image
# ---------------------------------------------------------------------------

def plot_rgroup_grid(
    sar_table: pd.DataFrame,
    core_mol: Chem.Mol,
    output_path: str,
) -> None:
    """Draw core + top R-group variants as a PIL grid image."""
    r_cols = sorted(
        [c for c in sar_table.columns if c.startswith("R") and c != "Core"],
        key=lambda x: int(x[1:]) if x[1:].isdigit() else 999,
    )

    if sar_table.empty or not r_cols:
        print("No matched compounds or R-group columns — skipping grid image.")
        return

    mols_to_draw = [core_mol]
    labels = ["Core"]

    # Up to 3 R columns, top 3 variants each
    for r_col in r_cols[:3]:
        top_smiles = (
            sar_table[r_col]
            .dropna()
            .value_counts()
            .head(3)
            .index
            .tolist()
        )
        for smi in top_smiles:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                mols_to_draw.append(mol)
                # Truncate long SMILES in legend
                legend = f"{r_col}: {smi[:24]}{'...' if len(smi) > 24 else ''}"
                labels.append(legend)
            else:
                print(f"  [WARN] Could not parse R-group SMILES: {smi!r} — skipping")

    if len(mols_to_draw) == 0:
        print("No drawable molecules — skipping grid image.")
        return

    img = Draw.MolsToGridImage(
        mols_to_draw,
        molsPerRow=4,
        subImgSize=(300, 300),
        legends=labels,
    )
    img.save(output_path, dpi=(150, 150))
    print(f"Grid image saved: {output_path}")


# ---------------------------------------------------------------------------
# 6. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="R-group Decomposition + SAR Table",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, help="Path to compound CSV")
    parser.add_argument("--core", default="N1CCNCC1",
                        help='Core SMARTS or "auto" for most frequent Murcko scaffold')
    parser.add_argument("--output-dir", default="output", help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    csv_path  = os.path.join(args.output_dir, "rgroup_table.csv")
    grid_path = os.path.join(args.output_dir, "rgroup_summary.png")

    # Load
    df = load_compounds(args.input)

    if df.empty:
        pd.DataFrame(columns=["compound_name", "pic50", "Core"]).to_csv(csv_path, index=False)
        print("No valid compounds — exiting.")
        sys.exit(0)

    # Core
    core_label, core_mol = select_core(df, args.core)

    # Decompose
    rgroup_df, unmatched_names = decompose_rgroups(df, core_mol)

    if rgroup_df.empty:
        pd.DataFrame(columns=["compound_name", "pic50", "Core"]).to_csv(csv_path, index=False)
        print("No compounds matched the core — exiting.")
        sys.exit(0)

    # SAR table
    matched_names = [n for n in df["compound_name"].tolist() if n not in unmatched_names]
    sar_table = build_sar_table(df, rgroup_df, matched_names)

    # Save CSV
    sar_table.to_csv(csv_path, index=False)
    print(f"\nSAR table ({len(sar_table)} rows):")
    print(sar_table.to_string(index=False))
    print(f"\nResults saved: {csv_path}")

    # Grid image
    plot_rgroup_grid(sar_table, core_mol, grid_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
