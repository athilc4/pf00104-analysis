#!/usr/bin/env python

"""
Build ESR1 LBD master table by merging:
- Conservation scores
- Functional residue annotation
- Pathogenic residue annotation
- Helix/region (from 1A52 helix ranges)

Output:
    results/esr1_master_table.csv
"""

from pathlib import Path
import pandas as pd


def assign_helix(residue: int, helix_df: pd.DataFrame) -> str:
    """
    Given an ESR1 residue number and a helix ranges table (1A52),
    return the helix label, or 'Non-helical' if it doesn't fall in any range.
    """
    for _, row in helix_df.iterrows():
        start, end = int(row["Start"]), int(row["End"])
        if start <= residue <= end:
            return row["Helix"]
    return "Non-helical"


def main():
    ROOT = Path(__file__).resolve().parents[1]
    results_dir = ROOT / "results"
    data_dir = ROOT / "data"
    results_dir.mkdir(parents=True, exist_ok=True)

    # 1) Load conservation table
    cons_path = results_dir / "esr1_conservation_filtered.csv"
    cons_df = pd.read_csv(cons_path)

    if "ESR1_resnum" not in cons_df.columns:
        raise ValueError(
            "Conservation table has no 'ESR1_resnum' column.\n"
            "Run msa_conservation_from_jalview.py with --target-id and --target-start."
        )

    cons_df["ESR1_resnum"] = pd.to_numeric(cons_df["ESR1_resnum"], errors="coerce")
    cons_df = cons_df[cons_df["ESR1_resnum"].notna()].copy()
    cons_df["Residue"] = cons_df["ESR1_resnum"].astype(int)
    cons_df = cons_df[["Residue", "conservation_score"]].drop_duplicates(subset=["Residue"])

    # 2) Functional residues
    func_path = data_dir / "esr1_lbd_functional_residues.csv"
    func_df = pd.read_csv(func_path)  # Residue, Helix_or_Region, Functional_Category

    # 3) Pathogenic residues
    path_path = data_dir / "esr1_lbd_pathogenic_residues.csv"
    path_df = pd.read_csv(path_path)
    path_df = path_df.rename(columns={"Functional_Category": "Pathogenic_Category"})

    # 4) Helix ranges (from 1A52)
    helix_path = data_dir / "1A52_helix_ranges.csv"
    helix_df = pd.read_csv(helix_path)  # Helix, Start, End

    # 5) Build master
    master = cons_df.copy()

    # Join functional annotation
    master = master.merge(
        func_df[["Residue", "Functional_Category"]],
        on="Residue",
        how="left",
    )
    master["is_functional"] = master["Functional_Category"].notna()

    # Join pathogenic annotation
    master = master.merge(
        path_df[["Residue", "Pathogenic_Category"]],
        on="Residue",
        how="left",
    )
    master["is_pathogenic"] = master["Pathogenic_Category"].notna()

    # Map helix/region
    master["Helix"] = master["Residue"].apply(lambda r: assign_helix(r, helix_df))

    out_path = results_dir / "esr1_master_table.csv"
    master.to_csv(out_path, index=False)
    print(f"[INFO] Saved master table to {out_path}")


if __name__ == "__main__":
    main()
