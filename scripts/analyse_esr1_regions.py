#!/usr/bin/env python

"""
Region/helix analyses for ESR1 LBD:
- Group 2 style: structural region patterns
- Group F: region-wise mutation density (E2)

Input:
    results/esr1_master_table.csv

Outputs:
    results/esr1_region_stats.csv
    figures/esr1_pathogenic_density_per_helix.png
    figures/esr1_pathogenic_counts_per_helix.png
"""

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


def main():
    ROOT = Path(__file__).resolve().parents[1]
    results_dir = ROOT / "results"
    figures_dir = ROOT / "figures"
    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    master_path = results_dir / "esr1_master_table.csv"
    master = pd.read_csv(master_path)

    if "Helix" not in master.columns:
        raise ValueError("Master table missing 'Helix' column.")
    if "is_functional" not in master.columns or "is_pathogenic" not in master.columns:
        raise ValueError("Master table missing functional/pathogenic flags.")

    # Group by helix/region
    region_df = (
        master
        .groupby("Helix", dropna=False)
        .agg(
            n_residues=("Residue", "count"),
            n_functional=("is_functional", "sum"),
            n_pathogenic=("is_pathogenic", "sum"),
            mean_conservation=("conservation_score", "mean"),
        )
        .reset_index()
    )

    region_df["pathogenic_density"] = region_df["n_pathogenic"] / region_df["n_residues"]
    region_df["functional_density"] = region_df["n_functional"] / region_df["n_residues"]

    # Sort helices in logical order
    helix_order = [
        "Helix 3", "Helix 4", "Helix 5", "Helix 6", "Helix 7",
        "Helix 8", "Helix 9", "Helix 10", "Helix 11", "Helix 12",
        "Non-helical",
    ]
    region_df["Helix"] = region_df["Helix"].astype(str)
    region_df["Helix_order"] = region_df["Helix"].apply(
        lambda h: helix_order.index(h) if h in helix_order else len(helix_order)
    )
    region_df = region_df.sort_values("Helix_order")

    # Save table
    out_csv = results_dir / "esr1_region_stats.csv"
    region_df.drop(columns=["Helix_order"]).to_csv(out_csv, index=False)
    print(f"[INFO] Saved region stats to {out_csv}")

    # Barplot: pathogenic density per helix
    plt.figure(figsize=(8, 4))
    plt.bar(region_df["Helix"], region_df["pathogenic_density"])
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Pathogenic density (# pathogenic / # residues)")
    plt.title("Pathogenic variant density per helix/region")
    plt.tight_layout()
    out_fig = figures_dir / "esr1_pathogenic_density_per_helix.png"
    plt.savefig(out_fig, dpi=300)
    plt.close()
    print(f"[INFO] Saved {out_fig}")

    # Barplot: raw pathogenic counts per helix
    plt.figure(figsize=(8, 4))
    plt.bar(region_df["Helix"], region_df["n_pathogenic"])
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Number of pathogenic residues")
    plt.title("Pathogenic residues per helix/region")
    plt.tight_layout()
    out_fig = figures_dir / "esr1_pathogenic_counts_per_helix.png"
    plt.savefig(out_fig, dpi=300)
    plt.close()
    print(f"[INFO] Saved {out_fig}")


if __name__ == "__main__":
    main()
