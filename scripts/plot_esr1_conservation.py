#!/usr/bin/env python

"""
Plot ESR1 LBD conservation profile using the corrected residue numbering.

Input:
    results/esr1_conservation_filtered.csv

Output:
    figures/esr1_conservation_profile.png
"""

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


def main():
    # Repo root = one level above scripts/
    ROOT = Path(__file__).resolve().parents[1]
    results_dir = ROOT / "results"
    figures_dir = ROOT / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    cons_path = results_dir / "esr1_conservation_filtered.csv"

    # Load conservation table
    df = pd.read_csv(cons_path)

    # We want real ESR1 numbering (not alignment column)
    if "ESR1_resnum" not in df.columns:
        raise ValueError(
            "Expected column 'ESR1_resnum' in esr1_conservation_filtered.csv.\n"
            "Make sure you regenerated it with --target-id and --target-start."
        )

    # Clean up: drop rows without mapped ESR1 residue numbers
    df = df.copy()
    df["ESR1_resnum"] = pd.to_numeric(df["ESR1_resnum"], errors="coerce")
    df = df[df["ESR1_resnum"].notna()].copy()
    df["ESR1_resnum"] = df["ESR1_resnum"].astype(int)

    # Optional: drop rows without conservation score
    if "conservation_score" not in df.columns:
        raise ValueError("Expected column 'conservation_score' in conservation table.")

    df = df[df["conservation_score"].notna()].copy()

    # Sort by ESR1 residue number so the plot is in sequence order
    df = df.sort_values("ESR1_resnum")

    # Make the plot
    plt.figure(figsize=(8, 4))
    plt.plot(
        df["ESR1_resnum"],
        df["conservation_score"],
        linewidth=1.2,
    )
    plt.xlabel("ESR1 residue number (LBD)")
    plt.ylabel("Conservation score")
    plt.title("ESR1 LBD conservation profile (PF00104)")
    plt.grid(axis="y", linestyle="--", alpha=0.3)

    out_path = figures_dir / "esr1_conservation_profile.png"
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()

    print(f"[INFO] Saved conservation plot to {out_path}")


if __name__ == "__main__":
    main()
