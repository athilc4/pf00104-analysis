#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

DATA = Path("../data/pf00104_conservation_summary.csv")
OUT  = Path("../figures/pf00104_conservation_plot.png")

def main():
    if not DATA.exists():
        raise FileNotFoundError(f"Could not find {DATA}")

    # Read CSV (comma-separated, as you showed)
    df = pd.read_csv(DATA)

    # Rename columns to a consistent format
    df = df.rename(columns={
        "position": "Position",
        "gap_fraction": "Gap_fraction",
        "entropy": "Entropy",
        "conservation_score": "Conservation",
    })

    # Check columns exist
    expected = {"Position", "Gap_fraction", "Entropy", "Conservation"}
    missing = expected - set(df.columns)
    if missing:
        raise ValueError(f"Still missing columns after rename: {missing}")

    # Make sure numeric
    df["Position"] = pd.to_numeric(df["Position"], errors="coerce")
    df["Conservation"] = pd.to_numeric(df["Conservation"], errors="coerce")

    df = df.dropna(subset=["Position", "Conservation"])
    df = df.sort_values("Position")

    # Plot
    plt.figure(figsize=(10, 4), dpi=150)
    plt.plot(df["Position"], df["Conservation"], linewidth=1)

    plt.xlabel("Alignment position")
    plt.ylabel("Conservation score")
    plt.title("PF00104 conservation profile")

    plt.grid(alpha=0.3, linewidth=0.4)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(OUT)
    print(f"Saved conservation plot → {OUT}")

if __name__ == "__main__":
    main()

