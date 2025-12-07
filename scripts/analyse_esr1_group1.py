#!/usr/bin/env python

"""
Group 1 analyses for ESR1 LBD:
- A: Fisher enrichment of pathogenic variants in functional residues
- B: Conservation comparison (functional vs non-functional)
- C: Conservation comparison (pathogenic vs non-pathogenic)

Inputs:
    results/esr1_master_table.csv

Outputs:
    results/esr1_group1_stats.txt
    results/esr1_group1_stats.csv
    figures/esr1_conservation_functional_boxplot.png
    figures/esr1_conservation_pathogenic_boxplot.png
"""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact, mannwhitneyu


def main():
    ROOT = Path(__file__).resolve().parents[1]
    results_dir = ROOT / "results"
    figures_dir = ROOT / "figures"
    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    master_path = results_dir / "esr1_master_table.csv"
    master = pd.read_csv(master_path)

    # Sanity check
    if "conservation_score" not in master.columns:
        raise ValueError("Master table missing 'conservation_score'.")
    if "is_functional" not in master.columns or "is_pathogenic" not in master.columns:
        raise ValueError("Master table missing functional/pathogenic flags.")

    # --- A. Fisher exact test: enrichment of pathogenic in functional ---
    A_mask = (master["is_functional"] & master["is_pathogenic"])
    B_mask = (master["is_functional"] & ~master["is_pathogenic"])
    C_mask = (~master["is_functional"] & master["is_pathogenic"])
    D_mask = (~master["is_functional"] & ~master["is_pathogenic"])

    A = int(A_mask.sum())
    B = int(B_mask.sum())
    C = int(C_mask.sum())
    D = int(D_mask.sum())

    contingency = np.array([[A, B], [C, D]])
    odds_ratio, p_fisher = fisher_exact(contingency)

    # --- B. Conservation: functional vs non-functional ---
    func_cons = master.loc[master["is_functional"], "conservation_score"].dropna()
    nonfunc_cons = master.loc[~master["is_functional"], "conservation_score"].dropna()

    if len(func_cons) > 0 and len(nonfunc_cons) > 0:
        stat_B, p_B = mannwhitneyu(func_cons, nonfunc_cons, alternative="two-sided")
    else:
        stat_B, p_B = np.nan, np.nan

    # --- C. Conservation: pathogenic vs non-pathogenic ---
    path_cons = master.loc[master["is_pathogenic"], "conservation_score"].dropna()
    nonpath_cons = master.loc[~master["is_pathogenic"], "conservation_score"].dropna()

    if len(path_cons) > 0 and len(nonpath_cons) > 0:
        stat_C, p_C = mannwhitneyu(path_cons, nonpath_cons, alternative="two-sided")
    else:
        stat_C, p_C = np.nan, np.nan

    # --- Write text report ---
    txt_path = results_dir / "esr1_group1_stats.txt"
    with open(txt_path, "w") as log:
        log.write("ESR1 LBD Group 1 Analyses (Evolution + Function + Disease)\n")
        log.write("=" * 70 + "\n\n")

        log.write("A. Fisher exact test: enrichment of pathogenic variants in functional residues\n")
        log.write("Contingency table (functional vs pathogenic):\n")
        log.write("            pathogenic   not_pathogenic\n")
        log.write(f"functional      {A:3d}           {B:3d}\n")
        log.write(f"nonfunctional   {C:3d}           {D:3d}\n\n")
        log.write(f"Odds ratio = {odds_ratio:.3f}\n")
        log.write(f"Fisher exact p-value (two-sided) = {p_fisher:.4g}\n\n")

        log.write("B. Conservation comparison: functional vs non-functional\n")
        log.write(f"n_functional = {len(func_cons)}, n_nonfunctional = {len(nonfunc_cons)}\n")
        log.write(f"median_conservation_functional = {func_cons.median():.3f}\n")
        log.write(f"median_conservation_nonfunctional = {nonfunc_cons.median():.3f}\n")
        log.write(f"Mann-Whitney U = {stat_B:.3f}, p = {p_B:.4g}\n\n")

        log.write("C. Conservation comparison: pathogenic vs non-pathogenic\n")
        log.write(f"n_pathogenic = {len(path_cons)}, n_nonpathogenic = {len(nonpath_cons)}\n")
        log.write(f"median_conservation_pathogenic = {path_cons.median():.3f}\n")
        log.write(f"median_conservation_nonpathogenic = {nonpath_cons.median():.3f}\n")
        log.write(f"Mann-Whitney U = {stat_C:.3f}, p = {p_C:.4g}\n\n")

    print(f"[INFO] Wrote Group 1 text stats to {txt_path}")

    # --- Write a compact CSV summary too ---
    summary_path = results_dir / "esr1_group1_stats.csv"
    summary = {
        "A_functional_pathogenic": A,
        "A_functional_not_pathogenic": B,
        "A_nonfunctional_pathogenic": C,
        "A_nonfunctional_not_pathogenic": D,
        "A_odds_ratio": odds_ratio,
        "A_p_fisher": p_fisher,
        "B_n_functional": len(func_cons),
        "B_n_nonfunctional": len(nonfunc_cons),
        "B_median_functional": func_cons.median() if len(func_cons) else np.nan,
        "B_median_nonfunctional": nonfunc_cons.median() if len(nonfunc_cons) else np.nan,
        "B_U_statistic": stat_B,
        "B_p_value": p_B,
        "C_n_pathogenic": len(path_cons),
        "C_n_nonpathogenic": len(nonpath_cons),
        "C_median_pathogenic": path_cons.median() if len(path_cons) else np.nan,
        "C_median_nonpathogenic": nonpath_cons.median() if len(nonpath_cons) else np.nan,
        "C_U_statistic": stat_C,
        "C_p_value": p_C,
    }
    pd.DataFrame([summary]).to_csv(summary_path, index=False)
    print(f"[INFO] Wrote Group 1 CSV stats to {summary_path}")

    # --- Plots ---

    # Boxplot: functional vs non-functional conservation
    plt.figure(figsize=(5, 4))
    plt.boxplot([func_cons.values, nonfunc_cons.values],
                labels=["Functional", "Non-functional"],
                showfliers=False)
    plt.ylabel("Conservation score")
    plt.title("Conservation of functional vs non-functional residues")
    plt.grid(axis="y", alpha=0.3, linestyle="--")
    fig_path = figures_dir / "esr1_conservation_functional_boxplot.png"
    plt.tight_layout()
    plt.savefig(fig_path, dpi=300)
    plt.close()
    print(f"[INFO] Saved {fig_path}")

    # Boxplot: pathogenic vs non-pathogenic conservation
    plt.figure(figsize=(5, 4))
    plt.boxplot([path_cons.values, nonpath_cons.values],
                labels=["Pathogenic", "Non-pathogenic"],
                showfliers=False)
    plt.ylabel("Conservation score")
    plt.title("Conservation of pathogenic vs non-pathogenic residues")
    plt.grid(axis="y", alpha=0.3, linestyle="--")
    fig_path = figures_dir / "esr1_conservation_pathogenic_boxplot.png"
    plt.tight_layout()
    plt.savefig(fig_path, dpi=300)
    plt.close()
    print(f"[INFO] Saved {fig_path}")


if __name__ == "__main__":
    main()
