#!/usr/bin/env python

"""
ESR1 Fisher's Exact Test for pathogenic variant enrichment
in functional residues of the ligand-binding domain (LBD).

Run from the repo root:
    python scripts/esr1_fisher_enrichment.py
"""

from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

# Try to import SciPy for Fisher's exact test
try:
    from scipy.stats import fisher_exact
except ImportError:
    fisher_exact = None
    print(
        "[WARNING] SciPy is not installed. "
        "The script will still produce the table and plot, "
        "but you won't get a p-value until you install scipy "
        "(e.g. 'pip install scipy' or conda equivalent)."
    )

# ------------------------------------------------------------
# 1. Define inputs (what YOU decided in the project)
# ------------------------------------------------------------

# ESR1 LBD domain range (inclusive)
LBD_START = 302
LBD_END = 552
LBD_LENGTH = LBD_END - LBD_START + 1  # should be 251

# Functional residues in the LBD:
# (pocket + AF-2 + interface), as you provided
functional_residues = {
    343, 346, 350, 353,
    387, 388, 391, 394,
    404, 424,
    524, 525,
}

# Pathogenic residues that fall inside the LBD
# (filtered from UniProt: P03372 "Disease" variants)
pathogenic_residues_LBD = {
    364, 375, 386, 394,
    400, 411, 447, 537, 539,
}

# Sanity checks
assert all(LBD_START <= r <= LBD_END for r in functional_residues), \
    "Some functional residues are outside the LBD range."
assert all(LBD_START <= r <= LBD_END for r in pathogenic_residues_LBD), \
    "Some pathogenic residues (LBD set) are outside the LBD range."

# ------------------------------------------------------------
# 2. Build the 2x2 contingency table
# ------------------------------------------------------------

# Universe of residues in the LBD
all_lbd_residues = set(range(LBD_START, LBD_END + 1))

# A: functional AND pathogenic
A = len(functional_residues & pathogenic_residues_LBD)

# B: functional AND NOT pathogenic
B = len(functional_residues - pathogenic_residues_LBD)

# C: non-functional AND pathogenic
nonfunctional_residues = all_lbd_residues - functional_residues
C = len(pathogenic_residues_LBD - functional_residues)

# D: non-functional AND NOT pathogenic
D = len(nonfunctional_residues - pathogenic_residues_LBD)

# Quick sanity: A+B+C+D should equal LBD length
assert A + B + C + D == LBD_LENGTH, "Counts do not sum to LBD length."

# ------------------------------------------------------------
# 3. Make a nice table (for Word/Docs + CSV)
# ------------------------------------------------------------

table_df = pd.DataFrame({
    "Category": ["Functional", "Non-functional"],
    "Pathogenic": [A, C],
    "Not_pathogenic": [B, D],
})

table_df["Total"] = table_df["Pathogenic"] + table_df["Not_pathogenic"]

# Add grand total row (optional but nice)
total_row = pd.DataFrame({
    "Category": ["Total"],
    "Pathogenic": [A + C],
    "Not_pathogenic": [B + D],
    "Total": [LBD_LENGTH],
})

full_table_df = pd.concat([table_df, total_row], ignore_index=True)

print("\n=== ESR1 LBD Fisher Table (2x2) ===")
print(full_table_df.to_string(index=False))

# ------------------------------------------------------------
# 4. Compute Fisher's Exact Test (using SciPy)
# ------------------------------------------------------------

odds_ratio = (A * D) / (B * C) if (B * C) != 0 else float("inf")
p_value = None

if fisher_exact is not None:
    # one-sided test: enrichment of pathogenic in functional residues
    contingency = [[A, B],
                   [C, D]]
    odds_ratio, p_value = fisher_exact(contingency, alternative="greater")

print("\n=== Fisher's Exact Test (Functional vs Non-functional) ===")
print(f"Odds ratio: {odds_ratio:.3f}")
if p_value is not None:
    print(f"P-value (one-sided, enrichment in functional): {p_value:.4g}")
else:
    print("P-value: SciPy not installed, cannot compute. "
          "Install scipy and re-run to get this.")

# ------------------------------------------------------------
# 5. Save CSV (for your repo)
# ------------------------------------------------------------

# Assume this script lives in scripts/, repo root is parent
ROOT = Path(__file__).resolve().parents[1]
results_dir = ROOT / "results"
results_dir.mkdir(exist_ok=True)

csv_path = results_dir / "esr1_fisher_table.csv"
full_table_df.to_csv(csv_path, index=False)
print(f"\n[INFO] Saved contingency table CSV to: {csv_path}")

# ------------------------------------------------------------
# 6. Make a bar plot of variant rates (functional vs non-functional)
# ------------------------------------------------------------

functional_total = A + B
nonfunctional_total = C + D

functional_rate = A / functional_total if functional_total > 0 else 0.0
nonfunctional_rate = C / nonfunctional_total if nonfunctional_total > 0 else 0.0

labels = ["Functional", "Non-functional"]
rates = [functional_rate, nonfunctional_rate]

plt.figure()
plt.bar(labels, rates)
plt.ylabel("Pathogenic variant rate")
plt.title("Pathogenic variant rate in functional vs non-functional residues\nESR1 LBD (302–552)")
for i, v in enumerate(rates):
    plt.text(i, v + 0.001, f"{v:.3f}", ha="center", va="bottom", fontsize=9)
plt.tight_layout()

figures_dir = ROOT / "figures"
figures_dir.mkdir(exist_ok=True)
plot_path = figures_dir / "esr1_fisher_barplot.png"
plt.savefig(plot_path, dpi=300)
plt.close()

print(f"[INFO] Saved bar plot to: {plot_path}\n")
print("[DONE] ESR1 Fisher analysis complete.")
