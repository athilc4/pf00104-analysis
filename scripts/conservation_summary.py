import pandas as pd
from Bio import AlignIO
import math

# === CONFIGURATION ===
input_file = "../data/pf00104_filtered.fasta"

# === LOAD ALIGNMENT ===
alignment = AlignIO.read(input_file, "fasta")
num_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()
print(f"Loaded alignment: {num_sequences} sequences, {alignment_length} columns")

# === COMPUTE GAP FRACTION & CONSERVATION (Shannon entropy) ===
records = []
for i in range(alignment_length):
    column = alignment[:, i]
    gap_fraction = column.count('-') / num_sequences

    # frequencies of amino acids (ignore gaps)
    residues = [res for res in column if res != '-']
    freq_series = pd.Series(residues).value_counts(normalize=True)

    # Shannon entropy: -Σ(p * log2(p))
    entropy = -sum(p * math.log2(p) for p in freq_series if p > 0)
    conservation_score = 1 / (1 + entropy)  # smaller entropy = higher conservation

    records.append({
        "position": i + 1,
        "gap_fraction": gap_fraction,
        "entropy": entropy,
        "conservation_score": conservation_score
    })

df = pd.DataFrame(records)
print(df.head())

# === SAVE SUMMARY ===
output_file = "../data/pf00104_conservation_summary.csv"
df.to_csv(output_file, index=False)
print(f"Summary saved to {output_file}")

# === SHOW TOP 20 CONSERVED POSITIONS ===
top20 = df.sort_values("conservation_score", ascending=False).head(20)
print("\nTop 20 most conserved positions:")
print(top20[["position", "conservation_score"]])
