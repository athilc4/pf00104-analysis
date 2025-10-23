from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment

# === CONFIGURATION ===
input_file = "../data/pf00104_alignment.fasta"        # input alignment
output_file = "../data/pf00104_filtered.fasta"        # output filtered alignment
gap_threshold = 0.5  # remove columns where ≥50% are gaps

# === LOAD ALIGNMENT ===
alignment = AlignIO.read(input_file, "fasta")
num_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()

print(f"Loaded alignment with {num_sequences} sequences and {alignment_length} columns.")

# === FILTER COLUMNS BY GAP FRACTION ===
columns_to_keep = []
for col_index in range(alignment_length):
    column = alignment[:, col_index]
    gap_fraction = column.count('-') / num_sequences
    if gap_fraction < gap_threshold:
        columns_to_keep.append(col_index)

removed = alignment_length - len(columns_to_keep)
percent_removed = (removed / alignment_length) * 100

print(f"Keeping {len(columns_to_keep)} columns (removed {removed}, {percent_removed:.1f}% of alignment).")

# === BUILD NEW ALIGNMENT ===
filtered_alignment = MultipleSeqAlignment(
    record[:, columns_to_keep[0]:columns_to_keep[-1] + 1] if columns_to_keep else []
    for record in alignment
)

# === SAVE NEW ALIGNMENT ===
with open(output_file, "w") as out_handle:
    AlignIO.write(filtered_alignment, out_handle, "fasta")

print(f"Filtered alignment saved to {output_file}")
