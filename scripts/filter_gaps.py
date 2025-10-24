from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# === CONFIGURATION ===
input_file = "../data/pf00104_alignment.fasta"         # input alignment
output_file = "../data/pf00104_filtered.fasta"         # output filtered alignment
gap_threshold = 0.5  # remove columns where ≥50% are gaps

# === LOAD ALIGNMENT ===
alignment = AlignIO.read(input_file, "fasta")
num_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()
print(f"Loaded alignment with {num_sequences} sequences and {alignment_length} columns.")

# === DECIDE WHICH COLUMNS TO KEEP ===
columns_to_keep = []
for col in range(alignment_length):
    column = alignment[:, col]  # string of residues at this column
    gap_fraction = column.count('-') / num_sequences
    if gap_fraction < gap_threshold:
        columns_to_keep.append(col)

removed = alignment_length - len(columns_to_keep)
if not columns_to_keep:
    raise RuntimeError("No columns left after gap filtering. Try a higher gap_threshold (e.g., 0.7).")

print(f"Keeping {len(columns_to_keep)} columns (removed {removed}, {(removed/alignment_length)*100:.1f}%).")

# === REBUILD SEQUENCES USING ONLY KEPT COLUMNS ===
filtered_records = []
for rec in alignment:
    filtered_seq = ''.join(rec.seq[i] for i in columns_to_keep)
    filtered_records.append(SeqRecord(Seq(filtered_seq), id=rec.id, description=rec.description))

filtered_alignment = MultipleSeqAlignment(filtered_records)

# === SAVE ===
AlignIO.write(filtered_alignment, output_file, "fasta")
print(f"Filtered alignment saved to {output_file}")
