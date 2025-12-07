#!/usr/bin/env python

"""
Compute per-column conservation from a Jalview-exported alignment (FASTA),
ignoring columns with too many gaps, while preserving the ORIGINAL
alignment column numbering.

Defaults:
- alignment file: data/alignment_conservation.fa
- output file: results/esr1_conservation_filtered.csv
- gap threshold: 0.5 (ignore columns with >50% gaps)

Optional:
- map alignment columns to ESR1 residue numbers using:
    --target-id and --target-start

Run from repo root, e.g.:

python scripts/msa_conservation_from_jalview.py \
    --target-id ESR1_HUMAN \
    --target-start 302
"""

import argparse
import math
import csv
from pathlib import Path


def read_fasta_alignment(path):
    records = []
    with open(path) as f:
        seq_id = None
        seq_chunks = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seq_id is not None:
                    records.append((seq_id, "".join(seq_chunks)))
                seq_id = line[1:].strip()
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if seq_id is not None:
            records.append((seq_id, "".join(seq_chunks)))

    if not records:
        raise ValueError("No sequences found in alignment file")

    lengths = {len(seq) for _, seq in records}
    if len(lengths) != 1:
        raise ValueError(f"Sequences have different lengths: {lengths}")

    return records  # list of (id, seq)


def shannon_entropy(column, gap_chars="-.", ignore_gaps=True):
    counts = {}
    total = 0
    for aa in column:
        if ignore_gaps and aa in gap_chars:
            continue
        counts[aa] = counts.get(aa, 0) + 1
        total += 1

    if total == 0 or len(counts) <= 1:
        return 0.0, total, counts

    entropy = 0.0
    for c in counts.values():
        p = c / total
        entropy -= p * math.log2(p)
    return entropy, total, counts


def main():
    ROOT = Path(__file__).resolve().parents[1]
    default_alignment = ROOT / "data" / "alignment_conservation.fa"
    default_output = ROOT / "results" / "esr1_conservation_filtered.csv"

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--alignment", "-a",
        default=str(default_alignment),
        help=f"Jalview-exported MSA in FASTA (aligned) format "
             f"[default: {default_alignment}]"
    )
    parser.add_argument(
        "--output", "-o",
        default=str(default_output),
        help=f"Output CSV path [default: {default_output}]"
    )
    parser.add_argument(
        "--gap-threshold", "-g",
        type=float,
        default=0.5,
        help="Max allowed gap fraction per column (0–1). "
             "Columns with gap_fraction > threshold are ignored. "
             "[default: 0.5]"
    )
    parser.add_argument(
        "--target-id", "-t",
        default=None,
        help="Sequence ID for ESR1 in the alignment (e.g. 'ESR1_HUMAN'). "
             "If provided, will map alignment columns to ESR1 residue numbers."
    )
    parser.add_argument(
        "--target-start", "-s",
        type=int,
        default=None,
        help="Residue number of the first non-gap in the target sequence "
             "(e.g. 302 for ESR1 LBD). Required if --target-id is used."
    )

    args = parser.parse_args()

    records = read_fasta_alignment(args.alignment)
    seq_ids = [rid for rid, _ in records]
    seqs = [seq for _, seq in records]

    n_seqs = len(seqs)
    aln_len = len(seqs[0])

    # Optional: find target sequence (ESR1) for residue mapping
    target_seq = None
    target_resnum = None
    if args.target_id is not None:
        matches = [seq for rid, seq in records if args.target_id in rid]
        if not matches:
            raise ValueError(
                f"Could not find target-id '{args.target_id}' in alignment IDs:\n{seq_ids}"
            )
        if len(matches) > 1:
            print(f"[WARNING] Multiple sequences match target-id '{args.target_id}', using the first.")
        target_seq = matches[0]
        if args.target_start is None:
            raise ValueError("You provided --target-id but not --target-start.")
        target_resnum = args.target_start

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(out_path, "w", newline="") as f:
        writer = csv.writer(f)
        header = [
            "alignment_col",      # 1-based index in ORIGINAL alignment (matches Jalview Pos)
            "gap_fraction",
            "effective_count",
            "entropy_bits",
            "conservation_score"
        ]
        if target_seq is not None:
            header.insert(1, "ESR1_resnum")  # after alignment_col
        writer.writerow(header)

        for col_idx in range(aln_len):
            column = [seq[col_idx] for seq in seqs]
            gap_count = sum(aa in "-." for aa in column)
            gap_fraction = gap_count / n_seqs

            # Track ESR1 residue number (even if column is skipped later)
            esr1_resnum = None
            if target_seq is not None:
                aa = target_seq[col_idx]
                if aa not in "-.":
                    esr1_resnum = target_resnum
                    target_resnum += 1
                # if it's a gap, we don't increment target_resnum

            # Skip columns that are too gappy (including empty ones at start/end)
            if gap_fraction > args.gap_threshold:
                continue

            entropy, eff_count, counts = shannon_entropy(column)

            k = len(counts.keys())
            if k <= 1:
                h_max = 1.0
            else:
                h_max = math.log2(k)
            conservation = 1.0 - (entropy / h_max) if h_max > 0 else 0.0

            row = [
                col_idx + 1,                 # ORIGINAL Jalview column number
                f"{gap_fraction:.3f}",
                eff_count,
                f"{entropy:.3f}",
                f"{conservation:.3f}",
            ]
            if target_seq is not None:
                row.insert(1, esr1_resnum if esr1_resnum is not None else "")
            writer.writerow(row)

    print(f"[INFO] Wrote filtered conservation table to {out_path}")
    print(f"[INFO] Alignment columns: {aln_len}")
    print(f"[INFO] Sequences: {n_seqs}")
    print(f"[INFO] Gap threshold: {args.gap_threshold}")
    if target_seq is not None:
        print(f"[INFO] ESR1 mapping started at residue {args.target_start}")


if __name__ == "__main__":
    main()
