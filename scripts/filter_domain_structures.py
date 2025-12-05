#!/usr/bin/env python3
"""
Filter PF00104 domain structures by method, resolution, and domain coverage.
Input:  ../data/pf00104_domain_structures_all.csv  (from scan_domains_pf00104.py)
Output: ../data/pf00104_domain_structures_quality.csv
        ../data/pf00104_domain_best_per_uniprot.csv
"""

from pathlib import Path
import argparse
import pandas as pd
import numpy as np

IN_ALL  = Path("../data/pf00104_domain_structures_all.csv")
OUT_Q   = Path("../data/pf00104_domain_structures_quality.csv")
OUT_BEST= Path("../data/pf00104_domain_best_per_uniprot.csv")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="X-ray diffraction",
                    help='Experimental method to keep (exact match). Use "" to keep all.')
    ap.add_argument("--max_res", type=float, default=2.0,
                    help="Max resolution (Å). Use -1 to disable.")
    ap.add_argument("--min_cov", type=float, default=0.7,
                    help="Min PF00104 domain coverage (0–1). Use -1 to disable.")
    args = ap.parse_args()

    if not IN_ALL.exists():
        raise FileNotFoundError(f"Missing input: {IN_ALL}")

    df = pd.read_csv(IN_ALL)

    # coerce numeric columns
    for col in ("resolution", "domain_coverage"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # Standardize method strings a bit
    df["method"] = df["method"].fillna("Unknown")

    # Filters
    q = df.copy()
    if args.method != "":
        q = q[q["method"].str.lower() == args.method.lower()]
    if args.max_res is not None and args.max_res >= 0:
        q = q[q["resolution"] <= args.max_res]
    if args.min_cov is not None and args.min_cov >= 0:
        q = q[q["domain_coverage"] >= args.min_cov]

    # Drop rows missing essentials
    q = q.dropna(subset=["uniprot", "pdb_id", "chain_id", "domain_coverage", "resolution"])

    # Sort: best domain coverage first, then best (lowest) resolution
    q = q.sort_values(["domain_coverage", "resolution"], ascending=[False, True])

    # Save quality subset
    OUT_Q.parent.mkdir(parents=True, exist_ok=True)
    q.to_csv(OUT_Q, index=False)

    # Best per UniProt (top row after sort for each accession)
    best = (q.groupby("uniprot", as_index=False)
              .first()
              .sort_values(["domain_coverage", "resolution"], ascending=[False, True]))
    best.to_csv(OUT_BEST, index=False)

    # Console summary
    print(f"Kept {len(q)} rows → {OUT_Q}")
    print(f"Best per UniProt: {len(best)} rows → {OUT_BEST}")
    print(best[["uniprot","pdb_id","chain_id","method","resolution","domain_coverage"]]
          .head(12).to_string(index=False))

if __name__ == "__main__":
    main()
