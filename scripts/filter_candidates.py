import math
import pandas as pd
from pathlib import Path

# === CONFIG ===
IN_CSV  = Path("../data/pf00104_pdb_candidates.csv")
OUT_BEST = Path("../data/pf00104_pdb_best_per_uniprot.csv")

MIN_COVERAGE = 0.70   # keep >= 70%
MAX_RES_A    = 2.00   # keep <= 2.0 Å

def coerce_float(x):
    try:
        return float(x)
    except Exception:
        return math.nan

def main():
    if not IN_CSV.exists():
        raise SystemExit(f"Input not found: {IN_CSV}")

    df = pd.read_csv(IN_CSV)

    # Normalise expected columns
    if "experimental_method" not in df.columns:
        df["experimental_method"] = ""
    if "coverage" not in df.columns:
        df["coverage"] = 0.0
    if "resolution" not in df.columns:
        df["resolution"] = None

    df["method_norm"] = df["experimental_method"].astype(str).str.lower()
    df["is_xray"] = df["method_norm"].str.contains("x-ray|xray|diffraction")
    df["coverage"] = df["coverage"].apply(coerce_float)
    df["resolution"] = df["resolution"].apply(coerce_float)
    if "score" not in df.columns:
        df["score"] = math.nan

    # Apply thresholds
    passed = df[
        (df["coverage"] >= MIN_COVERAGE) &
        (df["resolution"].notna()) &
        (df["resolution"] <= MAX_RES_A)
    ].copy()

    if passed.empty:
        print(f"No entries meet coverage >= {MIN_COVERAGE:.2f} and resolution <= {MAX_RES_A:.2f} Å.")
        return

    # Rank: prefer X-ray, then better resolution, then higher coverage, then lower score
    passed_sorted = passed.sort_values(
        by=["is_xray", "resolution", "coverage", "score"],
        ascending=[False, True, False, True],
        kind="mergesort"
    )

    # Keep only the best per UniProt (looks nice and curated)
    best_per_uniprot = (
        passed_sorted
        .groupby("uniprot", as_index=False)
        .first()
        .sort_values(by=["is_xray", "resolution", "coverage", "score"],
                     ascending=[False, True, False, True])
    )

    OUT_BEST.parent.mkdir(parents=True, exist_ok=True)
    best_per_uniprot.to_csv(OUT_BEST, index=False)
    print(f"Wrote best-per-UniProt shortlist → {OUT_BEST} (n={len(best_per_uniprot)})")

    # Console preview (top 10)
    preview_cols = ["uniprot","pdb_id","chain_id","experimental_method","resolution","coverage","score"]
    show = [c for c in preview_cols if c in best_per_uniprot.columns]
    print("\nTop 10 shortlisted structures:")
    print(best_per_uniprot[show].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
