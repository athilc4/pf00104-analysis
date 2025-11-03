import re
import csv
import time
import math
from pathlib import Path

import requests

# === CONFIG ===
FASTA_PATH = Path("../data/pf00104_filtered.fasta")   # or ../data/pf00104_alignment.fasta
OUT_CSV    = Path("../data/pf00104_pdb_candidates.csv")
TOP_N_PRINT = 12
SLEEP_SEC   = 0.15   # be polite to APIs

# Header looks like: ESR_MOUSE/336-535 or ESR1_HUMAN/xxx
ENTRY_RE = re.compile(r'^([A-Z0-9]+_[A-Z0-9]+)/')  # capture ESR_MOUSE
# Fallback: plain entry name without slash e.g. ESR1_HUMAN
ENTRY_ONLY_RE = re.compile(r'^([A-Z0-9]+_[A-Z0-9]+)$')

def read_fasta_headers(path: Path):
    headers = []
    with path.open() as fh:
        for line in fh:
            if line.startswith('>'):
                headers.append(line.strip()[1:])
    return headers

def extract_entry_names(headers):
    names = set()
    for h in headers:
        h0 = h.split()[0]  # just first token
        m = ENTRY_RE.match(h0)
        if m:
            names.add(m.group(1))
            continue
        m2 = ENTRY_ONLY_RE.match(h0)
        if m2:
            names.add(m2.group(1))
    return sorted(names)

def uniprot_accession_from_entry(entry_name):
    """
    Resolve entry name like ESR1_HUMAN or ESR_MOUSE → UniProt accession (e.g., P03372).
    Try exact ID match first; if no hit, fallback to general search.
    Prefer reviewed entries.
    """
    base = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": f"id:{entry_name} AND (reviewed:true OR reviewed:false)",
        "fields": "accession,id,organism_id,reviewed",
        "format": "json",
        "size": 3,
    }
    r = requests.get(base, params=params, timeout=20)
    if r.status_code != 200:
        return None, None  # (acc, reviewed)
    data = r.json()
    results = data.get("results", [])
    if not results:
        # Fallback broader search by ID token
        params["query"] = f"{entry_name} AND (reviewed:true OR reviewed:false)"
        r2 = requests.get(base, params=params, timeout=20)
        if r2.status_code != 200:
            return None, None
        results = r2.json().get("results", [])
        if not results:
            return None, None
    # Prefer reviewed=true if available
    results_sorted = sorted(results, key=lambda x: (x.get("entryType","")!="Reviewed"))  # Reviewed first
    top = results_sorted[0]
    acc = top.get("primaryAccession")
    reviewed = (top.get("entryType","") == "Reviewed")
    return acc, reviewed

def fetch_best_structures(uniprot_acc):
    """PDBe SIFTS best structures API."""
    url = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{uniprot_acc}"
    r = requests.get(url, timeout=20)
    if r.status_code != 200:
        return []
    data = r.json()
    entries = data.get(uniprot_acc.upper(), [])
    out = []
    for e in entries:
        out.append({
            "uniprot": uniprot_acc,
            "pdb_id": e.get("pdb_id"),
            "chain_id": e.get("chain_id"),
            "coverage": float(e.get("coverage", 0.0)),            # 0..1
            "resolution": e.get("resolution"),                    # may be None
            "experimental_method": e.get("experimental_method"),  # X-ray, EM, NMR
            "start": e.get("unp_start"),
            "end": e.get("unp_end"),
        })
    return out

def score_row(row):
    """Lower is better: method + resolution + coverage."""
    method = (row.get("experimental_method") or "").lower()
    res = row.get("resolution")
    cov = float(row.get("coverage") or 0.0)

    score = 0.0
    # Method
    if "x-ray" in method or "diffraction" in method:
        score += 0.0
    elif "electron" in method or "em" in method or "cryo" in method:
        score += 0.3
    elif "nmr" in method:
        score += 0.6
    else:
        score += 0.8
    # Resolution
    if res is None:
        score += 1.0
    else:
        try:
            resv = float(res)
            resv = max(0.8, min(resv, 10.0))
            score += (resv - 1.0) * 0.3
        except Exception:
            score += 1.0
    # Coverage (reward high coverage)
    score += (1.0 - cov) * 0.8
    return round(score, 3)

def main():
    if not FASTA_PATH.exists():
        print(f"ERROR: FASTA not found at {FASTA_PATH}")
        return

    headers = read_fasta_headers(FASTA_PATH)
    entry_names = extract_entry_names(headers)
    if not entry_names:
        print("No entry-name style headers detected (like ESR1_HUMAN/###-###).")
        print("Share a couple of raw header lines if you can.")
        return

    print(f"Detected {len(entry_names)} unique entry names from FASTA headers.")

    # Map entry name -> accession
    entry2acc = {}
    for i, entry in enumerate(entry_names, 1):
        acc, reviewed = uniprot_accession_from_entry(entry)
        if not acc:
            print(f"[{i}/{len(entry_names)}] {entry}: no UniProt match")
        else:
            entry2acc[entry] = (acc, reviewed)
            print(f"[{i}/{len(entry_names)}] {entry} → {acc} ({'reviewed' if reviewed else 'unreviewed'})")
        time.sleep(SLEEP_SEC)

    if not entry2acc:
        print("No UniProt accessions resolved. Aborting.")
        return

    # Fetch best structures for each accession
    all_rows = []
    accs = sorted({acc for acc,_rev in entry2acc.values()})
    print(f"\nFetching PDBe best structures for {len(accs)} accessions...")
    for j, acc in enumerate(accs, 1):
        rows = fetch_best_structures(acc)
        if not rows:
            print(f"[{j}/{len(accs)}] {acc}: no PDB structures")
        else:
            for r in rows:
                r["score"] = score_row(r)
            all_rows.extend(rows)
            best = min(rows, key=lambda x: x["score"])
            res_txt = "NA" if best["resolution"] is None else (f"{best['resolution']:.2f} Å" if isinstance(best["resolution"], (int,float)) else str(best["resolution"]))
            print(f"[{j}/{len(accs)}] {acc}: best {best['pdb_id']}:{best['chain_id']} | res {res_txt} | cov {best['coverage']:.0%} | {best['experimental_method']} | score {best['score']}")
        time.sleep(SLEEP_SEC)

    if not all_rows:
        print("No PDB candidates found for any accession.")
        return

    # Write CSV
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "uniprot","pdb_id","chain_id","experimental_method","resolution",
            "coverage","start","end","score"
        ])
        w.writeheader()
        for r in sorted(all_rows, key=lambda x: (x["score"], -(x["coverage"] or 0))):
            w.writerow(r)

    print(f"\nWrote ranked candidates → {OUT_CSV}")

    # Print top-N overall
    print(f"\nTop {TOP_N_PRINT} candidates overall:")
    top = sorted(all_rows, key=lambda x: x["score"])[:TOP_N_PRINT]
    for t in top:
        res_txt = "NA" if t["resolution"] is None else (f"{t['resolution']:.2f} Å" if isinstance(t["resolution"], (int,float)) else str(t["resolution"]))
        print(f"  {t['pdb_id']}:{t['chain_id']}  {t['uniprot']}  res {res_txt}  cov {t['coverage']:.0%}  {t['experimental_method']}  score={t['score']}")

if __name__ == "__main__":
    main()
