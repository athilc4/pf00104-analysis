#!/usr/bin/env python3
"""
Scan PF00104 sequences -> UniProt accessions
"""

from pathlib import Path
import re
import requests
import pandas as pd
from time import sleep

DATA = Path("../data/pf00104_alignment.fasta")
OUT = Path("../data/accessions.csv")

UNIPROT_API = "https://rest.uniprot.org/uniprotkb/"
PDBe_API = "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/"

# --- helper functions --------------------------------------------------------

def read_entry_names_from_fasta(fasta_path):
    """Grab all unique IDs from FASTA headers."""
    ids = set()
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                ids.add(line.split()[0].replace(">", "").split("/")[0])
    print(f"Found {len(ids)} unique headers in MSA.")
    return ids


def resolve_entry_names_to_accessions(ids):
    """
    Convert UniProt entry names (e.g. ESR1_HUMAN) to accessions (e.g. P03372)
    via UniProt REST API. Keeps direct accessions as-is.
    """
    accs = set()
    unresolved = set()

    for i in ids:
        # Matches UniProt accessions (e.g. P03372, Q9H0H5)
        if re.fullmatch(r"(?:[A-NR-Z][0-9]{5}|[OPQ][0-9][A-Z0-9]{3}[0-9])", i):
            accs.add(i)
            continue

        # Otherwise, assume it's an entry name like ESR1_HUMAN
        try:
            r = requests.get(f"{UNIPROT_API}{i}.json", timeout=10)
            if r.status_code == 200:
                js = r.json()
                acc = js.get("primaryAccession")
                if acc:
                    accs.add(acc)
                    print(f"{i} → {acc}")
                else:
                    unresolved.add(i)
            else:
                unresolved.add(i)
        except Exception as e:
            print(f"Error resolving {i}: {e}")
            unresolved.add(i)
        sleep(0.3)  # polite API pause

    print(f"Resolved {len(accs)} accessions, {len(unresolved)} unresolved.")
    return accs, unresolved



# --- main --------------------------------------------------------------------

def main():
    ids = read_entry_names_from_fasta(DATA)
    accs, unresolved = resolve_entry_names_to_accessions(ids)
    df = pd.DataFrame({"accession": sorted(accs)})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)
    print(f"Saved → {OUT}")
    if unresolved:
        with open(OUT.parent / "unresolved_ids.txt", "w") as f:
            f.write("\n".join(sorted(unresolved)))
        print(f"Unresolved entry names saved → unresolved_ids.txt")

if __name__ == "__main__":
    main()

