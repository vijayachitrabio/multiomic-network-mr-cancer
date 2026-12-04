#!/usr/bin/env python3
"""Map the FDR-significant breast proteins to Pietzner et al. 2021 (Science; SomaScan, n = 10,708)
GWAS Catalog studies (public, no token needed). Usage: python3 -I scripts/corrected/96c_find_pietzner_studies.py <project_dir>"""
import csv, json, re, sys, time, urllib.request
from pathlib import Path
P = Path(sys.argv[1]); out = P / "results/validation_corrected/pietzner_study_map.csv"
studies = []
for page in range(13):
    url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=34648354&size=300&page={page}"
    for a in range(3):
        try:
            d = json.load(urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=90)); break
        except Exception as e:
            time.sleep(4)
    studies += [(s["accession_id"], s["disease_trait"]) for s in d["_embedded"]["studies"]]
print("studies indexed:", len(studies))
pat = {"TLR1": r"^Toll-like receptor 1 levels", "PARK7": r"Protein deglycase DJ-1|\bDJ-1\b", "DNPH1": r"2'-deoxynucleoside 5'-phosphate N-hydrolase 1|DNPH1",
       "CASP8": r"^Caspase-8 levels", "MST1": r"Hepatocyte growth factor-like protein", "CD160": r"^CD160 antigen|CD160", "EFNA1": r"^Ephrin-A1 levels",
       "ABO": r"Histo-blood group ABO system transferase|\bABO\b", "ADA": r"^Adenosine deaminase levels", "ADAM15": r"metalloproteinase domain-containing protein 15",
       "LAYN": r"^Layilin levels", "FGL1": r"^Fibrinogen-like protein 1 levels", "SWAP70": r"Switch-associated protein 70", "PILRA": r"immunoglobulin-like type 2 receptor alpha",
       "PILRB": r"immunoglobulin-like type 2 receptor beta", "TREML2": r"Trem-like transcript 2 protein", "SAT2": r"Diamine acetyltransferase 2"}
rows = []
for g, rx in pat.items():
    for acc, tr in studies:
        if re.search(rx, tr, re.I):
            rows.append(dict(gene=g, accession=acc, trait=tr))
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["gene", "accession", "trait"]); w.writeheader(); w.writerows(rows)
found = {r["gene"] for r in rows}
for r in rows: print(f'{r["gene"]:7s} {r["accession"]} {r["trait"]}')
print("not found:", sorted(set(pat) - found))
