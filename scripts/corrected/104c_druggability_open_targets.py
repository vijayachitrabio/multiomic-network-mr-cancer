#!/usr/bin/env python3
"""Target tractability and known drug annotation for the 17 breast-cancer MR proteins (Open Targets Platform API).
Descriptive annotation only; it does not imply that modulating a target would affect breast cancer risk.
Usage: python3 -I scripts/corrected/104c_druggability_open_targets.py <project_dir>"""
import csv, json, sys, time, urllib.request
from pathlib import Path

proj = Path(sys.argv[1]); out = proj / "results" / "validation_corrected" / "druggability"; out.mkdir(parents=True, exist_ok=True)
URL = "https://api.platform.opentargets.org/api/v4/graphql"

def q(query):
    for k in range(4):
        try:
            req = urllib.request.Request(URL, data=json.dumps({"query": query}).encode(), headers={"Content-Type": "application/json"})
            return json.load(urllib.request.urlopen(req, timeout=90))["data"]
        except Exception as e:
            print("retry", k + 1, str(e)[:80]); time.sleep(4 * (k + 1))
    raise SystemExit("API failed")

meta = q("{ meta { name apiVersion { x y z } dataVersion { year month iteration } } }")["meta"]
dv = meta["dataVersion"]; release = f'{dv["year"]}.{int(dv["month"]):02d}'
prots = [r["protein"] for r in csv.DictReader(open(proj / "results/CORRECTED_integrated_evidence_table.csv"))]
PRI = {"SM": ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket", "Med-Quality Pocket", "Druggable Family"],
       "AB": ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "UniProt loc high conf", "GO CC high conf", "UniProt SigP or TMHMM", "UniProt loc med conf", "GO CC med conf", "Human Protein Atlas loc"],
       "PR": ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Literature", "UniProt Ubiquitination", "Database Ubiquitination", "Half-life Data", "Small Molecule Binder"],
       "OC": ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Preclinical", "Literature"]}
MOD = {"SM": "small molecule", "AB": "antibody", "PR": "PROTAC", "OC": "other modalities"}
rows, drugrows = [], []
for p in prots:
    hit = [h for h in q('{ search(queryString:"%s", entityNames:["target"], page:{index:0,size:5}){ hits{ id name } } }' % p)["search"]["hits"] if h["name"] == p]
    if not hit: rows.append({"protein": p, "note": "no exact target match"}); continue
    eid = hit[0]["id"]
    t = q('{ target(ensemblId:"%s"){ approvedSymbol approvedName targetClass{ label level } tractability{ modality label value } isEssential safetyLiabilities{ event } '
          'drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ name drugType } diseases{ disease{ name } } } } } }' % eid)["target"]
    row = {"protein": p, "ensembl_id": eid, "approved_name": t["approvedName"], "target_class": "; ".join(sorted({c["label"] for c in t["targetClass"] if c["level"] in ("l1", "l2")})) or "not classified"}
    for m, order in PRI.items():
        tr = {x["label"] for x in t["tractability"] if x["modality"] == m and x["value"]}
        best = next((l for l in order if l in tr), "none")
        row[f"tractability_{MOD[m]}"] = best
    row["clinical_candidates_n"] = t["drugAndClinicalCandidates"]["count"]
    row["safety_liability_events"] = "; ".join(sorted({s["event"] for s in t["safetyLiabilities"] if s.get("event")})[:4]) or "none recorded"
    row["essential_in_DepMap"] = t["isEssential"]
    row["open_targets_release"] = release
    rows.append(row)
    for d in t["drugAndClinicalCandidates"]["rows"][:40]:
        drugrows.append({"protein": p, "drug": d["drug"]["name"] if d["drug"] else "", "type": d["drug"]["drugType"] if d["drug"] else "", "max_clinical_stage": d["maxClinicalStage"],
                         "diseases": "; ".join(x["disease"]["name"] for x in (d["diseases"] or [])[:4] if x and x.get("disease"))})
    print(p, row["tractability_small molecule"], "|", row["tractability_antibody"], "| candidates", row["clinical_candidates_n"], flush=True); time.sleep(0.4)
for name, data in (("druggability_summary.csv", rows), ("known_drugs_and_candidates.csv", drugrows)):
    cols = list({k: 1 for r in data for k in r}) if data else ["protein"]
    with open(out / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(data)
print("Open Targets release", release, "| saved to", out)
