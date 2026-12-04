#!/usr/bin/env python3
"""Corrected rerun of R1 script 26 Part A (g:Profiler) with R1 settings: query = FDR-significant proteins
(corrected breast hits; ABO is also the endometrial hit), custom background = 701 cis-instrumentable
proteins, sources GO:BP/MF/CC, KEGG, REAC, WP, CORUM, FDR correction, threshold 0.05, IEA included."""
import json, urllib.request, csv, sys
from pathlib import Path
proj = Path(sys.argv[1]); out = proj / "results/pathway_corrected"
bg = sorted({r["exposure"] for r in csv.DictReader(open(proj / "data/pqtl/pqtl_instruments.csv"))})
hits = sorted({r["exposure"] for r in csv.DictReader(open(proj / "results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv"))
               if r["is_primary_estimate"] == "TRUE" and r["fdr"] not in ("", "NA") and float(r["fdr"]) < 0.05})
body = dict(organism="hsapiens", query=hits, sources=["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "CORUM"],
            user_threshold=0.05, significance_threshold_method="fdr", domain_scope="custom", background=bg,
            no_iea=False, all_results=True, no_evidences=False)
req = urllib.request.Request("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", data=json.dumps(body).encode(),
                             headers={"Content-Type": "application/json", "User-Agent": "gost-client"})
d = json.load(urllib.request.urlopen(req, timeout=300))
meta = d["meta"]; res = d["result"]
print("query", len(hits), hits); print("background", len(bg)); print("g:Profiler version", meta.get("version"))
rows = [dict(source=r["source"], term_id=r["native"], term_name=r["name"], p_adj=r["p_value"], significant=r["significant"],
             term_size=r["term_size"], intersection_size=r["intersection_size"]) for r in res]
rows.sort(key=lambda r: r["p_adj"])
with open(out / "gprofiler_r1_settings_corrected.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
sig = [r for r in rows if r["significant"]]
print("terms tested", len(rows), "| significant", len(sig))
for r in rows[:10]: print(f'{r["source"]:6s} {r["term_name"][:60]:60s} q={r["p_adj"]:.3g} k={r["intersection_size"]}/{r["term_size"]}')
