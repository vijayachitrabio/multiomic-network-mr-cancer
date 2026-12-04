#!/usr/bin/env python3
"""Background sensitivity for the R1-method g:Profiler enrichment (26c).

Same query and settings as 26c (FDR-significant proteins; GO:BP/MF/CC, KEGG, REAC, WP, CORUM; g:SCS replaced by
FDR, threshold 0.05, IEA included), run twice in the same session so the g:Profiler release is identical:
  A. background = 701 cis-instrumentable proteins (R1 / manuscript setting)
  B. background = proteins actually tested against overall breast cancer in the primary MR screen
Usage: python3 scripts/corrected/26d_gprofiler_background_sensitivity.py <project_dir>
Output: results/pathway_corrected/gprofiler_background_sensitivity.csv (both runs, all terms)
"""
import csv
import json
import sys
import urllib.request
from pathlib import Path

proj = Path(sys.argv[1])
out = proj / "results/pathway_corrected"
mr = list(csv.DictReader(open(proj / "results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")))
bg701 = sorted({r["exposure"] for r in csv.DictReader(open(proj / "data/pqtl/pqtl_instruments.csv"))})
bg_breast = sorted({r["exposure"] for r in mr if r["is_primary_estimate"] == "TRUE" and r["outcome"].startswith("Breast")})
hits = sorted({r["exposure"] for r in mr
               if r["is_primary_estimate"] == "TRUE" and r["fdr"] not in ("", "NA") and float(r["fdr"]) < 0.05})
assert set(hits) <= set(bg_breast) <= set(bg701), "query must lie within both backgrounds"


def run(bg):
    body = dict(organism="hsapiens", query=hits, sources=["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "CORUM"],
                user_threshold=0.05, significance_threshold_method="fdr", domain_scope="custom", background=bg,
                no_iea=False, all_results=True, no_evidences=False)
    req = urllib.request.Request("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json", "User-Agent": "gost-client"})
    d = json.load(urllib.request.urlopen(req, timeout=300))
    return d["meta"].get("version"), d["result"]


rows = []
for label, bg in (("A_701_cis_instrumentable", bg701), ("B_breast_tested", bg_breast)):
    version, res = run(bg)
    sig = [r for r in res if r["significant"]]
    multi = [r for r in sig if r["intersection_size"] >= 2]
    print(f"{label}: background {len(bg)} | g:Profiler {version} | terms tested {len(res)} | significant {len(sig)} "
          f"| with >=2 query proteins {len(multi)}")
    for r in sorted(multi, key=lambda r: r["p_value"]):
        print(f"    {r['source']:5s} {r['name'][:70]:70s} q={r['p_value']:.3g} k={r['intersection_size']}/{r['term_size']}")
    for r in res:
        rows.append(dict(background=label, background_size=len(bg), gprofiler_version=version, source=r["source"],
                         term_id=r["native"], term_name=r["name"], p_adj=r["p_value"], significant=r["significant"],
                         term_size=r["term_size"], intersection_size=r["intersection_size"]))
print("query", len(hits), hits)
with open(out / "gprofiler_background_sensitivity.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
