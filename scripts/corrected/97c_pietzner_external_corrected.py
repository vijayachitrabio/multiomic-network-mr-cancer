#!/usr/bin/env python3
"""Corrected run: external pQTL sensitivity analysis with Pietzner et al. 2021 SomaScan pQTLs
(n = 10,708, European; public GWAS Catalog association records, no token needed) for the FDR-significant
breast proteins. Instruments = genome-wide significant (p < 5e-8) cis variants (within 1 Mb of the gene)
listed for the study; beta and SE are recovered from the reported 95% CI (approximate: the Catalog reports
the CI to 3 decimals). Outcome = verified BCAC breast cancer GWAS (GCST010098). Wald ratio (1 SNP) or
fixed-effect IVW (>1 SNP). A platform/instrument sensitivity analysis, not independent replication.
Usage: python3 -I scripts/corrected/97c_pietzner_external_corrected.py <project_dir>"""
import csv, gzip, json, math, sys, time, urllib.request
from pathlib import Path
P = Path(sys.argv[1]); R = P / "results"
def get(url):
    for a in range(4):
        try:
            return json.load(urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=90))
        except Exception:
            time.sleep(3 * (a + 1))
    raise SystemExit("API failed: " + url)
disc = {r["exposure"]: r for r in csv.DictReader(open(R / "phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv"))
        if r["is_primary_estimate"] == "TRUE" and "Breast" in r["outcome"] and float(r["fdr"]) < 0.05}
smap = {}
for r in csv.DictReader(open(R / "validation_corrected/pietzner_study_map.csv")):
    if "Oxidized" in r["trait"] or "isoform" in r["trait"]:
        continue
    smap[r["gene"]] = r["accession"]
gene = {r["geneName"]: r for r in csv.DictReader(open(P / "data/pqtl/finngen_olink_probe_map.tsv"), delimiter="\t")}
inst = {}
for g, acc in smap.items():
    gi = gene[g]; chr_ = gi["chr2"].replace("chr", ""); lo, hi = int(gi["start"]) - 1_000_000, int(gi["end"]) + 1_000_000
    d = get(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id={acc}&size=500")
    for a in d.get("_embedded", {}).get("associations", []):
        loc = (a.get("locations") or [""])[0]
        if ":" not in loc or "ci_lower" not in a or not a.get("snp_allele"):
            continue
        c, p = loc.split(":"); p = int(p)
        if c != chr_ or not (lo <= p <= hi) or a["p_value"] >= 5e-8:
            continue
        b = (a["ci_lower"] + a["ci_upper"]) / 2; se = (a["ci_upper"] - a["ci_lower"]) / (2 * 1.96)
        if se <= 0 or "decrease" in a["beta"] and b > 0:
            b = -abs(b) if "decrease" in a["beta"] else b
        inst.setdefault(g, []).append(dict(rsid=a["snp_allele"][0]["rs_id"], ea=a["snp_allele"][0]["effect_allele"], pos=p, b=b, se=se, eaf=float(a["risk_frequency"]) if a.get("risk_frequency") else None, p=a["p_value"]))
    time.sleep(0.3)
want = {i["rsid"] for v in inst.values() for i in v}
print("proteins with cis instruments:", {g: len(v) for g, v in inst.items()}, "| unique rsIDs:", len(want))
out_rows = {}
with gzip.open(P / "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz", "rt") as fh:
    hdr = next(fh).rstrip("\n").split("\t"); ix = {k: hdr.index(k) for k in ("rsid", "effect_allele", "other_allele", "beta", "standard_error", "effect_allele_frequency")}
    for line in fh:
        f = line.split("\t")
        if f[ix["rsid"]] in want:
            out_rows[f[ix["rsid"]]] = (f[ix["effect_allele"]].upper(), f[ix["other_allele"]].upper(), float(f[ix["beta"]]), float(f[ix["standard_error"]]))
comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
res = []
for g, ins in inst.items():
    terms = []
    for i in ins:
        o = out_rows.get(i["rsid"])
        if not o: continue
        oea, ooa, ob, ose = o
        if {oea, ooa} == {comp.get(oea), comp.get(ooa)} and False: pass
        pal = comp.get(oea) == ooa
        if pal and i["eaf"] is not None and 0.42 < i["eaf"] < 0.58: continue
        if i["ea"].upper() == oea: ob_a = ob
        elif i["ea"].upper() == ooa: ob_a = -ob
        else: continue
        terms.append((i["b"], i["se"], ob_a, ose, i["rsid"]))
    if not terms: res.append(dict(protein=g, note="no instrument harmonisable")); continue
    if len(terms) == 1:
        b, se, ob, ose, rs = terms[0]; est = ob / b; sest = ose / abs(b); method = "Wald ratio"
    else:
        w = [(t[0] ** 2) / (t[3] ** 2) for t in terms]; est = sum((t[0] * t[2] / t[3] ** 2) for t in terms) / sum(w); sest = 1 / math.sqrt(sum(w)); method = "IVW (fixed)"
    z = est / sest; pv = math.erfc(abs(z) / math.sqrt(2))
    d = disc[g]
    res.append(dict(protein=g, method=method, nsnp=len(terms), snps=",".join(t[4] for t in terms), ext_OR=round(math.exp(est), 3), ext_p=f"{pv:.1e}", disc_OR=round(float(d["or"]), 3),
                    same_direction=(est > 0) == (float(d["b"]) > 0), note="ok"))
with open(R / "validation_corrected/pietzner_external_breast_corrected.csv", "w", newline="") as fh:
    keys = ["protein", "method", "nsnp", "snps", "ext_OR", "ext_p", "disc_OR", "same_direction", "note"]
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); [w.writerow({k: r.get(k, "") for k in keys}) for r in res]
for r in res: print(r)
