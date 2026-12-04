#!/usr/bin/env python3
"""Corrected run: GTEx v8 Breast_Mammary_Tissue cis-eQTL status of each cis-pQTL instrument of the
FDR-significant breast proteins (GTEx Portal API v2). Reports whether the instrument is an eQTL for the
protein's own gene and for which other genes.
Usage: python3 -I scripts/corrected/95c_gtex_breast_eqtl_corrected.py <project_dir>
"""
import csv, json, sys, time, urllib.parse, urllib.request
from pathlib import Path
proj = Path(sys.argv[1]); out_dir = proj / "results/validation_corrected"; out_dir.mkdir(parents=True, exist_ok=True)
hits = {r["exposure"] for r in csv.DictReader(open(proj / "results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv"))
        if r["is_primary_estimate"] == "TRUE" and "Breast" in r["outcome"] and float(r["fdr"]) < 0.05}
inst = [r for r in csv.DictReader(open(proj / "data/pqtl/pqtl_instruments.csv")) if r["protein"] in hits]
rows = []
for r in inst:
    vid = f'chr{r["chr.exposure"]}_{r["pos.exposure"]}_{r["other_allele.exposure"]}_{r["effect_allele.exposure"]}_b38'
    alts = [vid, f'chr{r["chr.exposure"]}_{r["pos.exposure"]}_{r["effect_allele.exposure"]}_{r["other_allele.exposure"]}_b38']
    found, status = [], "not_in_gtex_index"
    for v in alts:
        url = "https://gtexportal.org/api/v2/association/singleTissueEqtl?" + urllib.parse.urlencode(
            {"variantId": v, "tissueSiteDetailId": "Breast_Mammary_Tissue", "datasetId": "gtex_v8"})
        for attempt in range(3):
            try:
                data = json.load(urllib.request.urlopen(url, timeout=60)); break
            except Exception as e:
                time.sleep(3 * (attempt + 1)); data = None
        if data is None:
            status = "api_error"; continue
        found = data.get("data", [])
        if found or data.get("paging_info", {}).get("totalNumberOfItems", 0):
            status = "ok"; break
        status = "variant_found_no_breast_eqtl" if data.get("data") == [] else status
    genes = sorted({(d["geneSymbol"], d["pValue"], d["nes"]) for d in found}, key=lambda t: t[1])
    own = [g for g in genes if g[0] == r["protein"]]
    rows.append(dict(protein=r["protein"], instrument=r["SNP"], n_breast_eGenes=len(genes), eqtl_for_assayed_gene="YES" if own else "no",
                     assayed_gene_p=f"{own[0][1]:.2e}" if own else "", assayed_gene_nes=f"{own[0][2]:.2f}" if own else "",
                     other_eGenes="; ".join(f"{g[0]} (p={g[1]:.1e})" for g in genes if g[0] != r["protein"])[:300], status=status))
    print(f'{r["protein"]:8s} {r["SNP"]:22s} eGenes={len(genes)} own={rows[-1]["eqtl_for_assayed_gene"]} {status}', flush=True)
    time.sleep(0.3)
with open(out_dir / "gtex_breast_eqtl_corrected.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
