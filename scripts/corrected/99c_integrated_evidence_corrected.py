#!/usr/bin/env python3
"""Corrected run: consolidate all corrected analyses into one evidence table (no new analyses).
Usage: python3 -I scripts/corrected/99c_integrated_evidence_corrected.py <project_dir>"""
import csv, re, sys
from pathlib import Path
P = Path(sys.argv[1]); R = P / "results"
rd = lambda f: list(csv.DictReader(open(f)))
mr = {r["exposure"]: r for r in rd(R / "phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
      if r["is_primary_estimate"] == "TRUE" and "Breast" in r["outcome"] and float(r["fdr"]) < 0.05}
abf = {r["protein"]: r for r in rd(R / "phase2_protein_cancer_corrected/coloc/coloc_abf_breast_corrected.csv")}
sus = {r["protein"]: r for r in rd(R / "phase2_protein_cancer_corrected/coloc/coloc_susie_breast_corrected_1kgEUR.csv")}
stg = {}
for r in rd(R / "sensitivity_corrected/steiger_directionality_results.csv"):
    if "Breast" in r.get("cancer", "") or "Breast" in r.get("outcome", ""):
        stg.setdefault(r["protein"], []).append(r["steiger_dir"] == "TRUE")
sub = {r["exposure"]: r for r in rd(R / "subtype_corrected/subtype_comparison.csv")}
ari = {r["protein"]: r for r in rd(R / "replication/aric_corrected/aric_breast_corrected.csv")}
pie = {r["protein"]: r for r in rd(R / "validation_corrected/pietzner_external_breast_corrected.csv") if r["note"] == "ok"}
epi = {r["protein"]: r for r in rd(R / "validation_corrected/epitope_screen/epitope_screen_summary.csv")}
gtx = {}
for r in rd(R / "validation_corrected/gtex_breast_eqtl_corrected.csv"):
    gtx[r["protein"]] = "YES" if (gtx.get(r["protein"]) == "YES" or r["eqtl_for_assayed_gene"] == "YES") else "no"
tcga = {r["gene"]: r for r in rd(R / "tcga_immune_corrected/tcga_brca_target_tumour_vs_normal.csv")}
cell = {}
for r in rd(R / "scrna_corrected/tisch_brca_emtab8107_target_top_celltypes.csv"):
    g = r.get("gene") or r.get("Gene")
    cell.setdefault(g, r["top_celltype"])
bid = {r["protein"]: r for r in rd(R / "bidirectional_corrected/bidirectional_v2_results.csv")}
magma, loc = {}, {}
for l in open(P.parent / "uterine_fibroids/magma_inputs/NCBI37.3.gene.loc"):
    p = l.split(); loc[p[0]] = p[5]
rows = [re.split(r"\s+", l.strip()) for l in open(R / "pathway/magma_corrected/breast_genes.genes.out")][1:]
for r in rows: magma[loc.get(r[0], r[0])] = float(r[-1])
bonf = 0.05 / len(rows)
out = []
for p, m in sorted(mr.items(), key=lambda kv: float(kv[1]["pval"])):
    a, s = abf[p], sus.get(p, {}); e = epi[p]
    out.append({"protein": p, "MR_OR": f'{float(m["or"]):.3f}', "MR_p": f'{float(m["pval"]):.1e}', "MR_FDR": f'{float(m["fdr"]):.2g}', "n_instruments": m["nsnp"],
        "coloc_abf_PPH4": f'{float(a["PPH4"]):.3f}', "coloc_abf_PPH3": f'{float(a["PPH3"]):.3f}', "min_breast_GWAS_p_in_window": f'{float(a["min_gwas_p_window"]):.1e}',
        "coloc_susie_PPH4_1kgEUR": f'{float(s["PPH4_susie"]):.3f}' if s.get("PPH4_susie") else ("no GWAS credible set" if s else ""),
        "Steiger_forward": "all" if all(stg.get(p, [False])) else "NOT all", "MAGMA_p": f"{magma.get(p, float('nan')):.1e}",
        "MAGMA_Bonferroni": "yes" if magma.get(p, 1) < bonf else "no", "subtype_pattern": sub[p]["pattern"], "subtype_het_FDR": f'{float(sub[p]["fdr_het"]):.2g}',
        "ARIC_external": (f'OR {float(ari[p]["aric_OR"]):.3f}, p={float(ari[p]["aric_p"]):.1e}, ' + ("concordant" if ari[p]["same_direction"] == "TRUE" else "DISCORDANT")) if p in ari else "no ARIC cis-instrument",
        "Pietzner_SomaScan_external": (f'OR {pie[p]["ext_OR"]}, p={pie[p]["ext_p"]}, ' + ("concordant" if pie[p]["same_direction"] == "True" else "DISCORDANT")) if p in pie else "no cis genome-wide-significant instrument / not on platform",
        "epitope_instrument_is_PAV": e["instrument_is_protein_altering"], "epitope_strongest_coding_proxy_r2": e["strongest_PAV_proxy_r2"] or "none (r2>=0.5)", "epitope_change": (e["change"] or "")[:60],
        "GTEx_breast_own_gene_eQTL": gtx.get(p, "n/a"), "TCGA_tumour_vs_normal_logFC": f'{float(tcga[p]["logFC_tumour_vs_normal"]):+.2f}' if p in tcga else "", "top_cell_type_TISCH": cell.get(p, ""),
        "reverse_MR": (f'p={float(bid[p]["pval"]):.1e} (implausible effect size; breast variant acts on protein)' if p in bid else "not estimable")})
f = R / "CORRECTED_integrated_evidence_table.csv"
with open(f, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print("wrote", f, len(out), "proteins | MAGMA Bonferroni threshold", f"{bonf:.2e}")
for o in out: print(f'{o["protein"]:7s} OR {o["MR_OR"]} | abf PPH4 {o["coloc_abf_PPH4"]} (PPH3 {o["coloc_abf_PPH3"]}) | susie {o["coloc_susie_PPH4_1kgEUR"]:>20s} | MAGMA {o["MAGMA_Bonferroni"]:3s} | ARIC: {o["ARIC_external"][:38]:38s} | coding proxy: {o["epitope_strongest_coding_proxy_r2"]}')
