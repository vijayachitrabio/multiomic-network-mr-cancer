#!/usr/bin/env python3
"""R1-design TCGA-BRCA tumour vs adjacent normal: Wilcoxon rank-sum (unpaired), log2 normalised Xena HiSeqV2,
BH within analysis, prioritized breast proteins (R1 scope). DNPH1 = Xena label C6orf108."""
import sys, pandas as pd
from pathlib import Path
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
proj = Path(sys.argv[1]); cache = Path(sys.argv[2])
genes = {"TLR1": "TLR1", "PARK7": "PARK7", "DNPH1": "C6orf108", "MST1": "MST1", "EFNA1": "EFNA1"}
e = pd.read_csv(cache / "HiSeqV2.gz", sep="\t", index_col=0)
lab = {g: (l if l in e.index else g) for g, l in genes.items()}
code = pd.Series(e.columns.str[13:15], index=e.columns)
rows = []
for g, l in lab.items():
    if l not in e.index: rows.append(dict(protein=g, note="not in matrix")); continue
    t = e.loc[l, code[code == "01"].index].dropna(); n = e.loc[l, code[code == "11"].index].dropna()
    rows.append(dict(protein=g, xena_label=l, n_tumour=len(t), n_normal=len(n), median_tumour=t.median(), median_normal=n.median(),
                     diff_median=t.median() - n.median(), p_wilcoxon=mannwhitneyu(t, n, alternative="two-sided").pvalue))
d = pd.DataFrame(rows); ok = d.p_wilcoxon.notna()
d.loc[ok, "q_BH"] = multipletests(d.loc[ok, "p_wilcoxon"], method="fdr_bh")[1]
out = proj / "results/tcga_immune_corrected/tcga_tumour_vs_normal_wilcoxon_r1.csv"; d.to_csv(out, index=False)
print(d.round(4).to_string(index=False))

# DNPH1 (C6orf108) immune-signature Spearman correlations, same scores as 49c (absent there because of the label)
from scipy.stats import spearmanr
sc = pd.read_csv(proj / "results/tcga_immune_corrected/tcga_brca_immune_signature_scores.csv").set_index("sample")
sigs = ["B_cell", "CD8_T", "Cytotoxic", "Dendritic", "Immune_Checkpoint", "M1_Macrophage", "M2_Macrophage", "Macrophage", "Treg"]
v = e.loc["C6orf108"]; v = v[v.index.str[13:15] == "01"]; j = v.index.intersection(sc.index)
r = pd.DataFrame([dict(gene="DNPH1", signature=s, n=len(j), rho=spearmanr(v[j], sc.loc[j, s])[0], p=spearmanr(v[j], sc.loc[j, s])[1]) for s in sigs])
r["fdr"] = multipletests(r.p, method="fdr_bh")[1]
r.to_csv(proj / "results/tcga_immune_corrected/tcga_dnph1_immune_correlations_r1.csv", index=False); print(r.round(3).to_string(index=False))
