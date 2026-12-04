#!/usr/bin/env python3
"""R1-design MVMR feasibility: for each reported mediation path (corrected 6 weighted-median-supported triplets),
count SNPs genome-wide significant (P < 5e-8) in both the protein pQTL region and the metabolite GWAS.
R1 threshold: >= 3 shared instruments. GRCh38 pQTL positions are mapped to rsIDs via the BCAC file
(GRCh38 + rsid); the UKB NMR GWAS (GRCh37) is matched by rsID."""
import sys, gzip, pandas as pd
from pathlib import Path
proj = Path(sys.argv[1])
med = pd.read_csv(proj / "results/mediation_corrected/mediation_triplets_corrected.csv")
pairs = med[med.p_ind_wm < 0.05][["protein", "metabolite"]].drop_duplicates()
inst = pd.read_csv(proj / "data/pqtl/pqtl_instruments.csv")
gws = {}
for p in pairs.protein.unique():
    r = pd.read_csv(proj / f"data/pqtl/priority_regions_corrected/{p}_pqtl_regions.tsv.gz", sep="\t")
    gws[p] = r[r.p < 5e-8][["chr", "pos"]]
need = {(int(c), int(x)) for d in gws.values() for c, x in zip(d.chr, d.pos)}
rs = {}
with gzip.open(proj / "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz", "rt") as f:
    h = f.readline().rstrip("\n").split("\t"); ic, ip, ir = h.index("chromosome"), h.index("base_pair_location"), h.index("rsid")
    for line in f:
        v = line.split("\t")
        try: k = (int(v[ic]), int(v[ip]))
        except ValueError: continue
        if k in need and v[ir].startswith("rs"): rs[k] = v[ir]
rows = []
for met in pairs.metabolite.unique():
    m = pd.read_csv(proj / f"data/mqtl/mqtl_full_gwas/{met}_full_regenie.tsv.gz", sep=r"\s+", usecols=["ID", "LOG10P"])
    msig = set(m.loc[m.LOG10P > 7.30103, "ID"])
    for p in pairs[pairs.metabolite == met].protein:
        prs = {rs[(int(c), int(x))] for c, x in zip(gws[p].chr, gws[p].pos) if (int(c), int(x)) in rs}
        shared = prs & msig
        rows.append(dict(protein=p, metabolite=met, n_cis_instruments=int((inst.protein == p).sum()), n_protein_gws_snps=len(gws[p]),
                         n_protein_gws_with_rsid=len(prs), n_shared_gws=len(shared), mvmr_feasible=len(shared) >= 3))
d = pd.DataFrame(rows); d.to_csv(proj / "results/mediation_corrected/mvmr_feasibility_r1_corrected.csv", index=False)
print(d.to_string(index=False))
