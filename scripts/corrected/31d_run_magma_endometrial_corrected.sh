#!/usr/bin/env bash
# Corrected-settings MAGMA for the endometrial GWAS (GCST006464), matching 31c: SNP locations from the
# 1000G EUR .bim (GRCh37) to match NCBI37.3 gene locations, +/-10 kb window, SNP-wise mean model.
# (The R1-era run used GRCh38 GWAS positions against GRCh37 gene locations and no window.)
set -euo pipefail
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REF="$PROJECT_DIR/../uterine_fibroids"
MAGMA_BIN="$REF/magma_inputs/magma_download/magma"
GENE_LOC="$REF/magma_inputs/NCBI37.3.gene.loc"
LD_REF="$REF/mr_analysis_2026_04_16/reference_data/g1000_eur"
OUT="$PROJECT_DIR/results/pathway/magma_corrected"; mkdir -p "$OUT"
GWAS="$PROJECT_DIR/data/cancer_gwas/Endometrial_GCST006464.h.tsv.gz"
N=121885
gzcat "$GWAS" | awk -F'\t' -v N=$N 'NR==1{for(i=1;i<=NF;i++){if($i=="hm_rsid")r=i; if($i=="p_value")p=i}; print "SNP\tP\tN"; next}
  $r ~ /^rs/ && $p!="NA" && $p+0>0 {pv=$p+0; if(pv<1e-300)pv=1e-300; if(!seen[$r]++) print $r"\t"pv"\t"N}' > "$OUT/endometrial.pval"
wc -l "$OUT/endometrial.pval"
"$MAGMA_BIN" --annotate window=10,10 --snp-loc "$LD_REF.bim" --gene-loc "$GENE_LOC" --out "$OUT/endometrial"
"$MAGMA_BIN" --bfile "$LD_REF" synonyms="$LD_REF.synonyms" --pval "$OUT/endometrial.pval" use=SNP,P ncol=N \
  --gene-annot "$OUT/endometrial.genes.annot" --out "$OUT/endometrial_genes"
