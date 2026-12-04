#!/usr/bin/env bash
# Corrected run: MAGMA gene-level analysis of the verified BCAC breast cancer GWAS (GCST010098).
# SNP locations from the 1000 Genomes EUR reference (.bim, GRCh37) to match the GRCh37 gene
# locations; SNP-to-gene window +/-10 kb as stated in the Methods.
set -euo pipefail
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REF="$PROJECT_DIR/../uterine_fibroids"
MAGMA_BIN="$REF/magma_inputs/magma_download/magma"
GENE_LOC="$REF/magma_inputs/NCBI37.3.gene.loc"
LD_REF="$REF/mr_analysis_2026_04_16/reference_data/g1000_eur"
OUT="$PROJECT_DIR/results/pathway/magma_corrected"; mkdir -p "$OUT"
GWAS="$PROJECT_DIR/data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz"
N=247173
echo "building p-value file ..."
gzcat "$GWAS" | awk -F'\t' -v N=$N 'NR==1{for(i=1;i<=NF;i++){if($i=="rsid")r=i; if($i=="p_value")p=i}; print "SNP\tP\tN"; next}
  $r ~ /^rs/ && $p!="NA" && $p+0>0 {pv=$p+0; if(pv<1e-300)pv=1e-300; if(!seen[$r]++) print $r"\t"pv"\t"N}' > "$OUT/breast.pval"
wc -l "$OUT/breast.pval"
"$MAGMA_BIN" --annotate window=10,10 --snp-loc "$LD_REF.bim" --gene-loc "$GENE_LOC" --out "$OUT/breast"
"$MAGMA_BIN" --bfile "$LD_REF" synonyms="$LD_REF.synonyms" --pval "$OUT/breast.pval" use=SNP,P ncol=N \
  --gene-annot "$OUT/breast.genes.annot" --out "$OUT/breast_genes"
echo "MAGMA done"
