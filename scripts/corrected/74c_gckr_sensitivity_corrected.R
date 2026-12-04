#!/usr/bin/env Rscript
## Corrected rerun of R1 script 74: GCKR rs1260326 leave-one-locus-out for metabolite -> breast MR,
## verified BCAC GWAS (GCST010098), for the 9 FDR-supported metabolites (R1 estimators: IVW primary,
## weighted median as the step-2 estimator used in mediation).
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
h <- readRDS("data/harmonised_corrected/harmonised_metabolite_Breast_overall_Zhang2020_GCST010098.rds")
h <- h[h$mr_keep %in% TRUE & (h$beta.exposure / h$se.exposure)^2 > 10, ]
mc <- fread("results/phase4_metabolite_cancer_corrected/metabolite_cancer_mr_results_full.csv")
mets <- mc[is_primary_estimate == TRUE & fdr < 0.05, exposure]
h <- h[h$exposure %in% mets, ]
cat("rs1260326 present for:", paste(unique(h$exposure[h$SNP == "rs1260326"]), collapse = ", "), "\n")
m <- c("mr_ivw", "mr_weighted_median")
a <- setDT(mr(h, method_list = m)); b <- setDT(mr(h[h$SNP != "rs1260326", ], method_list = m))
o <- merge(a[, .(exposure, method, nsnp, b, se, pval)], b[, .(exposure, method, nsnp_noGCKR = nsnp, b_noGCKR = b, se_noGCKR = se, p_noGCKR = pval)], by = c("exposure", "method"))
o[, gckr_in_set := nsnp != nsnp_noGCKR]
fwrite(o, "results/validation_corrected/gckr_rs1260326_exclusion_corrected.csv")
print(o[, .(exposure, method, nsnp, b = signif(b, 3), p = signif(pval, 2), nsnp_noGCKR, b_noGCKR = signif(b_noGCKR, 3), p_noGCKR = signif(p_noGCKR, 2))])
