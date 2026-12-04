#!/usr/bin/env Rscript
## Corrected run: two-step mediation MR (protein -> metabolite -> breast cancer) with the verified
## BCAC GWAS. Step 1 (protein -> metabolite) is unchanged (valid inputs): Wald ratio for single-SNP
## instruments, MR-RAPS otherwise. Step 2 (metabolite -> breast): weighted median is the primary
## estimator (robust to invalid instruments), IVW is a sensitivity estimator. Total effect:
## protein -> breast (primary estimate). Product-of-coefficients indirect effect; delta-method SE.
## Candidate triplets: breast-associated proteins (FDR<0.05) x breast-associated metabolites
## (FDR<0.05) with a significant protein -> metabolite effect (FDR<0.05).
suppressPackageStartupMessages(library(data.table))
out_dir <- "results/mediation_corrected"; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pc <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
tot <- pc[is_primary_estimate == TRUE & grepl("Breast", outcome) & fdr < 0.05, .(protein = exposure, b_total = b, se_total = se, p_total = pval, nsnp_total = nsnp)]
mc <- fread("results/phase4_metabolite_cancer_corrected/metabolite_cancer_mr_results_full.csv")
met_sig <- mc[is_primary_estimate == TRUE & fdr < 0.05, exposure]
pm <- fread("results/phase3_protein_metabolite/protein_metabolite_mr_results_full.csv")
s1 <- pm[exposure %in% tot$protein & outcome %in% met_sig & fdr < 0.05]
s1 <- s1[, .SD[order(match(method, c("Wald ratio", "MR-RAPS simple", "MR-RAPS overdispersed")))][1], by = .(exposure, outcome)]
s1 <- s1[, .(protein = exposure, metabolite = outcome, step1_method = method, step1_nsnp = nsnp, b1 = b, se1 = se, p1 = pval, fdr1 = fdr)]
wm  <- mc[method == "Weighted median", .(metabolite = exposure, b2_wm = b, se2_wm = se, p2_wm = pval, nsnp2 = nsnp)]
ivw <- mc[method == "Inverse variance weighted", .(metabolite = exposure, b2_ivw = b, se2_ivw = se, p2_ivw = pval)]
eg  <- mc[method == "MR Egger", .(metabolite = exposure, p2_egger = pval, b2_egger = b)]
d <- Reduce(function(a, b) merge(a, b, by = "metabolite"), list(s1, wm, ivw, eg))
d <- merge(d, tot, by = "protein")
ind <- function(b1, se1, b2, se2) { bi <- b1 * b2; se <- sqrt(b1^2 * se2^2 + b2^2 * se1^2); c(bi, se, 2 * pnorm(-abs(bi / se))) }
w <- t(mapply(ind, d$b1, d$se1, d$b2_wm, d$se2_wm)); d[, `:=`(b_ind_wm = w[, 1], se_ind_wm = w[, 2], p_ind_wm = w[, 3])]
v <- t(mapply(ind, d$b1, d$se1, d$b2_ivw, d$se2_ivw)); d[, `:=`(b_ind_ivw = v[, 1], se_ind_ivw = v[, 2], p_ind_ivw = v[, 3])]
d[, prop_mediated_pct_wm := round(100 * b_ind_wm / b_total, 1)]
d[, direction_consistent := sign(b_ind_wm) == sign(b_total)]
setorder(d, p_ind_wm); fwrite(d, file.path(out_dir, "mediation_triplets_corrected.csv"))
cat(sprintf("triplets: %d  | WM indirect p<0.05: %d | IVW indirect p<0.05: %d | both: %d\n", nrow(d), sum(d$p_ind_wm < 0.05), sum(d$p_ind_ivw < 0.05), sum(d$p_ind_wm < 0.05 & d$p_ind_ivw < 0.05)))
print(d[, .(protein, metabolite, step1_nsnp, step1 = round(b1, 3), step2_WM = round(b2_wm, 3), p2_WM = signif(p2_wm, 2), p2_IVW = signif(p2_ivw, 2), p2_Egger = signif(p2_egger, 2),
            p_ind_WM = signif(p_ind_wm, 2), p_ind_IVW = signif(p_ind_ivw, 2), prop_pct = prop_mediated_pct_wm, dir_ok = direction_consistent)], nrows = 40)
