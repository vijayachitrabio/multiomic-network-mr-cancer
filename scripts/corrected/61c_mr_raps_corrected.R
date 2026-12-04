#!/usr/bin/env Rscript
# Corrected run of script 61: MR-RAPS sensitivity for multi-SNP FDR-significant associations
# Breast outcome: verified BCAC GCST010098 (Zhang et al. 2020); endometrial unchanged.
suppressPackageStartupMessages(library(mr.raps))
PROJ <- "/Users/vijayachitramodhukur/Desktop/ECLAI/MultiOmic_Network_MR_Project"
hd <- file.path(PROJ, "data/harmonised_corrected")
dat <- list(Breast = readRDS(file.path(hd, "harmonised_protein_Breast_overall_Zhang2020_GCST010098.rds")),
            Endometrial = readRDS(file.path(hd, "harmonised_protein_Endometrial_GCST006464.rds")))
sig <- read.csv(file.path(PROJ, "results/phase2_protein_cancer_corrected/protein_cancer_mr_results_significant.csv"))
sig <- sig[sig$nsnp >= 2, ]
sig$cancer <- ifelse(grepl("^Breast", sig$outcome), "Breast", "Endometrial")
rows <- list()
for (i in seq_len(nrow(sig))) {
  s <- sig[i, ]
  d <- dat[[s$cancer]]
  sub <- d[d$id.exposure == s$id.exposure & d$mr_keep, ]
  inp <- data.frame(beta.exposure = sub$beta.exposure, beta.outcome = sub$beta.outcome,
                    se.exposure = sub$se.exposure, se.outcome = sub$se.outcome)
  pdf(NULL)
  fit <- tryCatch(mr.raps(inp, diagnostics = FALSE, over.dispersion = TRUE, loss.function = "huber"),
                  error = function(e) NULL)
  meth <- "huber_overdispersed"
  if (is.null(fit)) { fit <- mr.raps(inp, diagnostics = FALSE, over.dispersion = FALSE, loss.function = "l2"); meth <- "l2_simple" }
  dev.off()
  b <- fit$beta.hat; se <- fit$beta.se; p <- 2 * pnorm(-abs(b / se))
  tau2 <- if (!is.null(fit$tau2)) fit$tau2 else if (!is.null(fit$tau2.hat)) fit$tau2.hat else NA
  rows[[i]] <- data.frame(protein = s$exposure, cancer = s$cancer, n_snps = nrow(sub),
    snps = paste(sub$SNP, collapse = "; "), IVW_OR = round(s$or, 4), IVW_pvalue = signif(s$pval, 3),
    RAPS_method = meth, RAPS_beta = round(b, 4), RAPS_SE = round(se, 4), RAPS_OR = round(exp(b), 4),
    RAPS_OR_95lo = round(exp(b - 1.96 * se), 4), RAPS_OR_95hi = round(exp(b + 1.96 * se), 4),
    RAPS_pvalue = signif(p, 3), tau2 = if (is.na(tau2)) NA else signif(tau2, 3),
    pleiotropy_flag = if (!is.na(tau2) && tau2 > 0.01) "possible" else "none",
    direction_consistent_with_IVW = ifelse(sign(b) == sign(s$b), "YES", "NO"))
}
out <- do.call(rbind, rows)
write.csv(out, file.path(PROJ, "results/sensitivity_corrected/mr_raps_corrected.csv"), row.names = FALSE)
print(out[, c("protein","cancer","n_snps","IVW_OR","RAPS_method","RAPS_OR","RAPS_OR_95lo","RAPS_OR_95hi","RAPS_pvalue","tau2","direction_consistent_with_IVW")])
