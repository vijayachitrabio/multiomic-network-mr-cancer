#!/usr/bin/env Rscript
## Corrected run: breast cancer subtype MR for the FDR-significant proteins, using the verified
## Zhang et al. 2020 BCAC intrinsic-subtype GWAS (luminal A, GCST90454345; triple-negative,
## GCST90454344). Harmonisation and estimators as in the primary screen; subtype heterogeneity
## tested as (b_luminalA - b_TNBC) / sqrt(se1^2 + se2^2) with BH-FDR across proteins.
set.seed(42)
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
harm_dir <- "data/harmonised_corrected"; out_dir <- "results/subtype_corrected"; dir.create(out_dir, showWarnings = FALSE)
make_variant_key <- function(chr, pos, a1, a2) {
  chr <- sub("^chr", "", as.character(chr)); a1 <- toupper(a1); a2 <- toupper(a2)
  paste(chr, pos, ifelse(a1 <= a2, a1, a2), ifelse(a1 <= a2, a2, a1), sep = ":")
}
overall <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
ov <- overall[is_primary_estimate == TRUE & grepl("Breast", outcome) & fdr < 0.05]
hits <- ov$exposure
exp_dat <- fread("data/pqtl/pqtl_instruments.csv")[exposure %in% hits & mr_keep == TRUE]; setDF(exp_dat)
files <- c(luminalA = "data/cancer_gwas/Breast_luminalA_Zhang2020_GCST90454345.h.tsv.gz",
           TNBC     = "data/cancer_gwas/Breast_TNBC_Zhang2020_GCST90454344.h.tsv.gz")
res <- list()
for (lab in names(files)) {
  g <- fread(cmd = sprintf("gunzip -c '%s'", files[[lab]]),
             select = c("chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","p_value"))
  g[, SNP_variant_key := make_variant_key(chromosome, base_pair_location, effect_allele, other_allele)]
  g <- g[SNP_variant_key %in% exp_dat$SNP]; setDF(g)
  od <- format_data(g, type = "outcome", snp_col = "SNP_variant_key", beta_col = "beta", se_col = "standard_error",
                    eaf_col = "effect_allele_frequency", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value")
  od$SNP <- toupper(od$SNP); od$outcome <- lab; od$id.outcome <- lab
  h <- harmonise_data(exp_dat, od, action = 2); saveRDS(h, file.path(harm_dir, paste0("harmonised_protein_Breast_", lab, ".rds")))
  for (p in intersect(hits, unique(h$exposure[h$mr_keep]))) {
    hh <- h[h$exposure == p & h$mr_keep, ]
    r <- mr(hh, method_list = if (nrow(hh) >= 2) "mr_ivw" else "mr_wald_ratio")
    if (nrow(r)) res[[paste(lab, p)]] <- data.table(exposure = p, subtype = lab, nsnp = r$nsnp, b = r$b, se = r$se, pval = r$pval)
  }
}
sub <- rbindlist(res); fwrite(sub, file.path(out_dir, "subtype_mr_results.csv"))
w <- dcast(sub, exposure ~ subtype, value.var = c("b","se","pval"))
comp <- merge(ov[, .(exposure, b_overall = b, se_overall = se, pval_overall = pval, fdr_overall = fdr)], w, by = "exposure", all.x = TRUE)
comp[, z_het := (b_luminalA - b_TNBC) / sqrt(se_luminalA^2 + se_TNBC^2)][, p_het := 2 * pnorm(-abs(z_het))][, fdr_het := p.adjust(p_het, "BH")]
comp[, pattern := fifelse(pval_luminalA < 0.05 & pval_TNBC >= 0.05, "luminal-A only",
                  fifelse(pval_TNBC < 0.05 & pval_luminalA >= 0.05, "TNBC only",
                  fifelse(pval_luminalA < 0.05 & pval_TNBC < 0.05, "both", "neither")))]
setorder(comp, pval_overall); fwrite(comp, file.path(out_dir, "subtype_comparison.csv"))
print(comp[, .(exposure, OR_overall = round(exp(b_overall), 3), OR_lumA = round(exp(b_luminalA), 3), p_lumA = signif(pval_luminalA, 2),
               OR_TNBC = round(exp(b_TNBC), 3), p_TNBC = signif(pval_TNBC, 2), fdr_het = signif(fdr_het, 2), pattern)])
