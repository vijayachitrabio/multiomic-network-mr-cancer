#!/usr/bin/env Rscript
## Corrected run: external pQTL sensitivity analysis with ARIC SomaScan cis-pQTL instruments
## (Sarnowski et al. 2024, European ancestry) for the FDR-significant proteins, against the
## verified BCAC breast cancer GWAS (GCST010098). Same instrument, outcome and cancer data as the
## discovery analysis, so this is a platform/instrument sensitivity analysis, not replication.
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
out_dir <- "results/replication/aric_corrected"; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
disc <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
disc <- disc[is_primary_estimate == TRUE & grepl("Breast", outcome) & fdr < 0.05]
inst <- fread("data/pqtl/pqtl_instruments_aric_ea_cis.csv")[protein %in% disc$exposure]
inst[, F := beta.exposure^2 / se.exposure^2]; inst <- inst[F > 10]
key <- function(chr, pos, a1, a2) { a1 <- toupper(a1); a2 <- toupper(a2); paste(sub("^chr", "", chr), pos, ifelse(a1 <= a2, a1, a2), ifelse(a1 <= a2, a2, a1), sep = ":") }
inst[, k := key(chr.exposure, pos.exposure, effect_allele.exposure, other_allele.exposure)]
g <- fread(cmd = "gzcat data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz",
           select = c("chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","p_value"))
g[, k := key(chromosome, base_pair_location, effect_allele, other_allele)]; g <- g[k %in% inst$k]; setDF(g)
od <- format_data(g, type = "outcome", snp_col = "k", beta_col = "beta", se_col = "standard_error", eaf_col = "effect_allele_frequency",
                  effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value")
od$SNP <- toupper(od$SNP); od$outcome <- "Breast"; od$id.outcome <- "Breast"
ex <- as.data.frame(inst); ex$SNP <- toupper(ex$k); ex$exposure <- ex$protein; ex$id.exposure <- ex$protein
ex$samplesize.exposure <- 7213
h <- harmonise_data(ex, od, action = 2)
res <- list()
for (p in unique(h$exposure[h$mr_keep])) {
  hh <- h[h$exposure == p & h$mr_keep, ]
  r <- tryCatch(mr(hh, method_list = if (nrow(hh) >= 2) "mr_ivw" else "mr_wald_ratio"), error = function(e) NULL)
  if (is.null(r) || !nrow(r)) next
  d <- disc[exposure == p]
  res[[p]] <- data.table(protein = p, aric_method = r$method, aric_nsnp = r$nsnp, aric_b = r$b, aric_se = r$se, aric_p = r$pval,
                         aric_OR = exp(r$b), disc_OR = d$or, disc_p = d$pval, same_direction = sign(r$b) == sign(d$b))
}
out <- rbindlist(res); setorder(out, aric_p); fwrite(out, file.path(out_dir, "aric_breast_corrected.csv"))
missing <- setdiff(disc$exposure, out$protein); cat("no ARIC cis instrument / not harmonisable:", paste(missing, collapse = ", "), "\n")
print(out[, .(protein, aric_nsnp, aric_OR = round(aric_OR, 3), aric_p = signif(aric_p, 2), disc_OR = round(disc_OR, 3), same_direction)])
