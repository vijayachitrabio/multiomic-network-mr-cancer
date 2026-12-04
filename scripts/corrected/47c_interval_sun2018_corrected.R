#!/usr/bin/env Rscript
## Corrected rerun of R1 script 47 (OpenGWAS INTERVAL pQTL sensitivity) using the same Sun et al. 2018
## INTERVAL summary statistics obtained from the GWAS Catalog (OpenGWAS token unavailable), against the
## verified BCAC breast GWAS (GCST010098); ABO also against endometrial (GCST006464), as in R1.
## Instrument selection reproduces OpenGWAS extract_instruments() defaults: p < 5e-8, PLINK clumping
## r2 < 0.001 within 10,000 kb on 1000 Genomes EUR, then F > 10. MR as R1: Wald ratio (1 SNP);
## IVW + weighted median (2 SNPs); IVW + MR-Egger + weighted median (>=3 SNPs); harmonise action = 2.
## Scope (R1): prioritized proteins with an available INTERVAL dataset.
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
set.seed(42)
PLINK <- "/Users/vijayachitramodhukur/Desktop/ECLAI/focused_coloc_check/scripts/plink/plink"
LDREF <- "../uterine_fibroids/mr_analysis_2026_04_16/reference_data/g1000_eur"
dir_in <- "data/interval_sun2018"; out_dir <- "results/replication/interval_corrected"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
map <- fread(file.path(dir_in, "sun2018_catalog_matches.tsv"))
map <- map[gene %in% c("TLR1", "PARK7", "DNPH1", "MST1", "EFNA1", "ABO")]  # R1 scope: prioritized proteins
map <- map[file.exists(file.path(dir_in, paste0(accession, ".h.tsv.gz")))]
outcomes <- list(Breast = list(file = "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz", rs = "rsid", ncase = 133384, nctrl = 113789),
                 Endometrial = list(file = "data/cancer_gwas/Endometrial_GCST006464.h.tsv.gz", rs = "hm_rsid", ncase = 12906, nctrl = 108979))
disc <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")[is_primary_estimate == TRUE]

inst_all <- list()
for (i in seq_len(nrow(map))) {
  a <- map$accession[i]; g <- map$gene[i]
  x <- fread(cmd = sprintf("gzcat %s/%s.h.tsv.gz", dir_in, a))
  x <- x[!is.na(p_value) & p_value < 5e-8 & grepl("^rs", hm_rsid) & !is.na(hm_beta) & standard_error > 0]
  if (!nrow(x)) { message(a, " no GWS variants"); next }
  x <- x[order(p_value)][!duplicated(hm_rsid)]
  tf <- tempfile(); fwrite(x[, .(SNP = hm_rsid, P = p_value)], paste0(tf, ".assoc"), sep = "\t")
  system2(PLINK, c("--bfile", LDREF, "--clump", paste0(tf, ".assoc"), "--clump-p1", "5e-8", "--clump-r2", "0.001",
                   "--clump-kb", "10000", "--out", tf), stdout = FALSE, stderr = FALSE)
  cl <- if (file.exists(paste0(tf, ".clumped"))) fread(paste0(tf, ".clumped"))$SNP else character(0)
  x <- x[hm_rsid %in% cl]
  x[, F_stat := (hm_beta / standard_error)^2]; x <- x[F_stat > 10]
  message(sprintf("%-6s %s: %d GWS-clumped instruments (in LD ref)", g, a, nrow(x)))
  if (!nrow(x)) next
  inst_all[[a]] <- x[, .(SNP = hm_rsid, chr = hm_chrom, pos = hm_pos, effect_allele.exposure = hm_effect_allele,
                         other_allele.exposure = hm_other_allele, eaf.exposure = hm_effect_allele_frequency,
                         beta.exposure = hm_beta, se.exposure = standard_error, pval.exposure = p_value,
                         exposure = paste0(g, " (", map$trait[i], ")"), id.exposure = a, protein = g, F_stat)]
}
inst <- rbindlist(inst_all)
fwrite(inst, file.path(out_dir, "interval_instruments_corrected.csv"))

res <- list(); harm_out <- list()
for (oc in names(outcomes)) {
  o <- outcomes[[oc]]
  gw <- fread(cmd = sprintf("gzcat '%s'", o$file))
  rsc <- o$rs
  bcol <- if ("hm_beta" %in% names(gw) && oc == "Endometrial") "hm_beta" else "beta"
  ea <- if (oc == "Endometrial") "hm_effect_allele" else "effect_allele"; oa <- if (oc == "Endometrial") "hm_other_allele" else "other_allele"
  af <- if (oc == "Endometrial") "hm_effect_allele_frequency" else "effect_allele_frequency"
  gw <- gw[get(rsc) %in% inst$SNP]
  od <- format_data(as.data.frame(gw), type = "outcome", snp_col = rsc, beta_col = bcol, se_col = "standard_error",
                    eaf_col = af, effect_allele_col = ea, other_allele_col = oa, pval_col = "p_value")
  od$outcome <- oc; od$id.outcome <- oc
  ex_ids <- if (oc == "Endometrial") unique(inst[protein == "ABO", id.exposure]) else unique(inst$id.exposure)
  for (a in ex_ids) {
    ex <- as.data.frame(inst[id.exposure == a]); ex$mr_keep.exposure <- TRUE
    h <- as.data.table(harmonise_data(ex, od, action = 2)); h <- h[mr_keep == TRUE]
    if (!nrow(h)) next
    m <- if (nrow(h) == 1) "mr_wald_ratio" else if (nrow(h) == 2) c("mr_ivw", "mr_weighted_median") else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    r <- tryCatch(as.data.table(mr(as.data.frame(h), method_list = m)), error = function(e) NULL)
    if (is.null(r)) next
    g <- inst[id.exposure == a, protein][1]
    d <- disc[exposure == g & grepl(if (oc == "Breast") "Breast" else "Endometrial", outcome)]
    r[, `:=`(protein = g, accession = a, disc_b = if (nrow(d)) d$b else NA_real_, disc_p = if (nrow(d)) d$pval else NA_real_)]
    r[, same_direction := sign(b) == sign(disc_b)]
    res[[paste(a, oc)]] <- r; harm_out[[paste(a, oc)]] <- h
  }
}
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(out_dir, "interval_mr_corrected.csv"))
fwrite(rbindlist(harm_out, fill = TRUE), file.path(out_dir, "interval_harmonised_corrected.csv"))
print(out[, .(protein, accession, outcome, method, nsnp, b = signif(b, 3), p = signif(pval, 2), disc_b = signif(disc_b, 3), same_direction)])
