#!/usr/bin/env Rscript
## Corrected run: coloc.abf for the FDR-significant proteins against the verified BCAC breast
## cancer GWAS (GCST010098). Window, harmonisation, palindromic rule and priors as in the
## primary analysis (+/-500 kb around the lead pQTL; exact GRCh38 position + allele matching;
## palindromic variants kept only if 0.1 < pQTL alt frequency < 0.9; default coloc priors).
suppressPackageStartupMessages({ library(data.table); library(coloc) })
reg_dir <- "data/pqtl/priority_regions_corrected"
out_dir <- "results/phase2_protein_cancer_corrected/coloc"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
GW_FILE <- "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz"
N_CASE <- 133384L; N_CTRL <- 113789L; GW_N <- N_CASE + N_CTRL; GW_S <- N_CASE / GW_N
WINDOW_BP <- 500000L
flip <- c(A = "T", T = "A", C = "G", G = "C")
res <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
hits <- res[is_primary_estimate == TRUE & fdr < 0.05 & grepl("Breast", outcome)][order(pval)]
message("reading GWAS ...")
gw <- fread(cmd = sprintf("gzcat '%s'", GW_FILE),
            select = c("chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","p_value","rsid"))
setnames(gw, c("chr","pos","ea","oa","beta_g","se_g","eaf_g","p_g","rsid"))
gw <- gw[!is.na(beta_g) & !is.na(se_g) & se_g > 0 & !is.na(eaf_g) & eaf_g > 0 & eaf_g < 1]
gw[, chr := as.character(chr)]
out <- list()
for (prot in hits$exposure) {
  pq <- fread(file.path(reg_dir, paste0(prot, "_pqtl_regions.tsv.gz")))
  pq <- pq[!is.na(beta) & !is.na(se) & se > 0 & !is.na(alt_freq) & alt_freq > 0 & alt_freq < 1 & nchar(ref) == 1 & nchar(alt) == 1]
  lead <- pq[which.min(p)]; ch <- as.character(lead$chr); lo <- lead$pos - WINDOW_BP; hi <- lead$pos + WINDOW_BP
  pq <- pq[pos >= lo & pos <= hi]; g <- gw[chr == ch & pos >= lo & pos <= hi]
  h <- merge(pq[, .(pos, ref = toupper(ref), alt = toupper(alt), beta, se, alt_freq)], g, by = "pos")
  h[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  h[, `:=`(d = alt == ea & ref == oa, s = alt == oa & ref == ea,
           fl = flip[alt] == ea & flip[ref] == oa, fs = flip[alt] == oa & flip[ref] == ea,
           palin = alt == flip[ref])]
  h <- h[(d | s | fl | fs) %in% TRUE & (!palin | (alt_freq > 0.1 & alt_freq < 0.9))]
  h[, beta_gh := fifelse(d | fl, beta_g, -beta_g)][, eaf_gh := fifelse(d | fl, eaf_g, 1 - eaf_g)]
  h <- unique(h, by = "pos")
  ids <- paste0(h$pos, ":", h$ref, ":", h$alt)
  ab <- coloc.abf(list(beta = h$beta, varbeta = h$se^2, snp = ids, type = "quant", N = 619L, MAF = pmin(h$alt_freq, 1 - h$alt_freq)),
                  list(beta = h$beta_gh, varbeta = h$se_g^2, snp = ids, type = "cc", N = GW_N, s = GW_S, MAF = pmin(h$eaf_gh, 1 - h$eaf_gh)))
  sm <- ab$summary; top <- ab$results[which.max(ab$results$SNP.PP.H4), ]
  out[[prot]] <- data.table(protein = prot, chr = ch, lead_pqtl_pos = lead$pos, lead_pqtl_p = lead$p, n_variants = nrow(h),
      min_gwas_p_window = min(h$p_g), PPH0 = sm[["PP.H0.abf"]], PPH1 = sm[["PP.H1.abf"]], PPH2 = sm[["PP.H2.abf"]],
      PPH3 = sm[["PP.H3.abf"]], PPH4 = sm[["PP.H4.abf"]], top_shared_snp = top$snp, top_shared_snp_pp = top$SNP.PP.H4)
  message(sprintf("%-8s n=%4d  min GWAS p %.1e  PPH3 %.3f  PPH4 %.3f", prot, nrow(h), min(h$p_g), sm[["PP.H3.abf"]], sm[["PP.H4.abf"]]))
}
fwrite(rbindlist(out), file.path(out_dir, "coloc_abf_breast_corrected.csv"))
