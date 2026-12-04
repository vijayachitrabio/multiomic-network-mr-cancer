#!/usr/bin/env Rscript
## Corrected run: coloc.susie for the FDR-significant proteins against the verified BCAC breast
## cancer GWAS (GCST010098), with 1000 Genomes EUR LD (primary specification: biallelic SNVs,
## MAF > 0.01, eigenvalue regularisation; +/-500 kb around the lead pQTL).
suppressPackageStartupMessages({ library(data.table); library(coloc); library(susieR); library(Rsamtools); library(GenomicRanges) })
set.seed(2026)
reg_dir <- "data/pqtl/priority_regions_corrected"
out_dir <- "results/phase2_protein_cancer_corrected/coloc"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
OUT <- file.path(out_dir, "coloc_susie_breast_corrected_1kgEUR.csv")
GW_FILE <- "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz"
GW_N <- 133384L + 113789L; GW_S <- 133384L / GW_N
MIN_SNPS <- 50L; MAF_FLOOR <- 0.01; WINDOW_BP <- 500000L
BASE_1KG <- "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
flip <- c(A = "T", T = "A", C = "G", G = "C")
panel <- fread("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt")
eur_all <- panel[Superpopulation == "EUR", SampleID]
fin_all <- panel[Population == "FIN", SampleID]

vcf_info <- function(chr) {
  url <- sprintf("%s/1kGP_high_coverage_Illumina.chr%s.filtered.SNV_INDEL_SV_phased_panel.vcf.gz", BASE_1KG, chr)
  hdr <- headerTabix(TabixFile(url))
  samples <- strsplit(hdr$header[length(hdr$header)], "\t", fixed = TRUE)[[1]][-(1:9)]
  eur_col <- which(samples %in% eur_all) + 9L
  list(url = url, eur_col = eur_col, eur_sample_order = samples[eur_col - 9L])
}
fetch_dosages <- function(chr, lo, hi, eur_col, url) {
  lines <- tryCatch(scanTabix(TabixFile(url), param = GRanges(paste0("chr", chr), IRanges(lo, hi)))[[1]],
                    error = function(e) character(0))
  if (!length(lines)) return(NULL)
  ids <- character(0); cols <- list()
  for (ln in lines) {
    f <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(f) < 10) next
    ref <- toupper(f[4]); alt <- toupper(f[5])
    if (nchar(ref) != 1L || nchar(alt) != 1L || grepl(",", alt, fixed = TRUE)) next
    gt <- f[eur_col]
    ids <- c(ids, paste0(f[2], ":", ref, ":", alt))
    cols[[length(cols) + 1]] <- as.numeric(as.integer(substr(gt, 1L, 1L)) + as.integer(substr(gt, 3L, 3L)))
  }
  M <- do.call(cbind, cols); colnames(M) <- ids
  M[, !duplicated(colnames(M)), drop = FALSE]
}
regularise <- function(ld) {
  ld[is.na(ld)] <- 0; diag(ld) <- 1
  eig <- eigen(ld, symmetric = TRUE)
  eig$values <- pmax(eig$values, 1e-4)
  r <- eig$vectors %*% diag(eig$values) %*% t(eig$vectors)
  dinv <- 1 / sqrt(diag(r)); r <- diag(dinv) %*% r %*% diag(dinv); diag(r) <- 1
  r
}
ld_1kg <- function(M, row_ids, ids, subset = NULL) {
  S <- M[, ids, drop = FALSE]
  if (!is.null(subset)) S <- S[row_ids %in% subset, , drop = FALSE]
  r <- regularise(suppressWarnings(cor(S))); dimnames(r) <- list(ids, ids); r
}
clean_lbf <- function(s) {
  if (!is.null(s$lbf_variable)) { b <- !is.finite(s$lbf_variable); if (any(b)) s$lbf_variable[b] <- 0 }; s
}
fit_susie <- function(D) {
  on.exit(setTimeLimit(elapsed = Inf, transient = TRUE))
  tryCatch({ setTimeLimit(elapsed = 600, transient = TRUE)
             runsusie(D, repeat_until_convergence = TRUE, maxit = 10000L) },
           error = function(e) NULL)
}
coloc_pair <- function(dp, dg, ld_p, ld_g, ids) {
  D1 <- list(beta = dp$beta, varbeta = dp$se^2, snp = ids, type = "quant", N = 619L, MAF = pmin(dp$af, 1 - dp$af), LD = ld_p)
  D2 <- list(beta = dg$beta, varbeta = dg$se^2, snp = ids, type = "cc", N = GW_N, s = GW_S, MAF = pmin(dg$af, 1 - dg$af), LD = ld_g)
  s1 <- fit_susie(D1); s2 <- fit_susie(D2)
  n1 <- if (!is.null(s1)) length(s1$sets$cs %||% list()) else NA_integer_
  n2 <- if (!is.null(s2)) length(s2$sets$cs %||% list()) else NA_integer_
  pph4 <- NA_real_
  if (isTRUE(n1 > 0) && isTRUE(n2 > 0)) {
    cs <- tryCatch(coloc.susie(clean_lbf(s1), clean_lbf(s2)), error = function(e) NULL)
    if (!is.null(cs) && !is.null(cs$summary) && nrow(cs$summary)) pph4 <- max(as.numeric(cs$summary$PP.H4.abf))
  }
  list(n_cs_pqtl = n1, n_cs_gwas = n2, PPH4_susie = pph4)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
s_rss <- function(z, R, n) tryCatch(as.numeric(estimate_s_rss(z, R, n = n)), error = function(e) NA_real_)


res_mr <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
hits <- res_mr[is_primary_estimate == TRUE & fdr < 0.05 & grepl("Breast", outcome)][order(pval), exposure]
gw <- fread(cmd = sprintf("gzcat '%s'", GW_FILE), select = c("chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency"))
setnames(gw, c("chr","pos","ea","oa","beta_g","se_g","eaf_g")); gw <- gw[!is.na(beta_g) & se_g > 0 & eaf_g > 0 & eaf_g < 1]; gw[, chr := as.character(chr)]
res <- list(); done <- character(0)
if (file.exists(OUT)) { prev <- fread(OUT); done <- prev$protein; for (pp in done) res[[pp]] <- prev[protein == pp] }
for (prot in setdiff(hits, done)) {
  pq <- fread(file.path(reg_dir, paste0(prot, "_pqtl_regions.tsv.gz")))
  pq <- pq[!is.na(beta) & se > 0 & alt_freq > 0 & alt_freq < 1 & nchar(ref) == 1 & nchar(alt) == 1]
  lead <- pq[which.min(p)]; ch <- as.character(lead$chr); lo <- lead$pos - WINDOW_BP; hi <- lead$pos + WINDOW_BP
  h <- merge(pq[pos >= lo & pos <= hi, .(pos, ref = toupper(ref), alt = toupper(alt), beta, se, alt_freq)], gw[chr == ch & pos >= lo & pos <= hi], by = "pos")
  h[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  h[, `:=`(d = alt == ea & ref == oa, s = alt == oa & ref == ea, fl = flip[alt] == ea & flip[ref] == oa, fs = flip[alt] == oa & flip[ref] == ea, palin = alt == flip[ref])]
  h <- unique(h[(d | s | fl | fs) %in% TRUE & (!palin | (alt_freq > 0.1 & alt_freq < 0.9))], by = "pos")
  h[, beta_gh := fifelse(d | fl, beta_g, -beta_g)][, eaf_gh := fifelse(d | fl, eaf_g, 1 - eaf_g)][, key := paste0(pos, ":", ref, ":", alt)]
  vi <- vcf_info(ch); M <- fetch_dosages(ch, lo, hi, vi$eur_col, vi$url)
  af <- colMeans(M) / 2; ok <- names(af)[af > MAF_FLOOR & af < 1 - MAF_FLOOR]
  common <- intersect(h$key, ok); vv <- h[match(common, key)]
  if (length(common) < MIN_SNPS) { res[[prot]] <- data.table(protein = prot, n_variants = length(common), note = "too_few_variants"); next }
  R <- ld_1kg(M, vi$eur_sample_order, common)
  r <- coloc_pair(list(beta = vv$beta, se = vv$se, af = vv$alt_freq), list(beta = vv$beta_gh, se = vv$se_g, af = vv$eaf_gh), R, R, common)
  res[[prot]] <- data.table(protein = prot, n_variants = length(common), n_cs_pqtl = r$n_cs_pqtl, n_cs_gwas = r$n_cs_gwas, PPH4_susie = r$PPH4_susie, note = "ok")
  message(sprintf("%-8s n=%4d CS pQTL=%s GWAS=%s SuSiE PPH4=%s", prot, length(common), r$n_cs_pqtl, r$n_cs_gwas, ifelse(is.na(r$PPH4_susie), "NA", sprintf("%.4f", r$PPH4_susie))))
  fwrite(rbindlist(res, fill = TRUE), OUT)
}
fwrite(rbindlist(res, fill = TRUE), OUT)
