#!/usr/bin/env Rscript
## Script 92: SuSiE colocalization with a large LD reference and dataset-specific LD
## ─────────────────────────────────────────────────────────────────────────────
## The breast cancer GWAS (BCAC, 133,384 cases / 113,789 controls) is European; the pQTL sample is
## Finnish (FinnGen R10 Olink, N = 619). Instead of one 1000 Genomes EUR matrix
## (n = 633) for both, each side is fitted with its own reference:
##   A        UK Biobank LD (~337k European) for both sides
##   B        1000G EUR (633; primary) for pQTL, UK Biobank LD for GWAS
##   C        1000G FIN (99) for pQTL, UK Biobank LD for GWAS
##   A_nopal  as A, palindromic variants removed
##   ref_1kg  1000G EUR for both (primary specification, same variant set)
## Variants, harmonisation, window and eigenvalue regularisation are as in
## scripts 86/89/90; all configurations use the same variant set (variants in
## both UKB LD and the 1000G panel). LD-z consistency is quantified with
## susieR::estimate_s_rss (smaller s = better fit of LD to the z-scores).
## Proteins analysed: TLR1 (strong coloc.abf and SuSiE support) and EFNA1 (LD-sensitive SuSiE support). No separate positive control is included.
## Input: results/validation_corrected/ukbb_ld/<protein>_{snps.tsv,ld_ukbb.bin} (script 91)
## Output: results/validation_corrected/susie_dataset_specific_ld_corrected.csv

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(susieR)
  library(Rsamtools); library(GenomicRanges)
})
set.seed(2026)
proj <- "."
in_dir <- file.path(proj, "results/validation_corrected/ukbb_ld")
OUT <- file.path(proj, "results/validation_corrected/susie_dataset_specific_ld_corrected.csv")
MIN_SNPS <- 50L
MAF_FLOOR <- 0.01
BASE_1KG <- "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
GW_N <- 133384L + 113789L; GW_S <- 133384L / GW_N
PUBLISHED <- c(TLR1 = 0.931, EFNA1 = 0.746)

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

res <- list()
if (file.exists(OUT)) {   # resume: keep proteins already completed (all 5 configs)
  prev <- fread(OUT)
  done <- prev[, .N, by = protein][N == 5, protein]
  for (pp in done) res[[paste(pp, "prev")]] <- prev[protein == pp]
} else done <- character(0)
for (prot in setdiff(names(PUBLISHED), done)) {
  message(sprintf("\n############ %s (published SuSiE PPH4 %.3f) ############", prot, PUBLISHED[[prot]]))
  v <- fread(file.path(in_dir, paste0(prot, "_snps.tsv")))
  n <- nrow(v)
  U <- matrix(readBin(file.path(in_dir, paste0(prot, "_ld_ukbb.bin")), "double", n * n, endian = "little"), n, n)
  v[, key := paste0(pos, ":", ref, ":", alt)]
  dimnames(U) <- list(v$key, v$key)
  chr <- sub("^chr", "", c(TLR1 = "4", EFNA1 = "1")[[prot]])
  vi <- vcf_info(chr)
  M <- fetch_dosages(chr, min(v$pos), max(v$pos), vi$eur_col, vi$url)
  af_eur <- colMeans(M) / 2; af_fin <- colMeans(M[vi$eur_sample_order %in% fin_all, , drop = FALSE]) / 2
  ok <- names(af_eur)[af_eur > MAF_FLOOR & af_eur < 1 - MAF_FLOOR & af_fin > MAF_FLOOR & af_fin < 1 - MAF_FLOOR]
  common <- intersect(v$key, ok)
  message(sprintf("  variants: %d mapped to UKB LD; %d also polymorphic in 1000G EUR and FIN", n, length(common)))
  vv <- v[match(common, key)]
  Ru <- regularise(U[common, common]); dimnames(Ru) <- list(common, common)
  Re <- ld_1kg(M, vi$eur_sample_order, common)
  Rf <- ld_1kg(M, vi$eur_sample_order, common, fin_all)
  dp <- list(beta = vv$beta_p, se = vv$se_p, af = vv$af_p)
  dg <- list(beta = vv$beta_g, se = vv$se_g, af = vv$eaf_g)
  zg <- vv$beta_g / vv$se_g; zp <- vv$beta_p / vv$se_p
  fit_s <- list(s_gwas_ukb = s_rss(zg, Ru, GW_N), s_gwas_1kgEUR = s_rss(zg, Re, GW_N),
                s_pqtl_ukb = s_rss(zp, Ru, 619), s_pqtl_1kgEUR = s_rss(zp, Re, 619), s_pqtl_1kgFIN = s_rss(zp, Rf, 619))
  message(sprintf("  LD-z inconsistency s: GWAS UKB %.3f vs 1KG-EUR %.3f | pQTL UKB %.3f, 1KG-EUR %.3f, 1KG-FIN %.3f",
                  fit_s$s_gwas_ukb, fit_s$s_gwas_1kgEUR, fit_s$s_pqtl_ukb, fit_s$s_pqtl_1kgEUR, fit_s$s_pqtl_1kgFIN))
  abf <- tryCatch(coloc.abf(list(beta = dp$beta, varbeta = dp$se^2, snp = common, type = "quant", N = 619L, MAF = pmin(dp$af, 1 - dp$af)),
                            list(beta = dg$beta, varbeta = dg$se^2, snp = common, type = "cc", N = GW_N, s = GW_S, MAF = pmin(dg$af, 1 - dg$af)))$summary,
                  error = function(e) c(PP.H4.abf = NA))
  np <- !vv$palin
  cfgs <- list(
    ref_1kg = list(p = Re, g = Re, sel = TRUE),
    A       = list(p = Ru, g = Ru, sel = TRUE),
    B       = list(p = Re, g = Ru, sel = TRUE),
    C       = list(p = Rf, g = Ru, sel = TRUE),
    A_nopal = list(p = Ru, g = Ru, sel = np))
  for (nm in names(cfgs)) {
    cf <- cfgs[[nm]]; sel <- if (isTRUE(cf$sel)) rep(TRUE, length(common)) else cf$sel
    ids <- common[sel]
    take <- function(d) lapply(d, function(x) x[sel])
    r <- coloc_pair(take(dp), take(dg), cf$p[ids, ids], cf$g[ids, ids], ids)
    message(sprintf("  [%-8s] n=%4d  CS pQTL=%s GWAS=%s  SuSiE PPH4=%s", nm, length(ids), r$n_cs_pqtl, r$n_cs_gwas,
                    ifelse(is.na(r$PPH4_susie), "NA", sprintf("%.4f", r$PPH4_susie))))
    res[[paste(prot, nm)]] <- data.table(protein = prot, config = nm, n_variants = length(ids),
      n_cs_pqtl = r$n_cs_pqtl, n_cs_gwas = r$n_cs_gwas, PPH4_susie = r$PPH4_susie,
      PPH4_susie_published = PUBLISHED[[prot]], PPH4_abf_same_variants = as.numeric(abf["PP.H4.abf"]),
      s_gwas_ukb = fit_s$s_gwas_ukb, s_gwas_1kgEUR = fit_s$s_gwas_1kgEUR,
      s_pqtl_ukb = fit_s$s_pqtl_ukb, s_pqtl_1kgEUR = fit_s$s_pqtl_1kgEUR, s_pqtl_1kgFIN = fit_s$s_pqtl_1kgFIN)
    fwrite(rbindlist(res, fill = TRUE), OUT)
  }
}
message("\n============ DATASET-SPECIFIC LD ============")
print(rbindlist(res)[, .(protein, config, n_variants, n_cs_pqtl, n_cs_gwas, PPH4_susie, PPH4_susie_published, PPH4_abf_same_variants)])
