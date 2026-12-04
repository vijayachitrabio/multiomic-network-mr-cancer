#!/usr/bin/env Rscript
## Corrected rerun of the R1 SuSiE LD-stability design (R1 scripts 85, 86 and 90) for the loci with
## evaluable SuSiE credible sets on both sides, against the verified BCAC breast GWAS (GCST010098).
## Primary specification as in R1 / 86c: biallelic SNVs, 1000G reference MAF > 0.01, eigenvalue
## floor 1e-4, +/-500 kb around the lead pQTL, palindromes retained if 0.1 < pQTL AF < 0.9.
## Configurations (R1): faithful | no_palin | eurboot1-3 (80% EUR) | no_regularise |
## eur_unrelated (founders) | fin_all_99 | fin_founders | nonfin_eur_rand1-3_99.
## Output: results/validation_corrected/susie_r1_ld_stability_corrected.csv
suppressPackageStartupMessages({ library(data.table); library(coloc); library(susieR); library(Rsamtools); library(GenomicRanges) })
set.seed(2026)
reg_dir <- "data/pqtl/priority_regions_corrected"
out_dir <- "results/validation_corrected"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
OUT <- file.path(out_dir, "susie_r1_ld_stability_corrected.csv")
GW_FILE <- "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz"
GW_N <- 133384L + 113789L; GW_S <- 133384L / GW_N
MIN_SNPS <- 50L; MAF_FLOOR <- 0.01; WINDOW_BP <- 500000L
TARGETS <- c("TLR1", "EFNA1")
BASE_1KG <- "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
flip <- c(A = "T", T = "A", C = "G", G = "C")
`%||%` <- function(a, b) if (is.null(a)) b else a

panel <- fread("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt")
eur_all <- panel[Superpopulation == "EUR", SampleID]
eur_unrel <- panel[Superpopulation == "EUR" & FatherID == "0" & MotherID == "0", SampleID]
fin_all <- panel[Population == "FIN", SampleID]
fin_unrel <- panel[Population == "FIN" & FatherID == "0" & MotherID == "0", SampleID]
nonfin <- setdiff(eur_all, fin_all)
rand_ctrl <- lapply(1:3, function(i) sample(nonfin, length(fin_all)))
message(sprintf("EUR %d | EUR founders %d | FIN %d | FIN founders %d", length(eur_all), length(eur_unrel), length(fin_all), length(fin_unrel)))

CONFIGS <- list(
  list(name = "faithful",            palin = FALSE, subset = NULL,       boot = 0L, reg = TRUE),
  list(name = "no_palin",            palin = TRUE,  subset = NULL,       boot = 0L, reg = TRUE),
  list(name = "eurboot1",            palin = FALSE, subset = NULL,       boot = 1L, reg = TRUE),
  list(name = "eurboot2",            palin = FALSE, subset = NULL,       boot = 2L, reg = TRUE),
  list(name = "eurboot3",            palin = FALSE, subset = NULL,       boot = 3L, reg = TRUE),
  list(name = "no_regularise",       palin = FALSE, subset = NULL,       boot = 0L, reg = FALSE),
  list(name = "eur_unrelated",       palin = FALSE, subset = eur_unrel,  boot = 0L, reg = TRUE),
  list(name = "fin_all_99",          palin = FALSE, subset = fin_all,    boot = 0L, reg = TRUE),
  list(name = "fin_founders",        palin = FALSE, subset = fin_unrel,  boot = 0L, reg = TRUE),
  list(name = "nonfin_eur_rand1_99", palin = FALSE, subset = rand_ctrl[[1]], boot = 0L, reg = TRUE),
  list(name = "nonfin_eur_rand2_99", palin = FALSE, subset = rand_ctrl[[2]], boot = 0L, reg = TRUE),
  list(name = "nonfin_eur_rand3_99", palin = FALSE, subset = rand_ctrl[[3]], boot = 0L, reg = TRUE))

vcf_info <- function(chr) {
  url <- sprintf("%s/1kGP_high_coverage_Illumina.chr%s.filtered.SNV_INDEL_SV_phased_panel.vcf.gz", BASE_1KG, chr)
  hdr <- headerTabix(TabixFile(url))
  samples <- strsplit(hdr$header[length(hdr$header)], "\t", fixed = TRUE)[[1]][-(1:9)]
  eur_col <- which(samples %in% eur_all) + 9L
  list(url = url, eur_col = eur_col, ids = samples[eur_col - 9L])
}
fetch_dosages <- function(chr, lo, hi, eur_col, url) {
  lines <- scanTabix(TabixFile(url), param = GRanges(paste0("chr", chr), IRanges(lo, hi)))[[1]]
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
build_ld <- function(M, sample_ids, want, cf) {
  S <- M
  if (!is.null(cf$subset)) S <- S[sample_ids %in% cf$subset, , drop = FALSE]
  if (cf$boot > 0L) { set.seed(1000L + cf$boot); S <- S[sample(seq_len(nrow(S)), floor(0.8 * nrow(S))), , drop = FALSE] }
  af <- colMeans(S) / 2
  S <- S[, af > MAF_FLOOR & af < 1 - MAF_FLOOR, drop = FALSE]
  shared <- intersect(colnames(S), want)
  if (length(shared) < MIN_SNPS) return(NULL)
  ld <- suppressWarnings(cor(S[, shared, drop = FALSE])); ld[is.na(ld)] <- 0; diag(ld) <- 1
  if (cf$reg) {
    eig <- eigen(ld, symmetric = TRUE); eig$values <- pmax(eig$values, 1e-4)
    ld <- eig$vectors %*% diag(eig$values) %*% t(eig$vectors)
    dinv <- 1 / sqrt(diag(ld)); ld <- diag(dinv) %*% ld %*% diag(dinv); diag(ld) <- 1
  }
  dimnames(ld) <- list(shared, shared)
  list(ld = ld, ids = shared, n_ref = nrow(S))
}
clean_lbf <- function(s) { if (!is.null(s$lbf_variable)) { b <- !is.finite(s$lbf_variable); if (any(b)) s$lbf_variable[b] <- 0 }; s }
fit_susie <- function(D) {
  on.exit(setTimeLimit(elapsed = Inf, transient = TRUE))
  tryCatch({ setTimeLimit(elapsed = 900, transient = TRUE); runsusie(D, repeat_until_convergence = TRUE, maxit = 10000L) },
           error = function(e) NULL)
}

gw <- fread(cmd = sprintf("gzcat '%s'", GW_FILE), select = c("chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency"))
setnames(gw, c("chr","pos","ea","oa","beta_g","se_g","eaf_g")); gw <- gw[!is.na(beta_g) & se_g > 0 & eaf_g > 0 & eaf_g < 1]; gw[, chr := as.character(chr)]

res <- list()
for (prot in TARGETS) {
  pq <- fread(file.path(reg_dir, paste0(prot, "_pqtl_regions.tsv.gz")))
  pq <- pq[!is.na(beta) & se > 0 & alt_freq > 0 & alt_freq < 1 & nchar(ref) == 1 & nchar(alt) == 1]
  lead <- pq[which.min(p)]; ch <- as.character(lead$chr); lo <- lead$pos - WINDOW_BP; hi <- lead$pos + WINDOW_BP
  h0 <- merge(pq[pos >= lo & pos <= hi, .(pos, ref = toupper(ref), alt = toupper(alt), beta, se, alt_freq)], gw[chr == ch & pos >= lo & pos <= hi], by = "pos")
  h0[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  h0[, `:=`(d = alt == ea & ref == oa, s = alt == oa & ref == ea, fl = flip[alt] == ea & flip[ref] == oa, fs = flip[alt] == oa & flip[ref] == ea, palin = alt == flip[ref])]
  h0 <- h0[(d | s | fl | fs) %in% TRUE]
  h0[, beta_gh := fifelse(d | fl, beta_g, -beta_g)][, eaf_gh := fifelse(d | fl, eaf_g, 1 - eaf_g)][, key := paste0(pos, ":", ref, ":", alt)]
  message(sprintf("%s: streaming chr%s:%d-%d", prot, ch, lo, hi))
  vi <- vcf_info(ch); M <- fetch_dosages(ch, lo, hi, vi$eur_col, vi$url)
  for (cf in CONFIGS) {
    h <- if (cf$palin) h0[palin %in% FALSE] else h0[palin %in% FALSE | (alt_freq > 0.1 & alt_freq < 0.9)]
    h <- unique(h, by = "pos")
    li <- build_ld(M, vi$ids, h$key, cf)
    if (is.null(li)) { res[[paste(prot, cf$name)]] <- data.table(protein = prot, config = cf$name, note = "too_few_variants"); next }
    vv <- h[match(li$ids, key)]
    D1 <- list(beta = vv$beta, varbeta = vv$se^2, snp = li$ids, type = "quant", N = 619L, MAF = pmin(vv$alt_freq, 1 - vv$alt_freq), LD = li$ld)
    D2 <- list(beta = vv$beta_gh, varbeta = vv$se_g^2, snp = li$ids, type = "cc", N = GW_N, s = GW_S, MAF = pmin(vv$eaf_gh, 1 - vv$eaf_gh), LD = li$ld)
    s1 <- fit_susie(D1); s2 <- fit_susie(D2)
    n1 <- if (!is.null(s1)) length(s1$sets$cs %||% list()) else NA_integer_
    n2 <- if (!is.null(s2)) length(s2$sets$cs %||% list()) else NA_integer_
    pph4 <- NA_real_
    if (isTRUE(n1 > 0) && isTRUE(n2 > 0)) {
      cs <- tryCatch(coloc.susie(clean_lbf(s1), clean_lbf(s2)), error = function(e) NULL)
      if (!is.null(cs) && !is.null(cs$summary) && nrow(cs$summary)) pph4 <- max(as.numeric(cs$summary$PP.H4.abf))
    }
    res[[paste(prot, cf$name)]] <- data.table(protein = prot, config = cf$name, n_ref_samples = li$n_ref, n_variants = length(li$ids),
                                              n_cs_pqtl = n1, n_cs_gwas = n2, PPH4_susie = pph4, note = "ok")
    message(sprintf("  %-6s %-20s nref=%3d n=%4d CS=%s/%s PPH4=%s", prot, cf$name, li$n_ref, length(li$ids), n1, n2,
                    ifelse(is.na(pph4), "NA", sprintf("%.4f", pph4))))
    fwrite(rbindlist(res, fill = TRUE), OUT)
  }
  rm(M); gc(verbose = FALSE)
}
fwrite(rbindlist(res, fill = TRUE), OUT)
print(rbindlist(res, fill = TRUE))
