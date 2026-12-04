## R1-design rerun (93e): proxies at r2 >= 0.10 (R1 tiers 0.10/0.50/0.80), prioritized proteins only.
#!/usr/bin/env Rscript
## Corrected run, step 1 of the Olink epitope-effect screen: LD proxies (1000 Genomes high-coverage
## EUR, r2 >= 0.5) of every cis-pQTL instrument of the FDR-significant proteins, within +/-250 kb.
## Step 2 (scripts/corrected/94c_vep_annotate_proxies_corrected.py) annotates consequences with Ensembl VEP.
suppressPackageStartupMessages({ library(data.table); library(Rsamtools); library(GenomicRanges) })
BASE_1KG <- "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
out_dir <- "results/validation_corrected/epitope_screen_r1"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
hits <- unique(fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")[is_primary_estimate == TRUE & fdr < 0.05, exposure])
PRIORITY <- c("TLR1", "PARK7", "DNPH1", "MST1", "EFNA1", "ABO")  # R1 scope: highest-tier breast + comparator
inst <- fread("data/pqtl/pqtl_instruments.csv")[protein %in% intersect(hits, PRIORITY)]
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

res <- list()
for (i in seq_len(nrow(inst))) {
  r <- inst[i]; ch <- as.character(r$chr.exposure); lp <- as.integer(r$pos.exposure)
  vi <- vcf_info(ch); lo <- lp - 250000L; hi <- lp + 250000L
  M <- fetch_dosages(ch, lo, hi, vi$eur_col, vi$url)
  if (is.null(M)) next
  lead_key <- grep(paste0("^", lp, ":"), colnames(M), value = TRUE)
  if (!length(lead_key)) { message(sprintf("%-8s %s: lead not a biallelic SNV in panel (indel?) - skipped", r$protein, r$SNP)); res[[i]] <- data.table(protein = r$protein, lead = r$SNP, note = "lead_not_biallelic_snv"); next }
  lead_key <- lead_key[1]
  af <- colMeans(M) / 2; keep <- af > 0.005 & af < 0.995
  r2 <- suppressWarnings(cor(M[, lead_key], M[, keep, drop = FALSE]))^2
  px <- data.table(vkey = colnames(r2), r2 = as.numeric(r2))[r2 >= 0.1]
  px[, c("pos", "ref", "alt") := tstrsplit(vkey, ":", fixed = TRUE)]
  px[, `:=`(protein = r$protein, lead = r$SNP, chr = ch, note = "ok")]
  res[[i]] <- px
  message(sprintf("%-8s %-22s %d proxies (r2>=0.1)", r$protein, r$SNP, nrow(px)))
}
fwrite(rbindlist(res, fill = TRUE), file.path(out_dir, "instrument_proxies_r2_0.1.csv"))
