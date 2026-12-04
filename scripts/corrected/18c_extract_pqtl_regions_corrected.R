#!/usr/bin/env Rscript
## Corrected run: FinnGen R10 Olink regional pQTL summary statistics (+/-500 kb around each
## instrument) for the FDR-significant proteins from the verified breast cancer screen.
suppressPackageStartupMessages({ library(data.table); library(Rsamtools); library(GenomicRanges) })
out_dir <- "data/pqtl/priority_regions_corrected"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
WINDOW_BP <- 500000L
base_url <- "https://storage.googleapis.com/finngen-public-data-r10/omics/proteomics/release_2023_03_02/data/Olink/pQTL"
res <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
hits <- unique(res[is_primary_estimate == TRUE & fdr < 0.05, exposure])
inst <- fread("data/pqtl/pqtl_instruments.csv")[protein %in% hits]
cols <- c("chr","pos","variant_id","ref","alt","alt_freq","beta","se","t_stat","p","log10_p","n")
manifest <- list()
for (prot in hits) {
  url <- sprintf("%s/Olink_Batch1_%s.txt.gz", base_url, prot)
  leads <- inst[protein == prot]
  regs <- list()
  for (i in seq_len(nrow(leads))) {
    lo <- max(1L, leads$pos.exposure[i] - WINDOW_BP); hi <- leads$pos.exposure[i] + WINDOW_BP
    lines <- tryCatch(scanTabix(TabixFile(url), param = GRanges(as.character(leads$chr.exposure[i]), IRanges(lo, hi)))[[1]],
                      error = function(e) { message("  ", prot, ": ", conditionMessage(e)); character(0) })
    if (!length(lines)) next
    x <- fread(text = paste(lines, collapse = "\n"), header = FALSE)
    setnames(x, cols[seq_len(ncol(x))]); if (!"n" %in% names(x)) x[, n := 619L]
    x[, protein := prot]; regs[[length(regs) + 1]] <- x
  }
  if (!length(regs)) { manifest[[prot]] <- data.table(protein = prot, n_variants = 0L); next }
  out <- unique(rbindlist(regs, fill = TRUE), by = c("chr","pos","ref","alt")); setorder(out, chr, pos)
  fwrite(out, file.path(out_dir, paste0(prot, "_pqtl_regions.tsv.gz")), sep = "\t")
  manifest[[prot]] <- data.table(protein = prot, n_instruments = nrow(leads), n_variants = nrow(out))
  message(sprintf("%-8s %d instrument(s), %d variants", prot, nrow(leads), nrow(out)))
}
fwrite(rbindlist(manifest, fill = TRUE), file.path(out_dir, "manifest.csv"))
