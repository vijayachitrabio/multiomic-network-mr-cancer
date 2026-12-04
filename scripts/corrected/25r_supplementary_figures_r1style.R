#!/usr/bin/env Rscript
## Script 25r: revision-2 (R2) Supplementary Figures 1-14, R1 style
## ---------------------------------------------------------------------------
## Rule for R2: same figure as revision 1 (layout, chart type, colours, fonts,
## titles, pixel dimensions); only the data change. R1 used a mis-assigned breast
## GWAS; R2 uses the verified BCAC breast GWAS (GCST010098, N = 247,173).
##
## The plotting code below is copied from the R1 scripts
##   25_supplementary_figures.R        (S1, S2, S3)
##   87_regen_fig5_and_sfig5.R         (S4)
##   26_pathway_druggability.R         (S5)
##   21_manuscript_figures.R           (S6 = fig5, S7 = fig6)
##   48_opengwas_replication_figure.R  (S8)
##   49/50/51 (+ corrected 49c, 51c)   (S9, S10, S11, S12)
##   52_integrated_evidence_map.R      (S13)
##   53_priority_pleiotropy_robustness_map.R (S14)
## and re-pointed at the corrected results (results/*_corrected/) and at the R2
## Supplementary Tables workbook (tier / coloc / MR summary for S13 and S14).
## The R1 scripts are NOT modified.
##
## Usage (from the project root or anywhere):
##   Rscript scripts/corrected/25r_supplementary_figures_r1style.R          # all 14
##   SFIGS=1,4,13 Rscript scripts/corrected/25r_supplementary_figures_r1style.R
##
## Output: <out_dir>/SupplementaryFigure{n}.png at the R1 pixel dimensions.

set.seed(42)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(dplyr)
  library(readxl)
})

proj    <- path.expand("~/Desktop/ECLAI/MultiOmic_Network_MR_Project")
setwd(proj)
align   <- path.expand("~/Downloads/BB_reports_submission/R4_v5_FINAL_RELEASE/_work/r1_alignment")
out_dir <- file.path(align, "figures", "supp")
xlsx    <- file.path(align, "Supplementary_Tables_S1-S26_R2.xlsx")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

want <- Sys.getenv("SFIGS", "all")
want <- if (identical(want, "all")) 1:14 else as.integer(strsplit(want, ",")[[1]])

## R1 pixel size of each supplementary figure (width x height)
r1_px <- list(`1` = c(5400, 3900), `2` = c(5400, 4200), `3` = c(4500, 3600),
              `4` = c(4920, 3120), `5` = c(3000, 2100), `6` = c(5100, 3300),
              `7` = c(5700, 3600), `8` = c(5400, 2640), `9` = c(4200, 2400),
              `10` = c(4800, 2400), `11` = c(4200, 2275), `12` = c(4200, 2275),
              `13` = c(7500, 3480), `14` = c(7680, 3420))

png_dim <- function(f) {
  b <- readBin(f, "raw", 32)
  c(sum(as.integer(b[17:20]) * 256^(3:0)), sum(as.integer(b[21:24]) * 256^(3:0)))
}

## Save a figure at exactly the R1 pixel size: size in inches = R1 pixels / dpi
save_sfig <- function(p, n, dpi) {
  px <- r1_px[[as.character(n)]]
  f  <- file.path(out_dir, sprintf("SupplementaryFigure%d.png", n))
  ggsave(f, p, width = px[1] / dpi, height = px[2] / dpi, dpi = dpi, bg = "white")
  d <- png_dim(f)
  cat(sprintf("  SupplementaryFigure%d.png  %d x %d px (R1: %d x %d) %s\n", n, d[1], d[2],
              px[1], px[2], if (all(d == px)) "OK" else "SIZE MISMATCH"))
}

col_breast <- "#E07B54"
col_ec     <- "#5B8DB8"

## ------------------------------------------------------------------ inputs
phase2 <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")
sigres <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_significant.csv")

## =========================================================================
## S1 - volcano (R1: scripts/25 SFig 1)
## =========================================================================
if (1 %in% want) {
  cat("S1: volcano\n")
  breast_all <- phase2[grepl("Breast", outcome) & is_primary_estimate == TRUE]
  breast_all[, log10p := -log10(pval)]
  ## R1 flagged the named FDR-significant breast proteins; R2: all breast FDR < 0.05
  breast_all[, hit := !is.na(fdr) & fdr < 0.05]
  fdr_thresh <- max(breast_all[fdr < 0.05]$pval, na.rm = TRUE)

  sfig1 <- ggplot(breast_all, aes(x = b, y = log10p, colour = hit, alpha = hit)) +
    geom_hline(yintercept = -log10(fdr_thresh), linetype = "dashed",
               colour = "firebrick", linewidth = 0.4) +
    geom_point(size = 1.2) +
    geom_text_repel(data = breast_all[hit == TRUE],
                    aes(label = exposure), size = 3, colour = "black",
                    box.padding = 0.4, max.overlaps = 20, seed = 42,
                    nudge_y = ifelse(breast_all[hit == TRUE]$exposure == "PILRA", 0.7, 0)) +
    scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "#E07B54"),
                        guide = "none") +
    scale_alpha_manual(values = c(`FALSE` = 0.5, `TRUE` = 1.0), guide = "none") +
    annotate("text", x = max(breast_all$b, na.rm = TRUE) * 0.85,
             y = -log10(fdr_thresh) + 0.8,
             label = "FDR < 0.05", size = 3, colour = "firebrick") +
    labs(
      title    = "Protein-breast cancer MR screen",
      subtitle = sprintf("FinnGen R10 Olink cis-pQTLs; %d harmonized proteins tested (701 cis-instrumentable); %d FDR < 0.05",
                         nrow(breast_all), sum(breast_all$hit)),
      x        = "MR beta (per SD protein increase on log-OR scale)",
      y        = expression(-log[10](p))
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12))
  save_sfig(sfig1, 1, 600)
}

## =========================================================================
## S2 - per-SNP Wald ratios for multi-instrument proteins (R1: scripts/25 SFig 2)
## R1: KLB, PM20D1, IL34, ABO (2-SNP IVW).  R2: ADA, ADAM15, PILRA, PILRB, ABO
## (endometrial) with 2 SNPs, and FGL1 with 3 SNPs.
## =========================================================================
stei <- fread("results/sensitivity_corrected/steiger_directionality_results.csv")
if (2 %in% want) {
  cat("S2: per-SNP Wald ratios\n")
  multi <- rbind(
    data.table(protein = c("ADA", "ADAM15", "PILRA", "PILRB", "FGL1"), cancer = "Breast"),
    data.table(protein = "ABO", cancer = "Endometrial"))
  multi[, panel := fifelse(cancer == "Endometrial", paste0(protein, " (endometrial)"), protein)]

  snp_rows <- merge(stei, multi, by = c("protein", "cancer"))
  snp_rows[, exposure := protein]
  ## Wald ratio per SNP from the harmonised pQTL / cancer effects
  snp_rows[, b  := beta.outcome / beta.exposure]
  snp_rows[, se := se.outcome / abs(beta.exposure)]
  snp_rows[, or     := exp(b)]
  snp_rows[, or_lci := exp(b - 1.96 * se)]
  snp_rows[, or_uci := exp(b + 1.96 * se)]
  snp_rows[, snp_label := paste0(exposure, "\n(", SNP, ")")]
  snp_rows[, type := "Wald ratio"]

  ## IVW summary row (primary estimate) from the corrected MR results
  ivw_rows <- merge(
    phase2[method == "Inverse variance weighted" & is_primary_estimate == TRUE,
           .(protein = exposure, outcome, b, se)][
             , cancer := fifelse(grepl("Breast", outcome), "Breast", "Endometrial")],
    multi, by = c("protein", "cancer"))
  stopifnot(nrow(ivw_rows) == nrow(multi))
  ivw_rows[, exposure := protein]
  ivw_rows[, or     := exp(b)]
  ivw_rows[, or_lci := exp(b - 1.96 * se)]
  ivw_rows[, or_uci := exp(b + 1.96 * se)]
  ivw_rows[, snp_label := paste0(exposure, "\n(IVW)")]
  ivw_rows[, type := "IVW"]

  ## directional-consistency check behind the subtitle
  chk <- rbind(snp_rows[, .(panel, b)], ivw_rows[, .(panel, b)])[
    , .(same_dir = uniqueN(sign(b)) == 1), by = panel]
  stopifnot(all(chk$same_dir))

  cols <- c("panel", "exposure", "snp_label", "type", "or", "or_lci", "or_uci")
  all_snp <- rbindlist(list(snp_rows[, ..cols], ivw_rows[, ..cols]), fill = TRUE)
  all_snp[, protein_f := factor(panel, levels = multi$panel)]

  sfig2 <- ggplot(all_snp[!is.na(or)],
                  aes(x = or, y = snp_label, colour = type, shape = type)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_errorbar(aes(xmin = or_lci, xmax = or_uci),
                  width = 0.2, linewidth = 0.6, orientation = "y") +
    geom_point(size = 3) +
    facet_wrap(~ protein_f, scales = "free", ncol = 2) +
    scale_colour_manual(name = "Method",
      values = c(`Wald ratio` = "#5B8DB8", IVW = "#C0392B")) +
    scale_shape_manual(name = "Method",
      values = c(`Wald ratio` = 16, IVW = 18)) +
    scale_x_continuous(trans = "log", labels = function(x) sprintf("%.3f", x)) +
    labs(
      title    = "Per-SNP directional consistency: multi-SNP IVW proteins",
      subtitle = sprintf("Individual Wald ratios vs IVW estimate; all SNPs point same direction for all %d proteins",
                         nrow(multi)),
      x        = "Odds ratio (95% CI)",
      y        = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      strip.text = element_text(face = "bold"),
      panel.grid.major.y = element_blank()
    )
  save_sfig(sfig2, 2, 600)
}

## =========================================================================
## S3 - Steiger R2 scatter (R1: scripts/25 SFig 3, z-score approximation branch)
## =========================================================================
if (3 %in% want) {
  cat("S3: Steiger R2\n")
  s3 <- copy(stei)
  s3[, z_exp := beta.exposure / se.exposure]
  s3[, z_out := beta.outcome  / se.outcome]
  s3[, r2_exp_approx := z_exp^2 / (z_exp^2 + samplesize.exposure)]
  s3[, r2_out_approx := z_out^2 / (z_out^2 + samplesize.outcome)]

  sfig3 <- ggplot(s3, aes(x = r2_exp_approx, y = r2_out_approx, label = protein)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(aes(colour = cancer), size = 3, alpha = 0.8) +
    geom_text_repel(size = 2.8, max.overlaps = 20, seed = 42) +
    scale_colour_manual(name = "Cancer",
      values = c(Breast = "#E07B54", Endometrial = "#5B8DB8")) +
    scale_x_log10(labels = scientific_format(digits = 2)) +
    scale_y_log10(labels = scientific_format(digits = 2)) +
    labs(
      title    = "Steiger directionality: variance explained by pQTL instruments",
      subtitle = "All points below diagonal: pQTL explains more variance in protein than in cancer",
      x        = expression(R^2~"in protein (exposure, N = 619)"),
      y        = expression(R^2~"in cancer (outcome)")
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12))
  save_sfig(sfig3, 3, 600)
}

## =========================================================================
## S4 - subtype pattern bar chart (R1: scripts/87 Supplementary Figure 5)
## R1: ER-positive / ER-negative; R2: luminal A-like / triple-negative (TNBC)
## =========================================================================
sub <- fread("results/subtype_corrected/subtype_comparison.csv")
if (4 %in% want) {
  cat("S4: subtype pattern bars\n")
  lut <- c(`TNBC-only`      = "TNBC only",
           `luminal-A only` = "Luminal A-like only",
           both             = "Both subtypes",
           neither          = "Neither")
  sub[, pat := fifelse(pattern %in% names(lut), lut[pattern], as.character(pattern))]
  counts <- sub[, .(N = .N), by = pat]
  n_fdr  <- sub[fdr_het < 0.05, .N]
  fdr_names <- paste(sub[fdr_het < 0.05][order(pval_overall)]$exposure, collapse = ", ")
  setorder(counts, -N)
  stopifnot(nrow(sub) == 17)

  sfig4 <- ggplot(counts, aes(x = reorder(pat, -N), y = N, fill = pat)) +
    geom_col(width = 0.62) +
    geom_text(aes(label = N), vjust = -0.5, size = 4, fontface = "bold") +
    scale_fill_manual(values = c(`Luminal A-like only` = "#D4868C", `Both subtypes` = "#9B59B6",
                                 Neither = "#BDC3C7", `TNBC only` = "#6A9CBF"),
                      guide = "none") +
    scale_y_continuous(limits = c(0, max(counts$N) + 2), expand = c(0, 0)) +
    labs(
      title    = "Nominal subtype association patterns among MR-prioritized proteins",
      subtitle = sprintf(paste0("%d breast cancer proteins at FDR < 0.05. Categories reflect nominal ",
                                "per-subtype significance (p < 0.05) only.\n",
                                "Exploratory luminal A-like versus triple-negative heterogeneity is FDR-supported ",
                                "for %d of the %d (%s);\n",
                                "these labels are not evidence of subtype specificity."),
                         nrow(sub), n_fdr, nrow(sub), fdr_names),
      x = NULL, y = "Number of proteins"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title    = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 8.2, colour = "grey30", lineheight = 1.2),
      plot.margin   = margin(t = 8, r = 14, b = 8, l = 8),
      panel.grid.major.x = element_blank()
    )
  save_sfig(sfig4, 4, 600)
}

## =========================================================================
## S5 - g:Profiler dot plot (R1: scripts/26 Part A)
## =========================================================================
if (5 %in% want) {
  cat("S5: g:Profiler dot plot\n")
  gp <- fread("results/pathway_corrected/gprofiler_r1_settings_corrected.csv")
  gp <- gp[significant == TRUE]
  ## R1 plotted the top 20 terms. In R2, 24 of the 28 significant terms are CORUM
  ## complexes tied at the same FDR (0.0241), so a top-20 cut would be an arbitrary
  ## subset of tied single-protein terms and would drop the multi-protein terms. All
  ## 28 significant terms are therefore shown.
  setorder(gp, p_adj, -intersection_size, term_name)
  top20 <- copy(gp)
  top20[, term_short := ifelse(nchar(term_name) > 45,
                               paste0(substr(term_name, 1, 42), "..."), term_name)]
  ## identical truncated names would otherwise merge on the discrete axis
  top20[, term_short := make.unique(term_short, sep = " ")]
  source_cols <- c(
    "GO:BP" = "#4A90D9", "GO:MF" = "#7B68EE", "GO:CC" = "#20B2AA",
    "KEGG"  = "#E07B54", "REAC"  = "#2C9E5B", "WP"    = "#9B59B6",
    "CORUM" = "#C0392B"
  )
  all_proteins <- unique(fread("data/pqtl/pqtl_instruments.csv")$exposure)
  n_query <- uniqueN(phase2[is_primary_estimate == TRUE & !is.na(fdr) & fdr < 0.05]$exposure)

  p_enrich <- ggplot(top20, aes(x = -log10(p_adj),
                                y = reorder(term_short, -p_adj),
                                size = intersection_size,
                                colour = source)) +
    geom_point(alpha = 0.85) +
    scale_colour_manual(name = "Database", values = source_cols,
                        drop = TRUE) +
    scale_size_continuous(name = "Proteins\nin term", range = c(3, 10)) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed",
               colour = "grey50", linewidth = 0.4) +
    labs(
      title    = sprintf("Pathway enrichment: %d MR-prioritized proteins", n_query),
      subtitle = sprintf("g:Profiler FDR < 0.05; background = %d FinnGen Olink proteins",
                         length(all_proteins)),
      x        = expression(-log[10](FDR)),
      y        = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11),
          legend.position = "right")
  save_sfig(p_enrich, 5, 300)
}

## =========================================================================
## S6 - metabolite -> breast coloc lollipop (R1: scripts/21 Figure 5)
## =========================================================================
if (6 %in% want) {
  cat("S6: metabolite coloc lollipop\n")
  coloc_best <- fread("results/validation_corrected/metabolite_cancer_coloc_best_loci_exhaustive.csv")
  coloc_best[, label := sprintf("%s -> %s\n(%s)", exposure,
    sub("_.*$", "", outcome), lead_snp)]
  setorder(coloc_best, -PP.H4)
  coloc_best[, sig_level := fifelse(PP.H4 >= 0.8, "Strong (PPH4>=0.8)",
                             fifelse(PP.H4 >= 0.5, "Moderate (>=0.5)",
                             "Weak (<0.5)"))]

  sfig6 <- ggplot(coloc_best, aes(x = reorder(label, PP.H4), y = PP.H4,
                                  colour = sig_level)) +
    geom_segment(aes(xend = reorder(label, PP.H4), y = 0, yend = PP.H4),
                 linewidth = 1) +
    geom_point(size = 4) +
    geom_hline(yintercept = c(0.5, 0.8), linetype = "dashed",
               colour = c("orange", "red"), alpha = 0.6) +
    coord_flip() +
    scale_colour_manual(name = "Evidence",
      values = c(`Strong (PPH4>=0.8)` = "#C0392B",
                 `Moderate (>=0.5)`   = "#E67E22",
                 `Weak (<0.5)`       = "#7F8C8D")) +
    scale_y_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1)) +
    labs(
      title    = "Metabolite -> Breast cancer colocalization (PPH4)",
      subtitle = paste0("Best locus per metabolite-cancer pair; n loci tested: ", nrow(coloc_best)),
      x        = NULL,
      y        = "Posterior probability of shared causal variant (PPH4)"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title     = element_text(face = "bold", size = 12),
      legend.position = "right"
    )
  save_sfig(sfig6, 6, 600)
}

## =========================================================================
## S7 - MAGMA gene-level bars (R1: scripts/21 Figure 6)
## =========================================================================
if (7 %in% want) {
  cat("S7: MAGMA bars\n")
  loc <- fread("~/Desktop/ECLAI/ECGeneAtlas/inputs_small/NCBI37.3.gene.loc", header = FALSE,
               col.names = c("GENE", "chr", "start", "stop", "strand", "symbol"))
  sym <- setNames(loc$symbol, as.character(loc$GENE))
  rd  <- function(f) { m <- fread(f); m[, symbol := sym[as.character(GENE)]]; m }
  mb  <- rd("results/pathway/magma_corrected/breast_genes.genes.out")
  me  <- rd("results/pathway/magma_corrected/endometrial_genes.genes.out")
  bonf_b <- 0.05 / nrow(mb); bonf_e <- 0.05 / nrow(me)

  prot <- unique(phase2[is_primary_estimate == TRUE & !is.na(fdr) & fdr < 0.05]$exposure)
  magma_hits <- rbindlist(lapply(prot, function(p) {
    b <- mb[symbol == p]; e <- me[symbol == p]
    data.table(protein = p, breast_p = b$P[1], endometrial_p = e$P[1],
               breast_bonferroni_sig = b$P[1] < bonf_b,
               endometrial_bonferroni_sig = e$P[1] < bonf_e)
  }))
  stopifnot(nrow(magma_hits) == 17, !anyNA(magma_hits$breast_p), !anyNA(magma_hits$endometrial_p))

  magma_long <- rbindlist(list(
    magma_hits[, .(protein, trait = "Breast",      p = breast_p,      bonf = breast_bonferroni_sig)],
    magma_hits[, .(protein, trait = "Endometrial", p = endometrial_p, bonf = endometrial_bonferroni_sig)]
  ), fill = TRUE)
  magma_long <- magma_long[!is.na(p) & p > 0]
  magma_long[, log10p := -log10(p)]
  magma_long[, protein_f := factor(protein, levels = magma_hits[order(breast_p)]$protein)]

  bonf_line <- -log10(bonf_b)
  sig_names <- magma_hits[breast_bonferroni_sig == TRUE][order(breast_p)]$protein
  sig_txt <- paste0(paste(head(sig_names, -1), collapse = ", "), " and ", tail(sig_names, 1))

  sfig7 <- ggplot(magma_long, aes(x = protein_f, y = log10p, fill = trait)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.65) +
    geom_hline(yintercept = bonf_line, linetype = "dashed", colour = "firebrick", linewidth = 0.5) +
    geom_point(
      data = magma_long[bonf == TRUE],
      aes(x = protein_f, y = log10p),
      inherit.aes = FALSE,
      colour = "black",
      fill = "white",
      shape = 21,
      size = 2.2,
      stroke = 0.4,
      position = position_dodge(width = 0.75)
    ) +
    scale_fill_manual(values = c(Breast = col_breast, Endometrial = col_ec), name = "MAGMA trait") +
    labs(
      title = "Gene-level MAGMA support for MR-prioritized proteins",
      subtitle = sprintf("%s show Bonferroni-significant breast cancer gene-level support", sig_txt),
      x = NULL,
      y = expression(-log[10](P))
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "top"
    )
  save_sfig(sfig7, 7, 600)
}

## =========================================================================
## S8 - cross-platform pQTL sensitivity forest (R1: scripts/48)
## R1: discovery (FinnGen Olink) vs OpenGWAS SomaScan (INTERVAL, Sun 2018);
## R2: same INTERVAL SomaScan source, corrected run.
## =========================================================================
if (8 %in% want) {
  cat("S8: cross-platform INTERVAL forest\n")
  disc <- sigres |>
    filter(grepl("Inverse|Wald", method)) |>
    mutate(cancer_short = case_when(
      grepl("Breast", outcome) ~ "Breast",
      grepl("Endometrial|GCST006464", outcome) ~ "Endometrial",
      grepl("Ovarian", outcome) ~ "Ovarian",
      TRUE ~ outcome
    )) |>
    select(protein = exposure, cancer_short, b_disc = b, se_disc = se,
           or_disc = or, lci_disc = or_lci95, uci_disc = or_uci95, pval_disc = pval)

  rep_raw <- fread("results/replication/interval_corrected/interval_mr_corrected.csv")
  rep <- rep_raw |>
    filter(grepl("Inverse|Wald", method)) |>
    ## PARK7 was measured by two aptamers; Supplementary Table 13 shows the
    ## two-instrument aptamer (PARK7.5016.61.2) -> keep the estimate with most SNPs
    group_by(protein, outcome) |> slice_max(nsnp, n = 1, with_ties = FALSE) |> ungroup() |>
    mutate(or_rep = exp(b), lci_rep = exp(b - 1.96 * se), uci_rep = exp(b + 1.96 * se)) |>
    select(protein, cancer_short = outcome, b_rep = b, se_rep = se,
           or_rep, lci_rep, uci_rep, pval_rep = pval, nsnp_rep = nsnp)

  combined <- inner_join(disc, rep, by = c("protein", "cancer_short")) |>
    mutate(dir_conc = sign(b_disc) == sign(b_rep), protein_label = protein)
  stopifnot(nrow(combined) == 3)
  print(combined |> select(protein, cancer_short, or_disc, pval_disc, or_rep, pval_rep, dir_conc))

  long <- bind_rows(
    combined |> transmute(protein = protein_label, cancer_short, dir_conc,
                          OR = or_disc, LCI = lci_disc, UCI = uci_disc, pval = pval_disc,
                          study = "Discovery\n(FinnGen Olink, N=619)"),
    combined |> transmute(protein = protein_label, cancer_short, dir_conc,
                          OR = or_rep, LCI = lci_rep, UCI = uci_rep, pval = pval_rep,
                          study = "Cross-platform pQTL sensitivity\n(OpenGWAS SomaScan)")
  ) |>
    mutate(
      study   = factor(study, levels = c("Discovery\n(FinnGen Olink, N=619)",
                                         "Cross-platform pQTL sensitivity\n(OpenGWAS SomaScan)")),
      sig_lab = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**", pval < 0.05 ~ "*", TRUE ~ ""),
      y_label = if_else(cancer_short == "Breast", protein,
                        paste0(protein, "\n[", cancer_short, "]"))
    )

  col_disc <- "#2471A3"
  col_rep  <- "#7D3C98"
  study_colours <- c("Discovery\n(FinnGen Olink, N=619)" = col_disc,
                     "Cross-platform pQTL sensitivity\n(OpenGWAS SomaScan)"  = col_rep)

  sfig8 <- ggplot(long, aes(x = OR, y = y_label, colour = study, shape = study)) +
    facet_wrap(~study, ncol = 2, scales = "free_x") +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    geom_errorbar(aes(xmin = LCI, xmax = UCI), width = 0.25, linewidth = 0.75, orientation = "y") +
    geom_point(size = 4) +
    geom_text(aes(x = UCI + 0.002, label = sig_lab),
              hjust = 0, size = 4.5, show.legend = FALSE, colour = "grey20") +
    scale_colour_manual(values = study_colours, name = NULL) +
    scale_shape_manual(values = c("Discovery\n(FinnGen Olink, N=619)" = 16,
                                  "Cross-platform pQTL sensitivity\n(OpenGWAS SomaScan)" = 17), name = NULL) +
    scale_x_continuous(labels = function(x) sprintf("%.3f", x),
                       expand = expansion(mult = c(0.05, 0.12))) +
    labs(
      x       = "Odds ratio (95% CI) per SD increase in protein level",
      y       = NULL,
      title   = "Cross-platform pQTL sensitivity: FinnGen Olink -> OpenGWAS SomaScan",
      subtitle = paste0(
        nrow(combined), " protein-cancer pairs.\n",
        sum(combined$dir_conc & combined$pval_rep < 0.05), " directionally concordant (p<0.05)."
      ),
      caption = "Significance: *** p<0.001, ** p<0.01, * p<0.05.\nOpenGWAS instruments from Sun et al. 2018 SomaScan (INTERVAL study, N~3,301)."
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title      = element_text(face = "bold", size = 13, colour = "#1A5276"),
      plot.subtitle   = element_text(size = 10, colour = "grey35"),
      plot.caption    = element_text(size = 8.5, colour = "grey55"),
      axis.text.y     = element_text(face = "italic", size = 11),
      strip.background = element_rect(fill = "grey95", colour = "grey70"),
      strip.text      = element_text(face = "bold", size = 10.5),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(colour = "grey94"),
      plot.margin = margin(5.5, 24, 5.5, 5.5)
    )
  save_sfig(sfig8, 8, 600)
}

## =========================================================================
## S9-S12 - tumour-context heatmaps (R1: scripts/49, 50, 51; corrected 49c, 51c)
## Five proteins: TLR1, PARK7, DNPH1, MST1, EFNA1 (as Supplementary Table 10)
## =========================================================================
TC <- c("TLR1", "PARK7", "DNPH1", "MST1", "EFNA1")

if (9 %in% want) {
  cat("S9: TCGA immune heatmap\n")
  ic <- rbind(fread("results/tcga_immune_corrected/tcga_brca_target_immune_correlations.csv"),
              fread("results/tcga_immune_corrected/tcga_dnph1_immune_correlations_r1.csv"))
  ic <- unique(ic[gene %in% TC], by = c("gene", "signature"))
  stopifnot(nrow(ic) == 45)
  top_cor <- ic[order(fdr)][1:min(.N, 45)]
  p9 <- ggplot(top_cor, aes(x = signature, y = gene, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = "#3568a6", mid = "white", high = "#b4443c", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "Spearman rho") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_sfig(p9, 9, 600)
}

if (10 %in% want) {
  cat("S10: CPTAC heatmap\n")
  cp <- fread("results/cptac_corrected/cptac_brca_target_protein_immune_correlations.csv")
  cp <- cp[gene %in% TC]
  ## R1 drew the 25 strongest protein-immune correlations (ranked by FDR);
  ## xCell and CIBERSORT features that share a name collapse onto one tile, so keep
  ## the more significant of the two.
  top_cp <- cp[order(fdr, p, gene)][1:25]
  top_cp <- top_cp[, .SD[which.min(fdr)], by = .(gene, immune_feature)]
  p10 <- ggplot(top_cp, aes(x = immune_feature, y = gene, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = "#3568a6", mid = "white", high = "#b4443c", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "Spearman rho") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_sfig(p10, 10, 600)
}

if (any(c(11, 12) %in% want)) {
  avg_long <- fread("results/scrna_corrected/tisch_brca_emtab8107_target_avg_expression_long.csv")
  avg_long <- avg_long[gene %in% TC]
}
if (11 %in% want) {
  cat("S11: TISCH major lineage\n")
  pdat <- avg_long[annotation_level == "major_lineage"]
  pdat[, celltype := factor(celltype, levels = unique(celltype[order(-avg_expression)]))]
  pdat[, gene := factor(gene, levels = TC[TC %in% pdat$gene])]
  p11 <- ggplot(pdat, aes(x = celltype, y = gene, fill = gene_z)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3568a6", mid = "white", high = "#b4443c", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "Gene z-score") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_sfig(p11, 11, 600)
}
if (12 %in% want) {
  cat("S12: TISCH minor lineage\n")
  pdat <- avg_long[annotation_level == "minor_lineage"]
  pdat[, celltype := factor(celltype, levels = unique(celltype))]   # file order, as in R1
  pdat[, gene := factor(gene, levels = TC[TC %in% pdat$gene])]
  p12 <- ggplot(pdat, aes(x = celltype, y = gene, fill = gene_z)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3568a6", mid = "white", high = "#b4443c", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "Gene z-score") +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_sfig(p12, 12, 600)
}

## =========================================================================
## S13 / S14 - integrated evidence map and pleiotropy robustness map
## (R1: scripts/52 and 53).  Rows: Tier 1 and Tier 2 proteins of Supplementary
## Table 7 (TLR1, PARK7, DNPH1, ABO [endometrial], EFNA1, CASP8, CD160, SWAP70,
## MST1, ADA, LAYN).
## =========================================================================
if (any(c(13, 14) %in% want)) {
  cat("S13/S14: evidence maps\n")
  master <- as.data.frame(read_excel(xlsx, sheet = "Supplementary Table 7", skip = 2))
  master <- master[grepl("^T[12]", master$Tier) & !is.na(master$Protein), ]
  ## the dagger (U+2021) does not render in this machine's PNG device (as in R1): use "*"
  tier_base <- sub("^(T[0-9][abc]?).*$", "\\1", master$Tier)
  master$Tier <- ifelse(master$Tier != tier_base, paste0(tier_base, "*"), tier_base)
  rows <- master[master$Tier != "T2c", ]               # Tier 1 + Tier 2a/2b
  rows$key <- paste(rows$Protein, rows$Cancer, sep = "|")
  keys <- rows$key
  stopifnot(length(keys) == 11)
  disp <- ifelse(rows$Cancer == "Endometrial", paste0(rows$Protein, ", endometrial"), rows$Protein)
  row_labels <- paste0(disp, " (", rows$Tier, ")")
  names(row_labels) <- keys

  extract_or <- function(x) as.numeric(sub("^([0-9.]+).*", "\\1", x))
  short_feature <- function(x) {
    x <- gsub("Immune_Checkpoint", "Checkpoint", x)
    x <- gsub("M1_Macrophage", "M1 macro", x)
    x <- gsub("M2_Macrophage", "M2 macro", x)
    x <- gsub("Macrophages M1", "M1 macro", x)
    x <- gsub("Macrophages M2", "M2 macro", x)
    x <- gsub("Macrophage", "Macro", x)
    x <- gsub("Macrophages", "Macro", x)
    x <- gsub("MicroenvironmentScore", "Microenv", x)
    x <- gsub("StromaScore", "Stroma", x)
    x <- gsub("ImmuneScore", "Immune", x)
    x <- gsub("CD8\\+ T-cells", "CD8 T", x)
    x <- gsub("T cells CD8", "CD8 T", x)
    x <- gsub("T cells regulatory \\(Tregs\\)", "Treg", x)
    x <- gsub("Dendritic cells activated", "Dendritic", x)
    x <- gsub("B-cells", "B cell", x)
    x <- gsub("B_cell", "B cell", x)
    x
  }

  ## ---- layer inputs
  intv <- fread("results/replication/interval_corrected/interval_mr_corrected.csv")
  intv <- intv[grepl("Inverse|Wald", method)]
  intv <- intv[order(-nsnp), .SD[1], by = .(protein, outcome)]
  tcga_w <- fread("results/tcga_immune_corrected/tcga_tumour_vs_normal_wilcoxon_r1.csv")
  tcga_i <- unique(rbind(fread("results/tcga_immune_corrected/tcga_brca_target_immune_correlations.csv"),
                         fread("results/tcga_immune_corrected/tcga_dnph1_immune_correlations_r1.csv"))[gene %in% TC],
                   by = c("gene", "signature"))
  cptac  <- fread("results/cptac_corrected/cptac_brca_target_protein_immune_correlations.csv")[gene %in% TC]
  scrna  <- fread("results/scrna_corrected/tisch_brca_emtab8107_target_top_celltypes.csv")[gene %in% TC]
  med    <- fread("results/mediation_corrected/mediation_triplets_corrected.csv")
  stc    <- fread("results/sensitivity_corrected/steiger_comparison_table.csv")

  ## ---- shared: coloc cell from the Table 7 verdict
  coloc_cell <- function(m, prot, strong_fmt = "Strong\nPPH4 %.2f") {
    verdict <- m$`Coloc verdict`[1]
    pph4_num <- suppressWarnings(as.numeric(sub(" .*", "", m$`Coloc PPH4`[1])))
    if (grepl("STRONG", verdict, ignore.case = TRUE)) {
      lab <- if (!is.na(pph4_num)) sprintf(strong_fmt, pph4_num) else "Strong"; cls <- "strong"
    } else if (grepl("DISTINCT", verdict, ignore.case = TRUE)) {
      lab <- "Distinct\nsignal"; cls <- "negative"
    } else if (grepl("MODERATE", verdict, ignore.case = TRUE)) {
      lab <- if (!is.na(pph4_num)) sprintf("Moderate\nPPH4 %.2f", pph4_num) else "Moderate"; cls <- "moderate"
    } else {
      lab <- "Insufficient"; cls <- "partial"
    }
    ## EFNA1 (Tier 2a*): SuSiE-only, LD-sensitive primary PPH4 -> partial fill, asterisk,
    ## exactly the R1 treatment of provisional SuSiE-only signals
    if (grepl("LD-sensitive", verdict, fixed = TRUE)) {
      lab <- sprintf("PPH4 %.3f*\nLD-sensitive", pph4_num); cls <- "partial"
    }
    list(label = lab, class = cls)
  }

  panel <- data.frame(); cells <- data.frame()
  add_panel <- function(key, domain, label, class) panel <<- rbind(panel, data.frame(
    key = key, domain = domain, label = label, class = class, stringsAsFactors = FALSE))
  add_cell <- function(key, domain, label, class) cells <<- rbind(cells, data.frame(
    key = key, domain = domain, label = label, class = class, stringsAsFactors = FALSE))

  domains13 <- c("Discovery MR", "Coloc", "OpenGWAS\npQTL MR", "TCGA\nexpression", "TCGA\nimmune",
                 "CPTAC\nprotein", "scRNA\nsource", "Metabolite\nmediation")
  domains14 <- c("Discovery", "MR-Egger", "Steiger", "Coloc", "OpenGWAS", "Mediation")

  for (i in seq_len(nrow(rows))) {
    m <- rows[i, , drop = FALSE]; prot <- m$Protein; cn <- m$Cancer; key <- m$key
    or <- extract_or(m$`MR OR (95% CI)`)
    nsnp <- suppressWarnings(as.integer(m$`MR SNPs`))
    cc <- coloc_cell(m, prot)
    ## INTERVAL ("OpenGWAS") column
    ip <- intv[protein == prot & outcome == cn]
    if (nrow(ip)) {
      og <- if (ip$pval[1] < 0.05 && sign(ip$b[1]) == sign(log(or))) list(l13 = "Cross-platform\nBRCA", l14 = sprintf("Cross-platform\nOR %.3f", exp(ip$b[1])), c = "strong") else
            list(l13 = "Tested\nNS", l14 = "Tested\nNS", c = "partial")
      if (cn == "Endometrial" && ip$pval[1] < 0.05) og$l13 <- "Cross-platform\nendometrial"
    } else og <- list(l13 = "Not\nfound", l14 = "No pQTL\nfound", c = "missing")
    ## mediation: nominal weighted-median paths only; no mediated fraction is shown
    md <- if (cn == "Breast") med[protein == prot] else med[0]
    md_nom <- md[p_ind_wm < 0.05]
    st <- stc[protein == prot & cancer == cn]

    ## ============ S13 cells
    add_panel(key, domains13[1], if (or >= 1) sprintf("Risk +\nOR %.3f", or) else sprintf("Protective\nOR %.3f", or),
              if (or >= 1) "risk" else "protective")
    add_panel(key, domains13[2], cc$label, cc$class)
    add_panel(key, domains13[3], og$l13, og$c)
    if (prot %in% TC) {
      tw <- tcga_w[protein == prot]
      if (tw$q_BH < 0.05) {
        add_panel(key, domains13[4], sprintf("%s\nlogFC %.2f", ifelse(tw$diff_median >= 0, "Tumour up", "Tumour down"), tw$diff_median),
                  ifelse(tw$diff_median >= 0, "expr_up", "expr_down"))
      } else add_panel(key, domains13[4], sprintf("No sig.\nlogFC %.2f", tw$diff_median), "missing")
      ti <- tcga_i[gene == prot & fdr < 0.05]
      if (nrow(ti)) { ti <- ti[order(-abs(rho))][1]
        add_panel(key, domains13[5], sprintf("%s\nrho %.2f", short_feature(ti$signature), ti$rho),
                  ifelse(ti$rho >= 0, "immune_pos", "immune_neg"))
      } else add_panel(key, domains13[5], "No sig.", "missing")
      cpp <- cptac[gene == prot & fdr < 0.05]
      if (nrow(cpp)) { cpp <- cpp[order(fdr)][1]
        add_panel(key, domains13[6], sprintf("%s\nrho %.2f", short_feature(cpp$immune_feature), cpp$rho),
                  ifelse(cpp$rho >= 0, "protein_pos", "protein_neg"))
      } else if (prot %in% unique(cptac$gene)) add_panel(key, domains13[6], "Protein\nNS", "partial")
      else add_panel(key, domains13[6], "Low coverage\n(n = 17)", "missing")     # TLR1: 17 tumours only
      sc <- scrna[gene == prot & annotation_level == "major_lineage"]
      if (nrow(sc)) { src <- sc$top_celltype[1]
        cls <- if (grepl("Malignant", src, ignore.case = TRUE)) "cell_malignant" else
          if (grepl("Macro|Mono", src, ignore.case = TRUE)) "cell_myeloid" else "cell_stromal"
        add_panel(key, domains13[7], src, cls)
      } else add_panel(key, domains13[7], "Not\ndetected", "missing")
    } else {
      for (d in domains13[4:7]) add_panel(key, d, "Not\navailable", "missing")
    }
    if (nrow(md_nom)) {
      md1 <- md_nom[order(p_ind_wm)][1]
      add_panel(key, domains13[8], sprintf("%s\np=%.2g", md1$metabolite, md1$p_ind_wm), "mediation")
    } else add_panel(key, domains13[8], "None", "missing")

    ## ============ S14 cells
    add_cell(key, domains14[1], if (is.na(nsnp)) "No\nMR" else if (nsnp == 1) "1 SNP\nWald" else if (nsnp == 2) "2 SNP\nIVW" else paste0(nsnp, " SNP\nMR"),
             if (is.na(nsnp)) "missing" else if (nsnp == 1) "limited" else if (nsnp == 2) "partial" else "strong")
    if (!is.na(nsnp) && nsnp < 3) add_cell(key, domains14[2], "Not testable\n<3 SNP", "limited")
    else add_cell(key, domains14[2], "Not\navailable", "missing")
    if (nrow(st)) add_cell(key, domains14[3], ifelse(isTRUE(st$direction_consistent[1]), "Forward\ndirection", "Reversed\nvariant"),
                           ifelse(isTRUE(st$direction_consistent[1]), "strong", "warning"))
    else add_cell(key, domains14[3], "Not\navailable", "missing")
    cc14 <- coloc_cell(m, prot)
    cls14 <- switch(cc14$class, negative = "warning", moderate = "partial", partial = if (cc14$label == "Insufficient") "limited" else "partial", cc14$class)
    lab14 <- if (cc14$label == "Distinct\nsignal") "Distinct\nlocus" else cc14$label
    add_cell(key, domains14[4], lab14, cls14)
    add_cell(key, domains14[5], og$l14, og$c)
    if (nrow(md)) {
      wm <- md[order(p_ind_wm)][1]
      add_cell(key, domains14[6], sprintf("%s\np=%.2g", wm$metabolite, wm$p_ind_wm), if (wm$p_ind_wm < 0.05) "partial" else "warning")
    } else add_cell(key, domains14[6], "No robust\npath", "missing")
  }

  ## ---- S13 -----------------------------------------------------------------
  if (13 %in% want) {
    panel$protein <- factor(panel$key, levels = rev(keys), labels = rev(row_labels[keys]))
    panel$domain  <- factor(panel$domain, levels = domains13)
    panel$class <- factor(panel$class, levels = c(
      "risk", "protective", "strong", "moderate", "partial", "negative", "expr_up",
      "expr_down", "immune_pos", "immune_neg", "protein_pos", "protein_neg",
      "cell_malignant", "cell_myeloid", "cell_stromal", "mediation", "missing"))
    palette13 <- c(
      risk = "#C75146", protective = "#3B78B4", strong = "#2E8B57", moderate = "#67A9CF",
      partial = "#D8A03D", negative = "#8A8F98", expr_up = "#D46A6A", expr_down = "#5B8CC0",
      immune_pos = "#8E5EA2", immune_neg = "#4FA39A", protein_pos = "#9966AA", protein_neg = "#58AFA5",
      cell_malignant = "#B85C38", cell_myeloid = "#7A6FAF", cell_stromal = "#8C9A45",
      mediation = "#C18F2D", missing = "#E7E8EA")

    p13 <- ggplot(panel, aes(x = domain, y = protein, fill = class)) +
      geom_tile(color = "white", linewidth = 1.2, width = 0.98, height = 0.92) +
      geom_text(aes(label = label), size = 3.05, lineheight = 0.9, color = "#1F2328") +
      scale_fill_manual(values = palette13, drop = FALSE, guide = "none") +
      scale_x_discrete(position = "top") +
      coord_cartesian(clip = "off") +
      labs(
        title = "Integrated evidence map for priority circulating proteins",
        subtitle = "Compact summary of genetic, tumour, proteomic, immune, single-cell and mediation evidence",
        x = NULL, y = NULL,
        caption = paste0("NS: not significant. BRCA: breast cancer. Only the strongest immune association per dataset is shown.\n",
                         "* Same designation as the dagger-marked flag in Table 1/Supplementary Table 7 (shown as an asterisk owing to a font-rendering limitation):\n",
                         "SuSiE-only shared-signal support that was sensitive to the linkage-disequilibrium reference (Supplementary Tables 25 and 26); classified as provisional (Tier 2a).")
      ) +
      theme_minimal(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold", size = 15, hjust = 0),
        plot.subtitle = element_text(size = 10.5, color = "#555A60", margin = margin(b = 10)),
        plot.caption = element_text(size = 8.5, color = "#62676D", hjust = 0, margin = margin(t = 10)),
        axis.text.x = element_text(face = "bold", size = 9.5, color = "#2A2F35", margin = margin(b = 6)),
        axis.text.y = element_text(face = "bold", size = 10, color = "#2A2F35", margin = margin(r = 8)),
        panel.grid = element_blank(),
        plot.margin = margin(14, 18, 12, 14)
      )
    save_sfig(p13, 13, 600)
  }

  ## ---- S14 -----------------------------------------------------------------
  if (14 %in% want) {
    cells$protein <- factor(cells$key, levels = rev(keys), labels = rev(row_labels[keys]))
    cells$domain  <- factor(cells$domain, levels = domains14)
    cells$class <- factor(cells$class, levels = c("strong", "partial", "limited", "warning", "missing"))
    palette14 <- c(strong = "#2E8B57", partial = "#D6A13A", limited = "#7FA6C7",
                   warning = "#B76B5C", missing = "#E6E7E9")

    p14 <- ggplot(cells, aes(x = domain, y = protein, fill = class)) +
      geom_tile(color = "white", linewidth = 1.35, width = 0.98, height = 0.9) +
      geom_text(aes(label = label), size = 3.0, lineheight = 0.9, color = "#20252B") +
      scale_fill_manual(
        values = palette14,
        breaks = c("strong", "partial", "limited", "warning", "missing"),
        labels = c("supports robustness", "suggestive/partial", "limited by design", "potential concern", "not available"),
        name = NULL, drop = FALSE
      ) +
      scale_x_discrete(position = "top") +
      labs(
        title = "Pleiotropy and robustness summary for priority proteins",
        subtitle = "Most discovery instruments are single-SNP cis-pQTLs; formal MR-Egger pleiotropy testing is therefore limited",
        x = NULL, y = NULL,
        caption = paste0("Coloc helps distinguish shared causal signal from linkage. Steiger supports protein-to-cancer directionality for the priority protein-cancer associations.\n",
                         "* Same designation as the dagger-marked flag in Table 1/Supplementary Table 7 (shown here as an asterisk owing to a font-rendering limitation):\n",
                         "SuSiE-only shared-signal support that was sensitive to the linkage-disequilibrium reference (Supplementary Tables 25 and 26); classified as provisional (Tier 2a).")
      ) +
      theme_minimal(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 10.5, color = "#555A60", margin = margin(b = 10)),
        plot.caption = element_text(size = 8.5, color = "#62676D", hjust = 0, margin = margin(t = 10)),
        axis.text.x = element_text(face = "bold", size = 10.5, color = "#2A2F35", margin = margin(b = 6)),
        axis.text.y = element_text(face = "bold", size = 10.5, color = "#2A2F35", margin = margin(r = 8)),
        legend.position = "bottom",
        legend.text = element_text(size = 9),
        legend.key.width = unit(0.55, "cm"),
        panel.grid = element_blank(),
        plot.margin = margin(14, 18, 12, 14)
      )
    save_sfig(p14, 14, 600)
  }
}

cat("\nDone. Figures written to:", out_dir, "\n")
