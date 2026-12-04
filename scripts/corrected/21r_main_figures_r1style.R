#!/usr/bin/env Rscript
## Script 21r: main Figures 2-7 for revision 2, drawn in the revision-1 style
## (same chart types, colours, titles and dimensions as the R1 figure scripts
## 21_manuscript_figures.R, 44_coloc_method_comparison_figure.R,
## 87_regen_fig5_and_sfig5.R, 45_aric_replication_forest.R and plot_forest.R),
## using the corrected BCAC breast cancer analyses (GCST010098).
##
## Usage: Rscript scripts/corrected/21r_main_figures_r1style.R <out_dir>
## Outputs: <out_dir>/Figure{2..7}_*.png at 600 dpi (R1 dimensions)

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales)
})

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "results/figures_corrected/r2_main"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
res <- "results"

## Figures 2-4: R1 files were written without colour management (ragg/AGG, sRGB values).
## Figures 5-7: the R1 scripts (87_regen_fig5_and_sfig5.R, 45_aric_replication_forest.R,
## plot_forest.R) used ggsave's default PNG device, which on macOS is quartz; quartz writes
## colour-managed values (e.g. #E05A5A is stored as #D64348), which is what the R1 upload
## files contain. Each figure is written with the device R1 used so that colours match R1.
save_fig <- function(p, name, w, h, quartz = FALSE) {
  f <- file.path(out_dir, paste0(name, ".png"))
  if (quartz) {
    grDevices::png(f, width = w, height = h, units = "in", res = 600, bg = "white", type = "quartz")
    print(p); invisible(grDevices::dev.off())
  } else {
    ggsave(f, p, width = w, height = h, dpi = 600, bg = "white", device = ragg::agg_png)
  }
  message(sprintf("  wrote %s.png (%.1f x %.1f in, 600 dpi, %s)", name, w, h, if (quartz) "quartz" else "ragg"))
}

col_breast <- "#E07B54"; col_ec <- "#5B8DB8"
col_lumA   <- "#D4868C"; col_tnbc <- "#6A9CBF"

sig <- fread(file.path(res, "phase2_protein_cancer_corrected/protein_cancer_mr_results_significant.csv"))
sig[, cancer_label := fifelse(grepl("Breast", outcome), "Breast", "Endometrial")]
stopifnot(nrow(sig) == 18, sum(sig$cancer_label == "Breast") == 17)

## ── FIGURE 2: forest of the 18 FDR-significant associations ────────────────
message("Figure 2")
h <- copy(sig)
h[, method_label := fifelse(nsnp == 1, "Wald ratio", sprintf("IVW (%d SNP)", nsnp))]
h[, y_lab := fifelse(cancer_label == "Endometrial", paste0(exposure, " (endometrial)"), exposure)]
setorder(h, cancer_label, or)
h[, ord := seq_len(.N)]
xb <- c(0.88, 0.92, 0.96, 1.0, 1.04, 1.08, 1.12)

fig2 <- ggplot(h, aes(x = or, y = reorder(y_lab, ord), colour = cancer_label, shape = method_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_errorbar(aes(xmin = or_lci95, xmax = or_uci95), width = 0.3, linewidth = 0.5, orientation = "y") +
  geom_point(size = 3) +
  scale_colour_manual(name = "Cancer", values = c(Breast = col_breast, Endometrial = col_ec)) +
  scale_shape_manual(name = "Method", values = c(`Wald ratio` = 16, `IVW (2 SNP)` = 17, `IVW (3 SNP)` = 15)) +
  scale_x_continuous(trans = "log", breaks = xb, labels = function(x) sprintf("%.2f", x)) +
  labs(title = "Protein-cancer MR (FDR < 0.05)",
       subtitle = "FinnGen R10 Olink pQTLs (N = 619) as instruments",
       x = "Odds ratio (95% CI) per SD protein increase", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), legend.position = "right",
        plot.title = element_text(face = "bold", size = 12),
        axis.text.y = element_text(face = "bold"))
save_fig(fig2, "Figure2_proteome_wide_MR_forest", 8.5, 6.5)

## ── FIGURE 3: overall vs luminal A-like vs triple-negative ─────────────────
message("Figure 3")
sc <- fread(file.path(res, "subtype_corrected/subtype_comparison.csv"))
stopifnot(nrow(sc) == 17)
long3 <- rbindlist(list(
  sc[, .(exposure, group = "Overall",   b = b_overall,  se = se_overall)],
  sc[, .(exposure, group = "Luminal A-like",  b = b_luminalA, se = se_luminalA)],
  sc[, .(exposure, group = "Triple-negative", b = b_TNBC,     se = se_TNBC)]
))
long3[, `:=`(or = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))]
long3[, group := factor(group, levels = c("Luminal A-like", "Overall", "Triple-negative"))]
long3[, exposure_f := factor(exposure, levels = sc[order(b_overall)]$exposure)]

fig3 <- ggplot(long3, aes(x = or, y = exposure_f, colour = group, shape = group)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lci, xmax = uci), width = 0.25, linewidth = 0.5, orientation = "y",
                position = position_dodge(width = 0.6)) +
  geom_point(size = 2.5, position = position_dodge(width = 0.6)) +
  scale_colour_manual(name = "Subtype",
    values = c(`Luminal A-like` = col_lumA, Overall = "black", `Triple-negative` = col_tnbc)) +
  scale_shape_manual(name = "Subtype",
    values = c(`Luminal A-like` = 17, Overall = 16, `Triple-negative` = 15)) +
  scale_x_continuous(trans = "log", breaks = c(0.80, 0.85, 0.90, 0.95, 1.0, 1.05, 1.10, 1.15),
                     labels = function(x) sprintf("%.2f", x)) +
  labs(title = "Breast cancer MR by subtype",
       subtitle = "Overall vs luminal A-like vs triple-negative breast cancer",
       x = "Odds ratio (95% CI) per SD protein increase", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), legend.position = "right",
        plot.title = element_text(face = "bold", size = 12))
save_fig(fig3, "Figure3_subtype_forest", 9, 7)

## ── FIGURE 4: coloc.abf vs coloc.susie ─────────────────────────────────────
message("Figure 4")
abf <- fread(file.path(res, "phase2_protein_cancer_corrected/coloc/coloc_abf_breast_corrected.csv"))
sus <- fread(file.path(res, "phase2_protein_cancer_corrected/coloc/coloc_susie_breast_corrected_1kgEUR.csv"))
priority <- c("TLR1", "PARK7", "DNPH1", "EFNA1", "CASP8", "CD160", "SWAP70", "MST1", "ADA", "LAYN")
d <- merge(abf[, .(protein, PPH4_abf = PPH4)], sus[, .(protein, PPH4_susie)], by = "protein", all.x = TRUE)
d <- d[protein %in% priority]
stopifnot(nrow(d) == length(priority))
d[, susie_evaluable := !is.na(PPH4_susie)]
d[is.na(PPH4_susie), PPH4_susie := 0]   # plotted at 0 where no credible set (as in R1); stated in caption
## R1 grouping and legend labels (44_coloc_method_comparison_figure.R). One data-forced
## difference: R1's SuSiE category required PPH4_susie >= 0.8; corrected EFNA1 has
## PPH4_susie = 0.75, which the manuscript text and legend describe as moderate SuSiE-only
## support, so the SuSiE category uses PPH4_susie >= 0.5 (EFNA1 is the only protein affected).
d[, group := fcase(
  PPH4_susie >= 0.5 & PPH4_abf < 0.5,  "SuSiE identifies shared signal",
  PPH4_susie >= 0.8 & PPH4_abf >= 0.5, "Concordant support",
  PPH4_abf   >= 0.5 & PPH4_susie < 0.5,"ABF-supported",
  default = "Neither")]
print(d[order(-PPH4_abf)])

colour_map <- c("SuSiE identifies shared signal" = "#B4473E", "Concordant support" = "#28607A",
                "ABF-supported" = "#D98A2B", "Neither" = "#9AA4A6")
shape_map  <- c("SuSiE identifies shared signal" = 17, "Concordant support" = 16,
                "ABF-supported" = 15, "Neither" = 16)
## R1 placement: labels sit next to their points with short leader lines
lab <- data.table(
  protein = c("TLR1", "EFNA1", "CASP8", "CD160", "SWAP70", "LAYN", "ADA", "MST1", "DNPH1", "PARK7"),
  label_x = c(0.880, 0.060, 0.055, 0.055, 0.360, 0.440, 0.565, 0.640, 0.925, 0.925),
  label_y = c(0.975, 0.700, 0.075, 0.035, 0.060, 0.110, 0.060, 0.060, 0.110, 0.055),
  hjust   = c(0,     0,     0,     0,     0,     0,     0,     0,     1,     1))
d <- merge(d, lab, by = "protein")
ref_lines <- data.frame(x = c(-0.04, -0.04, 0.8), y = c(-0.04, 0.8, -0.04),
                        xend = c(1.02, 1.02, 0.8), yend = c(1.02, 0.8, 1.02),
                        reference = c("Equal posterior support", "PPH4 = 0.80 threshold", "PPH4 = 0.80 threshold"))

fig4 <- ggplot(d, aes(x = PPH4_abf, y = PPH4_susie, colour = group, shape = group)) +
  annotate("rect", xmin = 0, xmax = 0.5, ymin = 0.8, ymax = 1, fill = "#B4473E", alpha = 0.055) +
  annotate("rect", xmin = 0.8, xmax = 1, ymin = 0.8, ymax = 1, fill = "#28607A", alpha = 0.055) +
  geom_segment(data = ref_lines, aes(x = x, y = y, xend = xend, yend = yend, linetype = reference),
               colour = "#8D8D8D", linewidth = 0.36, inherit.aes = FALSE) +
  geom_point(size = 4.3, stroke = 0.15, alpha = 0.96) +
  geom_segment(aes(xend = label_x, yend = label_y), colour = "#A5A5A5", linewidth = 0.28, show.legend = FALSE) +
  geom_text(aes(x = label_x, y = label_y, label = protein, hjust = hjust), fontface = "italic",
            size = 3.8, colour = "#222222", show.legend = FALSE) +
  scale_colour_manual(values = colour_map, name = NULL) +
  scale_shape_manual(values = shape_map, name = NULL) +
  scale_linetype_manual(values = c("PPH4 = 0.80 threshold" = "dotted", "Equal posterior support" = "longdash"),
                        name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = 0.02)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = 0.02)) +
  labs(x = "PPH4 from coloc.abf", y = "PPH4 from coloc.SuSiE",
       title = "Colocalization posterior agreement",
       subtitle = sprintf("%d priority proteins; breast cancer GWAS (N = 247,173); FinnGen pQTL (N = 619)", nrow(d))) +
  coord_cartesian(xlim = c(-0.04, 1.02), ylim = c(-0.04, 1.02), clip = "off") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14.5, colour = "#222222"),
        plot.subtitle = element_text(size = 10.2, colour = "#4F4F4F", margin = margin(t = 3, b = 8)),
        legend.position = "bottom", legend.box = "vertical",
        legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 9.2),
        legend.margin = margin(t = -2),
        panel.grid.major = element_line(colour = "#ECECEC", linewidth = 0.3),
        axis.line = element_line(colour = "#4C4C4C", linewidth = 0.35),
        axis.ticks = element_line(colour = "#4C4C4C", linewidth = 0.3),
        axis.title = element_text(size = 11.2, colour = "#222222"),
        axis.text = element_text(size = 9.6, colour = "#4C4C4C"),
        plot.margin = margin(12, 18, 10, 24)) +
  guides(colour = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 1, nrow = 1),
         linetype = guide_legend(order = 2, nrow = 1))
save_fig(fig4, "Figure4_coloc_abf_vs_susie", 8.4, 7.2)

## ── FIGURE 5: mediation indirect effects (weighted median) ─────────────────
message("Figure 5")
med <- fread(file.path(res, "mediation_corrected/mediation_triplets_corrected.csv"))
stopifnot(nrow(med) == 25)
med[, q_ind_wm := p.adjust(p_ind_wm, method = "BH")]
wm <- med[p_ind_wm < 0.05]
stopifnot(nrow(wm) == 6)
wm[, `:=`(ci95_lo = b_ind_wm - 1.96 * se_ind_wm, ci95_hi = b_ind_wm + 1.96 * se_ind_wm)]
wm[, path_label := paste0(protein, " -> ", metabolite)]
wm[, dir_label := fifelse(b_ind_wm < 0, "Protective", "Risk")]
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
wm[, lab := sprintf("p = %s\nq = %s", fmt_p(p_ind_wm), fmt_p(q_ind_wm))]
wm[, lab_y := fifelse(b_ind_wm < 0, ci95_lo * 100, ci95_hi * 100)]
print(wm[, .(path_label, b_ind_wm, p_ind_wm, q_ind_wm)])

fig5 <- ggplot(wm, aes(x = reorder(path_label, -abs(b_ind_wm)), y = b_ind_wm * 100, fill = dir_label)) +
  geom_col(width = 0.6, aes(colour = dir_label), linewidth = 0.6,
           show.legend = c(fill = TRUE, colour = FALSE)) +
  geom_errorbar(aes(ymin = ci95_lo * 100, ymax = ci95_hi * 100), width = 0.18, linewidth = 0.5, colour = "grey25") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_text(aes(y = lab_y, label = lab, vjust = ifelse(b_ind_wm < 0, 1.3, -0.3)),
            size = 2.9, lineheight = 0.95, colour = "grey20") +
  scale_fill_manual(name = NULL, values = c(Protective = "#4A90D9", Risk = "#E05A5A")) +
  scale_colour_manual(values = c(Protective = "#2C6BA8", Risk = "#A83A3A"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.22, 0.22))) +
  labs(title = "Protein -> metabolite -> breast cancer mediation: indirect effects",
       x = "Mediation path", y = "Indirect effect on ln(OR) x 100") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 9),
        plot.title = element_text(face = "bold", size = 11),
        legend.position = "top", panel.grid.major.x = element_blank())
save_fig(fig5, "Figure5_mediation_paths", 10, 6, quartz = TRUE)

## ── FIGURE 6: discovery vs ARIC SomaScan ───────────────────────────────────
message("Figure 6")
aric_b <- fread(file.path(res, "replication/aric_corrected/aric_breast_corrected.csv"))
aric_e <- fread(file.path(res, "replication/aric_replication_mr_results_combined.csv"))[
  exposure == "ABO" & grepl("Endometrial", outcome) & aric_analysis == "ea_cis" & method == "Inverse variance weighted"]
stopifnot(nrow(aric_b) == 8, nrow(aric_e) == 1)
ar <- rbind(
  aric_b[, .(protein, cancer = "Breast", b = aric_b, se = aric_se, p = aric_p, conc = same_direction)],
  aric_e[, .(protein = exposure, cancer = "Endometrial", b, se, p = pval, conc = direction_concordant)])
ds <- sig[, .(protein = exposure, cancer = cancer_label, b, se, p = pval)]
cmb <- merge(ds, ar, by = c("protein", "cancer"), suffixes = c("_d", "_a"))
stopifnot(nrow(cmb) == 9)
cmb[, y_lab := fifelse(protein == "ABO", sprintf("ABO (%s)", tolower(cancer)), protein)]
cmb[, y_lab := paste0(y_lab, fifelse(conc, "", " †"))]
s_disc <- "Discovery\n(FinnGen Olink, N=619)"
s_aric <- "Cross-platform pQTL sensitivity\n(ARIC SomaScan, N~7,000)"
long6 <- rbind(
  cmb[, .(y_lab, OR = exp(b_d), LCI = exp(b_d - 1.96 * se_d), UCI = exp(b_d + 1.96 * se_d), pval = p_d, study = s_disc)],
  cmb[, .(y_lab, OR = exp(b_a), LCI = exp(b_a - 1.96 * se_a), UCI = exp(b_a + 1.96 * se_a), pval = p_a, study = s_aric)])
long6[, study := factor(study, levels = c(s_disc, s_aric))]
long6[, sig_lab := fcase(pval < 0.001, "***", pval < 0.01, "**", pval < 0.05, "*", default = "")]
long6[, y_lab := factor(y_lab, levels = rev(sort(unique(y_lab))))]
long6[, txt_x := UCI + 0.003]   # R1: x = UCI + 0.003

fig6 <- ggplot(long6, aes(x = OR, y = y_lab, colour = study, shape = study)) +
  facet_wrap(~ study, ncol = 2, scales = "free_x") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  geom_errorbar(aes(xmin = LCI, xmax = UCI), width = 0.28, linewidth = 0.7, orientation = "y") +
  geom_point(size = 3.6) +
  geom_text(aes(x = txt_x, label = sig_lab), hjust = 0, size = 4.5, show.legend = FALSE, colour = "grey20") +
  scale_colour_manual(values = setNames(c("#2471A3", "#1E8449"), c(s_disc, s_aric)), name = NULL) +
  scale_shape_manual(values = setNames(c(16, 17), c(s_disc, s_aric)), name = NULL) +
  scale_x_continuous(labels = function(x) sprintf("%.3f", x), expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = "Odds ratio (95% CI) per SD increase in protein level", y = NULL,
       title = "Cross-platform pQTL sensitivity of MR-prioritized protein-cancer associations",
       caption = paste0("Significance: *** p<0.001, ** p<0.01, * p<0.05.  † Direction-discordant between platforms.  ",
                        "ARIC = Atherosclerosis Risk in Communities study.")) +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 13, colour = "#1A5276"),
        plot.caption = element_text(size = 8.5, colour = "grey55"),
        axis.text.y = element_text(face = "italic", size = 11),
        strip.background = element_rect(fill = "grey95", colour = "grey70"),
        strip.text = element_text(face = "bold", size = 10.5),
        legend.position = "none", panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey94"))
save_fig(fig6, "Figure6_ARIC_cross_platform_sensitivity", 9, 5.5, quartz = TRUE)

## ── FIGURE 7: deCODE lollipop ──────────────────────────────────────────────
message("Figure 7")
dc <- fread(file.path(res, "replication/decode_corrected/decode_mr_r1_corrected.csv"))
stopifnot(nrow(dc) == 5)
dc[, display_name := fifelse(protein == "ABO", sprintf("ABO (%s)", tolower(outcome)), protein)]
dc[, status := fcase(is.na(pval), "Not evaluable",
                     same_direction == FALSE, "Discordant",
                     pval < 0.05, "Concordant, p < 0.05",
                     default = "Concordant, not significant")]
dc[, status := factor(status, levels = c("Concordant, p < 0.05", "Concordant, not significant", "Discordant", "Not evaluable"))]
dc[, p_plot2 := fifelse(is.na(pval), 0, pmin(-log10(pval), 14))]
format_scientific_p <- function(p) {
  parts <- strsplit(sprintf("%.1e", p), "e", fixed = TRUE)
  mantissas <- vapply(parts, `[[`, character(1), 1)
  exponents <- as.integer(vapply(parts, `[[`, character(1), 2))
  sprintf("%s %%*%% 10^{%d}", mantissas, exponents)
}
dc[, p_label := as.character(signif(pval, 2))]
dc[pval < 0.001, p_label := format_scientific_p(pval)]
dc[, estimate_label := fcase(b > 0, "Positive estimate", b < 0, "Negative estimate", default = "Zero estimate")]
dc[, method_label := fifelse(is.na(pval), "no harmonisable instrument",
                     fifelse(nsnp == 1, "1 SNP Wald", sprintf("%d SNP IVW", nsnp)))]
prio7 <- c("TLR1", "PARK7", "MST1", "ABO (breast)", "ABO (endometrial)")
dc[, display_name := factor(display_name, levels = rev(prio7))]
dc[, x_text := 14.75]
dc[!is.na(pval), figure_label := sprintf(
  "paste('P = ', %s, '  |  %s  |  %s')", p_label, estimate_label, method_label
)]
dc[is.na(pval), figure_label := paste0("NA  not evaluable  |  ", method_label)]
print(dc[, .(display_name, status, figure_label)])

status_cols   <- c("Concordant, p < 0.05" = "#1B7F5A", "Concordant, not significant" = "#7A8793",
                   "Discordant" = "#B63E3E", "Not evaluable" = "#A7A7A7")
status_shapes <- c("Concordant, p < 0.05" = 16, "Concordant, not significant" = 1,
                   "Discordant" = 17, "Not evaluable" = 4)

fig7 <- ggplot(dc, aes(y = display_name)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = p_plot2, yend = display_name, color = status),
               linewidth = 1.4, alpha = 0.55, lineend = "round", show.legend = TRUE) +
  geom_point(aes(x = p_plot2, color = status, shape = status), size = 3.4, stroke = 1.1, show.legend = TRUE) +
  geom_text(data = dc[!is.na(pval)], aes(x = x_text, label = figure_label),
            parse = TRUE, hjust = 0, size = 3.15, color = "#263645") +
  geom_text(data = dc[is.na(pval)], aes(x = x_text, label = figure_label),
            hjust = 0, size = 3.15, color = "#263645") +
  annotate("text", x = -log10(0.05), y = length(prio7) + 0.55, label = "p = 0.05",
           hjust = -0.05, vjust = 0, size = 3, color = "#4B5563") +
  scale_x_continuous(limits = c(0, 22), breaks = c(0, 1.3, 3, 6, 9, 12, 14),
                     labels = c("0", "1.3", "3", "6", "9", "12", ">=14"), expand = expansion(mult = c(0, 0))) +
  scale_color_manual(values = status_cols, drop = FALSE) +
  scale_shape_manual(values = status_shapes, drop = FALSE) +
  labs(title = "deCODE cross-platform pQTL sensitivity analysis of manuscript instruments",
       x = expression(-log[10](italic(P))), y = NULL, color = NULL, shape = NULL) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0),
        axis.text.y = element_text(face = "bold", color = "#263645", size = 10.5),
        axis.text.x = element_text(color = "#4B5563"),
        axis.title.x = element_text(size = 10.5, margin = margin(t = 8)),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(color = "#E5E7EB", linewidth = 0.4),
        legend.position = "bottom", legend.justification = "left",
        legend.text = element_text(size = 9.5),
        plot.margin = margin(12, 235, 12, 12))
save_fig(fig7, "Figure7_deCODE_sensitivity", 10.5, 6.8, quartz = TRUE)   # R1 size (plot_forest.R)

message("Done.")
