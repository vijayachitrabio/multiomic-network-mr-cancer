#!/usr/bin/env Rscript
## Corrected rerun of R1 scripts 68/70 (deCODE pQTL sensitivity, Ferkingstad et al. 2021) with R1 method:
## deCODE exposure effects at the FinnGen manuscript instrument positions (GRCh38 chr:pos), harmonised to
## the outcome by TwoSampleMR action = 2 (eaf = ImpMAF as in R1), Wald ratio / IVW. Outcome: verified BCAC
## breast GWAS (GCST010098); ABO also against endometrial (GCST006464). Scope (R1): prioritized proteins
## available in deCODE (TLR1 16324_38, PARK7 19523_215, MST1 4407_10, ABO 9253_52); EFNA1, DNPH1 not assayed.
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
D <- "/Users/vijayachitramodhukur/Library/Mobile Documents/com~apple~CloudDocs/SUMMARY DATA-proteins"
out_dir <- "results/replication/decode_corrected"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
inst <- fread("data/pqtl/pqtl_instruments.csv")
targets <- list(list(p = "TLR1", f = "TLR1_cis.txt.gz", oc = "Breast"), list(p = "PARK7", f = "PARK7_cis.txt.gz", oc = "Breast"),
                list(p = "MST1", f = "MST1_cis.txt.gz", oc = "Breast"), list(p = "ABO", f = "9253_52_ABO_BGAT.txt.gz", oc = "Breast"),
                list(p = "ABO", f = "9253_52_ABO_BGAT.txt.gz", oc = "Endometrial"))
oc_file <- c(Breast = "data/cancer_gwas/Breast_overall_Zhang2020_GCST010098.h.tsv.gz", Endometrial = "data/cancer_gwas/Endometrial_GCST006464.h.tsv.gz")
disc <- fread("results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv")[is_primary_estimate == TRUE]
res <- list()
for (t in targets) {
  pos <- inst[protein == t$p, .(chr = as.character(chr.exposure), pos = pos.exposure)]
  cond <- paste(sprintf('(($1=="chr%s"||$1=="%s") && $2==%d)', pos$chr, pos$chr, pos$pos), collapse = " || ")
  x <- fread(cmd = sprintf("gzcat '%s/%s' | awk -F'\\t' 'NR==1 || %s'", D, t$f, cond))
  if (!nrow(x)) { message(t$p, ": instrument positions absent in deCODE"); next }
  x[, SNP_cp := paste(gsub("chr", "", Chrom), Pos, sep = ":")]
  ex <- format_data(as.data.frame(x), type = "exposure", snp_col = "SNP_cp", beta_col = "Beta", se_col = "SE", effect_allele_col = "effectAllele",
                    other_allele_col = "otherAllele", eaf_col = "ImpMAF", pval_col = "Pval")
  ex$exposure <- paste0(t$p, " (deCODE)"); ex$id.exposure <- t$p
  g <- fread(oc_file[[t$oc]])
  if (t$oc == "Endometrial") { g[, SNP_cp := paste(hm_chrom, hm_pos, sep = ":")]; b <- "hm_beta"; ea <- "hm_effect_allele"; oa <- "hm_other_allele"; af <- "hm_effect_allele_frequency"
  } else { g[, SNP_cp := paste(chromosome, base_pair_location, sep = ":")]; b <- "beta"; ea <- "effect_allele"; oa <- "other_allele"; af <- "effect_allele_frequency" }
  g <- g[SNP_cp %in% ex$SNP]
  if (!nrow(g)) { message(t$p, " ", t$oc, ": instrument positions present in deCODE are absent from the outcome GWAS (not estimable)"); res[[paste(t$p, t$oc)]] <- data.table(protein = t$p, outcome = t$oc, method = "not estimable", decode_file = t$f); next }
  od <- format_data(as.data.frame(g), type = "outcome", snp_col = "SNP_cp", beta_col = b, se_col = "standard_error", effect_allele_col = ea,
                    other_allele_col = oa, eaf_col = af, pval_col = "p_value")
  od$outcome <- t$oc; od$id.outcome <- t$oc
  h <- harmonise_data(ex, od, action = 2)
  if (!nrow(h) || !any(h$mr_keep)) { message(t$p, " ", t$oc, ": nothing after harmonisation"); next }
  r <- as.data.table(generate_odds_ratios(mr(h, method_list = c("mr_wald_ratio", "mr_ivw"))))
  d <- disc[exposure == t$p & grepl(t$oc, outcome)]
  r[, `:=`(protein = t$p, decode_file = t$f, snps = paste(h$SNP[h$mr_keep], collapse = ";"), disc_b = d$b, disc_p = d$pval,
           same_direction = sign(b) == sign(d$b))]
  res[[paste(t$p, t$oc)]] <- r
}
out <- rbindlist(res, fill = TRUE); fwrite(out, file.path(out_dir, "decode_mr_r1_corrected.csv"))
print(out[, .(protein, outcome, method, nsnp, snps, OR = signif(or, 4), lo = signif(or_lci95, 4), hi = signif(or_uci95, 4), p = signif(pval, 3), disc_b = signif(disc_b, 3), same_direction)])
