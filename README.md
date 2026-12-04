# Integrative proteogenomic and metabolomic triangulation prioritizes genetically supported circulating protein pathways in breast cancer susceptibility

**Vijayachitra Modhukur** et al. | University of Tartu | 2026

[Revision 2 interactive companion](https://vijayachitrabio.github.io/multiomic-network-mr-cancer/) · [Supplementary Tables 1–26](results/tables/R2_corrected/Supplementary_Tables_S1-S26.xlsx) · [Final R2 figures (TIFF)](results/figures/R2_final/) · [Analysis scripts](scripts/corrected/)

![Revision 2 study overview showing the genetic analysis, evidence triangulation and exploratory tumour-context annotation](docs/r2-corrected/figures/Figure1_study_overview.png)

## Overview

This repository contains the analysis code and summary results for a proteome-wide Mendelian randomization (MR) study of breast cancer susceptibility. It integrates circulating protein genetics, cancer GWAS, protein–cancer and metabolite–cancer colocalization, MAGMA gene-level analysis, two-step mediation MR, and tumour-context annotation. Endometrial and non-mucinous epithelial ovarian cancers are hormone-related comparators.

For revision 2, the mapping of the overall and subtype breast cancer GWAS files was corrected. Affected analyses were rerun with verified files.

## Key findings

FinnGen R10 Olink data provided instruments for 701 circulating proteins. The number of proteins tested varied by outcome after harmonization.

| Outcome | GWAS sample size | Proteins tested | Associations at FDR < 0.05 |
| --- | ---: | ---: | ---: |
| Overall breast cancer | 247,173 | 631 | 17 |
| Endometrial cancer | 121,885 | 614 | 1 |
| Non-mucinous epithelial ovarian cancer | 63,702 | 582 | 0 |

- **TLR1** had the strongest shared-signal evidence for breast cancer (coloc.abf PPH₄ = 0.974 and coloc.susie PPH₄ = 0.931). The coding haplotype and differing TLR1 aptamer associations warrant caution about the protein-abundance interpretation.
- **PARK7** and **DNPH1** had strong single-signal colocalization that was sensitive to the shared-variant prior. SuSiE could not be evaluated at either locus because no breast cancer credible set was identified. **EFNA1** had moderate, LD-sensitive SuSiE support and remained a provisional Tier 2a candidate. MAGMA provided gene-level support for **CASP8**, **CD160** and **SWAP70**.
- **ABO** was the sole FDR-significant endometrial cancer association and showed strong single-signal colocalization for that outcome (PPH₄ = 0.912).
- **Nine of 56** metabolites were associated with breast cancer at FDR < 0.05. Six of 25 weighted-median indirect effects were nominally significant. None survived Benjamini–Hochberg correction (minimum q = 0.096).
- deCODE estimates were directionally concordant for **TLR1**, **PARK7** and **MST1** in breast cancer and **ABO** in endometrial cancer. Cross-platform sensitivity analyses reuse the cancer outcome GWAS.
- Exploratory tumour-context analyses used TCGA-BRCA, CPTAC-BRCA, TISCH2 and the Human Protein Atlas to contextualize **TLR1**, **PARK7**, **DNPH1**, **MST1** and **EFNA1**.

<img width="800" alt="Revision 2 deCODE cross-platform pQTL sensitivity analysis" src="docs/r2-corrected/figures/Figure7_deCODE_sensitivity.png" />

## Study design and reproducibility

The main screen used cis-pQTL instruments and applied Benjamini–Hochberg correction within each cancer outcome to one primary estimate per protein. Single-instrument estimates used the Wald ratio and multi-instrument estimates used inverse-variance weighting. The subtype comparisons used luminal A-like and triple-negative breast cancer GWAS. Reverse-direction MR matched variants by exact GRCh38 position.

The [revision 2 workbook](results/tables/R2_corrected/Supplementary_Tables_S1-S26.xlsx) contains the full protein MR screen, instrument and sensitivity results, evidence tiers, and exploratory downstream analyses. The companion provides searchable tables, figures, and TSV downloads. [Revision 2 companion](https://vijayachitrabio.github.io/multiomic-network-mr-cancer/)

## Repository structure

- [Analysis scripts](scripts/corrected/) for the corrected analyses.
- [Revision 2 tables](results/tables/R2_corrected/) containing Supplementary Tables 1–26 and the two g:Profiler outputs.
- [Final R2 figures](results/figures/R2_final/) in publication-resolution TIFF format.
- [Companion site](docs/) containing the public interface and [revision 2 figures and downloadable tables](docs/r2-corrected/).
