# Pan-cancer immune infiltration patterns

Core analyses for *A Pan-Cancer Intermediate Monocyte-Enriched Immune Program Associated With Cytotoxic Lymphocyte Activity and Favorable Prognosis*.

This release starts from the **4,929 tumor profiles in Tables S1 and S2** and the processed single-cell and communication data listed below. Each script reads its own inputs and writes tables, plots and an R session record. The plots show the underlying comparisons. The journal figures were assembled separately.

## Run the analyses

From the directory containing this README, run any of the following commands. Scripts 01, 03 and 05 use base R. Script 02 also uses **survival**. Script 04 uses **Seurat**, **SeuratObject**, **Matrix** and **limma**.

If needed, install the analysis packages in R. The tested package versions are listed in [environment.tsv](environment.tsv).

```r
install.packages(c("survival", "Seurat", "SeuratObject", "Matrix", "BiocManager"))
BiocManager::install("limma", update = FALSE, ask = FALSE)
```

```sh
Rscript --vanilla scripts/01_immune_subtypes.R
Rscript --vanilla scripts/02_survival.R
Rscript --vanilla scripts/03_tumor_purity.R
Rscript --vanilla scripts/04_monocytes.R
Rscript --vanilla scripts/05_CCL_signaling.R
```

Outputs go to `results/` in separate subdirectories. Set the environment variable `OUTPUT_DIR` to change that location. Repeating a script updates its own outputs.

| Script | Manuscript panels | What the script computes |
|---|---|---|
| 01 | 1A–C, 1E, 3G | Rank-3 NMF assignments, consensus ordering, relative basis weights and monocyte comparisons |
| 02 | 2C–D, S2G–H, S3, S4A–B | Kaplan–Meier curves, cancer-specific and stratified Cox models, heterogeneity and proportional hazards checks |
| 03 | 2B, S2E, Table S5 | Distributions of 13 features and 39 contrasts adjusted for cancer type and ESTIMATE tumor purity |
| 04 | 3F, S5C, S6 | Three monocyte module scores, cell-level marker checks and paired expression summaries in tumor monocytes |
| 05 | 4C–D, 4F, S9 | Predicted outgoing CCL signaling, expression across cell types and comparisons in sorted blood cells |

## Inputs and analysis decisions

### Tumor profiles

- [profiles.tsv](data/profiles.tsv) contains the complete profile-to-subtype mapping, the 18 relative immune fractions and two bulk ssGSEA scores. Keep the full profile key, including suffixes. Several profiles may refer to one tumor sample. The 4,929 profiles represent 4,909 distinct sample identifiers and 4,893 patients. The first 16 characters give the TCGA sample identifier, and the first 12 give the participant identifier. A missing score indicates no full identifier match.
- [rank3.rds](data/rank3.rds) contains W, H, the number of runs and the consensus counts stored as unsigned bytes in R column order. Each profile receives the subtype with the largest H coefficient. Average-linkage clustering of the consensus dissimilarity orders profiles within each subtype.
- The source analysis used TCGA primary tumor counts converted to TPM with IOBR. CIBERSORT used LM22 in relative mode with 1,000 permutations, `arrays = FALSE` and quantile normalization disabled. Profiles with P ≤ 0.05 were retained. The NMF input excluded memory B cells, naïve CD4 T cells, gamma delta T cells and eosinophils. Fractions retain their original scale after exclusion.
- Script 01 reads the reported fit by default. To run a separate rank-3 Brunet fit with NMF installed, append `--refit` to the first command. It runs 20 starts with seed 123 and saves a separate object. Numeric component labels can permute across independent fits.

### Clinical and molecular analyses

- [survival.tsv](data/survival.tsv) contains one clinical record per matched TCGA patient (4,879 records). The first profile in Table S2 defines the subtype for patients with multiple profiles. OS and PFI use TCGA-CDR event indicators (1 for an event) and time in days. Stage is AJCC pathological or FIGO stage I–IV. The age variable is (age in years − 60) / 10.
- The cancer-specific OS hazard ratios compare S2 and S3 combined with S1 as the reference. Benjamini–Hochberg adjustment is separate for the six- and sixteen-cancer sets. The adjusted models use three distinct subtypes. The score model uses a within-cancer standardized 10-gene score, log₂(1 + TMB) and MANTIS multiplied by ten. Patients with zero follow-up are excluded from the score model.
- [tumor_features.tsv](data/tumor_features.tsv) contains the 4,824 matched records before feature-specific exclusions. The models use HC3 standard errors on the original scale. Holm adjustment is separate for the 30 tumor and nine immune contrasts. A positive difference means that the first group has the higher adjusted mean.

### Monocytes and signaling

- [KIRC](data/KIRC_monocytes.rds) and [LUAD](data/LUAD_monocytes.rds) contain filtered sparse monocyte count matrices and cell, donor and group identifiers. S1 denotes S1-associated monocytes and Neg denotes the remaining monocytes in the same single-cell dataset. These are cell labels. The labels do not assign a bulk tumor subtype to a donor.
- [signatures.tsv](data/signatures.tsv) separates the bulk, spatial and single-cell gene sets. It also records the GEP18 weights, housekeeping genes and two interferon signatures for reference. NA in the weight column denotes an unweighted gene list. The bulk and single-cell intermediate signatures differ. For single-cell scores, each cohort is normalized and scored separately with 24 bins, 100 controls per gene and seed 1.
- [cell_markers.tsv](data/cell_markers.tsv) preserves the original Seurat 4.4.0 marker results. Script 04 checks them with Seurat 5 and writes the new tests separately. Small numerical differences in Wilcoxon P values are possible. The paired analysis uses the original Bonferroni-adjusted calls, then averages normalized expression within each donor and group before applying log₂(1 + mean). A donor without both groups contributes no paired difference.
- [cellchat_pairs.tsv](data/cellchat_pairs.tsv) contains nonzero CCL and NPR2 interactions from the two monocyte groups passing the CellChat permutation threshold. Script 05 sums probabilities by recipient and pathway. The source analysis used trimeans, PPI smoothing, `raw.use = FALSE`, `population.size = FALSE`, 100 permutations and seed 1. The interaction P values do not test the difference between monocyte groups.
- [celltype_CCL.tsv](data/celltype_CCL.tsv) summarizes all annotated cells by cancer and cell type. [blood_CCL.tsv](data/blood_CCL.tsv) contains TPM values for three sorted monocyte populations from four donors. CM, IM and NCM denote classical, intermediate and non-classical monocytes.

## Reference checks

| Check | Expected result |
|---|---|
| Subtypes | 1,368 S1, 1,727 S2 and 1,834 S3 profiles |
| OS and PFI subtype models | 4,159 patients with 1,285 deaths and 4,155 patients with 1,260 PFI events |
| Cancer-specific OS | 6 cancers in Figure 2D and 16 cancers in Figure S3 |
| Tumor monocytes | 4,083 KIRC cells and 2,234 LUAD cells |
| Paired expression | 32 concordant genes, 18 KIRC pairs and 11 LUAD pairs |
| Sorted blood CCL5 | Unpaired P = 0.00404 and paired P = 0.125 |

## Environment and sources

The default scripts were checked under R 4.6.1 with survival 3.8-6, Seurat 5.6.0, SeuratObject 5.4.0, Matrix 1.7-5 and limma 3.68.5. [environment.tsv](environment.tsv) lists the packages loaded during verification. Original analyses used R 4.4.1, IOBR 0.99.9, NMF 0.28, GSVA 1.52.3, Seurat 4.4.0, Scissor 2.0.0 and CellChat 2.1.2.

- TCGA expression and clinical data via UCSC Xena, survival outcomes from TCGA-CDR and tumor features from Thorsson et al., [The Immune Landscape of Cancer](https://doi.org/10.1016/j.immuni.2018.03.023).
- Tumor single-cell RNA sequencing from [GSE207493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207493) and [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907). Sorted blood monocytes from [GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011).

The release covers selected analyses from processed inputs. Raw-data acquisition, upstream deconvolution, cell annotation, Scissor fitting, full CellChat network inference, pathway enrichment, spatial processing, trajectory reconstruction and final figure assembly are outside these five scripts. The [MIT license](LICENSE) covers the code. Please cite the original data sources when reusing their data.
