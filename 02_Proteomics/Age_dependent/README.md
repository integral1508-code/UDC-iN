# Age-associated proteomic analyses

This directory contains R scripts for investigating age-associated changes in protein abundance in directly induced neurons (UDC-iNs) and parental urine-derived cells (UDCs). The joint model uses 18 samples from nine paired healthy control (HC) donors, excluding the YoungControl group.

## Requirements

R (version 4.1 or later) with the following packages (missing packages are installed by the scripts):

- CRAN: BiocManager, readxl, readr, dplyr, ggplot2, ggrepel, stringr, statmod, patchwork, tidyr, and scales
- Bioconductor: limma, clusterProfiler, org.Hs.eg.db, AnnotationDbi, ReactomePA, and enrichplot (with fgsea as a dependency)

For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Create a `data/` directory in this folder and place the following files in it:

| File | Description |
| --- | --- |
| `20230316_iN_batch_All_ys_Proteins_KM edited(4).xlsx` | TMT scaled protein abundances in the first worksheet other than `metadata`, with protein accessions, gene symbols, and sample-specific abundance columns. The `metadata` worksheet contains sample information. |
| `Proteome_対応表(2).xlsx` | Sample correspondence workbook without a header row; the first three columns contain the sample name, diagnosis, and age, respectively. |

Required metadata columns: `File Name`, `Type`, `ID2`, `Dx`, `Age`, `Sex`, and `batch`. Original cell-type labels are `UDC` and `iN`. HC samples are selected using `1.HC`; the age-associated analyses use `ID2` as the donor identifier.

Sample names must match exactly between the abundance columns, the `File Name` metadata column, and the correspondence workbook for the samples included in each analysis. Preserve the original workbook row order and column names.

The default filenames follow the original analysis scripts. If the same source workbooks are stored under different filenames, specify their paths using the environment variables described below after verifying that the contents match. Input data are not included in this directory. Donor-level metadata should be handled in accordance with applicable ethical and data-sharing requirements.

## Usage

Run the scripts from this directory in the following order:

```sh
Rscript 01_Age_DEP_GO.R
Rscript 02_Age_Ribosomal_Proteins.R
Rscript 03_Age_GSEA.R
```

By default, input files are read from `data/`, and each script writes its results to a separate subdirectory of `results/` named after the script (without the `.R` extension).

Override the input or output directory with the environment variables `INPUT_DIR` and `OUTPUT_DIR`, respectively. To use a different filename or path for the proteomics workbook or correspondence workbook, set `PROTEOME_FILE` or `METADATA_FILE`, respectively. Paths are relative to the working directory unless absolute paths are provided. Use a separate output root for each analysis directory.

Both `02_Age_Ribosomal_Proteins.R` and `03_Age_GSEA.R` use the saved results from `01_Age_DEP_GO.R` and must be run after it, with the same `OUTPUT_DIR`. The three contrast-specific `All_Proteins.csv` files are located under `results/01_Age_DEP_GO/UDC_Age/`, `UDCiN_Age/`, and `Interaction/`. The ribosomal protein script also reads the saved protein annotation and consensus within-donor correlation and checks that protein identities and slopes agree with the source workbook. Use the complete, newly generated tables, including their `SYMBOL` columns, for GSEA.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_Age_DEP_GO.R` | Complete positive finite abundances across 18 samples; log2 transformation and removal of zero-variance proteins. Joint limma model (`~ Age10 * CellType + Sex + Batch`) with donor blocking using duplicateCorrelation; age centered and scaled per 10 years; empirical Bayes moderation (trend = TRUE, robust = FALSE). Three contrasts from the same fit: UDC age slope, UDC-iN age slope, and their difference. BH-adjusted P < 0.05, without an effect-size threshold. GO BP over-representation analysis separately by slope direction, using mapped tested genes as background; at least five input Entrez IDs, gene-set size 10–500, and BH-adjusted P < 0.05. | Protein-level slopes and significance tables, volcano plots, GO tables and all-significant-term dot plots, top-10 GO tables, design matrix, protein annotation, and analysis settings. |
| `02_Age_Ribosomal_Proteins.R` | Select all significant RPL/RPS genes from the saved UDC-iN age results (BH-adjusted P < 0.05), without additional GO filtering; choose one protein entry per gene by largest absolute UDC-iN slope and then smallest FDR. Refit coefficients using the original design and saved donor correlation only for sex- and batch-adjusted abundance visualization; no new significance testing. | Selected proteins, original slopes and FDRs, adjusted expression data, age-regression plots, and heatmaps with gene-wise Z-scores across both cell types. |
| `03_Age_GSEA.R` | Preranked GSEA for all three contrasts using the existing limma moderated t-statistics without significance prefiltering; gene symbols mapped to Entrez IDs, with mean t-statistics across protein entries per gene. GO BP and Reactome gene sets; fgsea multilevel via gseGO and gsePathway; nPermSimple = 10,000, eps = 0, gene-set size 10–500, and BH-adjusted P < 0.05 within each contrast and gene-set collection. | Gene rankings, GO BP and Reactome GSEA tables, enrichment plots, QC, and summaries. |

Positive slopes indicate increasing abundance with age. The interaction represents the UDC-iN age slope minus the UDC age slope. The ribosomal panel is significance-selected and descriptive, not an independent validation of age associations. The RPL/RPS panel in this analysis is distinct from the GO Cellular Component-based definition of cytosolic ribosomal genes used in the integrated RNA–protein analysis.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands, where present, were replaced with portable paths and batch-friendly execution. The patchwork package is loaded explicitly before figure composition to support fresh R sessions. Session information is recorded for all analyses. Use the original input workbooks and annotation package versions to reproduce the reported results.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
