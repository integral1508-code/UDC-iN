# UDC-iN vs UDC proteomic analyses

This directory contains R scripts for comparing directly induced neurons (UDC-iNs) with parental urine-derived cells (UDCs). The analysis uses 18 samples from nine paired healthy control (HC) donors, excluding the YoungControl group.

## Requirements

R (version 4.1 or later) with the following packages (missing packages are installed by the scripts):

- CRAN: BiocManager, readxl, dplyr, tibble, ggplot2, ggrepel, and stringr
- Bioconductor: limma, clusterProfiler, org.Hs.eg.db, and AnnotationDbi

For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Create a `data/` directory in this folder and place the following files in it:

| File | Description |
| --- | --- |
| `20230316_iN_batch_All_ys_Proteins_KM edited(4).xlsx` | TMT scaled protein abundances in the first worksheet other than `metadata`, with protein accessions, gene symbols, and sample-specific abundance columns. The `metadata` worksheet contains sample information. |
| `Proteome_対応表(2).xlsx` | Sample correspondence workbook without a header row; the first three columns contain the sample name, diagnosis, and age, respectively. |

Required metadata columns across the scripts: `File Name`, `Type`, `ID2`, `Patient`, `Dx`, `Age`, and `batch`. The original cell-type labels are `UDC` and `iN`. HC samples are selected using the diagnosis code `1.HC`; the PCA and paired analysis use `Patient` as the donor identifier.

Sample names must match exactly between the abundance columns, the `File Name` metadata column, and the correspondence workbook for the samples included in each analysis. Preserve the original workbook row order and column names.

The default filenames follow the original analysis scripts. If the same source workbooks are stored under different filenames, specify their paths using the environment variables described below after verifying that the contents match. Input data are not included in this directory. Donor-level metadata should be handled in accordance with applicable ethical and data-sharing requirements.

## Usage

Run each script independently from this directory:

```sh
Rscript 01_PCA.R
Rscript 02_DEP_GO.R
```

By default, input files are read from `data/`, and each script writes its results to a separate subdirectory of `results/` named after the script (without the `.R` extension).

Override the input or output directory with the environment variables `INPUT_DIR` and `OUTPUT_DIR`, respectively. To use a different filename or path for the proteomics workbook or correspondence workbook, set `PROTEOME_FILE` or `METADATA_FILE`, respectively. Paths are relative to the working directory unless absolute paths are provided. Use a separate output root for each analysis directory.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_PCA.R` | Log2 transformation of TMT scaled abundances; retain finite, positive proteins measured in every HC sample and exclude zero-variance proteins. Centered, unscaled PCA without additional batch correction; 95% covariance-based data ellipses by cell type. | PCA coordinates, variance, protein list, log2 abundance matrix, QC tables, and PNG and PDF figures. |
| `02_DEP_GO.R` | Same protein inclusion and transformation policy; paired limma analysis (`~ Donor + CellType`) with empirical Bayes moderation; BH-adjusted P < 0.05 and absolute log2 fold change > 1. GO Biological Process (BP) over-representation analysis separately for upregulated and downregulated proteins using mapped tested genes as background; at least five input Entrez IDs, gene-set size 10–500, and BH-adjusted P < 0.05. The ten most significant terms per direction are selected and plotted by GeneRatio. | Differentially abundant protein (DEP) tables, volcano plot, GO tables, top-10 GO dot plots, and analysis settings. |

Positive log2 fold changes indicate higher protein abundance in UDC-iNs relative to UDCs. Repeated accession rows are retained as separate protein entries in the primary analyses. No additional batch correction is applied.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands, where present, were replaced with portable paths and batch-friendly execution. Session information is recorded for all analyses. Use the original input workbooks and annotation package versions to reproduce the reported results.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
