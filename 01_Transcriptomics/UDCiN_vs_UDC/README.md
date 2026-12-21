# UDC-iN vs UDC transcriptomic analyses

This directory contains R scripts for comparing directly induced neurons (UDC-iNs) with parental urine-derived cells (UDCs). The input dataset comprises 22 samples from 11 paired donors.

## Requirements

R with the following packages (missing packages are installed by the scripts):

- CRAN: BiocManager, readxl, dplyr, tibble, ggplot2, ggrepel, stringr, and pheatmap
- Bioconductor: DESeq2, clusterProfiler, org.Hs.eg.db, AnnotationDbi, edgeR, and limma

For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Create a `data/` directory in this folder and place the following files in it:

| File | Description |
| --- | --- |
| `RNAseq_gene_count_matrix_22samples_GEO.csv` | Raw nonnegative integer counts, with a `Gene` column and sample IDs as the remaining column headers. The marker heatmap requires unique gene symbols. |
| `RNA-seq_Donor information.xlsx` | Sample metadata with the columns listed below. |

Required metadata columns: `FASTQ name`, `Donor ID`, `Age`, `Condition`, and `Cell type`. Cell types must be `UDC` and `UDC-iN`. PCA and DEG/GO analyses require exact matching of sample IDs and one sample of each cell type per donor. The marker heatmap selects HC pairs from the metadata.

The original marker heatmap script used a separately named metadata workbook (`RNA-seq_Donor information(5).xlsx`). Use the common metadata file only after confirming that it contains the same relevant records. Otherwise, specify the original workbook using `METADATA_FILE` for that script.

Input data are not included in this directory. Donor-level metadata should be handled in accordance with applicable ethical and data-sharing requirements.

## Usage

Run each script independently from this directory:

```sh
Rscript 01_PCA.R
Rscript 02_DEG_GO.R
Rscript 03_Marker_Heatmap.R
```

By default, input files are read from `data/`, and each script writes its results to a separate subdirectory of `results/` (`01_PCA/`, `02_DEG_GO/`, or `03_Marker_Heatmap/`).

Override the input or output directory with the environment variables `INPUT_DIR` and `OUTPUT_DIR`, respectively. To use a different metadata workbook, set `METADATA_FILE` to its path. Paths are relative to the working directory unless absolute paths are provided. Use a separate output root for each analysis directory.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_PCA.R` | Raw counts ≥10 in ≥3 samples; DESeq2 size-factor estimation and variance-stabilizing transformation (blind = TRUE); centered, unscaled PCA using all retained nonconstant genes; 95% covariance-based data ellipses by cell type. | PCA coordinates, variance, gene list, VST matrix, and PNG figures. |
| `02_DEG_GO.R` | Same count filter; paired DESeq2 Wald test (`~ Donor + CellType`); UDC-iN versus UDC; BH-adjusted P < 0.05 and absolute log2 fold change > 1. GO Biological Process over-representation analysis separately for upregulated and downregulated genes using mapped genes with nonmissing adjusted P values as background; at least 5 input Entrez IDs, gene-set size 10–500, and BH-adjusted P < 0.05. | DEG tables, volcano plot, GO tables, top-10 bar and dot plots, normalized counts, and analysis settings. |
| `03_Marker_Heatmap.R` | TMM normalization using all genes; log2 CPM (prior count = 2); gene-wise Z-scores of 10 predefined markers. Z-score color saturation at ±1.5 is for display only. Paired limma-voom analysis with `filterByExpr` is performed as supplementary QC. | Marker expression and unclipped Z-scores, QC tables, paired statistics, and PDF and 600-dpi PNG heatmaps. |

Positive log2 fold changes indicate higher expression in UDC-iNs. The PCA group-label positions are fixed to match the original figure. The marker heatmap is descriptive and is not a significance test.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands were replaced with portable paths and batch-friendly execution. Empty GO results are handled without failing the significance filter, and session information is recorded for all analyses.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
