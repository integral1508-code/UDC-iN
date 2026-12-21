# NPC vs HC transcriptomic analyses

This directory contains R scripts for comparing Niemann–Pick disease type C (NPC) and healthy control (HC) samples in UDC-iNs and induced pluripotent stem cell-derived induced neurons (iPSC-iNs). The input dataset comprises 26 samples, including all differentiation batches.

## Requirements

R with the following packages (missing packages are installed by the scripts):

- CRAN: BiocManager, readxl, dplyr, tibble, ggplot2, ggrepel, stringr, scales, pheatmap, and statmod
- Bioconductor: DESeq2, edgeR, limma, BiocParallel, clusterProfiler, org.Hs.eg.db, and AnnotationDbi

For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Create a `data/` directory in this folder and place the following files in it:

| File | Description |
| --- | --- |
| `RNAseq_gene_count_matrix_26samples_GEO.csv` | Raw nonnegative integer counts, with a `Gene` column and sample IDs as the remaining column headers. |
| `RNA-seq_Donor information_2.xlsx` | Sample metadata with the columns listed below. |

Required metadata columns: `FASTQ name`, `Donor ID`, `Age`, `Condition`, `Batch`, and `Cell type`. Diagnosis values must be `HC` or `NPC`, and cell types must be `UDC-iN` or `iPSC-iN`. PCA and DEG/GO analyses require exact matching of sample IDs. The DEG heatmap selects UDC-iN samples from the same metadata.

The original scripts used a workbook named `RNA-seq_Donor information_2(1).xlsx`. Rename a copy of that workbook to the default filename above, or specify its original path using `METADATA_FILE`.

Input data are not included in this directory. Donor-level metadata should be handled in accordance with applicable ethical and data-sharing requirements.

## Usage

Run each script independently from this directory:

```sh
Rscript 01_PCA.R
Rscript 02_DEG_GO.R
Rscript 03_DEG_Heatmap.R
```

By default, input files are read from `data/`, and each script writes its results to a separate subdirectory of `results/` (`01_PCA/`, `02_DEG_GO/`, or `03_DEG_Heatmap/`).

Override the input or output directory with the environment variables `INPUT_DIR` and `OUTPUT_DIR`, respectively. To use a different metadata workbook, set `METADATA_FILE` to its path. Paths are relative to the working directory unless absolute paths are provided. Use a separate output root for each analysis directory.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_PCA.R` | Joint PCA of UDC-iNs and iPSC-iNs using all batches; raw counts ≥10 in ≥3 samples across both cell types; DESeq2 size-factor estimation and variance-stabilizing transformation (blind = TRUE); centered, unscaled PCA using all retained nonconstant genes; 95% covariance-based data ellipses by cell type and diagnosis. No batch correction. | Sample metadata, PCA coordinates, label positions, variance, gene list, VST matrix, and PNG figures. |
| `02_DEG_GO.R` | Raw counts ≥10 in ≥3 samples within each cell type; TMM normalization, limma-voom, and empirical Bayes moderation, with donor blocking using duplicateCorrelation where repeated samples exist. Diagnosis-only model (`~ Diagnosis`), without adjustment for age or batch; NPC versus HC; BH-adjusted P < 0.05 and absolute log2 fold change > 1. GO Biological Process over-representation analysis separately for upregulated and downregulated genes using mapped genes with nonmissing adjusted P values as background; at least 5 input Entrez IDs, gene-set size 10–500, and BH-adjusted P < 0.05. | DEG tables, volcano plots, GO tables, top-10 bar and dot plots, sample and donor summaries, and analysis settings. |
| `03_DEG_Heatmap.R` | Independent DEG analysis in UDC-iNs using the same filtering, normalization, and statistical model as the DEG/GO script. Up to 50 significant DEGs selected by ascending adjusted P; TMM log2 CPM (prior count = 2) and gene-wise Z-scores. Rows are ordered by direction of change; Z-score color saturation at ±1.5 is for display only. | DEG tables, selected genes, log2 CPM values and unclipped Z-scores, analysis settings, and PDF and 600-dpi PNG heatmaps. |

Positive log2 fold changes indicate higher expression in NPC relative to HC. Absence of significant DEGs is not evidence of equivalence between diagnostic groups.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands were replaced with portable paths and batch-friendly execution. Empty GO results are handled without failing the significance filter, and the statmod dependency for donor correlation estimation is explicitly installed if missing.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
