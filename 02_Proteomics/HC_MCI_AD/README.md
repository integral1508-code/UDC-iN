# HC, MCI, and AD proteomic analyses

This directory contains R scripts for comparing protein abundance and pathway enrichment among healthy controls (HC), individuals with mild cognitive impairment (MCI), and individuals with Alzheimer's disease (AD) in directly induced neurons (UDC-iNs). The analyses use one UDC-iN sample per included donor. The original matched AD donor exclusion is retained, leaving 11 AD-derived UDC-iN samples.

## Requirements

R (version 4.1 or later) with the following packages (missing packages are installed by the scripts):

- CRAN: BiocManager, readxl, readr, dplyr, ggplot2, ggrepel, stringr, scales, statmod, and tidyr
- Bioconductor: limma, clusterProfiler, org.Hs.eg.db, and AnnotationDbi (with fgsea as a dependency)

For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Create a `data/` directory in this folder and place the following files in it:

| File | Description |
| --- | --- |
| `20230316_iN_batch_All_ys_Proteins_KM edited(4).xlsx` | TMT scaled protein abundances in the first worksheet other than `metadata`, with protein accessions, gene symbols, and sample-specific abundance columns. The `metadata` worksheet contains sample information. |
| `Proteome_対応表(2).xlsx` | Sample correspondence workbook without a header row; the first three columns contain the sample name, diagnosis, and age, respectively. |

Required metadata columns: `File Name`, `Type`, `ID2`, `Sex`, and `batch`. The diagnosis and age used in the models are obtained from the correspondence workbook. Diagnosis is classified using the text suffixes `HC`, `MCIduetoAD`, and `AD`, irrespective of numeric prefixes; the original cell-type label for UDC-iNs is `iN`.

The original study-specific sample exclusion is implemented using the exact two abundance-column identifiers for a matched AD donor (UDC and UDC-iN), with checks on donor identity, cell type, and diagnosis/age as specified in the original scripts. Preserve the identifiers in the authorized source data when reproducing these analyses.

Sample names must match exactly between the abundance columns, the `File Name` metadata column, and the correspondence workbook for the samples included in each analysis. Preserve the original workbook row order and column names.

The default filenames follow the original analysis scripts. If the same source workbooks are stored under different filenames, specify their paths using the environment variables described below after verifying that the contents match. Input data are not included in this directory. Donor-level metadata should be handled in accordance with applicable ethical and data-sharing requirements.

## Usage

Run the scripts from this directory in the following order:

```sh
Rscript 01_DEP_GO.R
Rscript 02_GSEA_GO.R
Rscript 03_RNA_Splicing_GO_Figure.R
Rscript 04_RNA_Splicing_Top20.R
```

By default, input files are read from `data/`, and each script writes its results to a separate subdirectory of `results/` named after the script (without the `.R` extension).

Override the input or output directory with the environment variables `INPUT_DIR` and `OUTPUT_DIR`, respectively. To use a different filename or path for the proteomics workbook or correspondence workbook, set `PROTEOME_FILE` or `METADATA_FILE`, respectively. Paths are relative to the working directory unless absolute paths are provided. Use a separate output root for each analysis directory.

`01_DEP_GO.R` and `02_GSEA_GO.R` are independent analyses. Both RNA splicing scripts require the results from `02_GSEA_GO.R` and must use the same `OUTPUT_DIR`. The GO figure reads the three significant GO BP tables from `results/02_GSEA_GO/`; the Top20 script reads the AD-versus-HC ranking and its corresponding significant GO BP table, as well as the source workbooks. The Top20 script also accepts `RANKING_FILE` and `GSEA_FILE` overrides; use only matching results from the same GSEA run.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_DEP_GO.R` | Complete positive finite abundances across the selected UDC-iN samples; log2 transformation and removal of zero-variance proteins. Limma (`~ 0 + Dx + Age10 + Sex + Batch`) with independent donors and empirical Bayes moderation (trend = TRUE, robust = FALSE). Contrasts: MCI vs HC, AD vs HC, and AD vs MCI; BH-adjusted P < 0.05 without a fold-change threshold. GO BP over-representation analysis separately for upregulated and downregulated proteins using mapped tested genes as background; at least five input Entrez IDs, gene-set size 10–500, and BH-adjusted P < 0.05; top ten significant terms per direction. | DEP tables, volcano plots, GO tables, GO dot plots, and design/QC tables. |
| `02_GSEA_GO.R` | Complete-case log2 protein abundances and limma with diagnosis, centered age per 10 years, sex, and batch (sex/batch included if represented by multiple levels; rank-deficient designs stop). Preranked GSEA using mean moderated t-statistics per Entrez ID, without significance prefiltering. GO BP gseGO via fgsea, nPermSimple = 10,000, eps = 0, gene-set size 10–500. Global BH correction across tested GO BP terms from all three contrasts; FDR < 0.05. | Ranked gene tables, full and significant GSEA tables, GO dot plots, and shared enrichment summaries. |
| `03_RNA_Splicing_GO_Figure.R` | Visualization of seven predefined negatively enriched RNA splicing-related GO BP terms significant in all three contrasts, using the saved NES and global BH-adjusted P values; no refitting or GSEA rerun. | Plot data and PNG and PDF dot plots. |
| `04_RNA_Splicing_Top20.R` | Union of leading-edge genes from the seven selected negative GO terms in AD vs HC; select the 20 genes with the most negative AD-vs-HC ranking scores, without using MCI for selection. Average log2 abundances across mapped protein entries per gene and donor; fit a diagnosis/age/sex/batch model for adjusted donor values and estimated marginal means, without new differential testing. | Leading-edge and selected gene tables, raw and adjusted donor values, adjusted three-group means, QC, and expression plots. |

Positive log2 fold changes or NES values indicate higher abundance or positive enrichment in the first-named group relative to the second (e.g., AD relative to HC). The GSEA global BH correction differs from the per-contrast correction used for the differential protein abundance analyses. The selected RNA splicing plots are descriptive and do not constitute independent validation.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands, where present, were replaced with portable paths and batch-friendly execution. Session information is recorded for all analyses. Use the original input workbooks and annotation package versions to reproduce the reported results.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
