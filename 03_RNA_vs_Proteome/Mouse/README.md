# Mouse cerebral cortex RNA–protein discordance analyses

This directory contains R scripts for reanalyzing published RNA-seq and proteomic data from mouse cerebral cortex at 3, 12, and 24 months of age (Li et al.). The scripts use published log2 fold changes and adjusted P values, rather than refitting the original mouse models.

## Requirements

R with the following packages (missing packages are installed by the scripts):

- CRAN: BiocManager, readxl, dplyr, and ggplot2
- Bioconductor: org.Mm.eg.db, AnnotationDbi, GO.db, fgsea, and BiocParallel

For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Create a `data/` directory in this folder and place the following files in it:

| File | Description |
| --- | --- |
| `1-s2.0-S0896627326008263-mmc3.xlsx` | Published proteomic results (Supplementary Table S2 of Li et al.). |
| `1-s2.0-S0896627326008263-mmc7.xlsx` | Published RNA-seq results (Supplementary Table S6 of Li et al.). |

Each workbook contains three relevant worksheets: `Proteomics (12M vs 3M)`, `Proteomics (24M vs 3M)`, and `Proteomics (24M vs 12M)` in the proteomic workbook, and the corresponding `RNA-seq (...)` worksheets in the RNA-seq workbook. Required proteomic columns: `UniProtID`, `gene symbol`, `logFC`, and `adj.P.Val`. Required RNA-seq columns: `Gene`, `logFC`, and `adj.P.Val`.

Use the original published supplementary workbooks. Input data are not included in this directory. If downloaded filenames include a numbered suffix, specify the corresponding workbook explicitly rather than choosing the newest file automatically.

## Usage

Run each script independently from this directory:

```sh
Rscript 01_RNA_Protein_Discordance.R
Rscript 02_Delta_LogFC_GSEA.R
```

By default, input files are read from `data/`, and each script writes its results to a separate subdirectory of `results/` named after the script (without the `.R` extension).

Override the input or output directory with the environment variables `INPUT_DIR` and `OUTPUT_DIR`, respectively. Paths are relative to the working directory unless absolute paths are provided. Use a separate output root for each analysis directory.

To use workbooks with different filenames, set `PROTEOME_FILE` and `RNA_FILE` to their paths. Both scripts use the same source workbooks and repeat the original matching procedure independently.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_RNA_Protein_Discordance.R` | For each of the 12M vs 3M, 24M vs 3M, and 24M vs 12M comparisons, map RNA gene symbols and protein UniProt IDs to Entrez IDs using org.Mm.eg.db. Exclude ambiguous or conflicting mappings, all duplicated mapped gene IDs, and nonfinite log2 fold changes. Retain all uniquely matched genes regardless of statistical significance. Primary ribosomal gene set: GO CC GO:0022625 and GO:0022627 (GOALL); Rpl/Rps-restricted gene set is a sensitivity analysis. Descriptive simple linear regression across all matched genes, paired effects, and directional counts. | Matched and excluded genes, ranked tables, GO gene-set annotations, gene-set summaries, scatter and paired plots, and discordant gene tables. |
| `02_Delta_LogFC_GSEA.R` | Repeat the identical mapping and matching criteria. Rank each comparison by RNA minus protein log2 fold change. GO BP gene sets are obtained from propagated GOALL annotations and restricted to the matched universe. fgseaMultilevel, nPermSimple = 10,000, eps = 0, gseaParam = 1, standard score type, gene-set size 10–500, serial execution, and seed = 123. BH-adjusted P values (padj) are evaluated separately for each comparison, with padj < 0.05. | Ranked genes, per-comparison GO BP GSEA tables (all and significant terms), combined GSEA tables, and summaries. |

Positive log2 fold changes indicate higher abundance in the older age group. Positive RNA-minus-protein differences indicate that RNA-level changes are more positive than protein-level changes. These log2 fold changes are contrasts between discrete mouse age groups, not per-decade slopes.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands, where present, were replaced with portable paths and batch-friendly execution. Session information is recorded for all analyses. Use the original input datasets and annotation package versions to reproduce the reported results.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
