# Human–mouse RNA–protein discordance comparison

This directory contains R scripts for comparing age-associated RNA–protein discordance in human UDC-iNs and published mouse cerebral cortex datasets. The scripts use the saved results from the human and mouse analyses, without refitting statistical models, modifying the matched gene sets, or recalculating GSEA.

## Requirements

R with ggplot2 installed (installed by the figure scripts if missing). The pathway overlap table script uses base R only. For exact reproduction, use the R and package versions from the original analyses, where available. Each script records its R session information in `R_SessionInfo.txt`.

## Input data

Run the relevant scripts in the sibling `UDCiN/` and `Mouse/` directories. The comparison scripts read their generated files directly:

| File relative to this analysis directory | Description |
| --- | --- |
| `../UDCiN/results/02_RNA_Protein_Discordance/Gene_Set_Summary.csv` | Human age-associated gene-set summary. |
| `../Mouse/results/01_RNA_Protein_Discordance/Gene_Set_Summary.csv` | Mouse gene-set summaries for the three age-group comparisons. |
| `../UDCiN/results/03_Delta_Slope_GSEA/GO_BP_FDR005.csv` | Significant human GO BP GSEA terms. |
| `../Mouse/results/02_Delta_LogFC_GSEA/12M_vs_3M_GO_BP_FDR005.csv` | Significant mouse GO BP GSEA terms, 12M vs 3M. |
| `../Mouse/results/02_Delta_LogFC_GSEA/24M_vs_3M_GO_BP_FDR005.csv` | Significant mouse GO BP GSEA terms, 24M vs 3M. |
| `../Mouse/results/02_Delta_LogFC_GSEA/24M_vs_12M_GO_BP_FDR005.csv` | Significant mouse GO BP GSEA terms, 24M vs 12M. |

The ribosomal comparison script uses gene-set summaries and selects the primary `Ribosomal` GO Cellular Component group from both datasets, without restricting the gene set to RPL/RPS symbols. The GO BP comparison scripts use the four significant GSEA tables, with columns `pathway`, `Description`, `NES`, and `padj`. Use the corresponding results from the same human and mouse analyses. Input data and upstream results are not included.

## Usage

Run each script independently from this directory after the corresponding upstream analyses are complete:

```sh
Rscript 01_Ribosomal_Mean_Donut.R
Rscript 02_GO_BP_Overlap.R
Rscript 03_GO_BP_Dotplot_Venn.R
```

Each script writes its results to a separate subdirectory of `results/` named after the script (without the `.R` extension). Override the output directory using `OUTPUT_DIR`. If upstream result directories differ from the default paths above, set `HUMAN_RESULTS_DIR` and `MOUSE_RESULTS_DIR` to the corresponding result roots (the directories containing the numbered script-specific output directories). Paths are relative to the working directory unless absolute paths are provided.

## Analysis overview

| Script | Methods | Outputs |
| --- | --- | --- |
| `01_Ribosomal_Mean_Donut.R` | Compare mean RNA and protein effects in the GO CC-defined cytosolic ribosomal gene set, together with counts and percentages of genes in the four directional categories and the category for either effect equal to zero. The central donut percentage represents genes with increased RNA and decreased protein abundance. No reanalysis or reselection. | Mean bar plot, per-comparison and combined donut plots, and source data. |
| `02_GO_BP_Overlap.R` | Compare significant GO BP terms (finite NES and BH-adjusted P < 0.05) by GO identifier and NES direction. Pairwise human–mouse comparisons and a comparison across all four datasets; retain concordant positive, concordant negative, opposite-direction, and other patterns separately. | Direction-specific tables, shared pathways, full wide-format tables, and summary counts. |
| `03_GO_BP_Dotplot_Venn.R` | Visualize the significant GO BP overlap. Dot size represents absolute NES, color represents signed −log10(adjusted P), and the number beside each dot represents NES. Summarize shared pathways and mouse-reference coverage, with Venn diagrams by NES direction. No new enrichment tests; schematic circles are not area proportional. | Shared-pathway and concordant-pathway dot plots, counts, coverage plots, direction-specific and combined Venn diagrams, and source data. |

RNA–protein mean effects in human UDC-iNs are log2 changes per 10 years, whereas mouse effects are log2 fold changes between age groups. The comparisons are descriptive, not formal tests of cross-species equality. GO BP terms are matched by GO identifier and NES direction, not by orthologous gene membership. Significant pathways are defined within the human GO BP collection and within each mouse comparison, using their original adjusted P values.

## Reproducibility notes

The scripts have been adapted from the original analysis code for public distribution, with the aim of preserving the original analytical procedures, statistical settings, and plotting parameters. Local desktop paths and automatic macOS opening commands, where present, were replaced with portable paths and batch-friendly execution. Session information is recorded for all analyses. Use the original input datasets and annotation package versions to reproduce the reported results.

The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.
