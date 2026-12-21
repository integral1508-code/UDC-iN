# RNA–protein discordance analyses

This directory contains R scripts used for age-associated transcriptomic analyses and integrated transcriptomic and proteomic analyses in human UDC-iNs and mouse cerebral cortex. Analysis-specific methods, input data requirements, and instructions are provided in the README files within each subdirectory.

## Analyses

- Human UDC-iNs: age-associated RNA-seq analysis in 15 healthy control (HC) donors, paired RNA–protein integration in nine shared HC donors, and preranked enrichment analyses of RNA minus protein age effects.
- Mouse cerebral cortex: reanalysis of published RNA-seq and proteomics data from Li et al. (Orchestrated multi-omic remodeling underlies brain aging, Neuron, 2026; https://doi.org/10.1016/j.neuron.2026.10.030), gene-level RNA–protein discordance, and GO Biological Process GSEA of RNA minus protein log2 fold changes.
- Human versus mouse: comparison of cytosolic ribosomal gene-set summaries and pathway enrichment patterns across human UDC-iNs and mouse cerebral cortex.

## Execution order

1. Generate the proteomics age-model results using `02_Proteomics/Age_dependent/01_Age_DEP_GO.R`.
2. Run the scripts in `UDCiN/`. The 15-donor age-associated RNA-seq analysis is independent of the nine-donor integrated analysis. Run the integrated analysis before its GSEA.
3. Run the scripts in `Mouse/`. These use the same published supplementary workbooks and can be run independently.
4. Run the scripts in `Human_vs_Mouse/` after the relevant human and mouse analyses have finished.

## Code reproducibility

The scripts in this repository have been adapted from the original analysis code used in this study to facilitate broader use and public distribution, with the aim of preserving the original analytical procedures and statistical settings. The original analyses were performed using the source datasets; however, the scripts have not been rerun in their current, generalized form.

Input data and generated results are not included. Follow the input-data instructions and script execution order in each analysis directory, and use the original R and package versions when available.
