# FGFBP2_allo-HSCT

## Overview

This repository contains R plotting scripts to reproduce the main figures from *"Longitudinal single-cell and TCR profiling after allogeneic hematopoietic stem cell transplantation delineates divergent CD8+ effector trajectories, including an FGFBP2-marked state"*.

## Code organization

All figure-plotting scripts are organized by figure inside the **`R`** directory:

- `R/FGFBP2_allo-HSCT_figure1.R` — Integrated PBMC UMAP, canonical lineage marker dot plot, longitudinal immune lineage stacked area plot, and stage-stratified 2D UMAP density plots.
- `R/FGFBP2_allo-HSCT_figure2.R` — T cell sub-population UMAP, canonical marker dot plot, temporal composition, functional module score violin/box plots, TCR clonal diversity/overlap, and TF activity heatmap.
- `R/FGFBP2_allo-HSCT_figure3.R` — CD8+ and CD4+ pseudotime trajectory visualizations, state/stage composition bar charts, pseudotime density plots, and single-tissue 3D `STARTRAC` plots (`Clonal Expansion Index`, `Clonal Gini Index`, and `State Transition Index`).
- `R/FGFBP2_allo-HSCT_figure4_cohort1.R` — External validation cohort 1 T cell UMAP, enrichment bar plots, marker dot plots/heatmaps, 3D `STARTRAC` plots, and `FGFBP2` split-violin plots.
- `R/FGFBP2_allo-HSCT_figure4_cohort2.R` — External validation cohort 2 annotated UMAP, marker z-score heatmap, cross-cohort `S2_CD8_Teff` transcriptional similarity ranking, and CR vs. REL patient-level clustered heatmap.
- `R/FGFBP2_allo-HSCT_figure4_cohort3.R` — External validation cohort 3 CD8+ UMAP, canonical marker dot plot, longitudinal `FGFBP2`/`ADGRG1` CR vs. REL z-score plots, and donor–recipient pair trajectories.
- `R/FGFBP2_allo-HSCT_figure5.R` — TCR V(D)J polar rose plot, state-highlighted effector UMAP, Top-10 TRA/TRB V-J alluvial diagrams, and CDR3β sequence motif logos.

## Reproducibility

Figures were generated in R (v4.1.0+ / v4.3.x). Package versions and the color palette registry used across figures are recorded under the **`r_environment`** directory (`r_environment/R_sessionInfo.txt` and `r_environment/global_palette.tsv`).

## Input data

To run the plotting scripts in this repository, place the processed Seurat objects and plot-ready summary tables (dataset access details are provided in the manuscript Data Availability section) into the **`Data`** directory. See `Data/data_readme.md` for expected input filenames.
