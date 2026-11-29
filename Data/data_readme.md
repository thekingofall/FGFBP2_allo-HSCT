# FGFBP2_allo-HSCT

## Input data for plotting scripts

Place the processed Seurat objects and plot-ready summary tables in this **`Data`** directory before running the figure-plotting scripts in `R/`:

- **Discovery cohort** (`figure1.R`, `figure2.R`, `figure3.R`, `figure5.R`): `PBMC_metadata.csv.gz`, `PBMC_UMAP.csv.gz`, `PBMC_marker_logexpression.csv.gz`, `Tcell_metadata.csv.gz`, `Tcell_marker_logexpression.csv.gz`, `CD8cds_*`, `CD4cds_*`, and the annotated `Tcell` Seurat object.
- **External validation cohorts 1–3** (`figure4_cohort1.R`, `figure4_cohort2.R`, `figure4_cohort3.R`): Corresponding processed validation Seurat objects and plot-ready summary tables (`cohort2_*.tsv`, `cohort3_*.tsv` / `cohort3_*.csv`).

Dataset access details and controlled-access links are provided in the **Data Availability** section of the accompanying manuscript.
