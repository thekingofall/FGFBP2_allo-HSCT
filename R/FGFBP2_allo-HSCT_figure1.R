# Figure 1: Integrated PBMC Landscape and Longitudinal Immune Remodeling
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed objects from Data/)

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(scales)
})

# --------------------------------------------------------------------------
# Shared palette and theme
# --------------------------------------------------------------------------
pal_dt <- fread("r_environment/global_palette.tsv")
get_pal <- function(pid) {
  sub <- pal_dt[palette_id == pid][order(order)]
  setNames(sub$hex, sub$label)
}

pbmc_cols <- get_pal("Primary_PBMC")
stage_order <- c("HD", "Pre-HSCT", "Post-1M", "Post-3M", "Post-6M")

theme_paper <- function(base_size = 13) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.7),
      axis.ticks = element_line(colour = "black", linewidth = 0.6),
      axis.text = element_text(colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.key.size = unit(4.5, "mm"),
      plot.margin = margin(8, 10, 8, 8)
    )
}

# --------------------------------------------------------------------------
# Load pre-processed PBMC plot inputs
# --------------------------------------------------------------------------
meta <- fread("Data/PBMC_metadata.csv.gz")
umap <- fread("Data/PBMC_UMAP.csv.gz")
expr <- fread("Data/PBMC_marker_logexpression.csv.gz")

df <- merge(meta[, .(cell_id, Celltype, condition)], umap, by = "cell_id", sort = FALSE)
df[, Celltype := factor(Celltype, levels = names(pbmc_cols))]
df[, condition := factor(condition, levels = stage_order)]

# --------------------------------------------------------------------------
# Figure 1B: Integrated PBMC UMAP
# --------------------------------------------------------------------------
set.seed(2026)
df_plot <- df[sample(.N)]

p_fig1b <- ggplot(df_plot, aes(UMAP_1, UMAP_2, colour = Celltype)) +
  geom_point(size = 0.15, alpha = 0.75, stroke = 0) +
  scale_colour_manual(values = pbmc_cols, name = "Lineage") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "UMAP 1", y = "UMAP 2", title = "Integrated PBMC landscape") +
  theme_paper()

# --------------------------------------------------------------------------
# Figure 1C: Canonical PBMC Lineage Marker Dot Plot
# --------------------------------------------------------------------------
pbmc_markers <- c(
  "CD34", "SPINK2", "PROM1",
  "CD3E", "CD3D", "CD3G",
  "GNLY", "NKG7", "CX3CR1",
  "CD79A", "CD19", "MS4A1",
  "CD14", "VCAN", "LYZ",
  "FCGR3B", "CMTM2", "S100A8",
  "CD1C", "FCER1A", "ENHO",
  "IL3RA", "CLEC4C", "JCHAIN",
  "PPBP", "PF4", "GP9"
)
pbmc_markers <- intersect(pbmc_markers, names(expr))

ex_m <- merge(meta[, .(cell_id, Celltype)], expr[, c("cell_id", pbmc_markers), with = FALSE],
              by = "cell_id", sort = FALSE)
long_m <- melt(ex_m, id.vars = c("cell_id", "Celltype"),
               variable.name = "Gene", value.name = "Expr")
dot_m <- long_m[, .(avg_exp = mean(Expr), pct_exp = mean(Expr > 0) * 100), by = .(Celltype, Gene)]
dot_m[, scaled_exp := as.numeric(scale(avg_exp)), by = Gene]
dot_m[, Celltype := factor(Celltype, levels = rev(names(pbmc_cols)))]
dot_m[, Gene := factor(Gene, levels = pbmc_markers)]

p_fig1c <- ggplot(dot_m, aes(Gene, Celltype, size = pct_exp, colour = scaled_exp)) +
  geom_point() +
  scale_size_area(max_size = 5.5, limits = c(0, 100), name = "Expressed (%)") +
  scale_colour_gradient2(low = "#326A82", mid = "#F7F7F7", high = "#B52635",
                         midpoint = 0, limits = c(-2, 2), oob = squish, name = "Scaled avg.") +
  labs(x = NULL, y = NULL, title = "Canonical PBMC lineage markers") +
  theme_paper(11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
        legend.position = "bottom")

# --------------------------------------------------------------------------
# Figure 1D: Longitudinal Immune Lineage Composition (Stacked Area)
# --------------------------------------------------------------------------
comp <- df[, .N, by = .(condition, Celltype)]
comp[, prop := N / sum(N) * 100, by = condition]
comp[, stage_x := as.integer(condition)]

p_fig1d <- ggplot(comp, aes(stage_x, prop, fill = Celltype)) +
  geom_area(colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = pbmc_cols, name = "Lineage") +
  scale_x_continuous(breaks = seq_along(stage_order), labels = stage_order,
                     expand = c(0.01, 0.01)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Proportion (%)", title = "Longitudinal immune lineage composition") +
  theme_paper()

# --------------------------------------------------------------------------
# Figure 1E: Stage-Stratified PBMC 2D UMAP Density
# --------------------------------------------------------------------------
p_fig1e <- ggplot(df_plot, aes(UMAP_1, UMAP_2)) +
  stat_density_2d(aes(fill = after_stat(ndensity)), geom = "raster", contour = FALSE) +
  scale_fill_distiller(palette = "Blues", direction = 1, name = "Relative\ndensity") +
  facet_wrap(~condition, nrow = 1) +
  labs(x = "UMAP 1", y = "UMAP 2", title = "PBMC density redistribution across sampling stages") +
  theme_paper(11) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6))
