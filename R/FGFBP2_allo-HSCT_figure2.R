# Figure 2: T Cell Sub-Populations, Functional Remodeling, TF Activity, and TCR Diversity
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed objects from Data/)

suppressPackageStartupMessages({
  library(Seurat)
  library(scRepertoire)
  library(ComplexHeatmap)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(scales)
  library(grid)
})

# --------------------------------------------------------------------------
# Shared palette and theme
# --------------------------------------------------------------------------
pal_dt <- fread("r_environment/global_palette.tsv")
get_pal <- function(pid) {
  sub <- pal_dt[palette_id == pid][order(order)]
  setNames(sub$hex, sub$label)
}

t_cols <- get_pal("Primary_Tcell")
tp_cols <- get_pal("Primary_Timepoint")
names(tp_cols)[names(tp_cols) == "Pre-HSCT"] <- "Pre"
stage_order <- c("Pre", "HD", "Post-1M", "Post-3M", "Post-6M")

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
# Load pre-processed T cell tables and Seurat object
# --------------------------------------------------------------------------
meta <- fread("Data/Tcell_metadata.csv.gz")
expr <- fread("Data/Tcell_marker_logexpression.csv.gz")
meta[, Celltype := factor(Celltype, levels = names(t_cols))]
meta[, condition := factor(condition, levels = stage_order)]

# --------------------------------------------------------------------------
# Figure 2A: T Cell Sub-Population UMAP
# --------------------------------------------------------------------------
set.seed(2026)
m_plot <- meta[sample(.N)]

p_fig2a <- ggplot(m_plot, aes(UMAP_1, UMAP_2, colour = Celltype)) +
  geom_point(size = 0.18, alpha = 0.8, stroke = 0) +
  scale_colour_manual(values = t_cols, name = "T cell subset") +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 3, alpha = 1))) +
  labs(x = "UMAP 1", y = "UMAP 2", title = "T cell sub-populations") +
  theme_paper()

# --------------------------------------------------------------------------
# Figure 2B: Canonical T Cell Marker Dot Plot
# --------------------------------------------------------------------------
t_markers <- c(
  "CD3D", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "TCF7", "SELL", "FOXP3", "IL2RA",
  "GZMK", "GNLY", "PRF1", "GZMH", "GZMB", "FGFBP2", "ADGRG1", "LAG3", "TIGIT", "PDCD1",
  "ZNF683", "KLRB1", "SLC4A10", "TRDC", "TRGC1", "TRGC2", "MKI67", "TOP2A"
)
t_markers <- intersect(t_markers, names(expr))

ex_t <- merge(meta[, .(cell_id, Celltype)], expr[, c("cell_id", t_markers), with = FALSE],
              by = "cell_id", sort = FALSE)
long_t <- melt(ex_t, id.vars = c("cell_id", "Celltype"),
               variable.name = "Gene", value.name = "Expr")
dot_t <- long_t[, .(avg_exp = mean(Expr), pct_exp = mean(Expr > 0) * 100), by = .(Celltype, Gene)]
dot_t[, scaled_exp := as.numeric(scale(avg_exp)), by = Gene]
dot_t[, Celltype := factor(Celltype, levels = rev(names(t_cols)))]
dot_t[, Gene := factor(Gene, levels = t_markers)]

p_fig2b <- ggplot(dot_t, aes(Gene, Celltype, size = pct_exp, colour = scaled_exp)) +
  geom_point() +
  scale_size_area(max_size = 5, limits = c(0, 100), name = "Expressed (%)") +
  scale_colour_gradient2(low = "#326A82", mid = "#F7F7F7", high = "#B52635",
                         midpoint = 0, limits = c(-2, 2), oob = squish, name = "Scaled avg.") +
  labs(x = NULL, y = NULL, title = "Lineage and functional markers across T cell subsets") +
  theme_paper(11) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1),
        legend.position = "bottom")

# --------------------------------------------------------------------------
# Figure 2C: Longitudinal T Cell Subset Composition (Stacked Area)
# --------------------------------------------------------------------------
stage_area <- c("HD", "Pre", "Post-1M", "Post-3M", "Post-6M")
comp <- meta[, .N, by = .(condition, Celltype)]
comp[, condition := factor(condition, levels = stage_area)]
comp[, prop := N / sum(N) * 100, by = condition]
comp[, stage_x := as.integer(condition)]

p_fig2c <- ggplot(comp, aes(stage_x, prop, fill = Celltype)) +
  geom_area(colour = "white", linewidth = 0.35) +
  scale_fill_manual(values = t_cols, name = "T cell subset") +
  scale_x_continuous(breaks = seq_along(stage_area), labels = stage_area,
                     expand = c(0.01, 0.01)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Proportion (%)", title = "Temporal dynamics of T cell subset composition") +
  theme_paper()

# --------------------------------------------------------------------------
# Figure 2D: Functional Module Scores Across Transplant Stages
# --------------------------------------------------------------------------
score_cols <- intersect(c("activation1", "cytotoxicity1", "texterm1", "TCRsign1", "cycle1"),
                        names(meta))
score_labels <- c(
  activation1 = "Activation",
  cytotoxicity1 = "Cytotoxicity",
  texterm1 = "Terminal exhaustion",
  TCRsign1 = "TCR signaling",
  cycle1 = "Proliferation"
)

sc_long <- melt(meta[, c("condition", score_cols), with = FALSE], id.vars = "condition",
                variable.name = "Program", value.name = "Score")
sc_long[, Program := factor(score_labels[as.character(Program)],
                            levels = unname(score_labels[score_cols]))]

p_fig2d <- ggplot(sc_long, aes(condition, Score, fill = condition)) +
  geom_violin(scale = "width", colour = "black", linewidth = 0.4, trim = TRUE) +
  geom_boxplot(width = 0.14, outlier.shape = NA, colour = "black", fill = "white", linewidth = 0.35) +
  facet_wrap(~Program, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = tp_cols, name = "Stage") +
  labs(x = NULL, y = "Module score", title = "Functional module scores across transplant stages") +
  theme_paper(11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "none")

# --------------------------------------------------------------------------
# Figure 2E-F: TCR Clonal Diversity and Clonal Overlap (from annotated Tcell.rds)
# --------------------------------------------------------------------------
plot_tcr_diversity <- function(Tcell) {
  div_df <- clonalDiversity(Tcell, split.by = "condition", cloneCall = "CTaa",
                            n.boots = 100, exportTable = TRUE)
  div_df$Group <- factor(div_df$Group, levels = stage_order)

  div_long <- div_df %>%
    pivot_longer(cols = c(Shannon, Inv.Simpson, Chao, ACE, Inv.Pielou),
                 names_to = "Index", values_to = "Value") %>%
    mutate(Index = factor(Index, levels = c("Shannon", "Inv.Simpson", "Chao", "ACE", "Inv.Pielou")))

  ggplot(div_long, aes(x = Group, y = Value, color = Group)) +
    geom_point(size = 3.5) +
    geom_line(aes(group = 1), linewidth = 0.9) +
    facet_wrap(~Index, scales = "free_y", ncol = 5) +
    scale_color_manual(values = tp_cols) +
    labs(title = "T cell clonal diversity", y = "Index score", x = NULL) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(size = 10, face = "bold"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5)
    )
}

plot_tcr_overlap <- function(Tcell, group_col = "Celltype") {
  clonalOverlap(Tcell, split.by = group_col, cloneCall = "CTaa", method = "overlap") +
    scale_fill_gradient(low = "#0269DD", high = "#F43A3A", na.value = "white") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          plot.title = element_text(hjust = 0.5))
}

# --------------------------------------------------------------------------
# Figure 2G: Transcription Factor Activity Heatmap (ViperTF assay)
# --------------------------------------------------------------------------
plot_tf_activity_heatmap <- function(Tcell) {
  DefaultAssay(Tcell) <- "ViperTF"
  tf_features <- c(
    "TCF7", "LEF1", "BACH2", "ETS1", "FOXP1", "BCL11B", "HMGA1",
    "ENO1", "XBP1", "LITAF", "TBX21", "HMGB2", "DRAP1",
    "RUNX3", "EOMES", "RORA", "KLF6", "ZEB2", "CNBP"
  )
  avg_tf <- AverageExpression(Tcell, features = tf_features,
                              group.by = "condition", slot = "data")
  mat <- as.matrix(avg_tf$ViperTF)
  scaled_mat <- t(scale(t(mat), scale = TRUE, center = TRUE))

  top_anno <- HeatmapAnnotation(
    Stage = colnames(scaled_mat),
    border = TRUE,
    show_annotation_name = FALSE,
    gp = gpar(col = "black"),
    col = list(Stage = tp_cols[colnames(scaled_mat)])
  )

  Heatmap(
    scaled_mat,
    name = "TF activity",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    column_title = "TF activity",
    col = colorRampPalette(c("#4865A9", "#F3E1BD", "#EF8A43"))(50),
    border = "white",
    rect_gp = gpar(col = "white", lwd = 1),
    row_names_gp = gpar(fontsize = 9),
    top_annotation = top_anno
  )
}
