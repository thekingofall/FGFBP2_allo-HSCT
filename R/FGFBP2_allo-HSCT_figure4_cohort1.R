# Figure 4A-G & Fig. S4: External Validation Cohort 1 (Salvage-Therapy Bone Marrow)
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed objects from Data/)

suppressPackageStartupMessages({
  library(Seurat)
  library(ComplexHeatmap)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(plot3D)
  library(grid)
})

# --------------------------------------------------------------------------
# Figure 4A: T Cell Sub-Population UMAP
# --------------------------------------------------------------------------
plot_cohort1_umap <- function(Tcell) {
  tcell_cols <- c(
    "#A3CFE8", "#8AC4C1", "#41A6AB", "#246B9A",
    "#CDB4D8", "#EC8EC8", "#764B88", "#A0478D", "#F7B7A3",
    "#F37A6A", "#9DAE55", "#64AE55"
  )
  DimPlot(Tcell, group.by = "Celltype2", label = TRUE, cols = tcell_cols, raster = FALSE)
}

# --------------------------------------------------------------------------
# Figure 4B-C: Treatment-Associated Subset Enrichment (log2 Odds Ratio)
# --------------------------------------------------------------------------
plot_treatment_enrichment <- function(pre_counts, post_counts, cell_types,
                                      pos_col = "#9684C2", neg_col = "#AFA0D4",
                                      plot_title = "Subset enrichment (Post vs. Pre)") {
  res <- lapply(seq_along(cell_types), function(i) {
    a <- pre_counts[i]
    b <- sum(pre_counts) - a
    c_val <- post_counts[i]
    d <- sum(post_counts) - c_val
    ft <- fisher.test(matrix(c(a, b, c_val, d), nrow = 2))
    or_val <- (a / sum(pre_counts)) / (c_val / sum(post_counts))
    data.frame(
      Cell_Type = cell_types[i],
      OR = or_val,
      log2_OR = log2(or_val),
      p_value = ft$p.value
    )
  })
  result_df <- do.call(rbind, res)
  result_df$color <- ifelse(result_df$log2_OR > 0, pos_col, neg_col)
  result_df$significance <- ifelse(
    result_df$p_value < 0.001, "***",
    ifelse(result_df$p_value < 0.01, "**",
           ifelse(result_df$p_value < 0.05, "*", "n.s"))
  )
  result_df$Cell_Type <- factor(result_df$Cell_Type, levels = cell_types, ordered = TRUE)

  ggplot(result_df, aes(x = Cell_Type, y = log2_OR, fill = color)) +
    geom_bar(stat = "identity") +
    geom_text(
      aes(label = significance,
          y = ifelse(log2_OR >= 0, log2_OR - 0.05, log2_OR)),
      vjust = ifelse(result_df$log2_OR >= 0, -0.8, 1.5),
      size = 4
    ) +
    scale_fill_identity() +
    labs(x = NULL, y = "Enrichment\n(log2OR)", title = plot_title) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.text = element_text(size = 10, colour = "black"),
      axis.ticks = element_line(linewidth = 0.5),
      axis.line = element_line(colour = "black", linewidth = 0.5),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5)
    )
}

# --------------------------------------------------------------------------
# Figure 4D & Fig. S4: Effector Marker Dot Plots and TF Activity Heatmap
# --------------------------------------------------------------------------
plot_tf_dotplot <- function(CD8) {
  tf_genes <- c(
    "PRDM1", "EOMES", "RUNX3", "HMGB2", "TBX21", "ZEB2",
    "BCL11B", "NFKB1", "FOXP1", "LEF1", "TCF7"
  )
  DotPlot(CD8, features = tf_genes, group.by = "State", cols = c("#F1EBF2", "#760B8A")) +
    coord_flip() +
    theme(
      axis.text = element_text(size = 8),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9),
      axis.title = element_text(size = 9)
    )
}

plot_effector_marker_dotplot <- function(Teff) {
  eff_genes <- c(
    "TRAV27", "S100B", "FGFBP2", "CD52", "SH3BGRL3", "GZMB", "CX3CR1",
    "FOS", "JUNB", "DUSP1", "JUN", "ZFP36"
  )
  DotPlot(Teff, features = eff_genes, group.by = "Celltype", cols = c("#D1CECE", "#940605")) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 10, angle = 60, vjust = 0.9, hjust = 0.9),
      legend.title = element_text(size = 10)
    )
}

plot_effector_marker_heatmap <- function(Teff) {
  features <- c(
    "TRAV27", "ADGRG1", "S100B", "FGFBP2", "CD52", "SH3BGRL3", "GZMB", "CX3CR1",
    "FOS", "JUNB", "DUSP1", "JUN", "ZFP36"
  )
  avg_exp <- AverageExpression(Teff, features = features,
                               group.by = "Celltype", slot = "data")
  mat <- as.matrix(avg_exp$RNA)
  scaled_mat <- t(scale(t(mat), scale = TRUE, center = TRUE))

  Heatmap(
    scaled_mat,
    name = "Z-score",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_column_names = TRUE,
    show_row_names = TRUE,
    col = colorRampPalette(c("#E8ECE8", "white", "#00691C"))(50),
    border = "white",
    rect_gp = gpar(col = "white", lwd = 1),
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 8, rot = 0)
  )
}

# --------------------------------------------------------------------------
# Figure 4E: Single-Tissue 3D STARTRAC Scatter Plot (CR vs. NR, Pre vs. Post)
# Axes: X = Clonal Expansion Index (expa), Y = Clonal Gini Index (gini),
#       Z = State Transition Index (tran)
# --------------------------------------------------------------------------
plot_cohort1_startrac_3d <- function(data_wide) {
  data_plot <- data_wide[complete.cases(data_wide[, c("expa", "gini", "tran")]), ]

  color_map <- c(
    "CR-Post_Naive" = "#CDB4D8", "CR-Post_Tcm" = "#EC8EC8",
    "CR-Post_Teff"  = "#A0478D", "CR-Post_Tem" = "#764B88",
    "CR-Pre_Naive"  = "#1E88E5", "CR-Pre_Tcm"  = "#5C6BC0",
    "CR-Pre_Teff"   = "#7E57FF", "CR-Pre_Tem"  = "#B39DDB",
    "NR-Post_Naive" = "#FFECB3", "NR-Post_Teff" = "#F57C00", "NR-Post_Tem" = "#FFB74D",
    "NR-Pre_Naive"  = "#66BB6A", "NR-Pre_Teff"  = "#2E7D32", "NR-Pre_Tem"  = "#43A047"
  )
  is_cr <- grepl("^CR", data_plot$majorCluster)
  pch_vec <- ifelse(is_cr, 21, 24)
  col_vec <- color_map[data_plot$majorCluster]

  op <- par(no.readonly = TRUE)
  par(mar = c(5, 6, 4, 8))
  on.exit(par(op))

  scatter3D(
    x = data_plot$expa, y = data_plot$gini, z = data_plot$tran,
    type = "p", pch = pch_vec, cex = 1.8, col = NA, lwd = 0.5,
    bg = col_vec, colkey = FALSE,
    xlab = "\nClonal Expansion Index",
    ylab = "\nClonal Gini Index",
    zlab = "\nState Transition Index",
    cex.lab = 1.0, font.lab = 1, cex.axis = 0.8,
    theta = 140, phi = 18, bty = "u", ticktype = "detailed",
    xlim = c(0, max(data_plot$expa, na.rm = TRUE) * 1.1),
    ylim = c(0, max(data_plot$gini, na.rm = TRUE) * 1.1),
    zlim = c(0, max(data_plot$tran, na.rm = TRUE) * 1.1),
    grid = TRUE, col.grid = "grey85", col.panel = "white",
    mgp = c(4, 1, 0)
  )

  segments3D(
    x0 = data_plot$expa, y0 = data_plot$gini, z0 = rep(0, nrow(data_plot)),
    x1 = data_plot$expa, y1 = data_plot$gini, z1 = data_plot$tran,
    add = TRUE, col = adjustcolor(col_vec, alpha.f = 0.8), lwd = 2
  )
}

# --------------------------------------------------------------------------
# Figure 4F-G: FGFBP2 Expression Split-Violin Plot (CR vs. NR, Pre vs. Post)
# --------------------------------------------------------------------------
plot_fgfbp2_split_violin <- function(Teff) {
  ts <- FetchData(Teff, vars = c("FGFBP2", "condition3"))
  ts$condition3 <- factor(ts$condition3, levels = c("CR-Pre", "CR-Post", "NR-Pre", "NR-Post"))
  ts$Group <- ifelse(grepl("^CR", ts$condition3), "CR", "NR")

  ggplot(ts, aes(x = Group, y = FGFBP2, fill = condition3)) +
    geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.9) +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.15,
                 outlier.shape = NA, alpha = 1) +
    stat_compare_means(
      aes(group = condition3),
      label = "p.signif",
      label.y = max(ts$FGFBP2, na.rm = TRUE) * 1.12,
      size = 5
    ) +
    scale_fill_manual(values = c(
      "CR-Pre" = "#EC8EC8", "CR-Post" = "#9B6EBD",
      "NR-Pre" = "#A3CFE8", "NR-Post" = "#246B9A"
    )) +
    labs(x = NULL, y = "Expression Level", title = "FGFBP2") +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 15),
      axis.title.y = element_text(size = 13, colour = "black"),
      axis.text = element_text(size = 13, colour = "black"),
      legend.title = element_blank(),
      legend.text = element_text(size = 13)
    )
}
