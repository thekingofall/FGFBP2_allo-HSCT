# Figure 4H & Fig. S5A-D: External Validation Cohort 2 (Day +100 Bone Marrow)
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed plot tables from Data/)

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

pal_dt <- fread("r_environment/global_palette.tsv")
get_pal <- function(pid) {
  sub <- pal_dt[palette_id == pid][order(order)]
  setNames(sub$hex, sub$label)
}

cell_colors <- get_pal("ExternalCohort2_Celltype")

# --------------------------------------------------------------------------
# Figure S5A: Annotated Bone Marrow UMAP
# --------------------------------------------------------------------------
plot_cohort2_umap <- function(seurat_obj) {
  umap <- Embeddings(seurat_obj, "umap")
  df <- data.frame(
    UMAP_1 = umap[, 1],
    UMAP_2 = umap[, 2],
    Celltype = as.character(seurat_obj@meta.data[rownames(umap), "Celltype"]),
    row.names = rownames(umap)
  )
  df$Celltype[df$Celltype %in% c("gdT", "γδ T")] <- "γδT"
  df$Celltype <- factor(df$Celltype, levels = names(cell_colors))

  label_pos <- data.frame(
    Celltype = names(cell_colors),
    label_x = c(
       2.8,  0.5, -3.9,  0.8, -5.2, -5.5, -5.1,  3.0,
       6.4,  8.0,  8.3,  4.0,  5.5,
      -2.1,  4.9,
     -12.1, -8.5,-13.5, -8.3,-10.4,-13.0, -7.1, -7.4,-12.2
    ),
    label_y = c(
      -3.7, -3.1, -1.9,  3.0,  0.3,  2.4,  4.4,  1.7,
      -1.8, -3.3, -5.3, -7.7,  0.0,
       8.1,  9.1,
      -7.5, -9.3, -5.7, -3.7, -3.0, -3.9, -5.3, -7.1,  9.6
    )
  )
  label_pos <- label_pos[label_pos$Celltype %in% df$Celltype, ]
  label_pos$anchor_x <- label_pos$anchor_y <- NA_real_

  for (i in seq_len(nrow(label_pos))) {
    z <- df[df$Celltype == label_pos$Celltype[i], ]
    j <- which.min((z$UMAP_1 - median(z$UMAP_1))^2 + (z$UMAP_2 - median(z$UMAP_2))^2)
    label_pos$anchor_x[i] <- z$UMAP_1[j]
    label_pos$anchor_y[i] <- z$UMAP_2[j]
  }

  ggplot(df, aes(UMAP_1, UMAP_2, colour = Celltype)) +
    geom_point(size = 1.25, alpha = 1, stroke = 0) +
    scale_colour_manual(values = cell_colors, breaks = names(cell_colors),
                        drop = FALSE, name = NULL) +
    geom_segment(
      data = label_pos, inherit.aes = FALSE,
      aes(x = anchor_x, y = anchor_y, xend = label_x, yend = label_y),
      colour = "#555555", linewidth = 0.4
    ) +
    geom_label(
      data = label_pos, inherit.aes = FALSE,
      aes(label_x, label_y, label = Celltype),
      size = 4.6, colour = "black", fill = alpha("white", 0.93),
      label.size = 0, label.padding = unit(0.10, "lines")
    ) +
    coord_equal(xlim = c(-15.5, 10), ylim = c(-11.7, 11.2), clip = "off") +
    theme_void(base_size = 18) +
    theme(
      legend.position = "left",
      legend.text = element_text(size = 14, colour = "black"),
      plot.margin = margin(10, 14, 10, 10),
      plot.background = element_rect(fill = "white", colour = NA)
    ) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 3.5, alpha = 1)))
}

# --------------------------------------------------------------------------
# Figure S5B: Marker-by-Celltype Z-Score Heatmap
# --------------------------------------------------------------------------
plot_cohort2_marker_heatmap <- function(
    heatmap_file = "Data/cohort2_marker_celltype_heatmap.tsv",
    marker_order_file = "Data/cohort2_marker_gene_order.tsv") {
  d <- fread(heatmap_file)
  marker <- fread(marker_order_file)
  ct_order <- names(cell_colors)
  family <- setNames(c(rep("CD8", 8), rep("CD4", 5), "γδT", "MAIT", rep("HSPC", 9)), ct_order)

  wide <- dcast(d, gene ~ Celltype, value.var = "plot_zscore")
  m <- as.matrix(wide[match(marker$gene, wide$gene), ..ct_order])
  rownames(m) <- marker$gene

  top_anno <- HeatmapAnnotation(
    Celltype = ct_order,
    col = list(Celltype = cell_colors),
    show_legend = FALSE,
    show_annotation_name = FALSE,
    simple_anno_size = unit(2.5, "mm")
  )

  Heatmap(
    m,
    name = "Expression\n(z-score)",
    col = colorRamp2(c(-2, 0, 2), c("#326A82", "#FBF9F4", "#B52635")),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = factor(marker$gene_family, levels = unique(marker$gene_family)),
    cluster_row_slices = FALSE,
    row_title = NULL,
    row_gap = unit(1.5, "mm"),
    column_split = factor(family[ct_order], levels = c("CD8", "CD4", "γδT", "MAIT", "HSPC")),
    cluster_column_slices = FALSE,
    column_gap = unit(c(2, 3, 6, 3), "mm"),
    column_title = c("CD8", "CD4", "", "", "HSPC"),
    column_title_gp = gpar(fontsize = 14, fontface = "bold"),
    top_annotation = top_anno,
    row_names_side = "left",
    row_names_gp = gpar(
      fontsize = 12,
      fontface = ifelse(rownames(m) %in% c("FGFBP2", "ADGRG1"), "bold", "plain")
    ),
    column_names_gp = gpar(fontsize = 12),
    column_names_rot = 90,
    rect_gp = gpar(col = "#D8D8D8", lwd = 0.35),
    border = TRUE
  )
}

# --------------------------------------------------------------------------
# Figure S5C: Cross-Cohort Transcriptional Similarity with S2_CD8_Teff
# --------------------------------------------------------------------------
plot_cohort2_similarity <- function(similarity_file = "Data/cohort2_similarity_rankings.tsv") {
  d <- fread(similarity_file)
  d <- d[method == "Centered HVG, markers excluded"][order(rank)]
  d[, celltype := factor(celltype, levels = rev(celltype))]

  ggplot(d, aes(rho, celltype, fill = celltype)) +
    geom_col(width = 0.65, colour = "black", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.3f", rho)), hjust = -0.15, size = 4.2, colour = "black") +
    scale_fill_manual(values = cell_colors, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.16))) +
    labs(x = "Spearman correlation with S2_CD8_Teff", y = NULL) +
    theme_classic(base_size = 15) +
    theme(
      axis.line = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks = element_line(linewidth = 0.7, colour = "black"),
      axis.text = element_text(size = 13, colour = "black")
    )
}

# --------------------------------------------------------------------------
# Figure 4H: CR vs. REL CD8+ Effector Patient-Level Clustered Heatmap
# --------------------------------------------------------------------------
plot_cohort2_cr_rel_heatmap <- function(
    zscore_file = "Data/cohort2_effector_cr_rel_zscores.tsv",
    patient_file = "Data/cohort2_patient_annotation.tsv") {
  d <- fread(zscore_file)
  z <- as.matrix(d[, -1, with = FALSE])
  rownames(z) <- d$gene

  patients <- fread(patient_file)
  patients <- patients[match(colnames(z), orig)]

  genes_CR <- c("KLRG1", "HLA-DRB5", "IKZF1", "GZMH", "CX3CR1", "ZNF683", "FGFBP2", "KLRD1", "TRGC2")
  genes_REL <- c("CXCR4", "DUSP2", "NR4A2", "TNFAIP3", "FTH1", "IFI6", "CD27")

  left_mark <- rowAnnotation(
    Genes = anno_mark(
      at = match(genes_REL, rownames(z)),
      labels = genes_REL, side = "left",
      labels_gp = gpar(fontsize = 12),
      link_gp = gpar(col = "black", lwd = 1),
      padding = unit(0.15, "mm")
    ),
    show_annotation_name = FALSE
  )
  right_mark <- rowAnnotation(
    Genes = anno_mark(
      at = match(genes_CR, rownames(z)),
      labels = genes_CR, side = "right",
      labels_gp = gpar(fontsize = 12),
      link_gp = gpar(col = "black", lwd = 1),
      padding = unit(0.15, "mm")
    ),
    show_annotation_name = FALSE
  )

  outcome_cols <- get_pal("ExternalCohort2_Outcome")
  top_anno <- HeatmapAnnotation(
    Group = factor(patients$group, levels = c("REL", "CR")),
    col = list(Group = outcome_cols),
    show_annotation_name = FALSE,
    simple_anno_size = unit(2, "mm"),
    annotation_legend_param = list(Group = list(title = "Outcome", direction = "horizontal", nrow = 1))
  )

  patient_tree <- as.dendrogram(hclust(dist(t(z)), method = "complete"))
  patient_tree <- reorder(patient_tree, wts = ifelse(patients$group == "REL", 0, 1), agglo.FUN = mean)

  Heatmap(
    z,
    name = "Z-score",
    col = colorRamp2(c(-2, 0, 2), c("#5C53B6", "#F7F7F7", "#F16643")),
    cluster_rows = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_method_rows = "complete",
    cluster_columns = patient_tree,
    column_dend_reorder = FALSE,
    show_row_names = FALSE,
    show_row_dend = FALSE,
    column_names_side = "top",
    column_names_rot = 90,
    column_names_gp = gpar(fontsize = 12),
    column_dend_height = unit(8, "mm"),
    top_annotation = top_anno,
    left_annotation = left_mark,
    right_annotation = right_mark,
    rect_gp = gpar(col = NA),
    border = FALSE,
    width = unit(65, "mm"),
    height = unit(45, "mm"),
    heatmap_legend_param = list(at = c(-2, -1, 0, 1, 2), legend_width = unit(45, "mm"),
                                direction = "horizontal")
  )
}
