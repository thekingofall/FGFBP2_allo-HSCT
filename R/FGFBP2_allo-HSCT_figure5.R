# Figure 5: TCR V(D)J Usage, State-Specific V-J Clonal Connectivity, and CDR3beta Motifs
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed objects from Data/)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(ggalluvial)
  library(ggseqlogo)
})

# --------------------------------------------------------------------------
# Figure 5A: Top V/J Segment Usage Polar Rose Plot
# --------------------------------------------------------------------------
plot_vj_polar_rose <- function(df, segment_col = "TRAJ") {
  df <- df %>% arrange(freq)
  df[[segment_col]] <- factor(df[[segment_col]], levels = df[[segment_col]])

  ggplot(df, aes(x = .data[[segment_col]], y = freq, fill = .data[[segment_col]])) +
    geom_col(width = 0.9, alpha = 0.85, color = "white") +
    coord_polar(start = 0) +
    ylim(-max(df$freq) * 0.4, max(df$freq) * 1.4) +
    geom_text_repel(
      aes(y = freq, label = paste0(.data[[segment_col]], "\n", prop, "%")),
      nudge_y = max(df$freq) * 0.25,
      segment.size = 0.3,
      segment.color = "#C8CECE",
      direction = "y",
      size = 3
    ) +
    scale_fill_brewer(palette = "Set3") +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(1, 1, 1, 1, "cm"))
}

# --------------------------------------------------------------------------
# Figure 5B: Highlighted Effector States on T Cell UMAP
# --------------------------------------------------------------------------
plot_highlighted_effector_umap <- function(Tcell) {
  highlight_cols <- c(
    "S2_CD4_Teff" = "#A52A2A",
    "S3_CD4_Teff" = "#4F7942",
    "S2_CD8_Teff" = "#A0478D",
    "S3_CD8_Teff" = "#FFB300"
  )
  all_levels <- unique(as.character(Tcell$Celltype2))
  pal <- setNames(rep("grey92", length(all_levels)), all_levels)
  pal[names(highlight_cols)] <- highlight_cols

  DimPlot(Tcell, group.by = "Celltype2", cols = pal, raster = FALSE) +
    labs(title = "S2/S3 effector states")
}

# --------------------------------------------------------------------------
# Figure 5C-D: State-Specific Top-10 V-J Alluvial Clonal Sharing
# --------------------------------------------------------------------------
plot_vj_alluvial <- function(seurat_obj,
                             groups = c("S2_CD8_Teff", "CD8_Tex"),
                             chain = c("TRA", "TRB")) {
  chain <- match.arg(chain)
  full_counts <- seurat_obj@meta.data %>%
    group_by(condition3) %>%
    summarise(total = n(), .groups = "drop")

  if (chain == "TRA") {
    plot_df <- seurat_obj@meta.data %>%
      filter(condition3 %in% groups) %>%
      mutate(VJ_pair = str_extract(CTgene, "TRAV[^.]+\\.[^.]+")) %>%
      filter(!is.na(VJ_pair))
    palette_hex <- c(
      "#6E5AB4", "#7D66BD", "#8C72C6", "#9B7ECF", "#AA8AD8",
      "#B996E1", "#C8A2EA", "#D7AEF3", "#E6BAFC", "#F5C6FF"
    )
  } else {
    plot_df <- seurat_obj@meta.data %>%
      filter(condition3 %in% groups) %>%
      mutate(VJ_pair = str_extract(CTgene, "TRBV[0-9A-Z.-]+\\.TRBJ[0-9A-Z.-]+")) %>%
      filter(!is.na(VJ_pair)) %>%
      mutate(VJ_pair = VJ_pair %>%
               str_remove_all("\\.NA") %>%
               str_remove_all("\\.TRBC[12]") %>%
               str_replace_all("\\.", ","))
    palette_hex <- c(
      "#168D6D", "#1A9A78", "#1EA783", "#22B48E", "#26C199",
      "#44CC9F", "#62D7A5", "#80E2AB", "#9EEDB1", "#BCF8B7"
    )
  }

  plot_df <- plot_df %>%
    group_by(condition3, VJ_pair) %>%
    summarise(count = n(), .groups = "drop") %>%
    left_join(full_counts, by = "condition3") %>%
    mutate(proportion = count / total)

  top_10 <- plot_df %>%
    group_by(VJ_pair) %>%
    summarise(sum_p = sum(proportion), .groups = "drop") %>%
    slice_max(sum_p, n = 10) %>%
    pull(VJ_pair)

  final_df <- plot_df %>%
    filter(VJ_pair %in% top_10) %>%
    mutate(VJ_pair = factor(VJ_pair, levels = rev(sort(top_10))))

  ggplot(final_df, aes(x = condition3, y = proportion,
                       stratum = VJ_pair, alluvium = VJ_pair)) +
    geom_stratum(aes(fill = VJ_pair), color = "black", linewidth = 0.3, width = 0.35) +
    geom_alluvium(aes(fill = VJ_pair), alpha = 0.4, width = 0.35) +
    scale_fill_manual(values = rev(palette_hex)) +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_discrete(expand = c(0, 0.5)) +
    labs(x = NULL, y = "Proportion") +
    theme_classic() +
    theme(
      legend.position = "right",
      legend.title = element_blank(),
      legend.text = element_text(size = 9),
      axis.text = element_text(size = 10, color = "black")
    ) +
    guides(fill = guide_legend(reverse = FALSE, ncol = 1))
}

# --------------------------------------------------------------------------
# Figure 5E: CDR3beta Sequence Motif Logo
# --------------------------------------------------------------------------
plot_cdr3_motif <- function(cdr3_seqs, lineage = c("CD8", "CD4")) {
  lineage <- match.arg(lineage)
  cs <- if (lineage == "CD8") {
    make_col_scheme(
      chars = c("R","K","D","E","N","Q", "S","G","H","T","A","P", "Y","V","M","C","L","F","I","W"),
      groups = c(rep("Hydrophilic", 6), rep("Neutral", 6), rep("Hydrophobic", 8)),
      cols = c(rep("#0985D4", 6), rep("#FDB400", 6), rep("#9F4693", 8))
    )
  } else {
    make_col_scheme(
      chars = c("R","K","D","E","N","Q", "S","G","H","T","A","P", "Y","V","M","C","L","F","I","W"),
      groups = c(rep("Hydrophilic", 6), rep("Neutral", 6), rep("Hydrophobic", 8)),
      cols = c(rep("#47773C", 6), rep("#C19B6C", 6), rep("#A52A29", 8))
    )
  }

  ggseqlogo(cdr3_seqs, method = "bits", col_scheme = cs) +
    labs(y = "Bits") +
    theme_classic(base_size = 12)
}
