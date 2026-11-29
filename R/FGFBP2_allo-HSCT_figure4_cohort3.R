# Figure 4I & Fig. S5E-G: External Validation Cohort 3 (Longitudinal Donor-Recipient)
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed plot tables from Data/)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(scales)
})

pal_dt <- fread("r_environment/global_palette.tsv")
get_pal <- function(pid) {
  sub <- pal_dt[palette_id == pid][order(order)]
  setNames(sub$hex, sub$label)
}

cd8_cols <- get_pal("ExternalCohort3_CD8")
pair_cols <- get_pal("ExternalCohort3_Pair")
outcome_cols <- get_pal("ExternalCohort3_Outcome")
labels_clean <- function(x) gsub(" \\(review\\)", "", x)

theme_cohort3 <- function(base_size = 16) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.line = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks = element_line(linewidth = 0.7, colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.margin = margin(10, 12, 10, 10)
    )
}

# --------------------------------------------------------------------------
# Figure S5E: CD8+ T Cell Sub-Population UMAP
# --------------------------------------------------------------------------
plot_cohort3_umap <- function(umap_file = "Data/cohort3_CD8_UMAP_annotated.tsv") {
  d <- fread(umap_file)
  type_order <- names(cd8_cols)
  d[, Celltype := factor(Celltype, levels = type_order)]
  set.seed(2026)
  d <- d[sample(.N)]

  lab <- d[, {
    mx <- median(UMAP_1)
    my <- median(UMAP_2)
    i <- which.min((UMAP_1 - mx)^2 + (UMAP_2 - my)^2)
    .(UMAP_1 = UMAP_1[i], UMAP_2 = UMAP_2[i], cells = .N)
  }, by = Celltype]
  lab[, label := labels_clean(as.character(Celltype))]

  ggplot(d, aes(UMAP_1, UMAP_2, colour = Celltype)) +
    geom_point(size = 0.25, alpha = 0.8, shape = 16) +
    geom_label_repel(
      data = lab[cells >= 500], aes(label = label),
      size = 4.4, colour = "black", fill = "white",
      label.size = 0.25, box.padding = 0.45, point.padding = 0.1,
      min.segment.length = 0, seed = 2026, max.overlaps = Inf, show.legend = FALSE
    ) +
    scale_colour_manual(values = cd8_cols, labels = labels_clean, name = NULL) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_cohort3() +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
}

# --------------------------------------------------------------------------
# Figure S5F: CD8+ Canonical Marker Dot Plot
# --------------------------------------------------------------------------
plot_cohort3_marker_dotplot <- function(dot_file = "Data/cohort3_CD8_marker_dotplot.tsv") {
  dot <- fread(dot_file)
  gene_order <- c(
    "CD3D", "CD8A", "CD4", "CCR7", "TCF7", "LEF1", "IL7R", "GZMK", "CCL5",
    "FGFBP2", "GZMB", "GZMH", "ZNF683", "MKI67", "TOP2A", "PDCD1", "LAG3",
    "TOX", "KLRB1", "SLC4A10", "TRDC", "TRGC2", "FCER1G"
  )
  dot[, `:=`(
    gene = factor(gene, levels = gene_order),
    Celltype = factor(Celltype, levels = rev(names(cd8_cols)))
  )]

  ggplot(dot, aes(gene, Celltype, size = percent_detected, colour = scaled_expression)) +
    geom_point() +
    scale_size_area(max_size = 5, limits = c(0, 100), breaks = c(25, 50, 75, 100),
                    name = "Detected (%)") +
    scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                           midpoint = 0, limits = c(-2, 2), oob = squish,
                           name = "Scaled expression") +
    scale_y_discrete(labels = labels_clean) +
    labs(x = NULL, y = NULL) +
    theme_cohort3(14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "bottom"
    )
}

# --------------------------------------------------------------------------
# Figure 4I: Longitudinal FGFBP2 / ADGRG1 Z-Score Trajectories (CR vs. REL)
# --------------------------------------------------------------------------
plot_cohort3_cr_rel_zscore <- function(expr_file = "Data/cohort3_sample_Teff_expression.csv",
                                       gene_symbol = c("FGFBP2", "ADGRG1")) {
  gene_symbol <- match.arg(gene_symbol)
  d <- read.csv(expr_file, stringsAsFactors = FALSE)
  d$timepoint <- factor(d$timepoint, levels = c("Pre_GCSF", "Post_GCSF", "D90", "D180"))
  d$x <- as.integer(d$timepoint)
  d$Pair <- factor(d$Pair, levels = LETTERS[1:5])
  d$outcome <- factor(d$outcome, levels = c("CR", "REL"))
  d$z_score <- ave(d$mean_log_expression, d$gene, FUN = function(v) (v - mean(v)) / sd(v))

  offsets <- c(A = -0.10, B = -0.035, C = 0.035, D = 0, E = 0.10)
  d$x_point <- d$x + offsets[as.character(d$Pair)]
  summary_data <- aggregate(z_score ~ gene + outcome + x, d, mean)

  points_df <- subset(d, gene == gene_symbol)
  means_df <- subset(summary_data, gene == gene_symbol)

  ggplot() +
    geom_line(data = means_df, aes(x = x, y = z_score, color = outcome, group = outcome),
              linewidth = 1.15) +
    geom_point(data = points_df, aes(x = x_point, y = z_score, color = outcome, shape = Pair),
               size = 3.3, stroke = 0.8) +
    scale_color_manual(values = outcome_cols, drop = FALSE) +
    scale_shape_manual(values = c(A = 16, B = 15, C = 18, D = 17, E = 8),
                       labels = paste("Pair", LETTERS[1:5]), drop = FALSE) +
    scale_x_continuous(breaks = 1:4, labels = c("Pre-GCSF", "Post-GCSF", "D90", "D180"),
                       limits = c(0.75, 4.25)) +
    scale_y_continuous(breaks = -2:2, limits = c(-2.1, 2.1)) +
    labs(x = NULL, y = paste0(gene_symbol, " expression (z-score)"),
         color = NULL, shape = NULL) +
    theme_cohort3() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
}

# --------------------------------------------------------------------------
# Figure S5G: Donor-to-Recipient Pair-Level Trajectories and Clonotype Persistence
# --------------------------------------------------------------------------
plot_pair_trajectory <- function(d, value_col, y_label, facet_col = NULL) {
  tp_order <- c("Pre_GCSF", "Post_GCSF", "D90", "D180")
  tp_labs <- c("Pre", "Post", "D90", "D180")
  dt <- copy(as.data.table(d))
  dt[, `:=`(x = match(timepoint, tp_order), Pair = factor(Pair, levels = LETTERS[1:5]),
            value = get(value_col))]

  bycols <- c("Pair", facet_col)
  grid_dt <- if (length(facet_col)) {
    g <- CJ(Pair = factor(LETTERS[1:5], levels = LETTERS[1:5]), x = 1:4,
            facet_value = unique(dt[[facet_col]]))
    setnames(g, "facet_value", facet_col)
    g
  } else {
    CJ(Pair = factor(LETTERS[1:5], levels = LETTERS[1:5]), x = 1:4)
  }

  q <- merge(grid_dt, dt[, c(bycols, "x", "value"), with = FALSE],
             by = c(bycols, "x"), all.x = TRUE)
  setorderv(q, c(bycols, "x"))
  q[, `:=`(xend = shift(x, type = "lead"), yend = shift(value, type = "lead")), by = bycols]
  seg <- q[is.finite(value) & is.finite(yend)]
  seg[, kind := ifelse(x == 2, "Donor to recipient", "Within person")]

  p <- ggplot(q, aes(x, value, color = Pair)) +
    geom_segment(data = seg, aes(xend = xend, yend = yend, linetype = kind),
                 linewidth = 0.85, show.legend = c(linetype = FALSE)) +
    geom_segment(data = seg[Pair == "D"], aes(xend = xend, yend = yend, linetype = kind),
                 linewidth = 1.35, show.legend = FALSE) +
    geom_point(aes(shape = Pair), size = 3.3, stroke = 0.6, na.rm = TRUE) +
    scale_color_manual(values = pair_cols, labels = paste("Pair", LETTERS[1:5])) +
    scale_shape_manual(values = c(16, 17, 15, 18, 8), labels = paste("Pair", LETTERS[1:5])) +
    scale_linetype_manual(values = c("Donor to recipient" = "dashed", "Within person" = "solid")) +
    scale_x_continuous(breaks = 1:4, labels = tp_labs, limits = c(0.85, 4.15)) +
    labs(x = NULL, y = y_label, color = NULL, shape = NULL) +
    theme_cohort3()

  if (length(facet_col)) {
    p <- p + facet_wrap(as.formula(paste("~", facet_col)), nrow = 1, scales = "free_y")
  }
  p
}
