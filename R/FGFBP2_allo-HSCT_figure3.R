# Figure 3: CD8+ and CD4+ Pseudotime Trajectories and Single-Tissue STARTRAC Plots
# Plotting script for FGFBP2_allo-HSCT (reads pre-processed trajectory & STARTRAC tables from Data/)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(plot3D)
  library(Startrac)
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
st_cols <- get_pal("Primary_Trajectory_State")
stage_cols <- c(HD = "#0070C0", Pre = "#7030A0", Post = "#E25A4C")

theme_paper <- function(base_size = 11) {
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
# Figure 3A-E & 3G-K: CD8+ and CD4+ Trajectory Embeddings and State Composition
# --------------------------------------------------------------------------
plot_lineage_trajectory <- function(lineage = c("CD8", "CD4")) {
  lineage <- match.arg(lineage)
  md <- fread(sprintf("Data/%scds_metadata.csv.gz", lineage))
  co <- fread(sprintf("Data/%scds_trajectory_coordinates.csv.gz", lineage))
  mp <- fread(sprintf("Data/%s_raw_state_to_saved_annotation.csv", lineage))

  df <- merge(md[, .(cell_id, Celltype, condition, Pseudotime, State)], co,
              by = "cell_id", sort = FALSE)
  map_vec <- setNames(as.character(mp$Saved_Tcell_state), as.character(mp$Raw_Monocle_state))
  df[, SavedState := factor(map_vec[as.character(State)], levels = c("S1", "S2", "S3"))]
  df[, StageGroup := factor(ifelse(condition %in% c("Post-1M", "Post-3M", "Post-6M"), "Post", condition),
                            levels = c("HD", "Pre", "Post"))]
  sub_cols <- t_cols[intersect(names(t_cols), unique(df$Celltype))]
  df[, Celltype := factor(Celltype, levels = names(sub_cols))]

  p_celltype <- ggplot(df, aes(V1, V2, colour = Celltype)) +
    geom_point(size = 0.25, alpha = 0.8, stroke = 0) +
    scale_colour_manual(values = sub_cols, name = paste(lineage, "subset")) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(x = "Component 1", y = "Component 2", title = paste(lineage, "trajectory: Cell type")) +
    theme_paper()

  p_state <- ggplot(df[!is.na(SavedState)], aes(V1, V2, colour = SavedState)) +
    geom_point(size = 0.25, alpha = 0.8, stroke = 0) +
    scale_colour_manual(values = st_cols, name = "Inferred state") +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(x = "Component 1", y = "Component 2", title = paste(lineage, "trajectory: Inferred states")) +
    theme_paper()

  p_pseudotime <- ggplot(df, aes(V1, V2, colour = Pseudotime)) +
    geom_point(size = 0.25, alpha = 0.8, stroke = 0) +
    scale_colour_viridis_c(option = "D", name = "Pseudotime") +
    labs(x = "Component 1", y = "Component 2", title = paste(lineage, "trajectory: Pseudotime")) +
    theme_paper()

  st_ct <- df[!is.na(SavedState), .N, by = .(SavedState, Celltype)]
  st_ct[, prop := N / sum(N) * 100, by = SavedState]
  p_state_comp <- ggplot(st_ct, aes(SavedState, prop, fill = Celltype)) +
    geom_col(width = 0.68, colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = sub_cols, name = paste(lineage, "subset")) +
    labs(x = "Inferred state", y = "Proportion (%)",
         title = paste(lineage, "subset distribution across states")) +
    theme_paper()

  st_cond <- df[!is.na(SavedState), .N, by = .(SavedState, Celltype, StageGroup)]
  st_cond[, prop := N / sum(N) * 100, by = .(SavedState, Celltype)]
  p_stage_breakdown <- ggplot(st_cond, aes(Celltype, prop, fill = StageGroup)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.25) +
    facet_wrap(~SavedState, nrow = 1, scales = "free_x") +
    scale_fill_manual(values = stage_cols, name = "Stage") +
    labs(x = NULL, y = "Proportion (%)",
         title = paste(lineage, "stage contribution across S1-S3 subsets")) +
    theme_paper(10.5) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  p_density <- ggplot(df, aes(x = Pseudotime, fill = StageGroup)) +
    geom_density(alpha = 0.7, colour = "#939292") +
    scale_fill_manual(values = c(HD = "#51A3B8", Pre = "#BBC258", Post = "#E25A4C"), name = NULL) +
    labs(x = "Pseudotime", y = "Density", title = paste(lineage, "pseudotime density")) +
    theme_paper()

  list(
    celltype = p_celltype,
    state = p_state,
    pseudotime = p_pseudotime,
    state_composition = p_state_comp,
    stage_breakdown = p_stage_breakdown,
    density = p_density
  )
}

# --------------------------------------------------------------------------
# Figure 3F & 3L: Single-Tissue 3D STARTRAC Scatter Plots
# Axes: X = Clonal Expansion Index (expa), Y = Clonal Gini Index (gini),
#       Z = State Transition Index (tran)
# --------------------------------------------------------------------------
plot_startrac_3d <- function(startrac_meta, lineage = c("CD8", "CD4")) {
  lineage <- match.arg(lineage)
  out <- Startrac.run(startrac_meta, proj = lineage, verbose = FALSE)

  data_wide <- out@cluster.data %>%
    group_by(majorCluster) %>%
    summarise(
      expa = median(expa, na.rm = TRUE),
      gini = median(gini, na.rm = TRUE),
      tran = median(tran, na.rm = TRUE),
      n_samples = n(),
      .groups = "drop"
    )
  data_plot <- data_wide[complete.cases(data_wide[, c("expa", "gini", "tran")]), ]

  if (lineage == "CD8") {
    color_map <- c(
      "S1_CD8_Naive" = "#26A69A", "S1_CD8_Tcm" = "#00897B", "S1_CD8_Tem" = "#0097A7",
      "S1_CD8_Teff" = "#0288D1", "S1_CD8_Tex" = "#1565C0",
      "S2_CD8_Naive" = "#CDB4D8", "S2_CD8_Tcm" = "#EC8EC8", "S2_CD8_Tem" = "#764B88",
      "S2_CD8_Teff" = "#A0478D", "S2_CD8_Tex" = "#F7B7A3",
      "S3_CD8_Naive" = "#FFECB3", "S3_CD8_Tcm" = "#FFD54F", "S3_CD8_Tem" = "#FFCA28",
      "S3_CD8_Teff" = "#FFB300", "S3_CD8_Tex" = "#FF8F00"
    )
    z_lim <- c(0, 1.6)
    z_tick <- seq(0, 1.6, by = 0.5)
  } else {
    color_map <- c(
      "S1_CD4_Naive" = "#B6D0E2", "S1_CD4_Tscm" = "#6495ED", "S1_CD4_Tcm" = "#0096FF",
      "S1_CD4_Tem" = "#7393B3", "S1_CD4_Treg" = "#5D3FD3",
      "S2_CD4_Naive" = "#E5AA70", "S2_CD4_Tscm" = "#C19A6B", "S2_CD4_Tcm" = "#C4A484",
      "S2_CD4_Tem" = "#C04000", "S2_CD4_Teff" = "#A52A2A", "S2_CD4_Treg" = "#967969",
      "S3_CD4_Naive" = "#C1E1C1", "S3_CD4_Tscm" = "#98FB98", "S3_CD4_Tcm" = "#C9CC3F",
      "S3_CD4_Tem" = "#4CBB17", "S3_CD4_Teff" = "#4F7942", "S3_CD4_Treg" = "#097969"
    )
    z_lim <- c(0, 0.6)
    z_tick <- seq(0, 0.6, by = 0.2)
  }

  state_prefix <- sub("_.*$", "", data_plot$majorCluster)
  shape_pch <- c(S1 = 21, S2 = 24, S3 = 22)
  col_vec <- color_map[data_plot$majorCluster]
  pch_vec <- shape_pch[state_prefix]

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
    zlim = z_lim, ztick = z_tick,
    grid = TRUE, col.grid = "grey85", col.panel = "white",
    mgp = c(4, 1, 0)
  )

  segments3D(
    x0 = data_plot$expa, y0 = data_plot$gini, z0 = rep(0, nrow(data_plot)),
    x1 = data_plot$expa, y1 = data_plot$gini, z1 = data_plot$tran,
    add = TRUE, col = adjustcolor(col_vec, alpha.f = 0.8), lwd = 2
  )

  legend_clusters <- unique(data_plot$majorCluster)
  par(xpd = NA)
  legend(
    "right",
    legend = legend_clusters,
    pch = shape_pch[sub("_.*$", "", legend_clusters)],
    pt.bg = color_map[legend_clusters],
    pt.cex = 1.3, col = "black", cex = 0.9, bty = "n",
    title = "Major Clusters"
  )
}
