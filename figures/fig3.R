#!/usr/bin/env Rscript
# Figure 3 panels (3F, representative single-niche FOVs, comes from stage 14).
#   3A  spatial maps of tissue region (Area_N_T), one per sample
#   3B  spatial maps of cell types (celltype.l2)
#   3C  spatial maps of niches (NicheID)
#   3D  niche proportions within tumor nodules by sample (y: proportion of tumor)
#   3E  cell-type proportions within each tumor niche T1-T8 (all cells of the niche)
# Note: in the submitted figure the D/E content is niches (D) and cell types by
# niche (E); the legend text has them the other way round. This script follows
# the figure.
# Spatial maps are drawn from cell centroids in slide coordinates, one panel
# per sample (the legacy ImageDimPlot showed the two slides; the per-sample
# layout was cut in Illustrator). Ported from
# Full_dataset_ingegrated_figure_plotting_09_12_25.R.
# Usage: Rscript figures/fig3.R [A B C D E]
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))

map_panel <- function(col, colours, panel, legend_title) {
  d <- cells_table()
  if (length(extra <- setdiff(unique(na.omit(d[[col]])), names(colours))))
    stop(col, " values without a colour: ", paste(extra, collapse = ", "))
  p <- spatial_maps(d, col, colours, cond_levels, flip_xy = isTRUE(fd$flip_xy), size = fd$spatial_point_size,
                    legend_title = legend_title)
  save_panel(p, "Fig3", panel, 183, 60, root = root, paths = paths, svg = cell_svg())
  save_source_data(d[, .N, by = c("SampleID", col)][order(SampleID)], "Fig3", paste0(panel, "_cell_counts"))
}

panel_A <- function() map_panel("Area_N_T", col_area, "Fig3A", "Tissue region")
panel_B <- function() {
  d <- cells_table()
  map_panel("celltype.l2", level_colours(col_l2, unique(d$celltype.l2)), "Fig3B", "Cell type")
}
panel_C <- function() map_panel("NicheID", col_niche, "Fig3C", "Niche")

panel_D <- function() {
  t <- prop_table("Tumor_nodules_only_niche_assignments_percent_by_SampleID.csv")
  p <- stacked_bar(t, "Sample ID", "Niche", col_niche, cond_levels, y_title = "Proportion of Tumor")
  save_panel(p, "Fig3", "Fig3D", 60, 70, root = root, paths = paths)
  save_source_data(t, "Fig3", "Fig3D")
}

panel_E <- function() {
  t <- prop_table("Integrated_celltype.l2_percent_by_niche_assignments.csv")
  tn <- unlist(params$descriptive$levels$niche)
  t <- t[Niche %chin% tn]
  p <- stacked_bar(t, "Niche", "Cell type", col_l2, tn, y_title = "Proportion in Niche", x_title = "Niche")
  save_panel(p, "Fig3", "Fig3E", 95, 75, root = root, paths = paths)
  save_source_data(t, "Fig3", "Fig3E")
}

run_panels(list(A = panel_A, B = panel_B, C = panel_C, D = panel_D, E = panel_E), 3)
