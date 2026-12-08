#!/usr/bin/env Rscript
# Figure 2 panels (2A schematic and 2B AtoMx image are not generated in R).
#   2C  UMAP of the 21 unsupervised clusters (ClusterID, labelled)
#   2D  UMAP of annotated cell types (celltype.l2): all cells, and split by sample
#   2E  cell-type proportions inside tumor nodules by sample (stage 07 corrected table)
# Inputs: results/07_descriptive/embeddings/ (07_descriptive.R embeddings) and
# results/07_descriptive/proportions/. Ported from
# Full_dataset_ingegrated_figure_plotting_09_12_25.R (DimPlot_scCustom, stacked bars).
# The submitted panels were finished in Illustrator; these reproduce the plots.
# Usage: Rscript figures/fig2.R [C D E]
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))

panel_C <- function() {
  d <- cells_table()
  lv <- as.character(sort(unique(as.integer(d$ClusterID))))
  cols <- name_palette(unname(pal$color.clust), lv)
  p <- umap_categorical(d, "ClusterID", cols, title = "Unsupervised Clusters", label = TRUE, size = fd$umap_point_size)
  save_panel(p, "Fig2", "Fig2C", 110, 90, root = root, paths = paths, svg = cell_svg())
  save_source_data(d[, .N, by = .(ClusterID)][order(as.integer(ClusterID))], "Fig2", "Fig2C_cells_per_cluster")
}

panel_D <- function() {
  d <- cells_table()
  cols <- level_colours(col_l2, unique(d$celltype.l2))
  left <- umap_categorical(d, "celltype.l2", cols, size = fd$umap_point_size, legend = FALSE)
  right <- wrap_plots(lapply(cond_levels, function(s)
    umap_categorical(d[SampleID == s], "celltype.l2", cols, title = s, size = fd$umap_point_size, legend = FALSE) +
      theme(axis.title = element_blank())), ncol = 2)
  p <- (left | right) + plot_layout(widths = c(1, 1))
  save_panel(p, "Fig2", "Fig2D", 183, 85, root = root, paths = paths, svg = cell_svg())
  save_panel(umap_categorical(d, "celltype.l2", cols, title = "Cell types", size = fd$umap_point_size),
             "Fig2", "Fig2D_with_legend", 140, 90, root = root, paths = paths, svg = cell_svg(), tiff = FALSE)
  save_source_data(d[, .N, by = .(SampleID, celltype.l2)][order(SampleID, celltype.l2)], "Fig2", "Fig2D_cells_per_sample_celltype")
}

panel_E <- function() {
  t <- prop_table("Tumor_nodules_only_celltype.l2_percent_by_SampleID.csv")
  p <- stacked_bar(t, "Sample ID", "Cell type", col_l2, cond_levels, y_title = "Proportion in Tumor Nodules")
  save_panel(p, "Fig2", "Fig2E", 75, 80, root = root, paths = paths)
  save_source_data(t, "Fig2", "Fig2E")
}

run_panels(list(C = panel_C, D = panel_D, E = panel_E), 2)
