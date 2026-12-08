#!/usr/bin/env Rscript
# Supplementary Figure S1, panels B and C: marker genes of the unsupervised
# clusters (B) and of the annotated cell types (C) as dot plots. Genes: the
# five markers of each group with the largest log2 fold change (stage 07
# `markers`), each gene once; dot size = percent of cells expressing, colour =
# scaled average expression (stage 07 `expression`, sets figS1B and figS1C).
# Panel A (AtoMx images) is not drawn by code.
# Ported from Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R.
#
# Usage: Rscript figures/figS1.R [B C]

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))

dot_panel <- function(set, group, file, levels = NULL) {
  t <- expr_table(set)
  if (is.null(levels)) levels <- unique(t[order(group_order)][[group]])
  p <- dot_plot(t, group, group_levels = as.character(levels), x_angle = 90, border = TRUE, base_size = 5, max_radius = 1.8)
  save_panel(p, "FigS1", file, 180, 28 + 2.6 * length(levels), root = root, paths = paths)
  save_source_data(t, "FigS1", file)
}
panel_B <- function() dot_panel("figS1B", "ClusterID", "FigS1B")
panel_C <- function() dot_panel("figS1C", "celltype.l2", "FigS1C")
run_panels(list(B = panel_B, C = panel_C), "S1")
