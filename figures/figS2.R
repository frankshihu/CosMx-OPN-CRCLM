#!/usr/bin/env Rscript
# Supplementary Figure S2, panels A and B: where the cells of each cell type
# are. One row per cell type: its cells (red) on the spatial map of each
# condition and on the UMAP of all cells. A = the five cancer-cell states,
# B = immune cell types (config/params.yml figures$descriptive$figS2A_celltypes,
# figS2B_celltypes). Drawn from the per-cell table of stage 07 `embeddings`.
# Panel C (one field of view per niche, cells coloured by niche) is drawn by
# scripts/14_fov_images.R (panels FigS2C_T1 ... FigS2C_T8).
# Ported from Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R
# (ImageDimPlot / DimPlot with cells.highlight).
#
# Usage: Rscript figures/figS2.R [A B]

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))

grid_panel <- function(groups, file) {
  d <- cells_table()
  groups <- unlist(groups)
  if (length(miss <- setdiff(names(groups), unique(d$celltype.l2)))) stop("Cell type(s) not in the data: ", paste(miss, collapse = ", "))
  p <- highlight_grid(d, "celltype.l2", groups, cond_levels, flip_xy = isTRUE(fd$flip_xy))
  save_panel(p, "FigS2", file, 125, 4 + 20 * length(groups), root = root, paths = paths, svg = cell_svg())
  n <- d[celltype.l2 %chin% names(groups), .(n_cells = .N), by = .(celltype.l2, SampleID)]
  save_source_data(data.table::dcast(n, celltype.l2 ~ SampleID, value.var = "n_cells", fill = 0L), "FigS2", paste0(file, "_cell_counts"))
}
panel_A <- function() grid_panel(fd$figS2A_celltypes, "FigS2A")
panel_B <- function() grid_panel(fd$figS2B_celltypes, "FigS2B")
run_panels(list(A = panel_A, B = panel_B), "S2")
