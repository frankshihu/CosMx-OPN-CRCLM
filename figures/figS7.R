#!/usr/bin/env Rscript
# Supplementary Figure S9, panel A of the final figures (file FigS7A, the
# earlier number; see docs/figure_panel_inventory.csv): expression of the Spp1 receptors (Cd44 and
# integrin subunits) by cell type within each tumor niche, as stacked violins
# of the log-normalized expression of single cells (stage 07 `expression`, set
# figS7A, which writes the values of every cell of the tumor niches).
# Panels B and C of that figure (human scRNA-seq, anti-CD44 proliferation) are
# not CosMx data.
# Ported from the Spp1 receptor block of
# Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R.
#
# Usage: Rscript figures/figS7.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))

panel_A <- function() {
  set <- params$descriptive$expression$sets$figS7A
  cells <- expr_table("figS7A", cells = TRUE)
  genes <- unlist(set$genes); niches <- intersect(unlist(set$cells$NicheID), unique(cells$NicheID))
  types <- intersect(names(col_l2), unique(cells$celltype.l2))
  ps <- lapply(niches, function(n) stacked_violins(cells[NicheID == n], "celltype.l2", genes, col_l2, types, title = n))
  p <- wrap_plots(ps, ncol = 4)
  save_panel(p, "FigS7", "FigS7A", 180, 110, root = root, paths = paths, svg = FALSE)   # one violin per cell type, niche and gene: large as SVG
  save_source_data(expr_table("figS7A"), "FigS7", "FigS7A")
  message("Supplementary Fig. S9A: ", format(nrow(cells), big.mark = ","), " cells, ", length(genes), " genes, ", length(niches), " niches")
}
run_panels(list(A = panel_A), "S7")
