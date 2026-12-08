#!/usr/bin/env Rscript
# CellChat in the representative field of view of each tumor niche (stage 10;
# one field per niche, spatially constrained). In the final figures this script
# draws three supplementary figures; the panel keys and file names keep the
# earlier numbering (see docs/figure_panel_inventory.csv):
#   A  number of predicted interactions between cell types   -> Supplementary Fig. S4A
#   B  summed interaction strength between cell types        -> Supplementary Fig. S4B
#   C  incoming signaling of every pathway by cell type       -> Supplementary Fig. S5
#   D  outgoing signaling of every pathway by cell type       -> Supplementary Fig. S6
# In A and B the line width is on one scale for the eight niches; an open grey
# ring marks a cell type that is not in the field. In C and D each pathway is
# shown relative to its largest value in that field, with the summed strength
# of each cell type on top and of each pathway at the right (the bars at the
# right on CellChat's scale -1/log(summed strength), linear on top).
# Drawn with ggplot2 from the saved stage-10 tables; they replace the panels of
# the submission, whose CellChat run is not part of this pipeline.
#
# Usage: Rscript figures/figS4.R [A B C D]

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))
source(file.path(root, "R", "plot_cellchat.R"))
net <- read_cellchat_table("representative_interaction_networks_T1_T8.csv", root, paths)
niches <- intersect(unlist(params$descriptive$levels$niche), unique(net$manuscript_niche))
node_order <- intersect(unlist(params$cellchat$celltype_order), unique(c(net$source, net$target)))
n_max <- max(net$source_cell_count)

circles <- function(value, title, file) {
  w_max <- max(net[[value]])
  ps <- lapply(niches, function(n) { f <- cellchat_field(net, n, value)
    cellchat_circle(f$edges, f$nodes, node_order, col_l2, w_max = w_max, n_max = n_max, title = n) })
  key <- cellchat_key(node_order, col_l2, ncol = 4, col_mm = 34)          # 20 cell types in four columns of five
  p <- wrap_plots(ps, nrow = 2) / key + plot_layout(heights = c(1, 0.27)) + plot_annotation(title = title) &
    theme(plot.title = element_text(size = 7, hjust = 0.5))
  save_panel(p, "FigS4", file, 180, 118, root = root, paths = paths)
  save_source_data(net, "FigS4", file)
}
heatmaps <- function(value, title, file) {
  r <- read_cellchat_table("representative_signaling_roles_T1_T8.csv", root, paths)
  pw <- r[, .(s = sum(get(value), na.rm = TRUE)), by = pathway][s > 0][order(-s), pathway]     # one pathway order for the eight niches
  ps <- lapply(niches, function(n) signaling_heatmap(r[manuscript_niche == n, .(pathway, celltype, strength = get(value))], node_order, col_l2,
                                                     title = n, base_size = 4, pathways = pw))
  p <- wrap_plots(ps, nrow = 2) + plot_annotation(title = title) & theme(plot.title = element_text(size = 7, hjust = 0.5))
  save_panel(p, "FigS4", file, 183, 230, root = root, paths = paths)
  save_source_data(r, "FigS4", file)
}
panel_A <- function() circles("interaction_count", "Number of interactions", "FigS4A")
panel_B <- function() circles("interaction_weight", "Strength of interactions", "FigS4B")
panel_C <- function() heatmaps("incoming_strength", "Incoming signaling patterns", "FigS4C")
panel_D <- function() heatmaps("outgoing_strength", "Outgoing signaling patterns", "FigS4D")
run_panels(list(A = panel_A, B = panel_B, C = panel_C, D = panel_D), "S4")
