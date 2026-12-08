#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Supplementary figure "CellChat": predicted signaling in the representative
# field of each tumor niche, and its recurrence in individual mice
# (Reviewer 3, comment 2 and minor point 1).
#   a  all pathways: summed interaction strength between cell types, T1-T8
#   b  the SPP1 pathway (params figures$supplement$cellchat$pathway), T1-T8
#   c  the two focal findings in every eligible mouse (descriptive recurrence)
# All three panels come from one CellChat run: stage 10, spatially constrained
# (results/10_cellchat/02_source_data/). In a and b the line width is on one
# scale for the eight niches of the panel, so the niches can be compared; an
# open grey ring marks a cell type that is not in the field. (CellChat reports
# no communication for a cell type with fewer than cellchat$min_cells cells.)
# No statistics here.
#
# Usage: Rscript figures/figS_cellchat.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "supplement_common.R"))
source(file.path(root, "R", "plot_cellchat.R"))
FIG <- "FigS_cellchat"
cc <- sup$cellchat
tab <- function(f) stage_table("10_cellchat", "02_source_data", f)

net <- tab("representative_interaction_networks_T1_T8.csv")
man <- stage_table("10_cellchat", "00_prepared_input", "representative_fov_manifest.csv")
niches <- man$manuscript_niche
nodes <- unique(net[, .(manuscript_niche, node = source, n_cells = source_cell_count)])
node_order <- intersect(unlist(params$cellchat$celltype_order), nodes$node)
if (length(miss <- setdiff(nodes$node, node_order))) stop("Cell types absent from cellchat$celltype_order: ", paste(miss, collapse = ", "))
n_max <- max(nodes$n_cells)

circles <- function(edges, unit_label) {
  w_max <- max(edges$weight)
  tot <- edges[, .(total = sum(weight)), by = manuscript_niche]
  ps <- lapply(niches, function(n) {
    m <- man[manuscript_niche == n]
    cellchat_circle(edges[manuscript_niche == n], nodes[manuscript_niche == n, .(node, n_cells)], node_order, col_l2,
                    w_max = w_max, n_max = n_max, min_fraction = cc$min_edge_fraction, width_max = cc$edge_width_max, title = n,
                    subtitle = sprintf("%s, FOV %d; %s %.3f", m$SampleID, m$fov, unit_label, tot[manuscript_niche == n, total]))
  })
  wrap_plots(ps, nrow = 2)
}

# a: all pathways
e_a <- net[, .(manuscript_niche, source, target, weight = interaction_weight)]
p_a <- circles(e_a, "total")
save_source_data(net, FIG, paste0(FIG, "_a"))

# b: one pathway
pw <- tab("representative_pathway_edges.csv")[pathway == cc$pathway]
if (!setequal(unique(pw$manuscript_niche), niches)) message("Note: ", cc$pathway, " has no predicted edge in: ",
                                                            paste(setdiff(niches, pw$manuscript_niche), collapse = ", "))
e_b <- pw[, .(manuscript_niche, source, target, weight = prob)]
p_b <- circles(e_b, cc$pathway)
save_source_data(pw, FIG, paste0(FIG, "_b"))

# c: recurrence in individual mice
support <- tab("mouse_level_claim_support.csv"); recur <- tab("claim_recurrence_summary.csv")
p_c <- cellchat_support_panel(support, recur, cond_cols, cond_shapes) + theme(legend.position = "bottom")
save_source_data(support, FIG, paste0(FIG, "_c_points")); save_source_data(recur, FIG, paste0(FIG, "_c_recurrence"))

key <- cellchat_key(node_order, col_l2, ncol = 2, width_max = cc$edge_width_max, width_key = cc$width_key)
bottom <- wrap_elements(full = key) + block(p_c, "c") + plot_layout(widths = c(1.5, 1))
fig <- block(p_a, "a") / block(p_b, "b") / bottom + plot_layout(heights = c(1, 1, 0.5))
save_panel(fig, FIG, FIG, 183, 242, root = root, paths = paths)
message("Supplementary figure written: ", FIG)
