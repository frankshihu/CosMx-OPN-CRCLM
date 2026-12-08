# Shared set-up for the co-localization figure scripts (sourced, not run).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
for (f in c("plotting.R", "plot_colocalization.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
cond_levels <- condition_labels(params)
cc <- params$figures$colocalization
coloc_cols <- unlist(cc$condition_colours)
targets <- coloc_targets(params$colocalization$target_pairs, cc$pair_labels)
niche_tab <- function(f) read_coloc_table("11_colocalization", "niche", f, root, paths)
cond_tab <- function(f) read_coloc_table("11_colocalization", "condition", f, root, paths)

#' Triangle heatmap of one niche, saved with its source data.
save_triangle <- function(summ, niche, figure, panel, width_mm = 183, height_mm = 165) {
  m <- coloc_matrix(summ, niche, min_mice = params$colocalization$niche$min_mice_per_heatmap_pair)
  p <- coloc_triangle(m, paste0("Colocalization (", niche, ")"), z_limit = cc$z_limit)
  save_panel(p, figure, panel, width_mm, height_mm, root = root, paths = paths)
  src <- summ[niche_id == niche, .(niche_id, pair_id, cell_type_A, cell_type_B, n_mice, mean_mouse_permutation_z,
                                   plotted_z = pmax(-cc$z_limit, pmin(cc$z_limit, mean_mouse_permutation_z)),
                                   mean_mouse_log2_enrichment, median_mouse_log2_enrichment)]
  src[, omitted_from_display := cell_type_A %chin% coloc_omitted(m) | cell_type_B %chin% coloc_omitted(m)]
  save_source_data(src, figure, panel)
  invisible(p)
}

#' Pooled analysis (all cells of a niche; stage 11 `pooled`): one triangle
#' heatmap per display of params figures$colocalization$pooled_displays, saved
#' as <panel>_<display> with the niche's rows as source data. Drawn at final
#' size in the layout of the manuscript panel (params
#' figures$colocalization$pooled_layout): the file size follows from the cell
#' and text size.
save_triangle_pooled <- function(niche, figure, panel) {
  tab <- read_coloc_table("11_colocalization", "pooled", "pooled_niche_colocalization.csv", root, paths)
  tab <- tab[graph == params$colocalization$pooled$primary_graph]
  lay <- cc$pooled_layout
  for (d in names(cc$pooled_displays)) {
    s <- cc$pooled_displays[[d]]
    m <- pooled_coloc_matrix(tab, niche, s$value, order = unlist(params$cellchat$celltype_order), same_type = FALSE)
    p <- coloc_triangle_final(m, sub("{niche}", niche, lay$title, fixed = TRUE), z_limit = if (is.null(s$limit)) 7 else s$limit,
                              legend_title = s$legend, inner_break = if (is.null(s$inner_break)) 3 else s$inner_break,
                              open = isTRUE(s$open), cell_mm = lay$cell_mm, fontsize = lay$fontsize, title_size = lay$title_size,
                              labels = unlist(lay$label_expressions), bar_mm = unlist(lay$colour_bar_mm), diagonal = lay$diagonal)
    save_panel(p$plot, figure, paste0(panel, "_", d), p$width_mm, p$height_mm, root = root, paths = paths)
    message(sprintf("%s_%s: %.1f x %.1f mm", panel, d, p$width_mm, p$height_mm))
  }
  src <- tab[niche_id == niche]
  src[, drawn_in_z_panel := estimable == TRUE & cell_type_A != cell_type_B]   # same-type pairs are not tested
  save_source_data(src, figure, panel)
}
