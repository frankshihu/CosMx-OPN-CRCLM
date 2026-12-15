#!/usr/bin/env Rscript
# Figure 4 panels (letters of the R1 figure). Figure scripts do no statistics:
# they read stage outputs.
#
#   4A  cell-type composition of niche T1 (stage 07, all cells of the niche)
#   4B  CellChat, representative T1 field: summed interaction strength between
#       cell types (circle plot; line width = strength, colour = sender)
#   4C  the same field: outgoing signaling by pathway and cell type, in the layout of
#       CellChat's heatmap (colour strip of the cell types at the bottom; pathway totals
#       at the right on CellChat's scale -1/log(total)); the 20 strongest pathways
#       (params fig4C_top_n) so that their names are readable
#   C_all  the same with all pathways, as CellChat draws it; file Fig4C_all_pathways
#   4D  the SPP1 pathway in that field (circle plot)
#   4E  sender, receiver, mediator and influencer scores of the cell types in
#       the SPP1 pathway (stage 10 `centrality`)
#   4F  cancer-cell subtype proportions in tumor nodules by sample (the tumor-
#       nodule cell-type table restricted to the five subtypes, rescaled to 1)
#   Panels 4G-J (fields of view) are drawn by scripts/14_fov_images.R.
#   4O  MAPK signature score of the cancer cells by sample (violins with box plots;
#       stage 07 `signature`: AddModuleScore of the MAPK Pathway Activity Score
#       genes; brackets: two-sided Wilcoxon tests on cells against WTt-WTm,
#       **** P < 1e-4, as in the legacy figure)
#   Sizes of the CellChat panels (params figures.descriptive.fig4_cellchat_mm) fit
#   their places in the assembled figure.
#   The CellChat panels come from stage 10 (one field of view per niche,
#   spatially constrained; coordinates in um) and are drawn with ggplot2 from
#   its saved tables, so they do not need the CellChat objects. They replace the
#   panels of the submission, whose CellChat run is not part of this pipeline.
#
# Panels of earlier versions of Figure 4, no longer in the manuscript (the final
# figure has no Spp1 UMAP and no Spp1-source pie); kept because the Results still
# refer to them and they are cheap to redraw:
#   SPP1_UMAP  UMAP of normalized Spp1 by sample (Seurat FeaturePlot equivalent;
#       lightgrey -> blue, one colour scale for the four panels). As the first
#       author did, Spp1 is set to 0 in tumor cells of tumor-OPN-KO samples and
#       in all non-tumor cells of host-OPN-KO samples (params
#       figures.descriptive.fig4_spp1_umap); Fig4_Spp1_UMAP_unmasked shows the
#       stored values, and Fig4_Spp1_UMAP_mask_accounting.csv counts the cells and
#       Spp1-expressing cells set to 0 per sample.
#   SPP1_SOURCE  source of the Spp1 transcripts of niche T1: cancer cells against
#       all other cell types, all cells of the niche taken together (stage 07
#       `source`). File Fig4_Spp1_source_T1.
#
# Not in the manuscript (mouse level; kept for studies with identified animals):
#   SPP1_SOURCE_MOUSE  source of Spp1 in T1, one pie per mouse; files
#       Fig4_Spp1_source_T1_mouse, Fig4_Spp1_source_T1_mouse_bars
#       (reads transcript_source/Spp1_T1_source_by_mouse_celltype.l1.csv).
#
# Usage: Rscript figures/fig4.R [A B C D E F O SPP1_UMAP SPP1_SOURCE SPP1_SOURCE_MOUSE]
#        (default: the manuscript panels)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "figures", "descriptive_common.R"))   # plotting helpers, params, palettes

panel_spp1_source_mouse <- function() {
  fp <- params$figures$fig4_spp1_source
  grp <- params$descriptive$transcript_source$per_mouse_niche$group_by
  min_cells <- params$descriptive$transcript_source$per_mouse_niche$min_niche_cells
  f <- results_path("07_descriptive", "transcript_source",
                    sprintf("%s_%s_source_by_mouse_%s.csv", fp$gene, fp$niche, grp), root = root, paths = paths)
  if (!file.exists(f)) stop("Run stage 07 first (Rscript scripts/07_descriptive.R source): ", f)
  d <- fread(f)
  metric <- fp$metric
  metric_label <- c(share_of_gene_counts = sprintf("Share of %s transcripts", fp$gene),
                    share_of_detected_cells = sprintf("Share of %s-expressing cells", fp$gene))[[metric]]
  setnames(d, grp, "cell_type")
  d[, value := get(metric)]

  pal_all <- load_palettes(paths)[[if (grp == "celltype.l1") "color.l1" else "color.l2"]]
  shown <- d[, .(any = any(value > 0, na.rm = TRUE)), by = cell_type][any == TRUE, cell_type]
  cats <- c(intersect(names(pal_all), shown), setdiff(shown, names(pal_all)))
  pal <- pal_all[cats]; pal[is.na(pal)] <- "grey60"; names(pal) <- cats
  d <- d[cell_type %chin% cats]
  d[, cell_type := factor(cell_type, levels = cats)]
  d[, condition := factor(condition, levels = cond_levels)]

  mice <- unique(d[, .(mouse_id, condition, tissue_id, niche_cells, niche_gene_counts, niche_detected_cells,
                       below_min_niche_cells)])[order(condition, tissue_id)]
  denom <- if (metric == "share_of_gene_counts") "niche_gene_counts" else "niche_detected_cells"
  mice[, label := sprintf("Mouse %s%s\n%s cells\n%s %s", tissue_id, ifelse(below_min_niche_cells & niche_cells > 0, "*", ""),
                          format(niche_cells, big.mark = ",", trim = TRUE), format(get(denom), big.mark = ",", trim = TRUE),
                          if (metric == "share_of_gene_counts") "tx" else "pos.")]
  save_source_data(d[, .(condition, mouse_id, tissue_id, NicheID, cell_type, n_cells, n_cells_detected, gene_counts,
                         niche_cells, niche_gene_counts, share_of_gene_counts, share_of_detected_cells,
                         below_min_niche_cells)][order(condition, tissue_id, cell_type)],
                   "Fig4", "Fig4_Spp1_source_T1_mouse")

  fill_scale <- scale_fill_manual(values = pal, limits = cats, drop = FALSE, name = "Cell type")
  one_pie <- function(mid) {
    x <- d[mouse_id == mid & value > 0]   # zero slices would leave white border stubs
    lab <- mice[mouse_id == mid, label]
    if (!nrow(x)) {
      msg <- if (mice[mouse_id == mid, niche_cells] == 0) paste("no", fp$niche, "cells") else paste("no", fp$gene)
      return(ggplot() + annotate("text", x = 0, y = 0, label = msg, size = 2) + labs(title = lab) +
               theme_void(base_size = 6) + theme(plot.title = element_text(size = 5.5, hjust = 0.5)))
    }
    ggplot(x, aes(x = 1, y = value, fill = cell_type)) +
      geom_col(width = 1, colour = "white", linewidth = 0.25, linejoin = "round") +
      scale_x_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +   # pie apex at the centre
      coord_polar(theta = "y") + fill_scale + labs(title = lab) +
      theme_void(base_size = 6) +
      theme(plot.title = element_text(size = 5.5, hjust = 0.5), legend.position = "none")
  }
  # One shared legend listing every cell type shown in any mouse (pies carry none,
  # because each pie's own legend would list only the cell types it contains).
  legend_plot <- ggplot(data.frame(cell_type = factor(cats, levels = cats), v = 1), aes(x = 1, y = v, fill = cell_type)) +
    geom_col(alpha = 0) + fill_scale + guides(fill = guide_legend(override.aes = list(alpha = 1))) +
    theme_void(base_size = 6) + theme(legend.key.size = unit(3, "mm"))
  n_col <- max(mice[, .N, by = condition]$N)
  rows <- lapply(cond_levels, function(cn) {
    ids <- mice[condition == cn, mouse_id]
    heading <- ggplot() + annotate("text", x = 0, y = 0, label = cn, fontface = "bold", size = 2.3, angle = 90) +
      theme_void()
    pies <- c(lapply(ids, one_pie), rep(list(plot_spacer()), n_col - length(ids)))
    wrap_plots(c(list(heading), pies), nrow = 1, widths = c(0.35, rep(1, n_col)))
  })
  note <- sprintf("All cells in niche %s, counted per mouse.%s", fp$niche,
                  if (any(mice$below_min_niche_cells & mice$niche_cells > 0)) sprintf(" * 1-%d %s cells (interpret with caution).", min_cells - 1, fp$niche) else "")
  p <- (wrap_plots(rows, ncol = 1) | legend_plot) + plot_layout(widths = c(1, 0.001), guides = "collect") +
    plot_annotation(title = sprintf("%s in niche %s by mouse", metric_label, fp$niche), caption = note,
                    theme = theme(plot.title = element_text(size = 7, face = "bold"),
                                  plot.caption = element_text(size = 5.5, hjust = 0)))
  save_panel(p, "Fig4", "Fig4_Spp1_source_T1_mouse", width_mm = 150, height_mm = 130, root = root, paths = paths)

  # Same data as stacked bars (easier to compare mice); for the authors' choice.
  mouse_levels <- as.character(sort(unique(mice$tissue_id)))
  mice[, mouse := factor(as.character(tissue_id), levels = mouse_levels)]
  # mice without T1 cells stay in the data as zero-height bars, so every facet keeps the mouse order
  bd <- copy(d)[, `:=`(mouse = factor(as.character(tissue_id), levels = mouse_levels),
                      value = fifelse(is.finite(value), value, 0))]
  b <- ggplot(bd, aes(x = mouse, y = value, fill = cell_type)) +
    geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
    facet_grid(. ~ condition, scales = "free_x", space = "free_x") +
    scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
    geom_text(data = mice[niche_cells == 0 | get(denom) == 0][, txt := fifelse(niche_cells == 0, paste("no", fp$niche, "cells"), paste("no", fp$gene))],
              aes(x = mouse, y = 0.5, label = txt),
              inherit.aes = FALSE, angle = 90, size = 1.8, colour = "grey30") +
    fill_scale + labs(x = "Mouse", y = sprintf("%s in %s", metric_label, fp$niche), caption = note) +
    theme_pub() + theme(plot.caption = element_text(size = 5.5, hjust = 0))
  save_panel(b, "Fig4", "Fig4_Spp1_source_T1_mouse_bars", width_mm = 120, height_mm = 60, root = root, paths = paths)
  message("Spp1 source by mouse written (", nrow(mice), " mice; metric: ", metric, ")")
}

panel_A <- function() {
  t <- prop_table("Integrated_celltype.l2_percent_by_niche_assignments.csv")[Niche == fd$fig4A_niche]
  p <- stacked_bar(t, "Niche", "Cell type", col_l2, fd$fig4A_niche, y_title = "Proportion of cell type") +
    labs(title = paste("Niche", fd$fig4A_niche))
  save_panel(p, "Fig4", "Fig4A", 55, 75, root = root, paths = paths)
  save_source_data(t, "Fig4", "Fig4A")
}

panel_spp1_umap <- function() {
  f4 <- fd$fig4_spp1_umap
  d <- cells_table()
  v <- paste0(f4$gene, "_data")
  if (!v %in% names(d)) stop("Gene not in the per-cell table: ", f4$gene, " (add it to descriptive$embeddings$genes)")
  m <- genotype_mask(d, v, "celltype.l1", unlist(fd$tumor_l1_labels))
  d[, shown := if (isTRUE(f4$genotype_mask)) m$values else get(v)]
  draw <- function(col, stem) {
    lim <- c(0, max(d[[col]], na.rm = TRUE))
    ps <- lapply(cond_levels, function(s) umap_feature(d[SampleID == s], col, lim, title = s, size = fd$umap_point_size,
                                                       legend_title = f4$gene))
    p <- wrap_plots(ps, ncol = 2) + plot_layout(guides = "collect")
    save_panel(p, "Fig4", stem, 120, 110, root = root, paths = paths, svg = cell_svg())
  }
  draw("shown", "Fig4_Spp1_UMAP")
  if (isTRUE(f4$genotype_mask)) draw(v, "Fig4_Spp1_UMAP_unmasked")
  save_source_data(m$accounting[order(match(SampleID, cond_levels))], "Fig4", "Fig4_Spp1_UMAP_mask_accounting")
  save_source_data(d[, .(n_cells = .N, n_expressing_shown = sum(shown > 0), mean_shown = mean(shown),
                         n_expressing_stored = sum(get(v) > 0), mean_stored = mean(get(v))),
                     by = .(SampleID, celltype.l1)][order(match(SampleID, cond_levels), celltype.l1)], "Fig4", "Fig4_Spp1_UMAP")
}

panel_F <- function() {
  t <- prop_table("Tumor_nodules_only_celltype.l2_percent_by_SampleID.csv")
  cc <- unlist(fd$cancer_subtypes)
  t <- t[`Cell type` %chin% cc][, Percent := Percent / sum(Percent), by = `Sample ID`]
  p <- stacked_bar(t, "Sample ID", "Cell type", col_l2, cond_levels, y_title = "Proportion of Tumor Cells")
  save_panel(p, "Fig4", "Fig4F", 70, 75, root = root, paths = paths)
  save_source_data(t, "Fig4", "Fig4F")
}

# --- CellChat in the representative T1 field (stage 10; spatially constrained, one field of view) ---
source(file.path(root, "R", "plot_cellchat.R"))
cc_niche <- fd$fig4A_niche
cc_mm <- function(panel, default) { s <- fd$fig4_cellchat_mm[[panel]]; if (is.null(s)) default else unlist(s) }
cc_nodes <- function() {
  net <- read_cellchat_table("representative_interaction_networks_T1_T8.csv", root, paths)
  list(net = net, order = intersect(unlist(params$cellchat$celltype_order), unique(c(net$source, net$target))),
       n_max = max(net$source_cell_count))
}

panel_B <- function() {                      # summed interaction strength between cell types, all pathways
  k <- cc_nodes(); f <- cellchat_field(k$net, cc_niche, "interaction_weight")
  p <- cellchat_circle(f$edges, f$nodes, k$order, col_l2, w_max = max(f$edges$weight), n_max = k$n_max,
                       title = sprintf("Interaction strength (%s)", cc_niche), label_size = 4.5,
                       title_face = "plain", title_size = 7)
  s <- cc_mm("B", c(70, 48)); save_panel(p, "Fig4", "Fig4B", s[1], s[2], root = root, paths = paths)
  save_source_data(k$net[manuscript_niche == cc_niche], "Fig4", "Fig4B")
}

# outgoing signaling by pathway; n_top = only the n pathways with the largest outgoing strength
outgoing_heatmap <- function(file, n_top = NULL, y_pt = 3.2) {
  k <- cc_nodes()
  r <- read_cellchat_table("representative_signaling_roles_T1_T8.csv", root, paths)[manuscript_niche == cc_niche]
  pw <- r[, .(s = sum(outgoing_strength, na.rm = TRUE)), by = pathway][s > 0][order(-s), pathway]
  if (!is.null(n_top)) pw <- utils::head(pw, n_top)
  p <- signaling_heatmap(r[, .(pathway, celltype, strength = outgoing_strength)], k$order, col_l2, pathways = pw,
                         title = sprintf("Outgoing signaling (%s)", cc_niche), base_size = 5, x_size = 3.6, compact_legend = TRUE,
                         y_size = y_pt, bar_scale = "cellchat", bar_axes = TRUE)
  s <- cc_mm("C", c(75, 95)); save_panel(p, "Fig4", file, s[1], s[2], root = root, paths = paths)
  save_source_data(r[pathway %chin% pw], "Fig4", file)
}
# 4C: the strongest pathways (params fig4C_top_n; 20 carry 99.98% of the outgoing strength of the
# T1 field), so that their names stay readable at the size of the panel
panel_C <- function() outgoing_heatmap("Fig4C", n_top = fd$fig4C_top_n)
# all pathways, as CellChat draws them (names overlap at the size of the panel)
panel_C_all <- function() outgoing_heatmap("Fig4C_all_pathways", y_pt = if (is.null(fd$fig4C_pathway_pt)) 2.6 else fd$fig4C_pathway_pt)

panel_D <- function() {                      # the SPP1 pathway
  k <- cc_nodes(); pw <- fd$fig4_pathway
  e <- read_cellchat_table("representative_pathway_edges.csv", root, paths)[manuscript_niche == cc_niche & pathway == pw]
  if (!nrow(e)) stop("No ", pw, " edge in ", cc_niche)
  f <- cellchat_field(k$net, cc_niche, "interaction_weight")
  p <- cellchat_circle(e[, .(source, target, weight = prob)], f$nodes, k$order, col_l2, w_max = max(e$prob), n_max = k$n_max,
                       title = sprintf("%s network (%s)", fd$fig4_pathway_label, cc_niche), label_size = 4.5,
                       title_face = "plain", title_size = 7)
  s <- cc_mm("D", c(70, 48)); save_panel(p, "Fig4", "Fig4D", s[1], s[2], root = root, paths = paths)
  save_source_data(e, "Fig4", "Fig4D")
}

panel_E <- function() {                      # network roles of the cell types in the SPP1 pathway
  k <- cc_nodes(); pw <- fd$fig4_pathway
  z <- read_cellchat_table("representative_pathway_centrality.csv", root, paths)[manuscript_niche == cc_niche & pathway == pw]
  if (!nrow(z)) stop("No centrality for ", pw, " in ", cc_niche)
  p <- centrality_heatmap(z, k$order, title = sprintf("%s network (%s)", fd$fig4_pathway_label, cc_niche), node_colours = col_l2,
                          vertical_legend_title = TRUE)
  s <- cc_mm("E", c(80, 38)); save_panel(p, "Fig4", "Fig4E", s[1], s[2], root = root, paths = paths)
  save_source_data(z, "Fig4", "Fig4E")
}

panel_O <- function() {                      # MAPK signature score of the cancer cells
  sg <- params$descriptive$signature
  f <- function(x) results_path("07_descriptive", "signature", x, root = root, paths = paths)
  if (!file.exists(f("fig4O_cells.csv.gz"))) stop("Missing ", f("fig4O_cells.csv.gz"), " - run: Rscript scripts/07_descriptive.R signature")
  d <- fread_gz(f("fig4O_cells.csv.gz")); tests <- fread(f("fig4O_tests.csv"))
  p <- score_violins(d, sg$group_by, cond_levels, pal$color.sample, tests, y_title = "MAPK signature score")
  s <- unlist(fd$fig4O_mm); save_panel(p, "Fig4", "Fig4O", s[1], s[2], root = root, paths = paths, svg = FALSE)
  save_source_data(tests, "Fig4", "Fig4O")    # the per-cell scores stay in results/07_descriptive/signature/
}

# Spp1 transcripts of niche T1 by source, all cells of the niche taken together
panel_spp1_source <- function() {
  fp <- params$figures$fig4_spp1_source
  f <- results_path("07_descriptive", "transcript_source", sprintf("%s_source_by_niche_celltype.csv", fp$gene), root = root, paths = paths)
  if (!file.exists(f)) stop("Run stage 07 first (Rscript scripts/07_descriptive.R source): ", f)
  d <- fread(f)[NicheID == fp$niche]
  d[, category := ifelse(celltype.l2 %chin% unlist(fd$cancer_subtypes), "Cancer cells", "Other cell types")]
  t <- d[, .(gene_counts = sum(gene_counts), n_cells = sum(n_cells)), by = category][, share := gene_counts / sum(gene_counts)]
  p <- share_pie(t, c("Cancer cells" = unname(col_l2[[unlist(fd$cancer_subtypes)[1]]]), "Other cell types" = "grey82"),
                 title = sprintf("%s source (%s)", fp$gene, fp$niche))
  save_panel(p, "Fig4", "Fig4_Spp1_source_T1", 42, 48, root = root, paths = paths)
  save_source_data(d[order(-gene_counts)], "Fig4", "Fig4_Spp1_source_T1")
}

manuscript <- c("A", "B", "C", "D", "E", "F", "O")
run_panels(list(A = panel_A, B = panel_B, C = panel_C, C_ALL = panel_C_all, D = panel_D, E = panel_E, F = panel_F, O = panel_O,
                SPP1_UMAP = panel_spp1_umap, SPP1_SOURCE = panel_spp1_source,
                SPP1_SOURCE_MOUSE = panel_spp1_source_mouse), 4, default = manuscript)
