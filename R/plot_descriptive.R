# Plot builders for the descriptive panels (Fig. 2C-E, 3A-E, 4A, 4F, 4O, 6, 7, S1, S2, S7A).
# Ported from Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R
# (DimPlot_scCustom / ImageDimPlot / stacked bars). The submitted panels were
# finished in Illustrator, so these reproduce the content, not the exact styling.
# Per-cell plots use scattermore (a Seurat dependency) when installed, so the
# PDF/SVG stay small with 1.17 million cells.
# Functions only: sourcing this file has no side effects.

#' Point layer for large per-cell plots.
cell_points <- function(mapping = NULL, data = NULL, size = 0.3, pixels = 1600, ...) {
  if (requireNamespace("scattermore", quietly = TRUE)) {
    scattermore::geom_scattermore(mapping = mapping, data = data, pointsize = max(1, size * 4), pixels = c(pixels, pixels), ...)
  } else {
    ggplot2::geom_point(mapping = mapping, data = data, size = size, stroke = 0, shape = 16, ...)
  }
}

#' SVG only when the cell layer is rasterized (otherwise 1.17M vector points).
cell_svg <- function() requireNamespace("scattermore", quietly = TRUE)

theme_umap <- function(base_size = 7) {
  theme_pub(base_size) + ggplot2::theme(aspect.ratio = 1, axis.text = ggplot2::element_blank(),
                                        axis.ticks = ggplot2::element_blank(),
                                        plot.title = ggplot2::element_text(hjust = 0.5))
}

theme_spatial <- function(base_size = 7) {
  theme_pub(base_size) + ggplot2::theme(axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                                        axis.ticks = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                                        plot.title = ggplot2::element_text(hjust = 0.5, face = "plain"))
}

#' Named colours for the levels present, in palette order (unknown levels grey).
level_colours <- function(pal, present) {
  lv <- c(intersect(names(pal), present), setdiff(present, names(pal)))
  out <- pal[lv]; out[is.na(out)] <- "grey60"; names(out) <- lv
  out
}

#' Name an unnamed legacy palette by the levels it was assigned to.
name_palette <- function(pal, levels) {
  if (!is.null(names(pal)) && !all(is.na(names(pal)))) return(pal)
  if (length(pal) < length(levels)) stop("Palette has ", length(pal), " colours for ", length(levels), " levels")
  stats::setNames(pal[seq_along(levels)], levels)
}

#' Cells in a stable, shuffled order (a fixed seed) so no group is hidden
#' under another; or in the table order when shuffle = FALSE.
plot_order <- function(d, shuffle = TRUE, seed = 1L) {
  if (!shuffle) return(d)
  set.seed(seed); d[sample.int(nrow(d))]
}

#' UMAP coloured by a categorical column (DimPlot_scCustom equivalent).
umap_categorical <- function(d, col, colours, title = NULL, label = FALSE, size = 0.3, legend = TRUE) {
  d <- plot_order(d[!is.na(get(col))])        # DimPlot_scCustom shuffles cells by default
  d[, grp := factor(get(col), levels = names(colours))]
  p <- ggplot2::ggplot(d, ggplot2::aes(UMAP_1, UMAP_2)) +
    cell_points(ggplot2::aes(colour = grp), size = size) +
    ggplot2::scale_colour_manual(values = colours, drop = TRUE, name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.2, shape = 16), ncol = if (length(colours) > 12) 2 else 1)) +
    ggplot2::labs(x = "UMAP_1", y = "UMAP_2", title = title) + theme_umap()
  if (label) {
    lab <- d[, .(UMAP_1 = stats::median(UMAP_1), UMAP_2 = stats::median(UMAP_2)), by = grp]   # as Seurat LabelClusters
    p <- p + (if (requireNamespace("ggrepel", quietly = TRUE))
      ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = grp), size = 2.3, family = pub_font(), min.segment.length = Inf)
      else ggplot2::geom_text(data = lab, ggplot2::aes(label = grp), size = 2.3, family = pub_font()))
  }
  if (!legend) p <- p + ggplot2::theme(legend.position = "none")
  p
}

#' UMAP coloured by expression (FeaturePlot equivalent: lightgrey -> blue,
#' one colour scale shared by all panels, cells in table order).
umap_feature <- function(d, value, limits, title = NULL, size = 0.3, colours = c("lightgrey", "blue"), legend_title = NULL) {
  ggplot2::ggplot(d, ggplot2::aes(UMAP_1, UMAP_2)) +
    cell_points(ggplot2::aes(colour = .data[[value]]), size = size) +
    ggplot2::scale_colour_gradient(low = colours[1], high = colours[2], limits = limits, name = legend_title) +
    ggplot2::labs(x = "UMAP_1", y = "UMAP_2", title = title) + theme_umap()
}

#' One spatial map per sample (cell centroids in slide mm), coloured by `col`.
#' flip_xy = TRUE draws the slide y coordinate horizontally, as Seurat's
#' ImageDimPlot does.
spatial_maps <- function(d, col, colours, samples, flip_xy = TRUE, size = 0.1, legend_title = NULL) {
  d <- plot_order(d[!is.na(get(col))])
  d[, grp := factor(get(col), levels = names(colours))]
  if (flip_xy) d[, `:=`(px = y_slide_mm, py = x_slide_mm)] else d[, `:=`(px = x_slide_mm, py = y_slide_mm)]
  ps <- lapply(samples, function(s) {
    ggplot2::ggplot(d[SampleID == s], ggplot2::aes(px, py)) +
      cell_points(ggplot2::aes(colour = grp), size = size, pixels = 1000) +
      ggplot2::scale_colour_manual(values = colours, drop = FALSE, name = legend_title) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.2, shape = 15))) +
      ggplot2::coord_equal() + ggplot2::labs(title = s) + theme_spatial()
  })
  patchwork::wrap_plots(ps, nrow = 1) + patchwork::plot_layout(guides = "collect")
}

#' Stacked proportion bars from a stage-07 table (columns: group, category, Percent).
stacked_bar <- function(tab, x, fill, colours, x_levels, y_title, x_title = NULL, drop_empty = TRUE) {
  t <- data.table::copy(tab)
  data.table::setnames(t, c(x, fill), c("x", "fill"))
  if (drop_empty) t <- t[fill %chin% t[, .(s = sum(Percent)), by = fill][s > 0, fill]]
  cols <- level_colours(colours, unique(t$fill))
  t[, `:=`(x = factor(x, levels = x_levels), fill = factor(fill, levels = names(cols)))]
  ggplot2::ggplot(t[!is.na(x)], ggplot2::aes(x, Percent, fill = fill)) +
    ggplot2::geom_col(position = "fill", width = 0.85) +   # first level on top, as in the legacy bars
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = x_title, y = y_title) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1)) +
    theme_pub() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Genotype mask for the Spp1 UMAP of an earlier Fig. 4 (figures/fig4.R SPP1_UMAP; authors' rule): in tumor-OPN-KO samples the
#' gene is set to 0 in tumor cells; in host-OPN-KO samples it is set to 0 in
#' all non-tumor cells. Returns the masked values and a per-sample accounting.
genotype_mask <- function(d, value, tumor_col, tumor_labels) {
  tumor <- d[[tumor_col]] %chin% tumor_labels
  zero <- (d$tumor_spp1 == "KO" & tumor) | (d$host_spp1 == "KO" & !tumor)
  acc <- d[, .(n_cells = .N, n_cells_masked = sum(zero[.I]), n_expressing = sum(get(value) > 0),
               n_expressing_masked = sum(zero[.I] & get(value) > 0)), by = .(SampleID)]
  list(values = ifelse(zero, 0, d[[value]]), masked = zero, accounting = acc)
}

#' Fields of view side by side, cells at their centroids coloured by `col`.
#' `x`: per-cell table with fov_id, x_slide_mm, y_slide_mm; `fields`: one row
#' per field with fov_id and label (the panel title). Every field is drawn on
#' the same scale, from its own lower-left corner, with one scale bar.
fov_fields <- function(x, fields, col, colours, flip_xy = TRUE, size = 0.4, scale_bar_um = 100, ncol = 4, legend_title = NULL) {
  d <- merge(x, fields[, .(fov_id, label)], by = "fov_id")
  d[, label := factor(label, levels = fields$label)]
  if (flip_xy) d[, `:=`(px = y_slide_mm, py = x_slide_mm)] else d[, `:=`(px = x_slide_mm, py = y_slide_mm)]
  d[, `:=`(px = 1000 * (px - min(px)), py = 1000 * (py - min(py))), by = fov_id]      # um from the field corner
  d[, grp := factor(get(col), levels = intersect(names(colours), unique(get(col))))]
  if (anyNA(d$grp)) stop("Cells with a ", col, " outside the palette")
  bar <- data.table::data.table(label = factor(fields$label[1], levels = fields$label), x = 15, xend = 15 + scale_bar_um, y = -22)
  ggplot2::ggplot(d, ggplot2::aes(px, py)) +
    ggplot2::geom_point(ggplot2::aes(colour = grp), size = size, stroke = 0, shape = 16, show.legend = TRUE) +
    ggplot2::geom_segment(data = bar, ggplot2::aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.6, inherit.aes = FALSE) +
    ggplot2::geom_text(data = bar, ggplot2::aes(x = xend + 12, y = y, label = paste(scale_bar_um, "\u00b5m")), hjust = 0, size = 2.1,
                       family = pub_font(), inherit.aes = FALSE) +
    ggplot2::facet_wrap(~ label, ncol = ncol) +
    ggplot2::scale_colour_manual(values = colours[levels(d$grp)], drop = FALSE, name = legend_title) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.4), nrow = 1)) +
    ggplot2::coord_equal(clip = "off") + theme_spatial() +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "plain", size = 6.5), legend.position = "bottom",
                   panel.spacing = grid::unit(2.5, "mm"))
}

#' Where the cells of each group are (Supplementary Fig. 2A-B): one row per
#' group; the cells of the group in `colour` on a spatial map of each sample
#' and on the UMAP of all cells (other cells grey on the UMAP only).
#' `d`: per-cell table with SampleID, x_slide_mm, y_slide_mm, UMAP_1, UMAP_2
#' and the column `col`; `groups`: named vector, value in `col` -> row label.
highlight_grid <- function(d, col, groups, samples, flip_xy = TRUE, colour = "#E41A1C", background = "grey85",
                           size = 0.3, alpha = 0.6, base_size = 6) {
  d <- data.table::copy(d)
  if (flip_xy) d[, `:=`(px = y_slide_mm, py = x_slide_mm)] else d[, `:=`(px = x_slide_mm, py = y_slide_mm)]
  lim <- d[, .(x0 = min(px), x1 = max(px), y0 = min(py), y1 = max(py)), by = SampleID]
  rows <- lapply(seq_along(groups), function(i) {
    g <- names(groups)[i]; cells <- d[get(col) == g]
    maps <- lapply(samples, function(s) {
      l <- lim[SampleID == s]
      ggplot2::ggplot(cells[SampleID == s], ggplot2::aes(px, py)) +
        cell_points(size = size, pixels = 700, colour = colour, alpha = alpha) +
        ggplot2::coord_equal(xlim = c(l$x0, l$x1), ylim = c(l$y0, l$y1)) +
        ggplot2::labs(title = if (i == 1) s) + theme_spatial(base_size) +
        ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = "grey70", linewidth = 0.2),
                       plot.margin = ggplot2::margin(0.5, 0.5, 0.5, 0.5, "mm"))
    })
    umap <- ggplot2::ggplot(d, ggplot2::aes(UMAP_1, UMAP_2)) +
      cell_points(size = size, pixels = 700, colour = background) +
      cell_points(data = cells, size = size, pixels = 700, colour = colour, alpha = alpha) +
      ggplot2::labs(title = groups[[i]], x = NULL, y = NULL) + theme_umap(base_size) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0, face = "bold", size = base_size - 0.5),
                     plot.title.position = "plot",
                     plot.margin = ggplot2::margin(0.5, 0.5, 0.5, 2, "mm"))
    patchwork::wrap_plots(c(maps, list(umap)), nrow = 1, widths = c(rep(1, length(samples)), 1.7))
  })
  patchwork::wrap_plots(rows, ncol = 1)
}

# --- Expression summaries (stage 07 `expression`) ---------------------------

#' Dot plot of an expression-summary table, drawn as scCustomize's
#' DotPlot_scCustom draws a Seurat DotPlot: dot size = percent of cells
#' expressing, colour = scaled average expression (viridis "plasma", dark =
#' high), groups from the bottom up in level order, genes along x.
#' @param tab    gene, <group>, pct_exp, avg_exp_scaled (+ group_order, gene_order)
#' @param group  name of the group column
dot_plot <- function(tab, group, group_levels = NULL, gene_levels = NULL, base_size = 6, max_radius = 2.4, x_angle = 45,
                     border = FALSE, pct_breaks = ggplot2::waiver()) {
  d <- data.table::copy(tab); data.table::setnames(d, group, "grp")
  if (is.null(group_levels)) group_levels <- unique(d[order(group_order), as.character(grp)])
  if (is.null(gene_levels)) gene_levels <- unique(d[order(gene_order), gene])
  d[, `:=`(grp = factor(as.character(grp), levels = group_levels), gene = factor(gene, levels = gene_levels))]
  d <- d[!is.na(grp) & !is.na(gene)]
  d[pct_exp == 0, pct_exp := NA_real_]                              # no dot where no cell expresses the gene
  ggplot2::ggplot(d, ggplot2::aes(gene, grp, size = pct_exp, colour = avg_exp_scaled)) +
    ggplot2::geom_point(na.rm = TRUE) +
    ggplot2::scale_radius(range = c(0, max_radius), name = "Percent\nexpressed", breaks = pct_breaks) +
    ggplot2::scale_colour_gradientn(colours = scales::viridis_pal(option = "C", direction = -1)(10), name = "Average\nexpression") +
    ggplot2::guides(size = ggplot2::guide_legend(order = 1, override.aes = list(colour = "black")),
                    colour = ggplot2::guide_colourbar(order = 2, barwidth = grid::unit(2, "mm"), barheight = grid::unit(10, "mm"))) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub(base_size) +
    ggplot2::theme(axis.text.x = if (x_angle == 90) ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5) else
                     ggplot2::element_text(angle = x_angle, hjust = 1),
                   axis.text = ggplot2::element_text(colour = "black"), legend.key.size = grid::unit(2.5, "mm"),
                   legend.spacing.y = grid::unit(1, "mm"),
                   panel.border = if (border) ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.4) else ggplot2::element_blank())
}

#' Grouped bars of one statistic of an expression-summary table: groups along
#' x, one bar per gene (Fig. 6J).
expression_bars <- function(tab, group, group_levels, value = "mean_data", y_title = "Mean expression", base_size = 6) {
  d <- data.table::copy(tab); data.table::setnames(d, c(group, value), c("grp", "value"))
  d[, `:=`(grp = factor(as.character(grp), levels = group_levels), gene = factor(gene, levels = unique(gene[order(gene_order)])))]
  ggplot2::ggplot(d, ggplot2::aes(grp, value, fill = gene)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.85), width = 0.85) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::labs(x = NULL, y = y_title, fill = "Gene") + theme_pub(base_size) +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"), legend.key.size = grid::unit(2.5, "mm"),
                   legend.text = ggplot2::element_text(face = "italic"))
}

#' Stacked violins of per-cell expression: one row per gene, one violin per
#' group, as scCustomize's Stacked_VlnPlot (violins scaled to equal width).
stacked_violins <- function(cells, group, genes, colours, group_levels, title = NULL, base_size = 5.5) {
  d <- data.table::melt(cells[, c(group, genes), with = FALSE], id.vars = group, variable.name = "gene", value.name = "value")
  data.table::setnames(d, group, "grp")
  d[, grp := factor(as.character(grp), levels = group_levels)]
  ggplot2::ggplot(d[!is.na(grp)], ggplot2::aes(grp, value, fill = grp)) +
    ggplot2::geom_violin(scale = "width", linewidth = 0.12, colour = "black") +
    ggplot2::facet_grid(gene ~ ., scales = "free_y", switch = "y") +
    ggplot2::scale_fill_manual(values = colours, guide = "none") + ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(position = "right", breaks = function(l) round(max(l) * 0.8, 1), expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = NULL, y = NULL, title = title) + theme_pub(base_size) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, colour = "black"),
                   strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 0, face = "italic", hjust = 1),
                   panel.spacing = grid::unit(0, "mm"), plot.title = ggplot2::element_text(hjust = 0.5, face = "plain"))
}

#' Violins of a per-cell score by group, with a box plot inside and brackets
#' from the reference group to each other group labelled with the test result
#' (Fig. 4O; as scCustomize::VlnPlot_scCustom with plot_boxplot = TRUE and
#' ggpubr::stat_compare_means). Cells beyond the whiskers are not drawn as
#' points (hundreds of thousands of cells).
#' @param cells  per-cell table with the group column and `score`
#' @param tests  table of signature_tests(): group column, reference, label
score_violins <- function(cells, group, group_levels, colours, tests, y_title, base_size = 6) {
  d <- data.table::copy(cells[, c(group, "score"), with = FALSE]); data.table::setnames(d, group, "grp")
  d[, grp := factor(as.character(grp), levels = group_levels)]
  d <- d[!is.na(grp)]
  t <- data.table::copy(tests); data.table::setnames(t, group, "grp")
  t <- t[nzchar(label)][order(match(grp, group_levels))]
  top <- max(d$score); span <- diff(range(d$score))
  t[, `:=`(x1 = match(reference, group_levels), x2 = match(grp, group_levels),
           y = top + span * (0.06 + 0.09 * (seq_len(.N) - 1)))]
  ggplot2::ggplot(d, ggplot2::aes(grp, score)) +
    ggplot2::geom_violin(ggplot2::aes(fill = grp), scale = "width", linewidth = 0.2, colour = "black", trim = TRUE) +
    ggplot2::geom_boxplot(width = 0.12, fill = "grey80", colour = "black", linewidth = 0.2, outlier.shape = NA) +
    ggplot2::geom_segment(data = t, ggplot2::aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
    ggplot2::geom_segment(data = t, ggplot2::aes(x = x1, xend = x1, y = y, yend = y - span * 0.02), inherit.aes = FALSE, linewidth = 0.25) +
    ggplot2::geom_segment(data = t, ggplot2::aes(x = x2, xend = x2, y = y, yend = y - span * 0.02), inherit.aes = FALSE, linewidth = 0.25) +
    ggplot2::geom_text(data = t, ggplot2::aes(x = (x1 + x2) / 2, y = y, label = label), inherit.aes = FALSE,
                       vjust = -0.1, size = base_size / ggplot2::.pt) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") + ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::labs(x = NULL, y = y_title) + theme_pub(base_size) +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

# --- Composition bars with a few categories of interest ---------------------

#' Stacked bar that keeps the categories of interest and sums the rest as
#' "other" (Fig. 6A-B, 7A-B). `tab`: x, fill and Percent (shares that add to 1
#' within x). With `label = TRUE` the percentage of each kept category is
#' written on its segment.
focus_bar <- function(tab, x, fill, keep, colours, x_levels, y_title, other = "Other cell types", other_colour = "grey88",
                      label = TRUE, x_title = NULL, base_size = 6) {
  t <- data.table::copy(tab); data.table::setnames(t, c(x, fill), c("x", "fill"))
  t[, fill := ifelse(fill %chin% keep, as.character(fill), other)]
  t <- t[, .(Percent = sum(Percent)), by = .(x, fill)]
  t[, Percent := Percent / sum(Percent), by = x]
  lev <- c(other, keep)                                              # the categories of interest at the bottom of the bar
  t[, `:=`(x = factor(as.character(x), levels = x_levels), fill = factor(fill, levels = lev))]
  t <- t[!is.na(x)]
  cols <- c(stats::setNames(other_colour, other), colours[keep])
  p <- ggplot2::ggplot(t, ggplot2::aes(x, Percent, fill = fill)) + ggplot2::geom_col(width = 0.85) +
    ggplot2::scale_fill_manual(values = cols, breaks = lev, name = NULL) +
    ggplot2::scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.25), limits = c(0, 1.0001)) +
    ggplot2::labs(x = x_title, y = y_title) + theme_pub(base_size) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), axis.text = ggplot2::element_text(colour = "black"),
                   legend.key.size = grid::unit(2.5, "mm"))
  if (label && length(keep) == 1L) p <- p +
    ggplot2::geom_text(data = t[fill %in% keep], ggplot2::aes(y = Percent, label = sprintf("%.1f%%", 100 * Percent)), vjust = -0.4,
                       size = base_size * 0.26, family = pub_font())
  p
}

#' Pie of the shares of a few categories (Spp1 source; figures/fig4.R SPP1_SOURCE): `tab` with `category` and
#' `share` (adds to 1); the percentage is written in each slice.
share_pie <- function(tab, colours, title = NULL, base_size = 6) {
  t <- data.table::copy(tab)[order(-share)]
  t[, category := factor(category, levels = category)]
  ggplot2::ggplot(t, ggplot2::aes(x = 1, y = share, fill = category)) +
    ggplot2::geom_col(width = 1, colour = "white", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f%%", 100 * share)), position = ggplot2::position_stack(vjust = 0.5),
                       size = base_size * 0.3, family = pub_font()) +
    ggplot2::coord_polar(theta = "y") + ggplot2::scale_fill_manual(values = colours, name = NULL) +
    ggplot2::labs(title = title) + ggplot2::theme_void(base_size = base_size, base_family = pub_font()) +
    ggplot2::theme(legend.position = "top", legend.key.size = grid::unit(2.5, "mm"),
                   plot.title = ggplot2::element_text(hjust = 0.5, size = base_size + 1))
}
