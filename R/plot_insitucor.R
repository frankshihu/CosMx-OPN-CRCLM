# Plot builders for the InSituCor panels: pooled heatmaps (Fig. 7K, Supplementary Fig. 10) and the
# mouse-level replication figure (figS_insitucor_mouse.R). Ported from the InSituCor block of
# Rscripts/scratch_space_code.R (pheatmap defaults kept, so the clustering is
# the published one) and Rscripts/plot_insitucor_mouse_replication_2026.R.
# Functions only: sourcing this file has no side effects.
# Inputs are stage-12 tables (results/12_insitucor/02_source_data/).

#' Rebuild a matrix from a stage-12 long table, in the deposited row/col order.
long_to_matrix <- function(d, row, col, value) {
  d <- data.table::as.data.table(d)
  rn <- unique(d[order(get(paste0(row, "_order")))][[row]])
  cn <- unique(d[order(get(paste0(col, "_order")))][[col]])
  M <- matrix(NA_real_, length(rn), length(cn), dimnames = list(rn, cn))
  M[cbind(match(d[[row]], rn), match(d[[col]], cn))] <- d[[value]]
  M
}

#' pheatmap with default clustering (as published), a titled colour bar and the
#' journal font (see pheatmap_element() in plotting.R).
pooled_heatmap <- function(M, colours, main, legend_title, fontsize = 6.5, treeheight = 25) {
  pheatmap_element(M, legend_title = legend_title, fontsize = fontsize,
                   color = grDevices::colorRampPalette(colours)(100), main = main,
                   cluster_rows = nrow(M) > 1L, cluster_cols = ncol(M) > 1L,     # nothing to cluster in a single row or column
                   treeheight_row = treeheight, treeheight_col = treeheight, border_color = "grey60")
}

# --- mouse-level replication ------------------------------------------------

theme_replication <- function(base_size = 7) {
  ggplot2::theme_classic(base_size = base_size, base_family = pub_font()) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.title = ggplot2::element_text(size = base_size),
      axis.text = ggplot2::element_text(size = base_size - 0.3, colour = "black"),
      legend.title = ggplot2::element_text(size = base_size - 0.2),
      legend.text = ggplot2::element_text(size = base_size - 0.5),
      strip.text = ggplot2::element_text(size = base_size, face = "bold"),
      plot.title = ggplot2::element_text(size = base_size + 0.8, face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.2, colour = "#444444"),
      panel.grid = ggplot2::element_blank(), plot.title.position = "plot",
      plot.margin = ggplot2::margin(4, 5, 4, 5))
}

#' 95% Wilson score interval for k successes out of n.
wilson_interval <- function(k, n, z = 1.96) {
  p <- k / n
  den <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  cbind(lower = centre - half, upper = centre + half)
}

#' Median and IQR of `value` by `by`.
median_iqr <- function(d, value, by) {
  d[, .(median = stats::median(get(value), na.rm = TRUE), q1 = stats::quantile(get(value), 0.25, na.rm = TRUE),
        q3 = stats::quantile(get(value), 0.75, na.rm = TRUE)), by = by]
}

#' One dot per mouse with the median and IQR in black (panels a, b, d).
#' `cond_labels` renames the key entries (e.g. to add the number of mice).
mouse_dot_panel <- function(d, x, y, cond_colours, cond_shapes, jitter = 0.14, bar_width = 0.16, size = 1.6, labels = NULL,
                            ylim = NULL, expand_top = 0.16, cond_labels = ggplot2::waiver()) {
  st <- median_iqr(d, y, x)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data[[x]], .data[[y]])) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.35, colour = "#888888") +
    ggplot2::geom_point(ggplot2::aes(colour = SampleID, shape = SampleID), size = size, alpha = 0.88,
                        position = ggplot2::position_jitter(width = jitter, height = 0, seed = 1)) +
    ggplot2::geom_errorbar(data = st, ggplot2::aes(x = .data[[x]], ymin = q1, ymax = q3), inherit.aes = FALSE,
                           width = bar_width, linewidth = 0.55, colour = "black") +
    ggplot2::geom_point(data = st, ggplot2::aes(x = .data[[x]], y = median), inherit.aes = FALSE,
                        shape = 95, size = 5.2, colour = "black") +
    ggplot2::scale_colour_manual(values = cond_colours, labels = cond_labels, drop = FALSE) +
    ggplot2::scale_shape_manual(values = cond_shapes, labels = cond_labels, drop = FALSE) +
    theme_replication() + ggplot2::theme(legend.position = "bottom")
  if (!is.null(labels)) p <- p + ggplot2::geom_text(data = labels, ggplot2::aes(y = y, label = label),
                                                    size = 2.15, family = pub_font(), vjust = 0)
  if (is.null(ylim)) p + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, expand_top)))
  else p + ggplot2::coord_cartesian(ylim = ylim)
}

#' Panel c: recurrence of the pooled top-two cell types, with Wilson intervals.
recurrence_panel <- function(primary, module_labels) {
  p <- data.table::copy(primary)
  p[, claim_label := paste0(celltype, " | ", gsub("\n.*", "", module_labels[module]))]
  ci <- wilson_interval(p$mice_top3, p$n_mice)
  p[, `:=`(ci_low = ci[, 1], ci_high = ci[, 2], count_label = paste0(mice_top3, "/", n_mice))]
  p[, count_x := pmin(ci_high + 0.03, 1.04)]
  data.table::setorder(p, module, prespecified_legacy_rank)
  p[, claim_label := factor(claim_label, levels = rev(unique(claim_label)))]
  ggplot2::ggplot(p, ggplot2::aes(fraction_mice_top3, claim_label)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.22,
                           linewidth = 0.45, colour = "#555555") +
    ggplot2::geom_point(size = 2.2, colour = "#147D7E") +
    ggplot2::geom_text(ggplot2::aes(x = count_x, label = count_label), hjust = 0, size = 2.2, family = pub_font()) +
    ggplot2::scale_x_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    ggplot2::labs(title = "Recurrence of leading cell types",
                  subtitle = "Pooled top-two cell types retained in each mouse's top three\n(point: fraction; bars: 95% Wilson CI)",
                  x = "Fraction of mice", y = NULL) +
    theme_replication() + ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

#' Table of the corrected all-cells runs (stage 12 `allcells_tables`).
read_allcells_table <- function(file, root, paths) {
  p <- results_path("12_insitucor", "allcells", "tables", file, root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run scripts/12_insitucor.R allcells and allcells_tables first")
  data.table::fread(p)
}

#' The module of Fig. 7K in several versions, as tiles in one common layout:
#' cell types and genes in the order of the submitted panel's matrix, one panel
#' per version, one colour scale. Genes of a version's module that are not in
#' the submitted module follow at the right; a gene missing from a version's
#' module is left blank.
#' @param long  source, celltype, gene, attribution (+ panel title in `label`)
attribution_comparison <- function(long, celltypes, genes, legend_title = "Attribution r") {
  d <- data.table::copy(long)
  row_levels <- rev(celltypes); col_levels <- c(genes, setdiff(unique(d$gene), genes))
  d[, `:=`(celltype = factor(celltype, levels = row_levels), gene = factor(gene, levels = col_levels),
           label = factor(label, levels = unique(label)))]
  lim <- range(d$attribution, na.rm = TRUE)
  ggplot2::ggplot(d, ggplot2::aes(gene, celltype, fill = attribution)) +
    ggplot2::geom_tile(colour = "grey70", linewidth = 0.1) +
    ggplot2::facet_wrap(~ label, ncol = 2) +
    ggplot2::scale_fill_gradientn(colours = grDevices::colorRampPalette(c("white", "darkblue"))(100), limits = lim, name = legend_title) +
    ggplot2::scale_x_discrete(drop = FALSE, expand = c(0, 0)) + ggplot2::scale_y_discrete(drop = FALSE, expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 5),
                   axis.text.y = ggplot2::element_text(size = 5.5), axis.line = ggplot2::element_blank(),
                   panel.background = ggplot2::element_rect(fill = "grey93", colour = NA),
                   strip.text = ggplot2::element_text(hjust = 0, face = "bold", size = 6.5), legend.key.height = grid::unit(5, "mm"))
}

#' Stage-12 table reader.
read_insitucor_table <- function(file, root, paths) {
  p <- results_path("12_insitucor", "02_source_data", file, root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run scripts/12_insitucor.R first")
  data.table::fread(p)
}
