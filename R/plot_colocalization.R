# Plot builders for the co-localization panels: niche triangle heatmaps
# (Fig. 6D, 7G), mouse-level support, radius sensitivity and
# the condition-level target pairs. Ported from
# Rscripts/plot_publication_niche_colocalization_figures.R (layout unchanged)
# and the plotting block of cell_colocalization_replicate_aware.R.
# Functions only: sourcing this file has no side effects.
# Inputs: stage-11 tables (results/11_colocalization/) and stage 08 prevalence.

theme_coloc <- function(base_size = 7.2) {
  ggplot2::theme_classic(base_size = base_size, base_family = pub_font()) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.title = ggplot2::element_text(size = base_size),
      axis.text = ggplot2::element_text(size = base_size - 0.5, colour = "black"),
      legend.title = ggplot2::element_text(size = base_size - 0.2),
      legend.text = ggplot2::element_text(size = base_size - 0.5),
      strip.text = ggplot2::element_text(size = base_size, face = "bold"),
      plot.title = ggplot2::element_text(size = base_size + 0.8, face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.3, colour = "#4D4D4D"),
      plot.tag = ggplot2::element_text(size = 8, face = "bold"),
      panel.grid = ggplot2::element_blank())
}

#' q labels as in the legacy figures.
coloc_q <- function(x) ifelse(is.na(x), "q=NA", ifelse(x < 0.001, "q<0.001",
                              ifelse(x < 0.01, sprintf("q=%.4f", x), sprintf("q=%.3f", x))))

#' Symmetric niche matrix of `value` (pairs with >= min_mice mice).
coloc_matrix <- function(summ, niche, value = "mean_mouse_permutation_z", min_mice = 3L) {
  ct <- unique(c(summ$cell_type_A, summ$cell_type_B))
  ct <- ct[order(tolower(ct), ct)]      # the legacy (macOS locale) order on any platform
  m <- matrix(NA_real_, length(ct), length(ct), dimnames = list(ct, ct))
  x <- summ[niche_id == niche & n_mice >= min_mice]
  i <- match(x$cell_type_A, ct); j <- match(x$cell_type_B, ct)
  m[cbind(i, j)] <- x[[value]]; m[cbind(j, i)] <- x[[value]]
  m
}

#' Cell types with no estimable entry (dropped from the display only).
coloc_omitted <- function(m) {
  r <- rowSums(is.finite(m)) > 0L; c <- colSums(is.finite(m)) > 0L
  if (!identical(unname(r), unname(c))) stop("Row/column estimability mismatch in symmetric matrix")
  rownames(m)[!r]
}

#' Symmetric niche matrix of `value` from the pooled analysis (stage 11
#' `pooled`, primary graph): estimable pairs only. `order`: cell types in the
#' order to draw (default alphabetical); `same_type = FALSE` leaves out the
#' pairs of a cell type with itself.
pooled_coloc_matrix <- function(tab, niche, value, order = NULL, same_type = TRUE) {
  ct <- unique(c(tab$cell_type_A, tab$cell_type_B))
  ct <- if (is.null(order)) ct[order(tolower(ct), ct, method = "radix")] else c(intersect(order, ct), setdiff(ct, order))
  m <- matrix(NA_real_, length(ct), length(ct), dimnames = list(ct, ct))
  x <- tab[niche_id == niche & estimable == TRUE & (same_type | cell_type_A != cell_type_B)]
  i <- match(x$cell_type_A, ct); j <- match(x$cell_type_B, ct)
  m[cbind(i, j)] <- x[[value]]; m[cbind(j, i)] <- x[[value]]
  m
}

#' Upper-triangle heatmap, unclustered, saturated at +/- z_limit (legend
#' ticks at 0, +/- inner_break and the limit). `open = TRUE` uses an open
#' scale instead: symmetric about 0 and wide enough for every value.
coloc_triangle <- function(m, title, z_limit = 7, fontsize = 7.2, legend_title = "Mean mouse z", inner_break = 3,
                           open = FALSE, angle_col = 45) {
  keep <- !rownames(m) %in% coloc_omitted(m)
  m <- m[keep, keep, drop = FALSE]
  m[lower.tri(m)] <- NA
  if (open) {
    z_limit <- max(abs(m), na.rm = TRUE)
    lb <- pretty(c(-z_limit, z_limit), n = 6); lb <- lb[abs(lb) <= z_limit]; ll <- as.character(lb)
  } else {
    lb <- c(-z_limit, -inner_break, 0, inner_break, z_limit)
    ll <- c(paste0("<= -", z_limit), -inner_break, "0", inner_break, paste0(">= ", z_limit))
  }
  m <- pmax(pmin(m, z_limit), -z_limit)
  pheatmap_element(m, legend_title = legend_title, fontsize = fontsize, left_mm = 12, main = title,
                   cluster_rows = FALSE, cluster_cols = FALSE, border_color = NA, na_col = "white",
                   color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdYlBu")))(100),
                   breaks = seq(-z_limit, z_limit, length.out = 101),
                   legend_breaks = lb, legend_labels = ll,
                   fontsize_row = fontsize - 0.2, fontsize_col = fontsize - 0.2, angle_col = angle_col)
}

#' Upper-triangle heat map at final size, laid out as the panel of the
#' manuscript figure: row labels at the right, column labels written downwards
#' from the diagonal (so they sit next to their column, not at the bottom),
#' colour bar in the empty lower-left corner. The size follows from the cell
#' size, the text size and the labels, so the panel is placed at 100%.
#' Colours and scale as `coloc_triangle()`.
#' @param labels  named character: plotmath strings for cell types whose label
#'   needs superscripts; other cell types are written as they are named.
#' @param diagonal  how the pairs of a cell type with itself are drawn when they
#'   hold no value (they are not tested in the pooled analysis): "grey" (filled
#'   with `diagonal_colour`, a colour that is not on the scale), "outline" (empty
#'   box with a thin outline), "zero" (the colour of 0, as the submitted panel)
#'   or "blank" (nothing; the column labels then start in the empty cell).
#' @return list(plot, width_mm, height_mm)
coloc_triangle_final <- function(m, title = "", z_limit = 7, legend_title = "z-score", inner_break = 3, open = FALSE,
                                 cell_mm = 1.75, fontsize = 5, title_size = 6.5, labels = NULL, bar_mm = c(1.8, 10),
                                 diagonal = c("grey", "outline", "zero", "blank"), diagonal_colour = "grey85") {
  diagonal <- match.arg(diagonal)
  keep <- !rownames(m) %in% coloc_omitted(m)
  m <- m[keep, keep, drop = FALSE]
  m[lower.tri(m)] <- NA
  if (open) {
    z_limit <- max(abs(m), na.rm = TRUE)
    lb <- pretty(c(-z_limit, z_limit), n = 4); lb <- lb[abs(lb) <= z_limit]; ll <- as.character(lb)   # few ticks: the bar is short
  } else {
    lb <- c(-z_limit, -inner_break, 0, inner_break, z_limit)
    ll <- c(paste0("<= -", z_limit), -inner_break, "0", inner_break, paste0(">= ", z_limit))
  }
  pal <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdYlBu")))(100)
  shade <- function(v) pal[pmin(100L, pmax(1L, ceiling((pmax(pmin(v, z_limit), -z_limit) + z_limit) / (2 * z_limit) * 100)))]
  n <- nrow(m); fam <- pub_font()
  gp <- grid::gpar(fontsize = fontsize, fontfamily = fam)
  lab <- lapply(rownames(m), function(x) if (x %in% names(labels)) parse(text = labels[[x]]) else x)
  mm <- function(g) grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE)
  lines <- strsplit(legend_title, "\n", fixed = TRUE)[[1]]
  size <- with_measuring_device(list(
    label = vapply(lab, function(x) mm(grid::textGrob(x, gp = gp)), 0),
    tick = max(vapply(ll, function(x) mm(grid::textGrob(x, gp = gp)), 0)),
    legend = max(vapply(lines, function(x) mm(grid::textGrob(x, gp = gp)), 0))))
  # geometry in mm from the top-left corner
  pad <- 0.5; gap <- 0.6; line_mm <- fontsize * 0.3528 * 1.15
  head <- if (nzchar(title)) title_size * 0.3528 * 1.5 else 0
  x0 <- pad; y0 <- pad + head; side <- n * cell_mm
  col_x <- x0 + (seq_len(n) - 0.5) * cell_mm
  empty_diag <- which(is.na(diag(m)))
  boxed <- diagonal != "blank" | !is.na(diag(m))                       # is there a box at the top of the column?
  col_top <- y0 + (seq_len(n) - 1 + boxed) * cell_mm + gap             # label starts under the diagonal cell (in it, if left blank)
  col_end <- col_top + size$label
  width <- x0 + side + gap + max(size$label) + pad
  leg_w <- max(bar_mm[1] + 1.2 + size$tick, size$legend)
  leg_h <- length(lines) * line_mm + 0.8 + bar_mm[2] + line_mm / 2     # title, bar, half a tick label below the bar
  under <- col_x - cell_mm / 2 < x0 + leg_w + 1                         # column labels that hang above the colour bar
  height <- max(y0 + side, col_end, max(col_end[under]) + 1 + leg_h) + pad
  X <- function(v) grid::unit(v, "mm"); Y <- function(v) grid::unit(height - v, "mm")
  ij <- which(!is.na(m), arr.ind = TRUE)
  bar_top <- height - pad - line_mm / 2 - bar_mm[2]
  k <- seq_len(100)
  grobs <- c(
    list(grid::rectGrob(X(x0 + (ij[, 2] - 0.5) * cell_mm), Y(y0 + (ij[, 1] - 0.5) * cell_mm), X(cell_mm), X(cell_mm),
                        gp = grid::gpar(fill = shade(m[ij]), col = shade(m[ij]), lwd = 0.2))),
    if (diagonal != "blank" && length(empty_diag)) {
      fill <- switch(diagonal, grey = diagonal_colour, zero = shade(0), outline = NA)
      inset <- if (diagonal == "outline") 0.15 else 0                    # the outline is drawn inside the cell
      list(grid::rectGrob(X(x0 + (empty_diag - 0.5) * cell_mm), Y(y0 + (empty_diag - 0.5) * cell_mm), X(cell_mm - inset), X(cell_mm - inset),
                          gp = grid::gpar(fill = fill, col = if (diagonal == "outline") "grey55" else fill, lwd = if (diagonal == "outline") 0.5 else 0.2)))
    },
    if (nzchar(title)) list(grid::textGrob(title, X(x0 + side / 2), Y(pad), just = c("centre", "top"),
                                           gp = grid::gpar(fontsize = title_size, fontfamily = fam))),
    lapply(seq_len(n), function(i) grid::textGrob(lab[[i]], X(x0 + side + gap), Y(y0 + (i - 0.5) * cell_mm), just = c("left", "centre"), gp = gp)),
    lapply(seq_len(n), function(j) grid::textGrob(lab[[j]], X(col_x[j]), Y(col_top[j]), rot = 90, just = c("right", "centre"), gp = gp)),
    list(grid::rectGrob(X(x0), Y(bar_top + bar_mm[2] * (1 - (k - 0.5) / 100)), X(bar_mm[1]), X(bar_mm[2] / 100), just = c("left", "centre"),
                        gp = grid::gpar(fill = pal, col = pal, lwd = 0.2)),
         grid::textGrob(ll, X(x0 + bar_mm[1] + 0.7), Y(bar_top + bar_mm[2] * (1 - (lb + z_limit) / (2 * z_limit))), just = c("left", "centre"), gp = gp),
         grid::segmentsGrob(X(x0 + bar_mm[1]), Y(bar_top + bar_mm[2] * (1 - (lb + z_limit) / (2 * z_limit))), X(x0 + bar_mm[1] + 0.4),
                            Y(bar_top + bar_mm[2] * (1 - (lb + z_limit) / (2 * z_limit))), gp = grid::gpar(lwd = 0.4)),
         grid::textGrob(paste(lines, collapse = "\n"), X(x0), Y(bar_top - 0.8), just = c("left", "bottom"),
                        gp = grid::gpar(fontsize = fontsize, fontfamily = fam, lineheight = 0.95))))
  tree <- grid::gTree(children = do.call(grid::gList, grobs),
                      vp = grid::viewport(width = grid::unit(width, "mm"), height = grid::unit(height, "mm")))
  list(plot = patchwork::wrap_elements(full = tree), width_mm = width, height_mm = height)
}

#' Target-pair labels and pair_id <-> target_pair map from params.
coloc_targets <- function(target_pairs, labels) {
  data.table::rbindlist(lapply(target_pairs, function(t) data.table::data.table(target_pair = t$id)))[
    , pair_label := unname(unlist(labels)[target_pair])][]
}

#' S9a: niche prevalence per mouse. `cond_shapes` (optional) gives each
#' condition its own point shape; `cond_labels` renames the key entries.
prevalence_panel <- function(prev, cond_levels, cond_colours, niches, cond_shapes = NULL, cond_labels = ggplot2::waiver()) {
  if (is.null(cond_shapes)) cond_shapes <- stats::setNames(rep(16, length(cond_levels)), cond_levels)
  p <- data.table::copy(prev)
  p[, `:=`(niche_id = factor(niche_id, levels = niches), condition = factor(condition, levels = cond_levels),
           niche_percent = 100 * niche_fraction)]
  ggplot2::ggplot(p, ggplot2::aes(condition, niche_percent, colour = condition)) +
    ggplot2::geom_boxplot(ggplot2::aes(group = condition), width = 0.58, outlier.shape = NA,
                          colour = "#4D4D4D", fill = "white", linewidth = 0.35, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = condition), position = ggplot2::position_jitter(width = 0.10, height = 0, seed = 1),
                        size = 1.25, alpha = 0.9) +
    ggplot2::facet_wrap(~ niche_id, ncol = 4, scales = "free_y") +
    ggplot2::scale_colour_manual(values = cond_colours, labels = cond_labels, drop = FALSE) +
    ggplot2::scale_shape_manual(values = cond_shapes, labels = cond_labels, drop = FALSE) +
    ggplot2::labs(x = NULL, y = "Cells assigned to niche (% per mouse)",
                  title = "Niche prevalence by tissue piece (taken as mice)",
                  subtitle = "Boxes: median and IQR; whiskers: 1.5 x IQR; points: mapped mice") +
    theme_coloc() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "bottom",
                   legend.title = ggplot2::element_blank())
}

#' Mouse level: five prespecified pairs in T6 and T7 at 40 um, one point per mouse.
#' `cond_shapes` and `cond_labels` as in prevalence_panel().
focal_pair_panel <- function(pts, tests, targets, cond_levels, cond_colours, cond_shapes = NULL, cond_labels = ggplot2::waiver()) {
  if (is.null(cond_shapes)) cond_shapes <- stats::setNames(rep(16, length(cond_levels)), cond_levels)
  lev <- targets$pair_label
  pts <- merge(data.table::copy(pts)[estimable == TRUE], targets, by = "target_pair")
  pts[, `:=`(niche_id = factor(niche_id, levels = c("T6", "T7")), pair_label = factor(pair_label, levels = lev),
             condition = factor(condition, levels = cond_levels))]
  tests <- merge(data.table::copy(tests), targets, by = "target_pair")
  tests[, `:=`(niche_id = factor(niche_id, levels = c("T6", "T7")), pair_label = factor(pair_label, levels = lev),
               q_label = coloc_q(q_value_BH_within_niche))]
  tests <- merge(tests, pts[, .(label_y = max(log2_enrichment, na.rm = TRUE) + 0.10), by = .(niche_id, pair_label)],
                 by = c("niche_id", "pair_label"), all.x = TRUE)
  ggplot2::ggplot(pts, ggplot2::aes(pair_label, log2_enrichment, colour = condition)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#808080", linewidth = 0.35, linetype = "dashed") +
    ggplot2::geom_boxplot(ggplot2::aes(group = pair_label), width = 0.58, outlier.shape = NA,
                          colour = "#4D4D4D", fill = "white", linewidth = 0.35, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = condition), position = ggplot2::position_jitter(width = 0.10, height = 0, seed = 1),
                        size = 1.35, alpha = 0.9) +
    ggplot2::geom_text(data = tests, ggplot2::aes(pair_label, label_y, label = q_label), inherit.aes = FALSE,
                       size = 2.35, family = pub_font(), vjust = 0) +
    ggplot2::facet_wrap(~ niche_id, nrow = 1) +
    ggplot2::scale_colour_manual(values = cond_colours, labels = cond_labels, drop = FALSE) +
    ggplot2::scale_shape_manual(values = cond_shapes, labels = cond_labels, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.22))) +
    ggplot2::labs(x = NULL, y = "log2(observed / expected adjacency)",
                  title = "Prespecified immune-cell associations within T6 and T7",
                  subtitle = "Two-sided mouse-level Wilcoxon tests vs 0; BH correction across five pairs within each niche") +
    theme_coloc() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 28, hjust = 1), legend.position = "none")
}

#' S11a-b: matched mouse estimates at 30/50 vs 40 um.
radius_scatter_panel <- function(matched, metrics) {
  sc <- rbind(matched[, .(comparison = "30 um vs 40 um", primary_40um = radius_40um, sensitivity_value = radius_30um)],
              matched[, .(comparison = "50 um vs 40 um", primary_40um = radius_40um, sensitivity_value = radius_50um)])
  lab <- merge(data.table::copy(metrics), sc[, .(x = min(primary_40um), y = max(sensitivity_value)), by = comparison],
               by = "comparison")
  lab[, metric_label := sprintf("rho = %.3f\nmedian |delta| = %.3f\nn = %s matched estimates",
                                spearman_rho, median_absolute_difference, format(n_matched, big.mark = ","))]
  ggplot2::ggplot(sc, ggplot2::aes(primary_40um, sensitivity_value)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#B2182B", linewidth = 0.45) +
    ggplot2::geom_point(size = 0.32, alpha = 0.14, colour = "#2B5C8A") +
    ggplot2::geom_text(data = lab, ggplot2::aes(x, y, label = metric_label), inherit.aes = FALSE,
                       hjust = 0, vjust = 1, size = 2.35, family = pub_font()) +
    ggplot2::facet_wrap(~ comparison, nrow = 1) + ggplot2::coord_equal() +
    ggplot2::labs(x = "40-um mouse-level log2 enrichment", y = "Sensitivity-radius mouse-level log2 enrichment",
                  title = "Global agreement across fixed-radius definitions",
                  subtitle = "Descriptive Spearman correlation across matched mouse-niche-cell-pair estimates") +
    theme_coloc()
}

#' S11c: the five T6/T7 pairs across radii, one line per mouse.
radius_focal_panel <- function(foc, tests, targets) {
  lev <- targets$pair_label
  foc <- merge(data.table::copy(foc), targets, by = "target_pair")
  foc[, `:=`(niche_id = factor(niche_id, levels = c("T6", "T7")), pair_label = factor(pair_label, levels = lev))]
  tests <- merge(data.table::copy(tests), targets, by = "target_pair")
  tests[, `:=`(niche_id = factor(niche_id, levels = c("T6", "T7")), pair_label = factor(pair_label, levels = lev),
               q_label = coloc_q(q_value_BH_within_niche_radius),
               hj = data.table::fifelse(radius_um == 30L, 0, data.table::fifelse(radius_um == 50L, 1, 0.5)))]
  pos <- foc[, .(label_y = max(log2_enrichment, na.rm = TRUE) + 0.08), by = .(niche_id, pair_label, radius_um)]
  pos[radius_um == 40L, label_y := label_y + 0.11]
  tests <- merge(tests, pos, by = c("niche_id", "pair_label", "radius_um"), all.x = TRUE)
  ggplot2::ggplot(foc, ggplot2::aes(radius_um, log2_enrichment, group = mouse_id)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#808080", linewidth = 0.30, linetype = "dashed") +
    ggplot2::geom_line(colour = "#9E9E9E", linewidth = 0.25, alpha = 0.45) +
    ggplot2::geom_point(colour = "#777777", size = 0.55, alpha = 0.65) +
    ggplot2::stat_summary(ggplot2::aes(group = 1), fun = stats::median, geom = "line", colour = "#B2182B", linewidth = 0.75) +
    ggplot2::stat_summary(ggplot2::aes(group = 1), fun = stats::median, geom = "point", colour = "#B2182B", size = 1.15) +
    ggplot2::geom_text(data = tests, ggplot2::aes(radius_um, label_y, label = q_label, hjust = hj), inherit.aes = FALSE,
                       size = 2.35, family = pub_font(), vjust = 0) +
    ggplot2::facet_grid(niche_id ~ pair_label, labeller = ggplot2::labeller(pair_label = ggplot2::label_wrap_gen(14))) +
    ggplot2::scale_x_continuous(breaks = c(30, 40, 50)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.24))) +
    ggplot2::labs(x = "Neighborhood radius (um)", y = "log2(observed / expected adjacency)",
                  title = "Focal T6/T7 conclusions across 30-, 40-, and 50-um radii",
                  subtitle = "Grey: individual mice; red: median; q: BH-adjusted within each niche and radius") +
    theme_coloc() + ggplot2::theme(strip.text.x = ggplot2::element_text(size = 6.7))
}

#' Mouse level: targeted pairs by condition (all tumor-object cells), one point per mouse.
condition_pair_panel <- function(mouse, targets, cond_levels, cond_colours) {
  d <- merge(data.table::copy(mouse), targets, by.x = "pair_id", by.y = "target_pair")
  d[, `:=`(condition = factor(condition, levels = cond_levels), pair_label = factor(pair_label, levels = targets$pair_label))]
  ggplot2::ggplot(d, ggplot2::aes(condition, log2_enrichment, colour = condition)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.35, linetype = 2, colour = "grey50") +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.55, colour = "#4D4D4D", fill = "white", linewidth = 0.35) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.08, height = 0, seed = 1), size = 1.35) +
    ggplot2::facet_wrap(~ pair_label, nrow = 1, scales = "free_y", labeller = ggplot2::label_wrap_gen(14)) +
    ggplot2::scale_colour_manual(values = cond_colours, drop = FALSE) +
    ggplot2::labs(x = NULL, y = "log2(observed / expected adjacency)",
                  title = "Targeted cell-pair adjacency within 40 um, by condition",
                  subtitle = "Each point is one mouse; labels permuted within FOV") +
    theme_coloc() + ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}

#' Mouse-level figure (not in the manuscript), panel D: 2 x 2 factorial coefficients (95% CI, BH q across the five pairs per term).
condition_coef_panel <- function(coefs, targets, term_labels) {
  d <- merge(data.table::copy(coefs)[term %chin% names(term_labels)], targets, by.x = "pair_id", by.y = "target_pair")
  d[, `:=`(term = factor(unname(term_labels[term]), levels = rev(unname(term_labels))),
           pair_label = factor(pair_label, levels = targets$pair_label), q_label = coloc_q(q_value_BH))]
  ggplot2::ggplot(d, ggplot2::aes(estimate, term)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#777777") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = conf_low, xmax = conf_high), height = 0.18, linewidth = 0.45) +
    ggplot2::geom_point(size = 1.6, colour = "#005A54") +
    ggplot2::geom_text(ggplot2::aes(label = q_label), vjust = -0.9, size = 2.1, family = pub_font()) +
    ggplot2::facet_wrap(~ pair_label, nrow = 1, labeller = ggplot2::label_wrap_gen(14)) +
    ggplot2::labs(x = "Coefficient (log2 enrichment; 95% CI)", y = NULL,
                  title = "Mouse-level 2 x 2 factorial model",
                  subtitle = "OLS per pair; q: BH across the five pairs within each term") +
    theme_coloc()
}

#' Stage-11 / stage-08 table reader.
read_coloc_table <- function(stage, sub, file, root, paths) {
  p <- if (is.null(sub)) results_path(stage, file, root = root, paths = paths)
       else results_path(stage, sub, file, root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run scripts/", stage, ".R first")
  data.table::fread(p)
}
