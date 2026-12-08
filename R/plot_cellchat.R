# Plot builders for the CellChat panels drawn from stage-10 tables
# (results/10_cellchat/02_source_data/): sender -> receiver networks of the
# representative fields as circle plots, and their keys.
# The circle plot follows CellChat's netVisual_circle (nodes on a circle, line
# colour = sender, line width = strength, loops = signaling within a cell
# type) but is drawn with ggplot2 from the saved edge table, so the figure does
# not need the CellChat objects. Functions only: no side effects.

#' Node positions: the cell types of `node_order` clockwise from 12 o'clock,
#' at the same place in every plot.
circle_layout <- function(node_order) {
  a <- pi / 2 - 2 * pi * (seq_along(node_order) - 1) / length(node_order)
  data.table::data.table(node = node_order, x = cos(a), y = sin(a))
}

#' Move values apart until neighbours differ by at least `gap` (order kept):
#' used to keep labels placed around a circle from overlapping.
spread_apart <- function(y, gap) {
  if (length(y) < 2L) return(y)
  o <- order(y); v <- y[o]
  for (it in seq_len(200L)) {
    d <- diff(v)
    if (all(d >= gap - 1e-9)) break
    for (i in which(d < gap)) { m <- (gap - d[i]) / 2; v[i] <- v[i] - m; v[i + 1L] <- v[i + 1L] + m }
  }
  y[o] <- v
  y
}

#' Line width of an edge: `width_min` plus its share of `w_max` times the rest,
#' so the weakest predicted interaction stays visible (as in CellChat).
edge_width <- function(weight, w_max, width_max = 2.2, width_min = 0.1) {
  width_min + (width_max - width_min) * pmin(weight / w_max, 1)
}

#' Label heights in the vertical order of their nodes (`y_node`), then moved apart by `gap`.
keep_order_apart <- function(y_node, y, gap) {
  o <- order(y_node, decreasing = TRUE); v <- y[o]
  if (length(v) > 1L) for (i in 2:length(v)) v[i] <- min(v[i], v[i - 1L])
  v <- -spread_apart(-v, gap)
  y[o] <- v
  y
}

#' One network as a circle plot.
#' @param edges  source, target, weight (one niche)
#' @param nodes  node, n_cells: the cell types present in the field (the others
#'   are drawn as open grey rings)
#' @param w_max  weight drawn at `width_max`; the same value for every plot of a panel
#' @param min_fraction  edges below min_fraction * w_max are not drawn. Default 0:
#'   every predicted interaction is drawn, as in CellChat's netVisual_circle, the
#'   weakest at `width_min` (CellChat: width 0.3 + weight / max * edge.width.max)
#' @param n_max  cell count drawn at the largest node size (shared across plots)
#' @param label_size  if given (pt), the cell types present are named next to their nodes
#' @param loop_length,loop_width  half length (radial) and half width of the oval loops, in units of the circle radius
cellchat_circle <- function(edges, nodes, node_order, node_colours, w_max, n_max, min_fraction = 0,
                            width_max = 2.2, width_min = 0.1, title = NULL, subtitle = NULL, label_size = NULL, label_gap = 0.17,
                            title_face = "bold", title_size = 7.5, loop_length = 0.26, loop_width = 0.14) {
  lay <- circle_layout(node_order)
  nd <- merge(lay, nodes, by = "node", all.x = TRUE)
  nd[, `:=`(present = !is.na(n_cells), colour = unname(node_colours[node]))]
  nd[, size := 1.1 + 2.6 * sqrt(pmin(n_cells, n_max) / n_max)]
  e <- data.table::copy(edges)[weight > 0 & weight >= min_fraction * w_max]
  e[, `:=`(lw = edge_width(weight, w_max, width_max, width_min), colour = unname(node_colours[source]))]
  data.table::setorder(e, weight)                                   # strongest on top
  e <- merge(e, lay[, .(source = node, x0 = x, y0 = y)], by = "source", sort = FALSE)
  e <- merge(e, lay[, .(target = node, x1 = x, y1 = y)], by = "target", sort = FALSE)
  data.table::setorder(e, weight)
  between <- e[source != target]
  # stop the line short of the receiving node, so the arrowhead stays visible
  between[, `:=`(x1 = x0 + 0.93 * (x1 - x0), y1 = y0 + 0.93 * (y1 - y0))]
  loops <- e[source == target]
  # loops (signaling within a cell type): ovals pointing away from the centre, starting at the node,
  # so that even a thick loop stays open (as CellChat draws them)
  t <- seq(0, 2 * pi, length.out = 60)
  loop_path <- loops[, {
    ux <- x0[1]; uy <- y0[1]                                         # radial direction (nodes lie on the unit circle)
    cx <- (1 + loop_length) * ux; cy <- (1 + loop_length) * uy     # centre of the oval; its inner end touches the node
    .(x = cx + loop_length * cos(t) * ux - loop_width * sin(t) * uy,
      y = cy + loop_length * cos(t) * uy + loop_width * sin(t) * ux, lw = lw[1], colour = colour[1])
  }, by = source]
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = nd[present == FALSE], ggplot2::aes(x, y), shape = 1, size = 0.9, stroke = 0.25, colour = "grey75")
  if (nrow(between)) p <- p +
    ggplot2::geom_curve(data = between, ggplot2::aes(x = x0, y = y0, xend = x1, yend = y1, linewidth = lw, colour = colour),
                        curvature = 0.22, alpha = 0.75, lineend = "round",
                        arrow = grid::arrow(length = grid::unit(0.9, "mm"), type = "closed", angle = 22))
  if (nrow(loop_path)) p <- p +
    ggplot2::geom_path(data = loop_path, ggplot2::aes(x, y, group = source, linewidth = lw, colour = colour), alpha = 0.85, lineend = "round")
  lim <- max(1.38, 1.05 + 2 * loop_length); ylim <- c(-lim, lim)
  if (!is.null(label_size)) {
    lim <- 2.25                                                       # room for the names around the circle
    # names stay clear of the loops (signaling within a cell type): further out for a
    # cell type with a loop and for its two neighbours on the circle
    k <- match(loops$source, node_order); n_nd <- length(node_order)       # positions on the circle
    near_loop <- node_order[unique(c(k, (k - 2L) %% n_nd + 1L, k %% n_nd + 1L))]
    nd[, lab_r := ifelse(node %chin% loops$source, 1.25 + 2 * loop_length, ifelse(node %chin% near_loop, 1.5, 1.2))]
    lab <- nd[present == TRUE, .(node, lx = lab_r * x, ly = lab_r * y, y_node = y, side = ifelse(x >= 0, 1, -1))]
    # names on one side keep the order of their nodes around the circle (names further out, next
    # to a loop, could otherwise pass their neighbours) and are never closer than label_gap
    lab[, ly := keep_order_apart(y_node, ly, label_gap), by = side]
    ylim <- range(c(ylim, lab$ly + 0.1, lab$ly - 0.1))                 # names above or below the circle stay inside the panel
    # on a white box, so that a loop passing behind a name does not hide it
    p <- p + ggplot2::geom_label(data = lab, ggplot2::aes(lx, ly, label = node, hjust = ifelse(side > 0, 0, 1)), vjust = 0.5,
                                 size = label_size * 0.3528, family = pub_font(), fill = grDevices::adjustcolor("white", 0.8),
                                 label.size = 0, label.r = grid::unit(0, "mm"), label.padding = grid::unit(0.15, "mm"))
  }
  p + ggplot2::geom_point(data = nd[present == TRUE], ggplot2::aes(x, y, size = size, fill = colour), shape = 21, colour = "white", stroke = 0.25) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_linewidth_identity() + ggplot2::scale_size_identity() +
    ggplot2::coord_equal(xlim = c(-lim, lim), ylim = ylim, clip = "off") +
    ggplot2::labs(title = title, subtitle = subtitle) + ggplot2::theme_void(base_size = 7, base_family = pub_font()) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = title_size, face = title_face, hjust = 0.5, margin = ggplot2::margin(b = 0.5)),
                   plot.subtitle = ggplot2::element_text(size = 5.6, hjust = 0.5, colour = "grey25", lineheight = 0.95,
                                                         margin = ggplot2::margin(b = 0)),
                   plot.margin = ggplot2::margin(1, 1, 1, 1, unit = "mm"))
}

#' Key for the circle plots: the cell types (colour) in `ncol` columns, then
#' the line widths of `width_key` (shares of the strongest edge of a panel).
#' Positions are in mm for a key about (ncol * col_mm + 36) mm wide.
cellchat_key <- function(node_order, node_colours, ncol = 2, col_mm = 37, row_mm = 3.6, width_max = 2.2, width_key = c(0.25, 0.5, 1),
                         width_min = 0.1) {
  k <- data.table::data.table(node = node_order, i = seq_along(node_order) - 1L)
  nrow_k <- ceiling(nrow(k) / ncol)
  k[, `:=`(x = (i %/% nrow_k) * col_mm, y = -(i %% nrow_k) * row_mm)]
  x_w <- ncol * col_mm + 2
  w <- data.table::data.table(share = unlist(width_key))
  w[, `:=`(y = -(seq_len(.N) + 1) * row_mm * 1.25, lw = edge_width(share, 1, width_max, width_min), label = paste0(round(100 * share), "%"))]
  txt <- function(...) ggplot2::geom_text(..., hjust = 0, size = 2.15, family = pub_font())
  ggplot2::ggplot() +
    ggplot2::geom_point(data = k, ggplot2::aes(x, y, fill = unname(node_colours[node])), shape = 21, size = 2.2, colour = "white", stroke = 0.2) +
    txt(data = k, ggplot2::aes(x + 2.2, y, label = node)) +
    ggplot2::annotate("text", x = x_w, y = -row_mm * 0.6, label = "Line width: share of the\nstrongest edge of the panel",
                      hjust = 0, vjust = 0.5, size = 2.15, lineheight = 0.95, family = pub_font()) +
    ggplot2::geom_segment(data = w, ggplot2::aes(x = x_w, xend = x_w + 6, y = y, yend = y, linewidth = lw), colour = "grey35", lineend = "round") +
    txt(data = w, ggplot2::aes(x_w + 8.5, y, label = label)) +
    ggplot2::annotate("point", x = x_w + 3, y = min(w$y) - row_mm * 1.4, shape = 1, size = 0.9, stroke = 0.25, colour = "grey60") +
    ggplot2::annotate("text", x = x_w + 8.5, y = min(w$y) - row_mm * 1.4, label = "cell type not in the field", hjust = 0, size = 2.15, family = pub_font()) +
    ggplot2::scale_fill_identity() + ggplot2::scale_linewidth_identity() +
    ggplot2::scale_x_continuous(limits = c(-2, x_w + 34), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(min(-(nrow_k - 1) * row_mm, min(w$y) - row_mm * 1.4) - row_mm, row_mm * 1.2), expand = c(0, 0)) +
    ggplot2::theme_void(base_size = 7, base_family = pub_font()) + ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 1, unit = "mm"))
}

#' Mouse-level support of the focal findings: the share of the predicted
#' pathway strength carried by the focal sender -> receiver edge, one point
#' per eligible mouse, with "n/N mice detected" from the stage's recurrence table.
cellchat_support_panel <- function(support, recur, cond_colours, cond_shapes) {
  niches <- unique(recur$manuscript_niche)
  s <- data.table::copy(support); r <- data.table::copy(recur)
  s[, `:=`(manuscript_niche = factor(manuscript_niche, levels = niches), condition = sub("__.*$", "", BioRep_ID))]
  s[, condition := factor(condition, levels = names(cond_colours))]
  r[, `:=`(manuscript_niche = factor(manuscript_niche, levels = niches),
           label = sprintf("%d of %d mice", n_mice_detected, n_eligible_mice))]
  # "T1" / "SPP1: High Cycling" / "to High Cycling"
  xl <- stats::setNames(paste0(r$manuscript_niche, "\n", sub(" to ", "\nto ", sub("^(\\S+) (from )?", "\\1: ", r$claim))), r$manuscript_niche)
  ggplot2::ggplot(s, ggplot2::aes(manuscript_niche, focal_fraction)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey75") +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.36, linewidth = 0.3, colour = "grey30") +
    ggplot2::geom_point(ggplot2::aes(colour = condition, shape = condition), size = 1.9, alpha = 0.9,
                        position = ggplot2::position_jitter(width = 0.07, height = 0, seed = 1)) +
    ggplot2::geom_text(data = r, ggplot2::aes(manuscript_niche, Inf, label = label), vjust = 1.4, size = 2.3, family = pub_font()) +
    ggplot2::scale_colour_manual(values = cond_colours, drop = TRUE, name = NULL) +
    ggplot2::scale_shape_manual(values = cond_shapes, drop = TRUE, name = NULL) +
    ggplot2::scale_x_discrete(labels = xl) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = ggplot2::expansion(mult = c(0.04, 0.2))) +
    ggplot2::labs(x = NULL, y = "Focal edge, share of the\npredicted pathway strength") + theme_pub()
}

#' Colour strip of the cell types under a heatmap (as in CellChat's heatmaps),
#' with the cell-type names below it.
celltype_strip <- function(levels, node_colours, base_size = 5, show_labels = TRUE, angle = 90) {
  d <- data.table::data.table(celltype = factor(levels, levels = levels))
  ggplot2::ggplot(d, ggplot2::aes(celltype, 1, fill = celltype)) + ggplot2::geom_tile(colour = "white", linewidth = 0.1) +
    ggplot2::scale_fill_manual(values = node_colours, guide = "none") +
    ggplot2::scale_x_discrete(expand = c(0, 0), drop = FALSE) + ggplot2::scale_y_continuous(expand = c(0, 0), breaks = NULL) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub(base_size) +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.text.x = if (show_labels) ggplot2::element_text(angle = angle, hjust = 1, vjust = if (angle == 90) 0.5 else 1,
                                                                        colour = "black") else ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(0, 0.3, 0.3, 0.3, "mm"))
}

#' The pathway totals as CellChat's netAnalysis_signalingRole_heatmap draws them:
#' -1/log(total); totals of 0 give 0, and totals >= 1 (for which -1/log is negative or
#' infinite) get evenly spaced values from 1.1 to 1.5 times the largest of the others, in the
#' order of their totals, as in CellChat.
cellchat_bar_scale <- function(total) {
  v <- -1 / log(total)
  v[is.na(v)] <- 0
  big <- which(is.infinite(v) | v < 0)
  if (length(big)) {
    ok <- v[-big]; m <- if (length(ok)) max(ok) else 1
    v[big] <- seq(1.1 * m, 1.5 * m, length.out = length(big))[rank(total[big], ties.method = "first")]
  }
  v
}

#' Outgoing or incoming signaling by pathway (rows) and cell type (columns), as
#' CellChat's netAnalysis_signalingRole_heatmap: each row scaled to its maximum,
#' total strength per cell type on top (bars in the cell-type colours), total per
#' pathway on the right, and the colour strip of the cell types at the bottom.
#' @param y_size  size (pt) of the pathway names (default base_size - 1)
#' @param x_size  size (pt) of the cell-type names under the strip (default base_size)
#' @param compact_legend  colour bar narrow, with its title turned along it (for small panels)
#' @param bar_scale  scale of the pathway totals at the right: "cellchat" = -1/log(total), the
#'   compressed scale of CellChat's netAnalysis_signalingRole_heatmap; "linear" = the totals
#' @param bar_axes  show the axes of the two bar plots (as CellChat does)
signaling_heatmap <- function(roles, node_order, node_colours, title = NULL, base_size = 5, pathways = NULL, show_x = TRUE,
                              y_size = base_size - 1, x_size = base_size, strip_rows = 1.2, compact_legend = FALSE,
                              bar_scale = c("cellchat", "linear"), bar_axes = FALSE) {
  bar_scale <- match.arg(bar_scale)
  d <- data.table::copy(roles)[celltype %chin% node_order]
  d[is.na(strength), strength := 0]
  if (is.null(pathways)) pathways <- d[, .(s = sum(strength)), by = pathway][s > 0][order(-s), pathway]
  d <- d[pathway %chin% pathways]
  pathways <- pathways[pathways %chin% d$pathway]                    # rows only for pathways of this field
  d[, relative := if (max(strength) > 0) strength / max(strength) else 0, by = pathway]
  present <- intersect(node_order, unique(d$celltype))
  d[, `:=`(pathway = factor(pathway, levels = rev(pathways)), celltype = factor(celltype, levels = present))]
  th <- theme_pub(base_size) + ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_line(linewidth = 0.15),
                                               plot.margin = ggplot2::margin(0.3, 0.3, 0, 0.3, "mm"))
  # the colour strip of the cell types is drawn inside the plot, under the heatmap, so that the
  # cell-type names follow right below it (as in CellChat); its height in rows of the heatmap
  n_pw <- length(pathways); n_ct <- length(present)
  strip_h <- max(strip_rows, 0.03 * n_pw); strip_gap <- 0.25 * strip_h
  # the heatmap and the bars at its right share one fixed y range (rows 1..n_pw plus the strip),
  # so that every bar stays level with its row
  y_lim <- c(0.5 - strip_gap - strip_h, n_pw + 0.5)
  y_coord <- ggplot2::coord_cartesian(ylim = y_lim, expand = FALSE, clip = "off")
  main <- ggplot2::ggplot(d, ggplot2::aes(celltype, pathway, fill = relative)) + ggplot2::geom_tile(colour = "white", linewidth = 0.1) +
    ggplot2::annotate("rect", xmin = seq_len(n_ct) - 0.5, xmax = seq_len(n_ct) + 0.5, ymin = 0.5 - strip_gap - strip_h, ymax = 0.5 - strip_gap,
                      fill = unname(node_colours[present]), colour = "white", linewidth = 0.1) +
    ggplot2::annotate("rect", xmin = 0.5, xmax = n_ct + 0.5, ymin = 0.5, ymax = n_pw + 0.5, fill = NA, colour = "grey40", linewidth = 0.2) +
    ggplot2::scale_fill_gradientn(colours = grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "BuGn"))(50), limits = c(0, 1),
                                  breaks = c(0, 1), name = "Relative\nstrength") +
    ggplot2::scale_x_discrete(expand = c(0, 0), drop = FALSE) + ggplot2::scale_y_discrete(drop = FALSE) + y_coord +
    ggplot2::labs(x = NULL, y = NULL) + th +
    ggplot2::theme(axis.text.x = if (show_x) ggplot2::element_text(size = x_size, angle = 90, hjust = 1, vjust = 0.5, colour = "black") else ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = y_size), legend.key.width = grid::unit(1.5, "mm"),
                   legend.key.height = grid::unit(4, "mm"))
  ax_txt <- ggplot2::element_text(size = max(base_size - 1.5, 2.5), colour = "black")
  top <- ggplot2::ggplot(d[, .(s = sum(strength)), by = celltype], ggplot2::aes(celltype, s, fill = celltype)) + ggplot2::geom_col(width = 0.9) +
    ggplot2::scale_fill_manual(values = node_colours, guide = "none") + ggplot2::scale_x_discrete(expand = c(0, 0), drop = FALSE) +
    ggplot2::scale_y_continuous(expand = c(0, 0), breaks = if (bar_axes) function(l) c(0, signif(0.9 * l[2], 1)) else NULL) +
    ggplot2::labs(x = NULL, y = NULL, title = title) + th +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(), axis.text.y = ax_txt,
                   plot.title = ggplot2::element_text(size = base_size + 1, face = "plain", hjust = 0.5))
  # pathway totals; CellChat draws them on the compressed scale -1/log(total) (cellchat_bar_scale),
  # so that weak pathways stay visible next to a dominant one
  tot <- d[, .(s = sum(strength)), by = pathway]
  if (bar_scale == "cellchat") tot[, s := cellchat_bar_scale(s)]
  tot[, pathway := factor(pathway, levels = levels(d$pathway))]
  right <- ggplot2::ggplot(tot, ggplot2::aes(s, pathway)) + ggplot2::geom_col(fill = "grey35", width = 0.85) +
    ggplot2::scale_y_discrete(drop = FALSE) + y_coord +
    ggplot2::scale_x_continuous(expand = c(0, 0), breaks = if (bar_axes) scales::breaks_pretty(3) else NULL) +
    ggplot2::labs(x = NULL, y = NULL) + th +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(size = max(base_size - 1.5, 2.5), colour = "black", angle = 90, hjust = 1, vjust = 0.5))
  if (compact_legend) main <- main + ggplot2::guides(fill = ggplot2::guide_colourbar(
    title.position = "left", title.theme = ggplot2::element_text(angle = 90, size = base_size - 0.5, hjust = 0.5, family = pub_font()),
    barwidth = grid::unit(1.2, "mm"), barheight = grid::unit(9, "mm"))) + ggplot2::theme(legend.margin = ggplot2::margin(0, 0, 0, 0),
                                                                                           legend.box.spacing = grid::unit(1, "mm"))
  gap <- function() patchwork::plot_spacer() + ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))   # no margin of its own
  # the scale of the bars at the right is named above them (an axis title under them would be
  # pushed below the cell-type names)
  corner <- if (bar_axes && bar_scale == "cellchat") {
    ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "-1/log(total)", hjust = 0, vjust = 0,
                                          size = max(base_size - 1.5, 2.5) * 0.3528, family = pub_font()) +
      ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::coord_cartesian(clip = "off") + ggplot2::theme_void() + ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0.5, 0, "mm"))
  } else gap()
  patchwork::wrap_plots(top, corner, main, right, ncol = 2, widths = c(1, if (compact_legend) 0.14 else 0.18),
                        heights = c(0.12, 1), guides = "collect")
}

#' Sender, receiver, mediator and influencer scores of the cell types in one
#' pathway, as CellChat's netAnalysis_signalingRole_network, with the colour
#' strip of the cell types under the heatmap.
centrality_heatmap <- function(centr, node_order, title = NULL, base_size = 5.5, node_colours = NULL, label_angle = 45,
                               vertical_legend_title = FALSE) {
  d <- data.table::copy(centr)[celltype %chin% node_order]
  present <- intersect(node_order, unique(d$celltype))
  d[, `:=`(role = factor(role, levels = rev(c("Sender", "Receiver", "Mediator", "Influencer"))),
           celltype = factor(celltype, levels = present))]
  p <- ggplot2::ggplot(d, ggplot2::aes(celltype, role, fill = relative)) + ggplot2::geom_tile(colour = "white", linewidth = 0.15) +
    ggplot2::scale_fill_gradientn(colours = grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "BuGn"))(50), limits = c(0, 1),
                                  breaks = c(0, 1), name = "Importance") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, title = title) + theme_pub(base_size) +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_text(colour = "black"), legend.key.width = grid::unit(1.5, "mm"),
                   legend.key.height = grid::unit(4, "mm"), plot.title = ggplot2::element_text(size = base_size + 1, face = "plain", hjust = 0.5))
  if (vertical_legend_title) p <- p + ggplot2::guides(fill = ggplot2::guide_colourbar(
    title.position = "left", title.theme = ggplot2::element_text(angle = 90, size = base_size, hjust = 0.5, family = pub_font()),
    barwidth = grid::unit(1.5, "mm"), barheight = grid::unit(12, "mm")))
  if (is.null(node_colours)) {
    return(p + ggplot2::coord_fixed() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = label_angle, hjust = 1)))
  }
  p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                          plot.margin = ggplot2::margin(0.3, 0.3, 0, 0.3, "mm"))
  strip <- celltype_strip(present, node_colours, base_size, angle = label_angle)
  patchwork::wrap_plots(p, strip, ncol = 1, heights = c(4, 0.45), guides = "collect")
}

#' Stage-10 table of the representative fields.
read_cellchat_table <- function(file, root, paths) {
  p <- results_path("10_cellchat", "02_source_data", file, root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run: Rscript scripts/10_cellchat.R",
                            if (grepl("centrality", file)) " centrality" else " (prepare, analyze)")
  data.table::fread(p)
}

#' Nodes (cell types present, with their cell numbers) and edges of one
#' representative field from the interaction-network table.
cellchat_field <- function(net, niche, value) {
  x <- net[manuscript_niche == niche]
  nodes <- unique(rbind(x[, .(node = source, n_cells = source_cell_count)], x[, .(node = target, n_cells = target_cell_count)]))
  list(nodes = nodes, edges = x[get(value) > 0, .(source, target, weight = as.numeric(get(value)))])
}

