# Shared figure style for figures/*.R.
# Functions only: sourcing this file has no side effects.
#
# Colours come from the manuscript's saved palette
# (paths.yml inputs$color_scheme = spatial_data_color_scheme.Rdata), so revised
# panels keep the colours of the unchanged ones.

#' The manuscript palettes: color.l1, color.l2, color.l3, color.clust,
#' color.sample, color.niche (named character vectors).
load_palettes <- function(paths = read_paths()) {
  e <- new.env()
  load(legacy_path(paths$inputs$color_scheme, paths), envir = e)
  as.list(e)
}

#' Condition labels as used in the manuscript, in design order.
condition_labels <- function(params = read_params()) unlist(params$study$conditions)

#' Font family for all figures: Arial when installed (journal style), else the default.
pub_font <- function() {
  ok <- requireNamespace("systemfonts", quietly = TRUE) &&
    "Arial" %in% systemfonts::system_fonts()$family
  if (ok) "Arial" else ""
}

#' Base theme for all panels (7 pt text, thin lines).
theme_pub <- function(base_size = 7) {
  ggplot2::theme_classic(base_size = base_size, base_family = pub_font()) +
    ggplot2::theme(
      line = ggplot2::element_line(linewidth = 0.3),
      axis.line = ggplot2::element_line(linewidth = 0.3),
      axis.ticks = ggplot2::element_line(linewidth = 0.3),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = base_size, face = "bold"),
      legend.key.size = ggplot2::unit(3, "mm"),
      legend.title = ggplot2::element_text(size = base_size),
      legend.text = ggplot2::element_text(size = base_size - 0.5),
      plot.title = ggplot2::element_text(size = base_size + 1, face = "bold"))
}

#' Output path for a figure file: results/figures/<figure>/<file>.
figure_path <- function(figure, file, root = pipeline_root(), paths = read_paths(root)) {
  results_path("figures", figure, file, root = root, paths = paths)
}

#' Open a PDF device that embeds the system font and handles Unicode text.
#'
#' cairo is used when it works. On macOS, cairo needs XQuartz; without it
#' cairo_pdf() only warns and opens nothing, so the plot would silently go to
#' Rplots.pdf. In that case the native Quartz PDF device is used, and as a last
#' resort the standard pdf() device with the figure font mapped to the built-in
#' Arial metrics. Returns the name of the device used.
open_pdf_device <- function(file, w, h) {
  opened <- function(expr) {
    n <- length(grDevices::dev.list())
    ok <- tryCatch({ suppressWarnings(expr); TRUE }, error = function(e) FALSE)
    ok && length(grDevices::dev.list()) > n
  }
  if (isTRUE(capabilities("cairo")) &&
      opened(grDevices::cairo_pdf(file, width = w, height = h, bg = "white"))) return(invisible("cairo"))
  if (isTRUE(capabilities("aqua")) &&
      opened(grDevices::quartz(file = file, type = "pdf", width = w, height = h, bg = "white"))) return(invisible("quartz"))
  fam <- pub_font()
  if (nzchar(fam) && !fam %in% names(grDevices::pdfFonts())) {
    do.call(grDevices::pdfFonts, stats::setNames(list(grDevices::pdfFonts()$ArialMT), fam))
  }
  grDevices::pdf(file, width = w, height = h, useDingbats = FALSE)
  invisible("pdf")
}

#' Save one panel as PDF (embedded fonts), SVG, 600-dpi PNG and
#' 600-dpi LZW TIFF (sizes in mm). TIFF can be skipped for large previews;
#' SVG is skipped for per-cell plots drawn without scattermore (file size).
save_panel <- function(plot, figure, panel, width_mm, height_mm, root = pipeline_root(), paths = read_paths(root),
                       tiff = TRUE, svg = TRUE) {
  base <- figure_path(figure, panel, root = root, paths = paths)
  w <- width_mm / 25.4; h <- height_mm / 25.4
  open_pdf_device(paste0(base, ".pdf"), w, h)
  print(plot); grDevices::dev.off()
  if (svg && requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(base, ".svg"), width = w, height = h, bg = "white"); print(plot); grDevices::dev.off()
  }
  raster <- function(ext, dev_ragg, dev_base) {
    f <- paste0(base, ext)
    if (requireNamespace("ragg", quietly = TRUE)) dev_ragg(f) else dev_base(f)
    print(plot); grDevices::dev.off()
  }
  raster(".png", function(f) ragg::agg_png(f, width = w, height = h, units = "in", res = 600, background = "white"),
         function(f) grDevices::png(f, width = w, height = h, units = "in", res = 600, bg = "white"))
  if (tiff) raster(".tiff", function(f) ragg::agg_tiff(f, width = w, height = h, units = "in", res = 600,
                                                       background = "white", compression = "lzw"),
                   function(f) grDevices::tiff(f, width = w, height = h, units = "in", res = 600, compression = "lzw"))
  invisible(paste0(base, c(".pdf", if (svg) ".svg", ".png", if (tiff) ".tiff")))
}

#' Evaluate `expr` while a throw-away PDF device with the figure font is open,
#' so that grid can measure text (label widths, plot margins) before a panel is sized.
with_measuring_device <- function(expr, width_mm = 180, height_mm = 180) {
  f <- tempfile(fileext = ".pdf")
  open_pdf_device(f, width_mm / 25.4, height_mm / 25.4)
  on.exit({ grDevices::dev.off(); unlink(f) })
  force(expr)
}

#' Panels for one row of a figure, at final size. Each plot keeps its own
#' width; all get the same height, and the plotting area (the axes) has the
#' same height and the same position in every panel, so that panels placed
#' side by side with their edges aligned have their axes aligned too.
#' Returns `panels` (drawable elements, named as `plots`), `row` (all panels
#' in one element, `gap_mm` apart), `widths_mm`, `row_width_mm` and `height_mm`.
row_panels <- function(plots, widths_mm, panel_height_mm, gap_mm = 2) {
  widths_mm <- unlist(widths_mm)[names(plots)]
  if (anyNA(widths_mm)) stop("row_panels: a width is needed for each of ", paste(names(plots), collapse = ", "))
  mm <- function(u) sum(grid::convertHeight(u, "mm", valueOnly = TRUE))
  parts <- lapply(names(plots), function(k) with_measuring_device({
    g <- ggplot2::ggplotGrob(plots[[k]])
    pr <- g$layout[g$layout$name == "panel", ]
    if (nrow(pr) != 1L) stop("row_panels: plots with one panel only")
    out <- list(top = mm(g$heights[seq_len(pr$t - 1L)]), bottom = mm(g$heights[seq(pr$b + 1L, length(g$heights))]))
    g$heights[pr$t] <- grid::unit(panel_height_mm, "mm")
    c(out, list(g = g))
  }, widths_mm[[k]], 4 * panel_height_mm))
  top <- max(vapply(parts, `[[`, 0, "top")); bottom <- max(vapply(parts, `[[`, 0, "bottom"))
  height <- top + panel_height_mm + bottom
  grobs <- lapply(parts, function(x) {
    g <- gtable::gtable_add_rows(x$g, grid::unit(top - x$top, "mm"), pos = 0)
    gtable::gtable_add_rows(g, grid::unit(bottom - x$bottom, "mm"), pos = -1)
  })
  n <- length(grobs)
  row <- gtable::gtable(widths = grid::unit(utils::head(as.vector(rbind(widths_mm, gap_mm)), -1L), "mm"), heights = grid::unit(height, "mm"))
  for (i in seq_len(n)) row <- gtable::gtable_add_grob(row, grobs[[i]], t = 1, l = 2 * i - 1, name = names(plots)[i])
  list(panels = stats::setNames(lapply(grobs, function(g) patchwork::wrap_elements(full = g)), names(plots)),
       row = patchwork::wrap_elements(full = row), widths_mm = widths_mm,
       row_width_mm = sum(widths_mm) + gap_mm * (n - 1), height_mm = height)
}

#' Condition labels with the number of mice, e.g. "WTt-WTm\nn = 4".
condition_n_labels <- function(mouse_table, cond_levels, cond_col = "condition", mouse_col = "mouse_id") {
  n <- mouse_table[, .(n = data.table::uniqueN(get(mouse_col))), by = cond_col]
  n <- stats::setNames(n$n, as.character(n[[cond_col]]))
  stats::setNames(paste0(cond_levels, "\nn = ", n[cond_levels]), cond_levels)
}

#' q values: 3 decimals, scientific below 0.001.
format_q <- function(x) ifelse(x < 0.001, format(x, scientific = TRUE, digits = 2), sprintf("%.3f", x))

#' Write the data behind a panel next to it (Nature Communications source data).
save_source_data <- function(dt, figure, panel, root = pipeline_root(), paths = read_paths(root)) {
  f <- figure_path(figure, paste0(panel, "_source_data.csv"), root = root, paths = paths)
  data.table::fwrite(dt, f)
  invisible(f)
}

#' A pheatmap as a patchwork element, with a titled colour bar and the journal
#' font. pheatmap's matrix column is 1npc minus the other columns, so the table
#' adapts to the panel size given to save_panel(). `...` goes to pheatmap().
#' `left_mm` adds a left margin (room for rotated column labels).
pheatmap_element <- function(M, legend_title, fontsize = 6.5, left_mm = 0, ...) {
  gt <- pheatmap::pheatmap(M, fontsize = fontsize, silent = TRUE, ...)$gtable
  m <- unique(gt$layout$l[gt$layout$name == "matrix"])
  i <- which(gt$layout$name == "legend")
  if (length(i)) {
    title <- grid::textGrob(legend_title, x = grid::unit(0, "npc"), y = grid::unit(1, "npc") - grid::unit(1, "mm"),
                            just = c("left", "top"), gp = grid::gpar(fontsize = fontsize))
    leg <- gt$grobs[[i]]
    leg$vp <- grid::viewport(y = 0, height = grid::unit(1, "npc") - grid::grobHeight(title) - grid::unit(2.5, "mm"),
                             just = "bottom")
    gt$grobs[[i]] <- grid::gTree(children = grid::gList(title, leg))
    j <- gt$layout$l[i]
    gt$widths[j] <- max(gt$widths[j], grid::grobWidth(title) + grid::unit(1, "mm"))
  }
  if (left_mm > 0) { gt <- gtable::gtable_add_cols(gt, grid::unit(left_mm, "mm"), pos = 0); m <- m + 1L }
  gt$widths[m] <- grid::unit(1, "npc") - sum(gt$widths[-m])     # keep the table inside the panel
  patchwork::wrap_elements(full = grid::gTree(children = grid::gList(gt), gp = grid::gpar(fontfamily = pub_font())))
}
