# Plot builders for the mouse-level pseudobulk panels (apoptosis genes and the two
# supplementary immune/checkpoint gene figures). Ported from
# Rscripts/plot_figure6k_*_mouse_revision_2026.R; the layout and colours are
# unchanged. Functions only: sourcing this file has no side effects.
# Inputs are stage-09 tables (results/09_pseudobulk_genes/<analysis>/).

PB_CONTRASTS <- c("Host OPN marginal KO-WT", "Host OPN KO-WT | tumor WT",
                  "Host OPN KO-WT | tumor KO", "Tumor-by-host interaction")
PB_CONTRAST_LABELS <- c("Host KO - WT (marginal)", "Host KO - WT | tumor WT",
                        "Host KO - WT | tumor KO", "Tumor x host interaction")
PB_CONTRAST_COLOURS <- c("#005A54", "#68AAA5", "#238A82", "#C76A1D")
PB_CONTRAST_SHAPES <- c(18, 21, 22, 24)
PB_OFFSETS <- c(0.24, 0.08, -0.08, -0.24)

theme_pb <- function(base_size = 6.5) {
  ggplot2::theme_classic(base_size = base_size, base_family = pub_font()) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.title = ggplot2::element_text(size = 6.5, colour = "black"),
      axis.text = ggplot2::element_text(size = 5.5, colour = "black"),
      legend.title = ggplot2::element_blank(), legend.text = ggplot2::element_text(size = 5.5),
      plot.title = ggplot2::element_text(size = 7.2, face = "italic", hjust = 0),
      plot.subtitle = ggplot2::element_text(size = 5.3, colour = "#333333", lineheight = 0.95),
      plot.tag = ggplot2::element_text(size = 8, face = "bold"),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2.5, 2.5, 2.5, 2.5, unit = "mm"))
}

#' One box-and-dot panel per gene (one dot per mouse) with the primary
#' contrast's estimate, 95% CI and family-wise q in the subtitle.
#' `effect_labels` (named: contrast -> short label) writes one line per
#' contrast instead ("label: log2FC (q)"), e.g. the host effect over all
#' tumors and within each tumor genotype. `n_labels = FALSE` leaves the number
#' of mice out of the x-axis labels (for figures that give it in a key).
pb_gene_panels <- function(expr, contrasts, genes, cond_levels, cond_colours, y_title,
                           primary = PB_CONTRASTS[1], q_col = "q_BH_family", effect_labels = NULL, n_labels = TRUE) {
  expr <- data.table::copy(expr)
  expr[, `:=`(gene = factor(gene, levels = genes), condition = factor(condition, levels = cond_levels))]
  prim <- contrasts[contrast == primary]
  labels <- if (n_labels) condition_n_labels(expr, cond_levels) else stats::setNames(cond_levels, cond_levels)
  lapply(seq_along(genes), function(i) {
    g <- genes[[i]]
    eff <- prim[gene == g]
    sub <- if (is.null(effect_labels)) {
      sprintf("Host KO - WT: log2FC = %.2f\n95%% CI %.2f to %.2f\nq = %s",
              eff$logFC, eff$conf_low_95, eff$conf_high_95, format_q(eff[[q_col]]))
    } else {
      e <- contrasts[gene == g][match(names(effect_labels), contrast)]
      if (anyNA(e$logFC)) stop("Contrast(s) missing for ", g, ": ", paste(names(effect_labels)[is.na(e$logFC)], collapse = ", "))
      paste(sprintf("%s: %+.2f (q = %s)", unlist(effect_labels), round(e$logFC, 2) + 0, format_q(e[[q_col]])), collapse = "\n")
    }
    ggplot2::ggplot(expr[gene == g], ggplot2::aes(condition, log2_CPM)) +
      ggplot2::geom_boxplot(ggplot2::aes(fill = condition), width = 0.58, linewidth = 0.35, alpha = 0.24, outlier.shape = NA) +
      ggplot2::geom_point(ggplot2::aes(fill = condition), shape = 21, colour = "black", stroke = 0.25, size = 1.8,
                          position = ggplot2::position_jitter(width = 0.075, height = 0, seed = 611)) +
      ggplot2::scale_fill_manual(values = cond_colours, guide = "none") +
      ggplot2::scale_x_discrete(labels = labels, drop = FALSE) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.12))) +
      ggplot2::labs(title = g, subtitle = sub, x = NULL, y = y_title[[i]]) +
      theme_pb() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 43, hjust = 1, vjust = 1, size = 5.2),
                     axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 1.4, unit = "mm")))
  })
}

#' Forest plot of the four factorial contrasts for every gene.
pb_forest <- function(contrasts, genes, x_breaks, x_limits) {
  f <- contrasts[contrast %in% PB_CONTRASTS]
  f[, contrast := factor(contrast, levels = PB_CONTRASTS)]
  f[, plot_y := (length(genes) + 1L) - match(gene, genes) + PB_OFFSETS[as.integer(contrast)]]
  cols <- stats::setNames(PB_CONTRAST_COLOURS, PB_CONTRASTS); shp <- stats::setNames(PB_CONTRAST_SHAPES, PB_CONTRASTS)
  lab <- stats::setNames(PB_CONTRAST_LABELS, PB_CONTRASTS)
  ggplot2::ggplot(f, ggplot2::aes(colour = contrast, fill = contrast, shape = contrast)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#777777") +
    ggplot2::geom_segment(ggplot2::aes(x = conf_low_95, xend = conf_high_95, y = plot_y, yend = plot_y),
                          linewidth = 0.6, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(x = logFC, y = plot_y), size = 2.0, stroke = 0.35) +
    ggplot2::scale_colour_manual(values = cols, breaks = PB_CONTRASTS, labels = lab) +
    ggplot2::scale_fill_manual(values = cols, breaks = PB_CONTRASTS, labels = lab) +
    ggplot2::scale_shape_manual(values = shp, breaks = PB_CONTRASTS, labels = lab) +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(genes)), labels = genes, expand = ggplot2::expansion(add = 0.48)) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = x_limits, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::labs(x = "edgeR estimate (log2 fold-change)", y = NULL,
                  subtitle = "Points show model contrasts; bars show 95% quasi-likelihood confidence intervals") +
    theme_pb() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 6.2), legend.position = "top",
                   legend.direction = "horizontal", legend.key.width = grid::unit(3.2, "mm"),
                   legend.spacing.x = grid::unit(1.5, "mm"), plot.subtitle = ggplot2::element_text(size = 5.7)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1, byrow = TRUE),
                    fill = ggplot2::guide_legend(nrow = 1, byrow = TRUE),
                    shape = ggplot2::guide_legend(nrow = 1, byrow = TRUE))
}

#' Leave-one-mouse-out refits of one gene against the full model.
pb_loo_detail <- function(loo, contrasts, g, x_breaks, x_limits, q_col = "q_BH_family", n_mice = NULL) {
  full <- contrasts[contrast == PB_CONTRASTS[1] & gene == g]
  l <- data.table::copy(loo[gene == g & contrast == PB_CONTRASTS[1]])
  if (is.null(n_mice)) n_mice <- max(l$n_mice) + 1L      # each refit omits one mouse
  data.table::setorder(l, logFC)
  l[, plot_y := seq(0.72, 1.28, length.out = .N)]
  lab_x <- x_limits[2] - 0.02
  n_pos <- sum(l$logFC > 0)
  ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#777777") +
    ggplot2::geom_segment(data = l, ggplot2::aes(x = conf_low_95, xend = conf_high_95, y = plot_y, yend = plot_y),
                          linewidth = 0.35, colour = "#9A9A9A", alpha = 0.75) +
    ggplot2::geom_point(data = l, ggplot2::aes(x = logFC, y = plot_y), shape = 21, size = 1.45, stroke = 0.25,
                        fill = "#68AAA5", colour = "black") +
    ggplot2::annotate("segment", x = full$conf_low_95, xend = full$conf_high_95, y = 2, yend = 2, linewidth = 0.8, colour = "#005A54") +
    ggplot2::annotate("point", x = full$logFC, y = 2, shape = 18, size = 2.6, colour = "#005A54") +
    ggplot2::annotate("text", x = lab_x, y = 2.17, hjust = 1, size = 1.95, family = pub_font(), label = paste0("q = ", format_q(full[[q_col]]))) +
    ggplot2::annotate("text", x = lab_x, y = 0.55, hjust = 1, size = 1.8, colour = "#555555", family = pub_font(),
                      label = sprintf("%d/%d effects > 0; max q = %s", n_pos, nrow(l), format_q(max(l[[q_col]])))) +
    ggplot2::scale_y_continuous(breaks = c(1, 2),
                                labels = c(sprintf("Leave one mouse out\n(%d refits)", nrow(l)), sprintf("Full model\n(n = %d mice)", n_mice)),
                                limits = c(0.42, 2.30), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = x_limits, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::labs(x = paste(g, "host KO - WT estimate (log2 fold-change)"), y = NULL,
                  subtitle = "Each leave-one-out point and line is an edgeR estimate and 95% CI") +
    theme_pb() + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 5.8), plot.subtitle = ggplot2::element_text(size = 5.7))
}

#' Leave-one-mouse-out range of the primary estimate for every gene.
pb_loo_range <- function(loo_summary, contrasts, genes, x_breaks, x_limits) {
  full <- contrasts[contrast == PB_CONTRASTS[1], .(gene, full_logFC = logFC, full_low = conf_low_95, full_high = conf_high_95)]
  d <- merge(loo_summary, full, by = "gene")
  d[, gene_y := (length(genes) + 1L) - match(gene, genes)]
  ggplot2::ggplot(d, ggplot2::aes(y = gene_y)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#777777") +
    ggplot2::geom_segment(ggplot2::aes(x = min_logFC, xend = max_logFC, yend = gene_y), linewidth = 1.2, colour = "#8CBDB8") +
    ggplot2::geom_segment(ggplot2::aes(x = full_low, xend = full_high, yend = gene_y), linewidth = 0.8, colour = "#005A54") +
    ggplot2::geom_point(ggplot2::aes(x = full_logFC), shape = 18, size = 2.5, colour = "#005A54") +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(genes)), labels = genes, expand = ggplot2::expansion(add = 0.48)) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = x_limits, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::labs(x = "Host KO - WT estimate (log2 fold-change)", y = NULL,
                  subtitle = "Teal range: leave-one-mouse-out point estimates; dark interval: full-model 95% CI") +
    theme_pb() + ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 6.2),
                                plot.subtitle = ggplot2::element_text(size = 5.7))
}

#' Read one stage-09 analysis folder.
read_pb_results <- function(analysis, root, paths) {
  f <- function(x) {
    p <- results_path("09_pseudobulk_genes", analysis, x, root = root, paths = paths)
    if (!file.exists(p)) stop("Missing ", p, " - run scripts/09_pseudobulk_genes.R first")
    data.table::fread(p)
  }
  list(expr = f("expression_by_mouse.csv"), contrasts = f("edgeR_QL_contrasts.csv"),
       loo = f("edgeR_leave_one_mouse_out.csv"), loo_summary = f("edgeR_leave_one_mouse_out_summary.csv"))
}
