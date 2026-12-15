# Descriptive tables for stage 07: cell-type and niche composition, marker
# tables and the Spp1 transcript source.
# Functions only: sourcing this file has no side effects.

#' Levels of a column: factor levels if it is a factor, otherwise sorted values.
column_levels <- function(x) if (is.factor(x)) levels(x) else sort(unique(as.character(x)))

#' Composition of `cat_col` within each group (long format, zero-filled).
#'
#' Equivalent to `as.data.frame(prop.table(table(group, cat), margin = 1))`:
#' cells whose category is not in `cat_levels` are dropped before the totals
#' are taken (as `table()` drops values outside a factor's levels), every
#' group x category combination is reported, and percent = n / group total
#' (NaN for an empty group). `percent` is a fraction in [0, 1], as in the
#' legacy tables.
#'
#' @param dt data.table of cells.
#' @param group_cols one or more grouping columns.
#' @param cat_col category column.
#' @param cat_levels categories to report (default: all present).
#' @param group_levels optional list of level vectors, one per group column
#'   (default: the column's factor levels, or its values). Groups with no
#'   cells are reported with NaN, as `table()` does for unused factor levels.
composition_table <- function(dt, group_cols, cat_col, cat_levels = NULL, group_levels = NULL) {
  stopifnot(data.table::is.data.table(dt), all(c(group_cols, cat_col) %in% names(dt)))
  if (is.null(cat_levels)) cat_levels <- column_levels(dt[[cat_col]])
  x <- dt[, group_cols, with = FALSE]
  for (g in group_cols) data.table::set(x, j = g, value = as.character(x[[g]]))
  data.table::set(x, j = "category", value = as.character(dt[[cat_col]]))
  x <- x[category %chin% cat_levels]
  if (is.null(group_levels)) {
    group_levels <- lapply(stats::setNames(group_cols, group_cols), function(g) column_levels(dt[[g]]))
  }
  grid <- do.call(data.table::CJ, c(unname(group_levels), list(cat_levels, sorted = FALSE)))
  data.table::setnames(grid, c(group_cols, "category"))
  n <- x[, .(n = .N), by = c(group_cols, "category")]
  out <- merge(grid, n, by = c(group_cols, "category"), all.x = TRUE, sort = FALSE)
  out[is.na(n), n := 0L]
  out[, total := sum(n), by = group_cols]
  out[, percent := n / total]
  out[]
}

#' Composition within each level of the category's margin (margin = 2 in the
#' legacy `prop.table(table(celltype, niche), margin = 2)` tables): the share
#' of each cell type among the cells of each niche.
within_group_composition <- function(dt, cat_col, group_col, cat_levels = NULL, group_levels = NULL) {
  composition_table(dt, group_cols = group_col, cat_col = cat_col, cat_levels = cat_levels,
                    group_levels = if (is.null(group_levels)) NULL else stats::setNames(list(group_levels), group_col))
}

#' Condition summary of a per-mouse value (mice with no cells in the group,
#' i.e. NaN values, are left out and counted separately).
summarize_mouse_values <- function(tab, by, value = "percent") {
  tab[, {
    v <- get(value); ok <- is.finite(v)
    list(n_mice = sum(ok), n_mice_without_cells = sum(!ok),
         mean = if (any(ok)) mean(v[ok]) else NA_real_,
         sd = if (sum(ok) > 1) stats::sd(v[ok]) else NA_real_,
         median = if (any(ok)) stats::median(v[ok]) else NA_real_,
         min = if (any(ok)) min(v[ok]) else NA_real_,
         max = if (any(ok)) max(v[ok]) else NA_real_)
  }, by = by]
}

#' Is a niche the same mixture of cell types in every mouse?
#'
#' Each mouse x niche with at least `min_cells` cells gives one composition
#' profile (share of each cell type among the niche's cells in that mouse).
#' The profile is compared (Pearson r) with the mean profile of every niche in
#' the OTHER mice: the mouse is left out of every reference, and mice weigh
#' equally. A profile is `matched` when its own niche is the most similar
#' reference. Descriptive; no test.
#'
#' @param comp long table with one row per mouse x niche x cell type and the
#'   cell count (columns named by the `*_col` arguments).
#' @param niches niches to compare.
#' @return list(by_mouse = one row per profile, reference = one row per
#'   profile x reference niche, summary = one row per niche).
niche_identity <- function(comp, niches, min_cells, mouse_col = "mouse_id", niche_col = "NicheID",
                           type_col = "celltype.l2", n_col = "n_cells") {
  x <- data.table::data.table(mouse = as.character(comp[[mouse_col]]), niche = as.character(comp[[niche_col]]),
                              type = as.character(comp[[type_col]]), n = as.numeric(comp[[n_col]]))[niche %chin% niches]
  w <- data.table::dcast(x, mouse + niche ~ type, value.var = "n", fun.aggregate = sum, fill = 0)
  P <- as.matrix(w[, -(1:2)])
  w <- w[, .(mouse, niche)][, n_cells := rowSums(P)]
  keep <- w$n_cells >= min_cells
  if (!any(keep)) {                       # no mouse x niche profile is large enough (e.g. a small test data set)
    ch <- character(); nu <- numeric(); int <- integer()
    return(list(by_mouse = data.table::data.table(mouse_id = ch, NicheID = ch, n_cells = nu, r_own_niche = nu, n_reference_mice = int,
                                                  most_similar_other_niche = ch, r_most_similar_other = nu, matched = logical()),
                reference = data.table::data.table(mouse_id = ch, NicheID = ch, reference_niche = ch, n_reference_mice = int, r = nu),
                summary = data.table::data.table(NicheID = ch, n_mice = int, n_matched = int, median_r_own_niche = nu,
                                                 min_r_own_niche = nu, median_r_most_similar_other = nu)))
  }
  w <- w[keep]; P <- P[keep, , drop = FALSE]; P <- P / rowSums(P)
  ref <- data.table::rbindlist(lapply(seq_len(nrow(w)), function(i) {
    data.table::rbindlist(lapply(niches, function(k) {
      j <- w$mouse != w$mouse[i] & w$niche == k
      data.table::data.table(mouse_id = w$mouse[i], NicheID = w$niche[i], reference_niche = k, n_reference_mice = sum(j),
                             r = if (any(j)) stats::cor(P[i, ], colMeans(P[j, , drop = FALSE])) else NA_real_)
    }))
  }))
  by_mouse <- ref[, {
    own <- r[reference_niche == NicheID[1]]
    oth <- !is.na(r) & reference_niche != NicheID[1]
    b <- if (any(oth)) which(oth)[which.max(r[oth])] else NA_integer_
    .(r_own_niche = own, n_reference_mice = n_reference_mice[reference_niche == NicheID[1]],
      most_similar_other_niche = if (is.na(b)) NA_character_ else reference_niche[b],
      r_most_similar_other = if (is.na(b)) NA_real_ else r[b],
      matched = if (is.na(own) || is.na(b)) NA else own > r[b])
  }, by = .(mouse_id, NicheID)]
  by_mouse <- merge(w[, .(mouse_id = mouse, NicheID = niche, n_cells)], by_mouse, by = c("mouse_id", "NicheID"))
  summ <- by_mouse[!is.na(matched), .(n_mice = .N, n_matched = sum(matched), median_r_own_niche = stats::median(r_own_niche),
                                      min_r_own_niche = min(r_own_niche),
                                      median_r_most_similar_other = stats::median(r_most_similar_other)), by = NicheID]
  list(by_mouse = by_mouse[], reference = ref[], summary = summ[match(intersect(niches, NicheID), NicheID)])
}

#' Cells inside tumor nodules: tumor niches only, minus excluded cell types.
#'
#' @param exclude_l2 celltype.l2 labels removed. Labels that do not occur in
#'   the data are reported (a misspelled label silently keeps its cells; see
#'   docs/ANALYSIS_NOTES.md, note 3).
tumor_nodule_cells <- function(md, niche_col, l2_col, exclude_niches, exclude_l2, strict = TRUE) {
  absent <- setdiff(exclude_l2, unique(as.character(md[[l2_col]])))
  if (length(absent)) {
    msg <- paste0("Excluded cell type(s) not present in ", l2_col, ": ", paste(absent, collapse = ", "))
    if (strict) stop(msg) else message("Note (legacy mode): ", msg)
  }
  md[!(as.character(get(niche_col)) %chin% exclude_niches) & !(as.character(get(l2_col)) %chin% exclude_l2)]
}

#' Format a composition table with the legacy column names.
legacy_columns <- function(tab, group_col, group_name, cat_name) {
  out <- tab[, c(group_col, "category", "percent"), with = FALSE]
  data.table::setnames(out, c(group_name, cat_name, "Percent"))
  out[]
}

#' Rows of `markers` in the top `n` of each cluster by `wt`, keeping ties and
#' the input row order (identical to dplyr::group_by(cluster) + top_n(n, wt)).
top_markers <- function(markers, n, wt) {
  m <- data.table::as.data.table(markers)
  top_n_ <- n
  m[, .keep := data.table::frank(-get(wt), ties.method = "min") <= top_n_, by = cluster]
  m <- m[(.keep)]
  m[, .keep := NULL][]
}

#' Summaries of a gene's transcripts by cell type from per-cell counts.
#'
#' @param cells data.table with one row per cell (grouping columns).
#' @param gene_counts numeric vector: the gene's raw counts per cell.
#' @param total_counts numeric vector: all raw counts per cell.
#' @param by grouping columns (must include the cell-type column).
transcript_source_table <- function(cells, gene_counts, total_counts, by) {
  stopifnot(nrow(cells) == length(gene_counts), length(gene_counts) == length(total_counts))
  x <- data.table::data.table(cells[, by, with = FALSE], g = as.numeric(gene_counts), t = as.numeric(total_counts))
  x[, .(n_cells = .N, n_cells_detected = sum(g > 0), gene_counts = sum(g), total_counts = sum(t)), by = by]
}

#' Add shares and CPM to a transcript-source table aggregated by `by`,
#' with the share taken within `share_within` (e.g. per niche, per mouse).
add_source_shares <- function(tab, share_within) {
  tab[, `:=`(fraction_detected = n_cells_detected / n_cells,
             cpm = 1e6 * gene_counts / total_counts)]
  tab[, share_of_gene_counts := gene_counts / sum(gene_counts), by = share_within]
  tab[]
}

#' Expression of genes summarised by group of cells, with the statistics of a
#' Seurat DotPlot: `avg_exp` = mean of expm1(data), `pct_exp` = percent of cells
#' with data > 0, `avg_exp_scaled` = z-score of log1p(avg_exp) over the groups
#' of a gene, limited to [-2.5, 2.5] (log1p(avg_exp) if there is one group).
#' Also `mean_data`, the mean of the log-normalized values themselves, and
#' the number of cells. With `split`, the groups are formed and scaled within
#' each level of `split` (Seurat's DotPlot with split.by scales across all
#' group x split combinations instead). A gene with the same average in every
#' group gets 0 (Seurat: NaN). Cells without a group or split label are not
#' accepted: remove them first.
#' @param X      genes x cells matrix of log-normalized expression (sparse or dense)
#' @param group  group of each cell (factor levels give the order)
#' @param split  optional second label of each cell
expression_summary <- function(X, group, split = NULL) {
  stopifnot(length(group) == ncol(X), is.null(split) || length(split) == ncol(X))
  if (anyNA(group) || anyNA(split)) stop("expression_summary: cells without a group or split label")
  lev <- function(x) if (is.factor(x)) levels(droplevels(x)) else unique(as.character(x))
  g_lev <- lev(group); s_lev <- if (is.null(split)) NA_character_ else lev(split)
  group <- as.character(group); split <- if (is.null(split)) rep(NA_character_, length(group)) else as.character(split)
  res <- data.table::rbindlist(lapply(s_lev, function(s) data.table::rbindlist(lapply(g_lev, function(g) {
    j <- which(group == g & (is.na(s) | split == s))
    if (!length(j)) return(NULL)
    sub <- X[, j, drop = FALSE]
    data.table::data.table(split = s, group = g, gene = rownames(X), n_cells = length(j),
                           avg_exp = Matrix::rowMeans(expm1(sub)), pct_exp = 100 * Matrix::rowSums(sub > 0) / length(j),
                           mean_data = Matrix::rowMeans(sub))
  }))))
  res[, avg_exp_scaled := if (.N > 1L) {
    z <- as.numeric(scale(log1p(avg_exp))); z[!is.finite(z)] <- 0; pmax(pmin(z, 2.5), -2.5)
  } else log1p(avg_exp), by = .(split, gene)]
  res[, `:=`(group_order = match(group, g_lev), gene_order = match(gene, rownames(X)))]
  if (all(is.na(res$split))) res[, split := NULL]
  res[]
}

#' Genes for a marker dot plot as the legacy script chose them: the `n` markers
#' of each cluster with the largest `by`, clusters and genes in the order of
#' the marker table, each gene once.
marker_genes <- function(markers, n, by = "avg_log2FC") unique(top_markers(markers, n, by)$gene)


#' Compare a per-cell score between each group and a reference group, as the
#' legacy figure (ggpubr::stat_compare_means, method "wilcox.test"): two-sided
#' Wilcoxon rank-sum tests on cells (normal approximation), with ggpubr's
#' significance labels. Also gives the Benjamini-Hochberg adjustment across the
#' comparisons. Cells are the unit: the P values describe the profiled cells,
#' not variation between animals.
#' @param score     numeric score of each cell
#' @param group     group of each cell
#' @param reference the group the others are compared with
#' @param levels    order of the groups (default: as they first occur)
#' @return one row per group: n_cells, mean, median, quartiles and, for the
#'   groups other than the reference, the difference in medians, P, BH P and label
signature_tests <- function(score, group, reference, levels = NULL) {
  stopifnot(length(score) == length(group))
  group <- as.character(group)
  if (is.null(levels)) levels <- unique(group)
  levels <- intersect(levels, unique(group))
  if (!reference %in% levels) stop("signature_tests: no cell of the reference group ", reference)
  ref <- score[group == reference]
  res <- data.table::rbindlist(lapply(levels, function(g) {
    x <- score[group == g]
    p <- if (g == reference) NA_real_ else stats::wilcox.test(x, ref, exact = FALSE)$p.value
    data.table::data.table(group = g, n_cells = length(x), mean = mean(x), median = stats::median(x),
                           q25 = unname(stats::quantile(x, 0.25)), q75 = unname(stats::quantile(x, 0.75)),
                           reference = reference,
                           median_difference = if (g == reference) NA_real_ else stats::median(x) - stats::median(ref),
                           p_value = p)
  }))
  res[, p_bh := stats::p.adjust(p_value, method = "BH")]
  res[, label := data.table::fifelse(is.na(p_value), "",
         as.character(cut(p_value, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf), c("****", "***", "**", "*", "ns"))))]
  res[]
}
