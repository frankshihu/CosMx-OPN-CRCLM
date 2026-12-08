# InSituCor helpers for stage 12.
# Functions only: sourcing this file has no side effects.
# Ported from Rscripts/insitucor_mouse_replication_2026.R (R1 revision);
# numerical steps unchanged.

safe_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

#' Gene weights of the target modules, frozen from the pooled result.
weights_from_result <- function(result, target_modules) {
  modules <- data.table::as.data.table(result$modules)
  missing <- setdiff(target_modules, unique(modules$module))
  if (length(missing)) stop("InSituCor result lacks module(s): ", paste(missing, collapse = ", "))
  lapply(stats::setNames(target_modules, target_modules), function(m) {
    x <- modules[module == m]
    stats::setNames(x$weight, x$gene)
  })
}

#' k-nearest-neighbour graph built separately inside each FOV (no edges across
#' imaging fields). FOVs with <= k cells use all other cells in the FOV.
build_fov_knn_graph <- function(xy, fov_id, requested_k) {
  if (nrow(xy) != length(fov_id)) stop("xy and FOV id lengths differ")
  edges <- data.table::rbindlist(lapply(unique(fov_id), function(f) {
    idx <- which(fov_id == f)
    n <- length(idx)
    if (n < 2) stop("FOV has fewer than two cells: ", f)
    k <- min(as.integer(requested_k), n - 1L)
    nn <- spatstat.geom::nnwhich(data.frame(x = xy[idx, 1], y = xy[idx, 2]), k = seq_len(k))
    if (k == 1L) nn <- matrix(nn, ncol = 1L)
    data.table::data.table(i = rep(idx, times = k), j = idx[as.vector(nn)])
  }))
  Matrix::sparseMatrix(i = edges$i, j = edges$j, x = 1, dims = c(nrow(xy), nrow(xy)),
                       dimnames = list(rownames(xy), rownames(xy)))
}

#' Mean (and median, positive fraction) of within-module conditional gene
#' correlations for each module.
module_coherence <- function(condcor, module_weights) {
  data.table::rbindlist(lapply(names(module_weights), function(m) {
    genes <- intersect(names(module_weights[[m]]), colnames(condcor))
    x <- as.matrix(condcor[genes, genes, drop = FALSE])
    v <- if (length(genes) >= 2) x[upper.tri(x)] else numeric()
    data.table::data.table(
      module = m, n_genes = length(genes), n_gene_pairs = length(v),
      mean_conditional_correlation = if (length(v)) mean(v, na.rm = TRUE) else NA_real_,
      median_conditional_correlation = if (length(v)) stats::median(v, na.rm = TRUE) else NA_real_,
      fraction_positive = if (length(v)) mean(v > 0, na.rm = TRUE) else NA_real_,
      fraction_above_0.1 = if (length(v)) mean(v >= 0.1, na.rm = TRUE) else NA_real_)
  }))
}

#' Two-sided one-sample Wilcoxon (normal approximation); NA if < 3 values.
safe_wilcox <- function(x, mu = 0) {
  x <- x[is.finite(x)]
  if (length(x) < 3 || all(x == mu)) return(c(statistic = NA_real_, p_value = NA_real_))
  t <- suppressWarnings(stats::wilcox.test(x, mu = mu, alternative = "two.sided", exact = FALSE))
  c(statistic = unname(t$statistic), p_value = t$p.value)
}

#' Pooled cell-type attribution (involvement) for the target modules, ranked.
pooled_attribution <- function(result, target_modules) {
  a <- data.table::as.data.table(as.table(result$celltypeinvolvement))
  data.table::setnames(a, c("module", "celltype", "legacy_attribution"))
  a <- a[module %chin% target_modules]
  a[, legacy_rank := data.table::frank(-legacy_attribution, ties.method = "min"), by = module]
  a[]
}

# --- corrected all-cells runs (stage 12 `allcells`) ---------------------------

#' A matrix as a long table (r, c, their positions in the matrix, value).
matrix_long <- function(M, rn, cn, value) {
  M <- as.matrix(M)
  d <- data.table::data.table(r = rep(rownames(M), times = ncol(M)), c = rep(colnames(M), each = nrow(M)),
                              row = rep(seq_len(nrow(M)), times = ncol(M)), col = rep(seq_len(ncol(M)), each = nrow(M)),
                              v = as.vector(M))
  data.table::setnames(d, c("r", "c", "row", "col", "v"), c(rn, cn, paste0(rn, "_order"), paste0(cn, "_order"), value))
  d[]
}

#' Data frame of the variables to condition on, from metadata columns.
#' "log_total_counts" is log1p(nCount_RNA); factors become character.
conditionon_frame <- function(metadata, variables) {
  out <- lapply(stats::setNames(variables, variables), function(v) {
    x <- if (v == "log_total_counts") log1p(metadata$nCount_RNA) else metadata[[v]]
    if (is.null(x)) stop("Metadata lacks the conditioning variable: ", v)
    if (is.factor(x)) as.character(x) else x
  })
  data.frame(out, row.names = rownames(metadata), stringsAsFactors = FALSE, check.names = FALSE)
}

#' For every reference module, the module of `new` that shares most genes
#' (Jaccard index). Both are data frames with columns module and gene.
match_modules <- function(reference, new) {
  ref <- split(as.character(reference$gene), as.character(reference$module))
  nw <- split(as.character(new$gene), as.character(new$module))
  data.table::rbindlist(lapply(names(ref), function(m) {
    j <- vapply(nw, function(g) length(intersect(g, ref[[m]])) / length(union(g, ref[[m]])), 0)
    if (!length(j) || max(j) == 0) return(data.table::data.table(module = m, n_genes = length(ref[[m]]), matched_module = NA_character_,
                                                               matched_n_genes = NA_integer_, n_shared = 0L, jaccard = 0))
    b <- names(j)[which.max(j)]
    data.table::data.table(module = m, n_genes = length(ref[[m]]), matched_module = b, matched_n_genes = length(nw[[b]]),
                           n_shared = length(intersect(nw[[b]], ref[[m]])), jaccard = max(j))
  }))
}

#' Agreement of two attribution matrices (cell types x genes) over the shared
#' cell types and genes: correlations of the values, and the share of genes
#' whose two top cell types are the same pair.
compare_attribution <- function(A, B) {
  ct <- intersect(rownames(A), rownames(B)); g <- intersect(colnames(A), colnames(B))
  if (length(ct) < 3L || !length(g)) return(data.table::data.table(n_shared_genes = length(g), n_values = 0L, spearman = NA_real_,
                                                                  pearson = NA_real_, fraction_genes_same_top2 = NA_real_))
  a <- A[ct, g, drop = FALSE]; b <- B[ct, g, drop = FALSE]
  top2 <- function(M) apply(M, 2L, function(v) paste(sort(names(sort(v, decreasing = TRUE))[1:2]), collapse = " + "))
  data.table::data.table(n_shared_genes = length(g), n_values = length(a),
                         spearman = suppressWarnings(stats::cor(as.vector(a), as.vector(b), method = "spearman")),
                         pearson = suppressWarnings(stats::cor(as.vector(a), as.vector(b))),
                         fraction_genes_same_top2 = mean(top2(a) == top2(b)))
}
