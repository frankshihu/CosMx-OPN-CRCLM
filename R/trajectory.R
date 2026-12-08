# Myeloid trajectory helpers for stage 13.
# Functions only: sourcing this file has no side effects.

#' Run Slingshot on an embedding and collect everything needed downstream.
#'
#' Equivalent to the legacy call in Rscripts/New Pseudotime.R
#' (`slingshot(sce, clusterLabels, reducedDim = "UMAP", start.clus = "Monocytes")`):
#' the SingleCellExperiment method passes the reducedDim matrix to the matrix
#' method used here. Slingshot is deterministic (no random steps).
#'
#' @param emb cells x dims matrix (rownames = cell ids).
#' @param labels cluster labels (factor; the level order is kept).
#' @param start root cluster, or NULL for an unrooted fit.
#' @param end terminal clusters (a known endpoint is forced to be a leaf), or NULL.
run_slingshot <- function(emb, labels, start = NULL, end = NULL) {
  stopifnot(nrow(emb) == length(labels), !anyNA(labels))
  labels <- if (is.factor(labels)) droplevels(labels) else factor(labels)
  t0 <- Sys.time()
  fit <- slingshot::slingshot(emb, clusterLabels = labels, start.clus = start, end.clus = end)
  pt <- slingshot::slingPseudotime(fit)             # NA where a cell's weight on the lineage is 0
  w <- slingshot::slingCurveWeights(fit)
  curves <- slingshot::slingCurves(fit)
  dist <- sapply(curves, function(cv) cv$dist_ind)  # squared distance of each cell to its projection
  if (is.null(dim(dist))) dist <- matrix(dist, ncol = 1)
  colnames(dist) <- colnames(pt)
  rownames(pt) <- rownames(w) <- rownames(dist) <- rownames(emb)
  lin <- slingshot::slingLineages(fit)
  mst <- igraph::as_edgelist(slingshot::slingMST(fit))
  list(pseudotime = pt, weights = w, dist = dist,
       lineages = data.table::data.table(lineage = names(lin), path = vapply(lin, paste, "", collapse = " -> ")),
       mst = data.table::data.table(from = mst[, 1], to = mst[, 2]),
       curves = lapply(curves, function(cv) cv$s[cv$ord, , drop = FALSE]),
       minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

#' Weight-averaged pseudotime across lineages (one value per cell).
average_pseudotime <- function(pt, w) {
  p <- pt; p[is.na(p)] <- 0
  ww <- w; ww[is.na(pt)] <- 0
  s <- rowSums(ww)
  out <- rowSums(p * ww) / s
  out[s == 0] <- NA_real_
  out
}

#' Share of each label's cells whose k nearest neighbours carry the same label.
#' A random subset of query cells (n_query) keeps this fast on large data.
label_purity <- function(emb, labels, k = 15, n_query = 20000, seed = 1) {
  labels <- as.character(labels)
  set.seed(seed)
  q <- if (nrow(emb) > n_query) sort(sample.int(nrow(emb), n_query)) else seq_len(nrow(emb))
  nn <- dbscan::kNN(emb, k = k, query = emb[q, , drop = FALSE])$id
  # the query cell itself is in `emb`; drop it where it appears as its own neighbour
  same <- matrix(labels[nn] == labels[q], nrow = length(q))
  self <- nn == q
  same[self] <- NA
  frac <- rowMeans(same, na.rm = TRUE)
  data.table::data.table(label = labels[q], frac = frac)[, .(n_query_cells = .N, mean_same_label_fraction = mean(frac),
                                                           median_same_label_fraction = stats::median(frac)), by = label]
}

#' Label centroids and how far each label's cells sit from their own centroid
#' relative to the other centroids.
centroid_diagnostics <- function(emb, labels) {
  labels <- as.character(labels)
  lv <- sort(unique(labels))
  cen <- t(vapply(lv, function(l) colMeans(emb[labels == l, , drop = FALSE]), numeric(ncol(emb))))
  d <- sapply(lv, function(l) sqrt(rowSums((emb - matrix(cen[l, ], nrow(emb), ncol(emb), byrow = TRUE))^2)))
  nearest <- lv[max.col(-d, ties.method = "first")]
  out <- data.table::data.table(label = labels, nearest = nearest)[, .(n_cells = .N, fraction_nearest_own_centroid = mean(nearest == label)), by = label]
  cd <- as.matrix(stats::dist(cen)); diag(cd) <- NA
  spread <- vapply(lv, function(l) stats::median(d[labels == l, l]), 0)
  out <- merge(out, data.table::data.table(label = lv, median_distance_to_own_centroid = spread,
                                           distance_to_closest_other_centroid = apply(cd, 1, min, na.rm = TRUE)), by = "label")
  list(summary = out, centroids = data.table::data.table(label = lv, cen))
}

#' Pseudotime ties: cells projected onto the same point of a curve (typically
#' a curve end) share one value. Large tie groups flag cells the curve does
#' not pass through.
pseudotime_ties <- function(pt_vec, labels, top = 5) {
  x <- data.table::data.table(pt = pt_vec, label = as.character(labels))[!is.na(pt)]
  if (!nrow(x)) return(data.table::data.table())
  mx <- max(x$pt)
  tie <- x[, .(n = .N), by = pt][order(-n)][seq_len(min(top, .N))]
  tie[, `:=`(fraction_of_cells = n / nrow(x), at = data.table::fifelse(pt == 0, "root (0)", data.table::fifelse(pt == mx, "curve end (max)", "interior")))]
  by_label <- x[, .(n_cells = .N, fraction_at_zero = mean(pt == 0), fraction_at_max = mean(pt == mx)), by = label]
  list(top_ties = tie, by_label = by_label)
}

#' Legacy Fig. 5G: cut(pseudotime, breaks = n_bins) over all cells, then the
#' share of each bin's cells coming from each group (sums to 1 within a bin).
legacy_bin_composition <- function(pt, group, n_bins = 20) {
  df <- data.table::data.table(pseudotime = pt, sample = as.character(group))[!is.na(pseudotime)]
  df[, pt_bin := cut(pseudotime, breaks = n_bins)]
  out <- df[, .(n = .N), by = .(pt_bin, sample)]
  out[, prop := n / sum(n), by = pt_bin]
  out[, bin_index := as.numeric(pt_bin)]
  out[order(bin_index, sample)]
}

#' Within-group distribution over the same bins: the share of each group's
#' cells falling in each bin (sums to 1 within a group). Zero-filled.
within_group_bins <- function(pt, group, n_bins = 20) {
  df <- data.table::data.table(pseudotime = pt, group = as.character(group))[!is.na(pseudotime)]
  br <- levels(cut(df$pseudotime, breaks = n_bins))
  df[, bin_index := as.integer(cut(pseudotime, breaks = n_bins))]
  grid <- data.table::CJ(group = unique(df$group), bin_index = seq_len(n_bins))
  out <- merge(grid, df[, .(n = .N), by = .(group, bin_index)], by = c("group", "bin_index"), all.x = TRUE)
  out[is.na(n), n := 0L]
  out[, fraction := n / sum(n), by = group]
  out[, bin := br[bin_index]]
  out[]
}

#' GAM trend of expression along pseudotime, as geom_smooth(method = "gam",
#' formula = y ~ s(x, bs = "cs")) draws it (REML), on a regular grid.
gam_trend <- function(x, y, n_grid = 200) {
  ok <- is.finite(x) & is.finite(y)
  d <- data.frame(x = x[ok], y = y[ok])
  fit <- mgcv::gam(y ~ s(x, bs = "cs"), data = d, method = "REML")
  g <- data.frame(x = seq(min(d$x), max(d$x), length.out = n_grid))
  p <- stats::predict(fit, g, se.fit = TRUE)
  data.table::data.table(pseudotime = g$x, fit = as.numeric(p$fit), se = as.numeric(p$se.fit),
                         lower = as.numeric(p$fit - stats::qnorm(0.975) * p$se.fit),   # as ggplot2 draws the band
                         upper = as.numeric(p$fit + stats::qnorm(0.975) * p$se.fit))
}
