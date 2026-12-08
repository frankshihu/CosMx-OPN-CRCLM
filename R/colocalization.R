# Cell-type co-localization statistics on per-FOV spatial graphs.
# Functions only: sourcing this file has no side effects.
# Ported verbatim (numerically) from the R1 revision scripts
#   Rscripts/cell_colocalization_replicate_aware.R        (targeted pairs, strata nulls)
#   Rscripts/cell_colocalization_niche_replicate_aware.R  (all pairs within niches)
# Global constants of the legacy scripts (K, pair tables) are now arguments.
#
# Pairs are unordered: an edge between types a and b is coded
# min(a,b) + (max(a,b) - 1) * K, so A-B and B-A are counted once.

pair_code <- function(a, b, K) pmin(a, b) + (pmax(a, b) - 1L) * K

#' Pair table for all unordered cell-type pairs (A <= B).
all_pair_table <- function(levels) {
  K <- length(levels)
  pt <- data.table::CJ(A_code = seq_len(K), B_code = seq_len(K))[A_code <= B_code]
  pt[, `:=`(cell_type_A = levels[A_code], cell_type_B = levels[B_code])]
  pt[, pair_id := paste(cell_type_A, cell_type_B, sep = " || ")]
  pt[, pair_code := pair_code(A_code, B_code, K)]
  pt[]
}

#' Pair table for the prespecified target pairs (list of {id, A, B}).
target_pair_table <- function(targets, levels) {
  pt <- data.table::rbindlist(lapply(targets, function(t)
    data.table::data.table(pair_id = t$id, cell_type_A = t$A, cell_type_B = t$B)))
  pt[, `:=`(A_code = match(cell_type_A, levels), B_code = match(cell_type_B, levels))]
  if (anyNA(pt$A_code) || anyNA(pt$B_code)) {
    stop("Target cell type(s) absent: ", paste(setdiff(c(pt$cell_type_A, pt$cell_type_B), levels), collapse = ", "))
  }
  pt[]
}

#' Observed undirected edge counts for each pair in `pairs`.
observed_pair_counts <- function(labels, edges, pairs, K) {
  if (!nrow(edges)) return(rep(0, nrow(pairs)))
  if (!is.integer(labels)) labels <- as.integer(labels)
  code <- pair_code(labels[edges$i], labels[edges$j], K)
  as.numeric(tabulate(code, nbins = K * K)[pair_code(pairs$A_code, pairs$B_code, K)])
}

#' Expected undirected pair counts under label exchangeability within strata
#' (one stratum = within-FOV null; FOV x area = stronger null).
expected_pair_counts <- function(labels, strata, edges, pairs) {
  if (!nrow(edges)) return(rep(0, nrow(pairs)))
  strata <- as.character(strata)
  strata[is.na(strata) | strata == ""] <- "MISSING"
  slev <- unique(strata)
  sid <- match(strata, slev)
  n_s <- tabulate(sid, nbins = length(slev))
  si <- sid[edges$i]
  sj <- sid[edges$j]
  vapply(seq_len(nrow(pairs)), function(k) {
    A <- pairs$A_code[k]
    B <- pairs$B_code[k]
    nA <- tabulate(sid[labels == A], nbins = length(slev))
    nB <- tabulate(sid[labels == B], nbins = length(slev))
    same <- si == sj
    prob <- numeric(nrow(edges))
    if (any(same)) {
      s <- si[same]
      denom <- n_s[s] * pmax(n_s[s] - 1, 1)
      prob[same] <- if (A == B) nA[s] * pmax(nA[s] - 1, 0) / denom else 2 * nA[s] * nB[s] / denom
      prob[same & n_s[si] < 2L] <- 0
    }
    if (any(!same)) {
      a <- si[!same]
      b <- sj[!same]
      prob[!same] <- if (A == B) (nA[a] / n_s[a]) * (nA[b] / n_s[b]) else
        (nA[a] / n_s[a]) * (nB[b] / n_s[b]) + (nB[a] / n_s[a]) * (nA[b] / n_s[b])
    }
    sum(prob)
  }, numeric(1))
}

#' Expected counts for all pairs under a single-stratum (within-FOV) null.
expected_all_pairs <- function(labels, n_edges, pairs, K) {
  if (n_edges == 0L || length(labels) < 2L) return(rep(0, nrow(pairs)))
  counts <- tabulate(labels, nbins = K)
  n <- length(labels)
  a <- counts[pairs$A_code]
  b <- counts[pairs$B_code]
  same <- pairs$A_code == pairs$B_code
  probability <- ifelse(same, a * pmax(a - 1, 0), 2 * a * b) / (n * (n - 1))
  n_edges * probability
}

#' Shuffle labels within strata (without replacement).
permute_within_strata <- function(labels, strata) {
  strata <- as.character(strata)
  strata[is.na(strata) | strata == ""] <- "MISSING"
  out <- labels
  for (idx in split(seq_along(labels), strata, drop = TRUE)) {
    if (length(idx) > 1L) out[idx] <- sample(labels[idx], length(idx), replace = FALSE)
  }
  out
}

#' Strata vector for a null model.
null_strata <- function(fov_dt, null_name, area_col = "broad_area") {
  switch(null_name,
         within_fov = rep("all", nrow(fov_dt)),
         within_fov_area = fov_dt[[area_col]],
         stop("Unknown null model: ", null_name))
}

#' Two-sided empirical permutation p-value around the permutation mean,
#' (1 + #|T_perm - mean| >= |T_obs - mean|) / (n_perm + 1), per column.
empirical_p <- function(perm, observed) {
  mu <- colMeans(perm)
  centered <- abs(observed - mu)
  vapply(seq_len(ncol(perm)), function(k) (1 + sum(abs(perm[, k] - mu[k]) >= centered[k])) / (nrow(perm) + 1),
         numeric(1))
}

#' Index-fixed null (the test of the submitted analysis): for each index cell
#' type A, the A cells stay in place and the labels of all other cells are
#' shuffled within their field. It asks whether, given where the A cells are,
#' cell type B is over-represented among their other neighbours; clustering of
#' A with itself does not enter. The result is directional (A -> B and B -> A
#' have the same observed count, but different nulls).
#' @param labels  integer cell-type codes 1..K, cells ordered by field
#' @param field   integer field index of each cell (non-decreasing)
#' @param edges   two-column matrix of cell indices: undirected edges, each once
#' @return K x K matrices (row = index type, column = other type): observed,
#'   expected (analytic), perm_mean, perm_sd, z and two-sided empirical p;
#'   NA on the diagonal and for index types without a neighbour of another type.
index_fixed_null <- function(labels, field, edges, K, n_perm) {
  stopifnot(length(labels) == length(field), !is.unsorted(field), ncol(edges) == 2L)
  n <- length(labels)
  na_mat <- function() matrix(NA_real_, K, K)
  out <- list(observed = na_mat(), expected = na_mat(), perm_mean = na_mat(), perm_sd = na_mat(), z = na_mat(), p = na_mat())
  la <- labels[edges[, 1L]]; lb <- labels[edges[, 2L]]
  weighted_counts <- function(w, l) { v <- numeric(K); r <- rowsum(w, l); v[as.integer(rownames(r))] <- r[, 1L]; v }
  for (a in which(tabulate(labels, nbins = K) > 0L)) {
    # w: number of index-type neighbours of every other cell
    w <- tabulate(c(edges[la == a & lb != a, 2L], edges[lb == a & la != a, 1L]), nbins = n)
    use <- which(labels != a & field %in% unique(field[w > 0L]))        # only fields that can contribute
    if (!length(use)) next
    W <- w[use]; L <- labels[use]; Fi <- field[use]; pos <- which(W > 0L)
    obs <- weighted_counts(W[pos], L[pos])
    # analytic expectation: per field, (A to non-A edges) x share of each type among the non-A cells
    f <- match(Fi, unique(Fi))
    type_by_field <- matrix(tabulate((L - 1L) * max(f) + f, nbins = max(f) * K), nrow = max(f))
    ex <- colSums(type_by_field * (as.vector(rowsum(W, f, reorder = TRUE)) / rowSums(type_by_field)))
    perm <- matrix(0, n_perm, K)
    for (p in seq_len(n_perm)) {
      Lp <- L[order(Fi + stats::runif(length(Fi)))]                     # shuffle within field
      perm[p, ] <- weighted_counts(W[pos], Lp[pos])
    }
    mu <- colMeans(perm); s <- apply(perm, 2L, stats::sd)
    out$observed[a, ] <- obs; out$expected[a, ] <- ex; out$perm_mean[a, ] <- mu; out$perm_sd[a, ] <- s
    out$z[a, ] <- ifelse(s > 0, (obs - mu) / s, NA_real_)
    out$p[a, ] <- empirical_p(perm, obs)
    for (m in names(out)) out[[m]][a, a] <- NA_real_
  }
  out
}

#' Mouse-level 2x2 factorial OLS on log2 enrichment (estimable rows only).
fit_factorial_enrichment <- function(x) {
  x <- x[estimable == TRUE & is.finite(log2_enrichment)]
  if (nrow(x) < 8L || data.table::uniqueN(x$condition) < 4L) return(NULL)
  x[, tumor_spp1 := factor(tumor_spp1, levels = c("WT", "KO"))]
  x[, host_spp1 := factor(host_spp1, levels = c("WT", "KO"))]
  model <- stats::lm(log2_enrichment ~ tumor_spp1 * host_spp1, data = x)
  sm <- summary(model)$coefficients
  ci <- suppressMessages(stats::confint(model))
  keep <- setdiff(rownames(sm), "(Intercept)")
  data.table::data.table(
    term = keep, estimate = sm[keep, "Estimate"], std_error = sm[keep, "Std. Error"],
    statistic = sm[keep, "t value"], p_value = sm[keep, "Pr(>|t|)"],
    conf_low = ci[keep, 1], conf_high = ci[keep, 2],
    n_mice = nrow(x), residual_df = stats::df.residual(model)
  )
}

#' Two-sided one-sample Wilcoxon test of mouse values against zero
#' (normal approximation, as in the R1 scripts); NA when < 3 values or all zero.
wilcox_vs_zero <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) >= 3L && any(values != 0))
    suppressWarnings(stats::wilcox.test(values, mu = 0, exact = FALSE)$p.value) else NA_real_
}

#' Cell table for co-localization: metadata of the tumor object joined to
#' mouse IDs, with coordinates in micrometres. Column names follow
#' params.yml colocalization$columns.
prepare_coloc_cells <- function(md, fov_map, cols) {
  need <- unlist(cols[c("sample", "fov", "cell_type", "niche", "area", "x_mm", "y_mm")])
  missing <- setdiff(need, names(md))
  if (length(missing)) stop("Cell metadata lacks: ", paste(missing, collapse = ", "))
  x <- data.table::data.table(
    cell_key = md$cell_key,
    SampleID = as.character(md[[cols$sample]]),
    fov = as.integer(md[[cols$fov]]),
    cell_type = as.character(md[[cols$cell_type]]),
    niche_id = as.character(md[[cols$niche]]),
    broad_area = as.character(md[[cols$area]]),
    x_um = as.numeric(md[[cols$x_mm]]) * 1000,
    y_um = as.numeric(md[[cols$y_mm]]) * 1000
  )
  if (any(!is.finite(x$x_um)) || any(!is.finite(x$y_um))) stop("Non-finite coordinates after mm-to-um conversion")
  join_mouse_ids(x, fov_map)
  own <- x[, .(n_mouse = data.table::uniqueN(mouse_id), n_slide = data.table::uniqueN(slide_id)), by = fov_id]
  if (any(own$n_mouse != 1L | own$n_slide != 1L)) stop("A FOV maps to more than one mouse or slide")
  x[]
}
