# Content checks for frozen Seurat objects (tools/verify_analysis_object.R).
# Functions only: sourcing this file has no side effects.

#' Structural and value checks of a sparse count/data matrix.
sparse_integrity <- function(m, expect_integer = TRUE) {
  if (!methods::is(m, "dgCMatrix")) m <- methods::as(m, "CsparseMatrix")
  valid <- methods::validObject(m, test = TRUE)
  x <- m@x
  data.table::data.table(
    n_rows = nrow(m), n_cols = ncol(m), n_nonzero = length(x),
    structure_valid = isTRUE(valid),
    structure_message = if (isTRUE(valid)) "" else as.character(valid),
    n_na = sum(is.na(x)), n_infinite = sum(is.infinite(x)), n_negative = sum(x < 0, na.rm = TRUE),
    n_non_integer = if (expect_integer) sum(abs(x - round(x)) > 0, na.rm = TRUE) else NA_integer_,
    max_value = if (length(x)) max(x, na.rm = TRUE) else NA_real_)
}

#' Does the normalized layer follow from the counts?
#'
#' method "LogNormalize": log1p(x / colSum * scale_factor) (Seurat NormalizeData);
#' method "log1p": log1p(x) (SCT data layer); method "none": data equal to
#' counts (never normalized). Requires identical sparsity
#' patterns; otherwise reports that and compares nothing.
normalization_consistency <- function(counts, data, method = c("LogNormalize", "log1p", "none"), scale_factor = 1e4, tol = 1e-6) {
  method <- match.arg(method)
  same_pattern <- identical(dim(counts), dim(data)) && identical(counts@p, data@p) && identical(counts@i, data@i)
  if (!same_pattern) {
    return(data.table::data.table(method = method, same_sparsity_pattern = FALSE, n_compared = 0L,
                                  n_mismatch = NA_integer_, n_cells_mismatch = NA_integer_, max_abs_diff = NA_real_))
  }
  expected <- if (method == "LogNormalize") {
    cs <- Matrix::colSums(counts)
    log1p(counts@x / rep(cs, diff(counts@p)) * scale_factor)
  } else if (method == "log1p") log1p(counts@x) else counts@x
  d <- abs(data@x - expected)
  bad <- which(!(d <= tol))                  # NA-safe
  col_of <- rep(seq_len(ncol(counts)), diff(counts@p))
  data.table::data.table(method = method, same_sparsity_pattern = TRUE, n_compared = length(d),
                         n_mismatch = length(bad), n_cells_mismatch = length(unique(col_of[bad])),
                         max_abs_diff = if (length(d)) max(d, na.rm = TRUE) else 0)
}

#' Compare two count matrices on their shared genes and cells.
compare_count_matrices <- function(a, b) {
  g <- intersect(rownames(a), rownames(b)); cl <- intersect(colnames(a), colnames(b))
  out <- data.table::data.table(genes_a = nrow(a), genes_b = nrow(b), genes_shared = length(g),
                                cells_a = ncol(a), cells_b = ncol(b), cells_shared = length(cl),
                                n_entries_differ = NA_integer_, n_cells_differ = NA_integer_, max_abs_diff = NA_real_)
  if (!length(g) || !length(cl)) return(out)
  D <- Matrix::drop0(methods::as(a[g, cl, drop = FALSE] - b[g, cl, drop = FALSE], "CsparseMatrix"))
  out[, `:=`(n_entries_differ = length(D@x), n_cells_differ = sum(diff(D@p) > 0L),
             max_abs_diff = if (length(D@x)) max(abs(D@x)) else 0)]
  out[]
}

#' Compare metadata columns shared by two objects, on shared cells.
compare_metadata <- function(ma, mb) {
  cl <- intersect(rownames(ma), rownames(mb))
  cols <- intersect(colnames(ma), colnames(mb))
  data.table::rbindlist(lapply(cols, function(k) {
    x <- ma[cl, k]; y <- mb[cl, k]
    if (is.factor(x) || is.factor(y) || is.character(x) || is.character(y)) { x <- as.character(x); y <- as.character(y) }
    same <- (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
    diff_num <- if (is.numeric(x) && is.numeric(y)) suppressWarnings(max(abs(x - y), na.rm = TRUE)) else NA_real_
    data.table::data.table(column = k, cells_compared = length(cl), n_mismatch = sum(!same),
                           max_abs_diff = if (is.finite(diff_num)) diff_num else NA_real_)
  }))
}
