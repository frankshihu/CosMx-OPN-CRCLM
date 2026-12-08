# Mouse-level pseudobulk aggregation of raw counts.
# Functions only: sourcing this file has no side effects.
# Ported from Rscripts/figure6k_apoptosis_mouse_revision_2026.R (R1 revision).

#' Sparse cell-by-group membership matrix (columns ordered as `levels`).
membership_matrix <- function(groups, levels, cell_names = NULL) {
  f <- factor(groups, levels = levels)
  if (anyNA(f)) stop("Some cells belong to a group not in `levels`")
  Matrix::sparseMatrix(
    i = seq_along(f), j = as.integer(f), x = 1,
    dims = c(length(f), length(levels)),
    dimnames = list(cell_names, levels)
  )
}

#' Sum raw counts over cells within each group.
#'
#' @param counts genes x cells raw count matrix (dgCMatrix), all cells.
#' @param cell_index integer column indices of the cells to aggregate.
#' @param groups group label (e.g. mouse_id) for each selected cell.
#' @param levels group order for the output columns.
#' @return integer matrix, genes x groups.
pseudobulk_counts <- function(counts, cell_index, groups, levels) {
  if (length(cell_index) != length(groups)) stop("cell_index and groups differ in length")
  x <- counts@x
  if (any(x < 0) || any(abs(x - round(x)) > 1e-8)) {
    stop("Counts are not non-negative integers; use the raw counts layer")
  }
  m <- membership_matrix(groups, levels)
  pb <- as.matrix(counts[, cell_index, drop = FALSE] %*% m)
  storage.mode(pb) <- "integer"
  colnames(pb) <- levels
  pb
}

#' Number of cells with >= 1 count, per gene and group.
detection_counts <- function(counts, genes, cell_index, groups, levels) {
  m <- membership_matrix(groups, levels)
  d <- as.matrix((counts[genes, cell_index, drop = FALSE] > 0) %*% m)
  dimnames(d) <- list(genes, levels)
  d
}

#' Per-mouse manifest for a cell subset, in condition then tissue order.
#'
#' Mice with fewer than `min_cells` cells either stop the run
#' (on_low = "stop") or are kept and flagged in `low_cell_count_flag`
#' (on_low = "flag"; used for T cells, where two mice have < 100 cells).
subset_manifest <- function(cells, min_cells = 100L, expected_mice = NULL,
                            condition_levels = levels(cells$condition),
                            on_low = c("stop", "flag")) {
  on_low <- match.arg(on_low)
  s <- cells[, .(n_cells = .N, n_fovs = data.table::uniqueN(fov_id)),
             by = .(mouse_id, condition, tissue_id, tumor_spp1, host_spp1)]
  s[, condition := factor(as.character(condition), levels = condition_levels)]
  data.table::setorder(s, condition, tissue_id)
  if (!is.null(expected_mice) && nrow(s) != expected_mice) {
    stop("Expected ", expected_mice, " mice; found ", nrow(s))
  }
  s[, low_cell_count_flag := n_cells < min_cells]
  if (on_low == "stop" && any(s$low_cell_count_flag)) {
    stop("Mouse/mice with < ", min_cells, " cells: ", paste(s$mouse_id[s$low_cell_count_flag], collapse = ", "))
  }
  s[]
}
