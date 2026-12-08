# Spatial neighbour graphs, built strictly within one physical FOV.
# Functions only: sourcing this file has no side effects.
# Ported from Rscripts/cell_colocalization_replicate_aware.R (R1 revision).
#
# Two errors in the legacy co-localization code are fixed by design here:
#   - coordinates are converted from mm to um explicitly (1 mm = 1000 um);
#   - graphs never connect cells from different FOVs or slides.

#' Slide coordinates in micrometres from the AtoMx mm columns.
coords_um <- function(md, x_mm = "x_slide_mm", y_mm = "y_slide_mm") {
  if (!all(c(x_mm, y_mm) %in% names(md))) stop("Coordinate columns absent: ", x_mm, ", ", y_mm)
  xy <- cbind(x_um = 1000 * as.numeric(md[[x_mm]]), y_um = 1000 * as.numeric(md[[y_mm]]))
  if (any(!is.finite(xy))) stop("Non-finite coordinates after mm-to-um conversion")
  xy
}

empty_edges <- function() {
  data.table::data.table(i = integer(), j = integer(), distance_um = numeric())
}

#' Every undirected pair of cells within `radius_um` (no hidden k cap).
build_radius_edges <- function(xy, radius_um) {
  n <- nrow(xy)
  if (n < 2L) return(empty_edges())
  nn <- dbscan::frNN(xy, eps = radius_um, sort = FALSE)
  i <- rep.int(seq_len(n), lengths(nn$id))
  j <- unlist(nn$id, use.names = FALSE)
  d <- unlist(nn$dist, use.names = FALSE)
  keep <- i < j
  data.table::data.table(i = i[keep], j = j[keep], distance_um = d[keep])
}

#' k nearest neighbours (optionally capped at a distance), as undirected edges.
build_knn_edges <- function(xy, k, max_distance_um = Inf) {
  n <- nrow(xy)
  if (n < 2L) return(empty_edges())
  k_use <- min(as.integer(k), n - 1L)
  nn <- dbscan::kNN(xy, k = k_use, sort = FALSE)
  i <- rep.int(seq_len(n), k_use)
  j <- as.integer(c(t(nn$id)))
  d <- as.numeric(c(t(nn$dist)))
  keep <- is.finite(d) & d <= max_distance_um & i != j
  ans <- data.table::data.table(i = pmin(i[keep], j[keep]), j = pmax(i[keep], j[keep]),
                                distance_um = d[keep])
  if (!nrow(ans)) return(empty_edges())
  ans[, .(distance_um = min(distance_um)), by = .(i, j)]
}

#' Graph from a spec: list(type = "radius", radius_um = 40) or
#' list(type = "knn", k = 6, max_distance_um = 40).
build_graph <- function(xy, spec) {
  switch(spec$type,
         radius = build_radius_edges(xy, spec$radius_um),
         knn = build_knn_edges(xy, spec$k, if (is.null(spec$max_distance_um)) Inf else spec$max_distance_um),
         stop("Unknown graph type: ", spec$type))
}

#' Graph specs from params.yml (a list of lists), each given a name.
graph_specs <- function(specs) {
  lapply(specs, function(s) {
    if (is.null(s$name)) {
      s$name <- if (s$type == "radius") paste0("radius_", s$radius_um, "um") else
        paste0("knn", s$k, if (!is.null(s$max_distance_um)) paste0("_max", s$max_distance_um, "um") else "")
    }
    s
  })
}

#' Build a graph separately inside every FOV and return edges with global
#' row indices into `md`. `fov_col` must be a globally unique FOV id
#' (e.g. fov_id = slide__fov).
build_graph_by_fov <- function(md, spec, fov_col = "fov_id", xy = coords_um(md)) {
  idx_by_fov <- split(seq_len(nrow(md)), md[[fov_col]])
  data.table::rbindlist(lapply(names(idx_by_fov), function(f) {
    idx <- idx_by_fov[[f]]
    e <- build_graph(xy[idx, , drop = FALSE], spec)
    if (!nrow(e)) return(NULL)
    e[, `:=`(i = idx[i], j = idx[j], fov_id = f)]
    e
  }))
}

#' Per-graph QC summary for one FOV.
graph_qc <- function(edges, n_cells, xy, graph_name) {
  degree <- if (nrow(edges)) tabulate(c(edges$i, edges$j), nbins = n_cells) else integer(n_cells)
  nn1 <- if (n_cells > 1L) dbscan::kNN(xy, k = 1)$dist[, 1] else NA_real_
  data.table::data.table(
    graph = graph_name, n_cells = n_cells, n_edges = nrow(edges),
    mean_degree = mean(degree), median_degree = stats::median(degree),
    max_degree = max(degree), n_isolated = sum(degree == 0L),
    median_nearest_neighbor_um = stats::median(nn1, na.rm = TRUE),
    x_span_um = diff(range(xy[, 1])), y_span_um = diff(range(xy[, 2]))
  )
}
