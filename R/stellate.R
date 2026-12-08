# Hepatic stellate cells (HSC) and Spp1 (Reviewer 2, comment 2).
# Functions only: sourcing this file has no side effects.
#
# The mouse-level modes treat the mouse as the unit: cells are summed into
# mouse-level pseudobulks before any comparison. The `pooled` mode of stage 16
# sums all cells of a group instead and uses no mouse assignment.

#' Count matrix (cells x genes) of selected genes, plus the per-cell total,
#' from an AtoMx exprMat flat file, read in column batches so memory stays
#' small. Negative and system-control probes are excluded from the total.
#' Cell keys follow the analysis object: slide<n>_c_<n>_<fov>_<cell_ID>.
atomx_counts <- function(file, slide_numeric, genes, batch = 150L) {
  hdr <- names(data.table::fread(file, nrows = 0))
  ctrl <- grepl("^(Negative|SystemControl)", hdr)
  gene_cols <- hdr[!ctrl & !hdr %in% c("fov", "cell_ID")]
  absent <- setdiff(genes, gene_cols)
  if (length(absent)) stop("Genes absent from ", basename(file), ": ", paste(absent, collapse = ", "))
  id <- data.table::fread(file, select = c("fov", "cell_ID"))
  total <- numeric(nrow(id))
  for (b in split(gene_cols, ceiling(seq_along(gene_cols) / batch))) {
    x <- data.table::fread(file, select = b)
    for (g in b) total <- total + x[[g]]
    rm(x); invisible(gc())
  }
  out <- data.table::fread(file, select = genes)
  out[, `:=`(cell_key = sprintf("slide%d_c_%d_%d_%d", slide_numeric, slide_numeric, id$fov, id$cell_ID),
             nCount = total)]
  data.table::setcolorder(out, c("cell_key", "nCount"))
  out[]
}

#' Assign each mesenchymal sub-cluster to a state from its pooled profile.
#'
#' One rule for every cluster: a cluster is Acta2-high when its pooled Acta2
#' level is >= `acta2_cut` transcripts per 10,000. Liver-niche clusters become
#' labels$liver_low / liver_high (qHSC / aHSC), tumor-niche clusters
#' labels$tumor_low / tumor_high (Acta2-low / Acta2-high CAF).
#' @param cells data.table with columns compartment, subcluster, nCount, Acta2.
assign_states <- function(cells, acta2_cut, labels) {
  prof <- cells[, .(n_cells = .N, acta2_per10k = 1e4 * sum(Acta2) / sum(nCount)), by = .(compartment, subcluster)]
  prof[, high := acta2_per10k >= acta2_cut]
  prof[, state := data.table::fcase(
    compartment == "Liver" & !high, labels$liver_low,
    compartment == "Liver" & high, labels$liver_high,
    compartment == "Tumor" & !high, labels$tumor_low,
    compartment == "Tumor" & high, labels$tumor_high)]
  data.table::setorder(prof, compartment, -n_cells)
  prof[]
}

#' Pseudobulk: summed counts, transcripts per 10,000 and the fraction of cells
#' with >= 1 transcript, for each gene and group.
#' @param by grouping columns (with mouse_id for mouse-level tables; without it
#'   all cells of a group are taken together).
mouse_pseudobulk <- function(cells, genes, by) {
  long <- data.table::melt(cells[, c(by, "nCount", genes), with = FALSE],
                           id.vars = c(by, "nCount"), variable.name = "gene", value.name = "count")
  long[, .(n_cells = .N, total_counts = sum(nCount), gene_counts = sum(count),
           per10k = 1e4 * sum(count) / sum(nCount), fraction_detected = mean(count > 0)),
       by = c(by, "gene")]
}

#' Paired comparison of two groups within mice (e.g. aHSC vs qHSC).
#'
#' For each gene: log2 ratio of per-10k levels per mouse (pseudocount 0.5
#' transcripts per 10k), median across mice, exact Wilcoxon signed-rank
#' p-value, and BH q across genes.
paired_mouse_test <- function(pb, group_col, a, b, min_cells, pseudo = 0.5) {
  x <- pb[get(group_col) %in% c(a, b) & n_cells >= min_cells]
  w <- data.table::dcast(x, mouse_id + condition + gene ~ get(group_col), value.var = "per10k")
  data.table::setnames(w, c(a, b), c("A", "B"))
  w <- w[!is.na(A) & !is.na(B)]
  w[, lfc := log2((A + pseudo) / (B + pseudo))]
  res <- w[, {
    p <- if (.N >= 3 && any(lfc != 0)) suppressWarnings(stats::wilcox.test(lfc, mu = 0, exact = TRUE)$p.value) else NA_real_
    .(n_mice = .N, median_A = stats::median(A), median_B = stats::median(B),
      median_log2FC = stats::median(lfc), n_mice_up = sum(lfc > 0), p_wilcoxon = p)
  }, by = gene]
  res[, `:=`(comparison = paste(a, "vs", b), q_BH = stats::p.adjust(p_wilcoxon, method = "BH"))]
  list(per_mouse = w[, .(mouse_id, condition, gene, A, B, log2FC = lfc, comparison = paste(a, "vs", b))], summary = res[])
}

#' Exact stratified permutation test of host genotype (KO minus WT).
#'
#' Host labels are permuted within each tumor-genotype stratum (the slide),
#' over all assignments that keep each stratum's group sizes. The statistic
#' is the mean over strata of (mean KO - mean WT). Two-sided p-value =
#' share of assignments with |statistic| >= observed (observed included).
#' @param dt one row per mouse: the value column `col`, tumor_spp1, host_spp1.
host_permutation_test <- function(dt, col = "value") {
  dt <- dt[is.finite(dt[[col]])]
  strata <- split(dt, by = "tumor_spp1", drop = TRUE)
  stat_one <- function(v, ko) mean(v[ko]) - mean(v[!ko])
  obs_s <- vapply(strata, function(s) stat_one(s[[col]], s$host_spp1 == "KO"), 0)
  if (any(!is.finite(obs_s))) return(list(estimate = NA_real_, p = NA_real_, n_perm = 0L, by_stratum = obs_s))
  perms <- lapply(strata, function(s) {
    n <- nrow(s); k <- sum(s$host_spp1 == "KO")
    cmb <- utils::combn(n, k)
    apply(cmb, 2, function(i) { ko <- seq_len(n) %in% i; stat_one(s[[col]], ko) })
  })
  grid <- as.matrix(expand.grid(perms))
  null <- rowMeans(grid)
  obs <- mean(obs_s)
  list(estimate = obs, p = mean(abs(null) >= abs(obs) - 1e-12), n_perm = length(null), by_stratum = obs_s)
}

#' For each query cell, the transcripts of `gene` and the total transcripts
#' of all OTHER cells whose centroid lies within `radius_um` in the same FOV.
#' @param cells data.table with fov_id, x_um, y_um, nCount and `gene`.
#' @param query logical vector: cells to compute the neighbourhood for.
neighbour_load <- function(cells, query, gene, radius_um) {
  cells <- cells[, .(row = .I, fov_id, x_um, y_um, nCount, g = get(gene), query = query)]
  res <- cells[, {
    q <- which(query)
    if (!length(q)) NULL else {
      nn <- dbscan::frNN(as.matrix(.SD[, .(x_um, y_um)]), eps = radius_um,
                         query = as.matrix(.SD[q, .(x_um, y_um)]))
      # frNN with a query returns the query cell itself (distance 0); drop it
      ids <- Map(function(i, self) i[i != self], nn$id, q)
      .(row = row[q], nbr_n = lengths(ids),
        nbr_gene = vapply(ids, function(i) sum(g[i]), 0),
        nbr_total = vapply(ids, function(i) sum(nCount[i]), 0))
    }
  }, by = fov_id]
  res[order(row)][, fov_id := NULL][]
}

#' Distance (um) from each query cell to the nearest target cell in the same
#' FOV; NA when the FOV holds no target cell.
nearest_target_distance <- function(cells, query, target) {
  cells <- cells[, .(row = .I, fov_id, x_um, y_um, query = query, target = target)]
  cells[, {
    q <- which(query); t <- which(target)
    if (!length(q)) NULL else if (!length(t)) .(row = row[q], dist_um = NA_real_) else {
      nn <- dbscan::kNN(as.matrix(.SD[t, .(x_um, y_um)]), k = 1, query = as.matrix(.SD[q, .(x_um, y_um)]))
      .(row = row[q], dist_um = as.numeric(nn$dist[, 1]))
    }
  }, by = fov_id][order(row)][, fov_id := NULL][]
}

#' Contiguous blocks of fields of view (tissue regions) from geometry alone:
#' two FOVs are joined when their centres are within `factor` times the typical
#' distance between neighbouring FOVs (median nearest-neighbour distance), and
#' a region is a connected set of joined FOVs. Uses no tissue or mouse label.
#' @param cx,cy FOV centres (same unit), one group of FOVs (e.g. one condition)
#' @return integer region index per FOV, numbered from the largest region.
fov_regions <- function(cx, cy, factor = 1.5) {
  n <- length(cx)
  if (n < 2L) return(rep(1L, n))
  d <- as.matrix(stats::dist(cbind(cx, cy)))
  near <- d <= factor * stats::median(apply(d + diag(Inf, n), 1L, min))
  region <- integer(n); k <- 0L
  for (i in seq_len(n)) if (!region[i]) {
    k <- k + 1L; queue <- i
    while (length(queue)) {
      v <- queue[1L]; queue <- queue[-1L]
      if (!region[v]) { region[v] <- k; queue <- c(queue, which(near[v, ] & !region)) }
    }
  }
  size <- tabulate(region, nbins = k)
  match(region, order(-size, seq_len(k)))
}
