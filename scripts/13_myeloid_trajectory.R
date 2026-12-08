#!/usr/bin/env Rscript
# Stage 13 - myeloid trajectory (Fig. 5).
#
# This stage also writes mouse-level tables (every tissue piece taken as one
# animal). They are NOT USED IN THE MANUSCRIPT (docs/ANALYSIS_NOTES.md, note 1);
# the manuscript panels read the all-cells tables only.
#
#   reproduce  the submitted Fig. 5 analysis, exactly as run in
#              Rscripts/New Pseudotime.R: Slingshot on the myeloid object's
#              harmony_umap, celltype.l2 (M1/M2/monocytes) as the cluster
#              nodes, monocytes as root, lineage 1 plotted. Writes the per-cell
#              table and the data behind panels B-G.
#   diagnose   why Fig. 5D looks the way it does: lineage structure, how well
#              the three labels separate in each embedding, cells the curve
#              does not reach (projection ties), and Slingshot refits that
#              change one choice at a time (embedding UMAP vs Harmony/PCA,
#              label vs unsupervised cluster nodes, rooted vs unrooted).
#   revised    the fit of Fig. 5D-G (params.yml myeloid$revised$variant; by default
#              the known-biology fit: monocyte root, M1-like and M2-like as two
#              endpoints, on Harmony PCs): per-cell branch pseudotime, Cxcl10
#              along each branch, and mouse-level summaries with a 2 x 2 HC3
#              model (not used in the manuscript). Uses the fit saved by `diagnose`.
#   one_axis   the revised fit on its single monocyte-to-macrophage axis (the
#              weighted-average pseudotime of the two branches), tabulated in
#              the layout of the submitted panels E-G: pseudotime by cell
#              type, one Cxcl10 trend over all cells, and the pooled share of
#              each bin's cells by condition. Reads the per-cell table saved
#              by `revised`; no object read and no refit. Uses no mouse
#              assignment. Run and checked by run_fig5_efg.sh.
#   mouse      mouse-level summaries of the legacy pseudotime (not used in the
#              manuscript): each
#              mouse's distribution over the Fig. 5G bins (normalized within
#              the mouse) and median pseudotime by cell type, so the
#              condition comparison no longer pools cells across mice.
#
# The myeloid object is used as is (built by Rscripts/Myeloid_subset_analysis.R;
# its Harmony step integrated over SampleID, which is the condition label).
# Nothing here claims lineage: pseudotime is a descriptive ordering.
#
# Usage:
#   Rscript scripts/13_myeloid_trajectory.R reproduce
#   Rscript scripts/13_myeloid_trajectory.R diagnose [variant ...]   # variants from params.yml
#     (each variant is saved under results/13_myeloid_trajectory/diagnose/variants/;
#      delete a variant's file to refit it after changing its settings)
#   Rscript scripts/13_myeloid_trajectory.R mouse
#   Rscript scripts/13_myeloid_trajectory.R revised
#   Rscript scripts/13_myeloid_trajectory.R one_axis     # after revised
#   Rscript scripts/13_myeloid_trajectory.R all

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "all"
if (!mode %in% c("reproduce", "diagnose", "mouse", "revised", "one_axis", "all")) stop("Mode must be reproduce, diagnose, mouse, revised, one_axis or all")
run <- function(m) mode %in% c(m, "all")

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "models.R", "trajectory.R")) source(file.path(root, "R", f))
params <- read_params(root)
paths <- read_paths(root)
cfg <- params$myeloid
cond_levels <- unlist(params$study$conditions)
out <- function(...) results_path("13_myeloid_trajectory", ..., root = root, paths = paths)
cache_file <- out("cache", "myeloid_inputs.rds")
id_cols <- c("mouse_id", "condition", "tissue_id", "tumor_spp1", "host_spp1")

# ---------------------------------------------------------------------------
# one_axis: the revised (two-endpoint) fit on its single axis, in the layout of
# the submitted panels E-G. Most cells lie on both branches, and the revised
# mode already gives each cell one value (weighted average over the branches);
# that value colours the UMAP panel and enters the mouse summaries. Here the
# same value is tabulated without splitting by branch.
# ---------------------------------------------------------------------------
if (mode == "one_axis") {
  f <- out("revised", "cells.csv.gz")
  if (!file.exists(f)) stop("Run the revised mode first; missing ", f)
  cells <- fread_gz(f)[!is.na(pseudotime)]
  fwrite(cells[, .(n_cells = .N, median = median(pseudotime), q25 = quantile(pseudotime, 0.25),
                   q75 = quantile(pseudotime, 0.75), min = min(pseudotime), max = max(pseudotime)), by = celltype],
         out("revised", "one_axis_pseudotime_by_celltype.csv"))
  trend <- rbindlist(lapply(unlist(cfg$legacy$trend_genes), function(g) {
    col <- names(cells)[names(cells) == paste0("expr_", g) | startsWith(names(cells), paste0("expr_", g, "/"))]
    if (!length(col)) return(NULL)
    cbind(data.table(gene = g), gam_trend(cells$pseudotime, cells[[col[1]]]))
  }))
  fwrite(trend, out("revised", "one_axis_gene_trend.csv"))
  bins <- legacy_bin_composition(cells$pseudotime, cells$condition, cfg$legacy$n_bins)
  bins[, n_bin := sum(n), by = bin_index]                          # cells behind each point of panel G
  fwrite(bins, out("revised", "one_axis_bin_composition_pooled.csv"))
  message(sprintf("One axis: %d cells, pseudotime %.1f to %.1f", nrow(cells), min(cells$pseudotime), max(cells$pseudotime)))
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------
# Inputs: embeddings, labels, metadata (cached after the first object read)
# ---------------------------------------------------------------------------
load_inputs <- function() {
  if (file.exists(cache_file)) {
    inp <- readRDS(cache_file)
    if (identical(inp$stamp, file.info(legacy_path(paths$inputs[[cfg$input]], paths))[, c("size", "mtime")])) return(inp)
  }
  suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
  f <- legacy_path(paths$inputs[[cfg$input]], paths)
  obj <- read_frozen_rds(f)
  md <- as.data.table(obj@meta.data, keep.rownames = "cell_id")
  need <- c("SampleID", "fov", cfg$label_col)
  if (length(miss <- setdiff(need, names(md)))) stop("Myeloid metadata lacks: ", paste(miss, collapse = ", "))
  reds <- Reductions(obj)
  emb <- lapply(setNames(reds, reds), function(r) Embeddings(obj, reduction = r))
  genes_all <- rownames(obj[[cfg$assay]])
  resolve <- function(g) { hit <- genes_all[genes_all == g | startsWith(genes_all, paste0(g, "/"))]; if (length(hit)) hit[1] else NA_character_ }
  want <- unique(c(unlist(cfg$legacy$trend_genes), unlist(cfg$fig5b_genes)))
  gene_map <- data.table(requested = want, feature = vapply(want, resolve, ""))
  feats <- gene_map[!is.na(feature), feature]
  expr <- as.matrix(t(LayerData(obj[[cfg$assay]], layer = "data")[feats, , drop = FALSE]))
  # Fig. 5B: Seurat's own dot-plot summary (average scaled expression, percent expressing)
  Idents(obj) <- cfg$label_col
  dot <- as.data.table(DotPlot(obj, features = feats, assay = cfg$assay, group.by = cfg$label_col)$data)
  obj_info <- list(n_cells = ncol(obj), assays = Assays(obj), reductions = reds,
                   default_assay = DefaultAssay(obj), meta_columns = names(md))
  rm(obj); invisible(gc())
  inp <- list(stamp = file.info(f)[, c("size", "mtime")], md = md, emb = emb, expr = expr,
              gene_map = gene_map, dot = dot, obj_info = obj_info)
  saveRDS(inp, cache_file)
  inp
}
inp <- load_inputs()
md <- copy(inp$md)
invisible(join_mouse_ids(md, read_fov_map(root, cond_levels), sample_col = "SampleID", fov_col = "fov"))
labels <- factor(as.character(md[[cfg$label_col]]), levels = unlist(cfg$labels))
if (anyNA(labels)) stop(sum(is.na(labels)), " cells have a ", cfg$label_col, " outside: ", paste(unlist(cfg$labels), collapse = ", "))
has_clusters <- cfg$cluster_col %in% names(md)
niche_col <- intersect(c("NicheID", "niche_id"), names(md))[1]

get_emb <- function(reduction, dims) {
  e <- inp$emb[[reduction]]
  if (is.null(e)) return(NULL)
  e[md$cell_id, seq_len(min(dims, ncol(e))), drop = FALSE]
}
legacy_file <- out("reproduce", "legacy_slingshot_fit.rds")

# ---------------------------------------------------------------------------
# 1. Reproduce the submitted analysis
# ---------------------------------------------------------------------------
if (run("reproduce")) {
  umap <- get_emb(cfg$legacy$reduction, 2)
  if (is.null(umap)) stop("Reduction absent: ", cfg$legacy$reduction)
  fit <- run_slingshot(umap, labels, cfg$root)
  saveRDS(fit, legacy_file)
  lin_used <- cfg$legacy$lineage_used
  cells <- data.table(cell_id = md$cell_id, md[, id_cols, with = FALSE],
                      NicheID = if (!is.na(niche_col)) as.character(md[[niche_col]]) else NA_character_,
                      celltype = as.character(labels),
                      cluster = if (has_clusters) as.character(md[[cfg$cluster_col]]) else NA_character_,
                      UMAP_1 = umap[, 1], UMAP_2 = umap[, 2])
  for (l in colnames(fit$pseudotime)) {
    set(cells, j = paste0("pseudotime_", l), value = unname(fit$pseudotime[, l]))
    set(cells, j = paste0("weight_", l), value = unname(fit$weights[, l]))
    set(cells, j = paste0("curve_dist2_", l), value = unname(fit$dist[, l]))
  }
  set(cells, j = "pseudotime_legacy", value = unname(fit$pseudotime[, lin_used]))
  for (g in colnames(inp$expr)) set(cells, j = paste0("expr_", g), value = unname(inp$expr[md$cell_id, g]))
  cells[, condition := factor(as.character(condition), levels = cond_levels)]
  fwrite(cells, out("reproduce", "cells.csv.gz"))
  fwrite(fit$lineages, out("reproduce", "lineages.csv"))
  fwrite(fit$mst, out("reproduce", "mst_edges.csv"))
  fwrite(rbindlist(lapply(names(fit$curves), function(l) data.table(lineage = l, point = seq_len(nrow(fit$curves[[l]])),
                                                                     UMAP_1 = fit$curves[[l]][, 1], UMAP_2 = fit$curves[[l]][, 2]))),
         out("reproduce", "curves_umap.csv"))
  # Fig. 5E: pseudotime by cell type (lineage used in the figure)
  fwrite(cells[, .(n_cells = .N, n_without_pseudotime = sum(is.na(pseudotime_legacy)),
                   median = median(pseudotime_legacy, na.rm = TRUE),
                   q25 = quantile(pseudotime_legacy, 0.25, na.rm = TRUE), q75 = quantile(pseudotime_legacy, 0.75, na.rm = TRUE),
                   min = min(pseudotime_legacy, na.rm = TRUE), max = max(pseudotime_legacy, na.rm = TRUE)), by = celltype],
         out("reproduce", "fig5E_pseudotime_by_celltype.csv"))
  # Fig. 5F: GAM trend of each gene along pseudotime (all cells pooled, as submitted)
  trend <- rbindlist(lapply(unlist(cfg$legacy$trend_genes), function(g) {
    feat <- inp$gene_map[requested == g, feature]
    if (is.na(feat)) return(NULL)
    cbind(data.table(gene = g), gam_trend(cells$pseudotime_legacy, cells[[paste0("expr_", feat)]]))
  }))
  fwrite(trend, out("reproduce", "fig5F_gene_trend_gam.csv"))
  # Fig. 5G as submitted: within each of 20 bins, the share of cells from each condition
  fwrite(legacy_bin_composition(cells$pseudotime_legacy, cells$condition, cfg$legacy$n_bins),
         out("reproduce", "fig5G_legacy_bin_composition.csv"))
  # Fig. 5B: dot-plot data
  fwrite(inp$dot, out("reproduce", "fig5B_dotplot_data.csv"))
  fwrite(inp$gene_map, out("reproduce", "gene_name_map.csv"))
  # What the object contains
  comp <- cells[, .N, by = c("condition", "celltype", if (!is.na(niche_col)) "NicheID")]
  fwrite(comp[order(condition, celltype)], out("reproduce", "object_composition.csv"))
  info <- inp$obj_info
  fwrite(data.table(item = c("cells", "assays", "reductions", "default_assay", "lineages", "slingshot_minutes"),
                    value = c(info$n_cells, paste(info$assays, collapse = ", "), paste(info$reductions, collapse = ", "),
                              info$default_assay, paste(fit$lineages$path, collapse = " | "), round(fit$minutes, 1))),
         out("reproduce", "object_summary.csv"))
  # A Slingshot result stored in the object by scop::RunSlingshot (Myeloid_subset_analysis.R), if any
  sc <- grep("^Lineage[0-9]+$|[Ss]lingshot|[Pp]seudotime", names(md), value = TRUE)
  if (length(sc)) {
    fwrite(rbindlist(lapply(sc, function(k) {
      v <- suppressWarnings(as.numeric(md[[k]]))
      ok <- is.finite(v) & is.finite(cells$pseudotime_legacy)
      data.table(object_column = k, n_cells_compared = sum(ok),
                 spearman_vs_reproduced = if (sum(ok) > 10) cor(v[ok], cells$pseudotime_legacy[ok], method = "spearman") else NA_real_)
    })), out("reproduce", "object_stored_pseudotime_vs_reproduced.csv"))
  }
  message(sprintf("Reproduce: %d cells; lineages: %s (%.1f min)", nrow(cells), paste(fit$lineages$path, collapse = " | "), fit$minutes))
}

# ---------------------------------------------------------------------------
# 2. Diagnostics
# ---------------------------------------------------------------------------
if (run("diagnose")) {
  dg <- cfg$diagnostics
  variants <- dg$variants
  pick <- if (mode == "diagnose" && length(args) > 1) args[-1] else names(variants)
  if (length(bad <- setdiff(pick, names(variants)))) stop("Unknown variant(s): ", paste(bad, collapse = ", "))
  if (!file.exists(legacy_file)) stop("Run the reproduce mode first")
  legacy_fit <- readRDS(legacy_file)
  legacy_pt <- legacy_fit$pseudotime[, cfg$legacy$lineage_used]
  node_labels <- function(kind) {
    if (kind == "labels") return(labels)
    if (!has_clusters) return(NULL)
    factor(as.character(md[[cfg$cluster_col]]))
  }
  # "auto": the cluster with the highest share of cells carrying the given label
  richest <- function(nodes, label) { share <- tapply(labels == label, nodes, mean); names(share)[which.max(share)] }
  resolve_start <- function(start, nodes) {
    if (is.null(start)) return(NULL)
    if (identical(start, "auto")) return(richest(nodes, cfg$root))
    start
  }
  resolve_end <- function(end, nodes, kind) {
    if (is.null(end)) return(NULL)
    end <- unlist(end)
    if (kind == "labels") return(end)
    unique(vapply(end, function(l) richest(nodes, l), ""))      # clusters richest in each end label
  }
  for (v in pick) {
    ck <- out("diagnose", "variants", paste0(v, ".rds"))
    if (file.exists(ck)) { message("  variant (checkpoint): ", v); next }
    spec <- variants[[v]]
    emb <- get_emb(spec$reduction, spec$dims)
    nodes <- node_labels(spec$clusters)
    if (is.null(emb) || is.null(nodes)) { message("  skipped ", v, ": reduction or cluster column absent"); next }
    st <- resolve_start(spec$start, nodes)
    en <- resolve_end(spec$end, nodes, spec$clusters)
    message(sprintf("  variant %s: %s[1:%d], nodes = %s, start = %s, end = %s", v, spec$reduction, ncol(emb), spec$clusters,
                    if (is.null(st)) "none" else st, if (is.null(en)) "none" else paste(en, collapse = " + ")))
    fit <- run_slingshot(emb, nodes, st, en)
    fit$curves <- NULL
    fit$spec <- c(spec[setdiff(names(spec), "end")], list(start_resolved = if (is.null(st)) NA_character_ else st,
                                                          end_resolved = if (is.null(en)) NA_character_ else paste(en, collapse = " + ")))
    saveRDS(fit, ck)
  }
  vfile <- function(v) out("diagnose", "variants", paste0(v, ".rds"))
  done <- names(variants)[vapply(names(variants), function(v) file.exists(vfile(v)), TRUE)]
  fits <- lapply(setNames(done, done), function(v) readRDS(vfile(v)))

  if ("legacy" %in% done) {
    same <- isTRUE(all.equal(fits$legacy$pseudotime, legacy_fit$pseudotime, tolerance = 1e-10))
    fwrite(data.table(check = "diagnose variant 'legacy' equals the reproduce run", pass = same),
           out("diagnose", "legacy_variant_check.csv"))
  }
  lin_tab <- rbindlist(lapply(done, function(v) {
    f <- fits[[v]]
    data.table(variant = v, reduction = f$spec$reduction, dims = f$spec$dims, nodes = f$spec$clusters,
               start = f$spec$start_resolved, end = if (is.null(f$spec$end_resolved)) NA_character_ else f$spec$end_resolved, f$lineages,
               n_cells_on_lineage = colSums(f$weights > 0)[f$lineages$lineage], minutes = round(f$minutes, 1))
  }))
  fwrite(lin_tab, out("diagnose", "variant_lineages.csv"))

  order_tab <- rbindlist(lapply(done, function(v) {
    f <- fits[[v]]
    avg <- average_pseudotime(f$pseudotime, f$weights)
    per_lin <- rbindlist(lapply(colnames(f$pseudotime), function(l)
      data.table(variant = v, pseudotime = paste0(l, ": ", f$lineages[lineage == l, path]), celltype = as.character(labels), pt = f$pseudotime[, l])))
    rbind(data.table(variant = v, pseudotime = "weighted average over lineages", celltype = as.character(labels), pt = avg), per_lin)[
      , .(n_cells = .N, fraction_without_pseudotime = mean(is.na(pt)),
          median = median(pt, na.rm = TRUE), q25 = quantile(pt, 0.25, na.rm = TRUE), q75 = quantile(pt, 0.75, na.rm = TRUE)),
      by = .(variant, pseudotime, celltype)]
  }))
  order_tab[, rank_of_median := frank(median, ties.method = "min", na.last = "keep"), by = .(variant, pseudotime)]
  fwrite(order_tab, out("diagnose", "variant_celltype_order.csv"))

  agree <- rbindlist(lapply(done, function(v) {
    f <- fits[[v]]
    avg <- average_pseudotime(f$pseudotime, f$weights)
    ok <- is.finite(avg) & is.finite(legacy_pt)
    r <- cor(avg[ok], legacy_pt[ok], method = "spearman")
    # an unrooted fit may run in either direction; |rho| compares the ordering itself
    data.table(variant = v, n_cells_compared = sum(ok), spearman_vs_legacy = r, abs_spearman = abs(r),
               direction = if (r < 0) "reversed" else "same")
  }))
  fwrite(agree, out("diagnose", "variant_agreement_with_legacy.csv"))

  # Projection: cells the curve does not pass through pile up on one value
  proj <- rbindlist(lapply(done, function(v) {
    f <- fits[[v]]
    rbindlist(lapply(colnames(f$pseudotime), function(l) {
      tt <- pseudotime_ties(f$pseudotime[, l], labels)
      if (!length(tt)) return(NULL)
      d <- f$dist[, l]; on <- f$weights[, l] > 0
      cbind(data.table(variant = v, lineage = l), tt$by_label,
            median_curve_distance = tapply(sqrt(d[on]), as.character(labels)[on], median)[tt$by_label$label])
    }))
  }))
  fwrite(proj, out("diagnose", "projection_by_celltype.csv"))
  ties_legacy <- pseudotime_ties(legacy_pt, labels, top = 10)
  fwrite(ties_legacy$top_ties, out("diagnose", "legacy_largest_pseudotime_ties.csv"))

  # How well the three labels separate in each embedding
  embs <- unique(rbindlist(lapply(variants, function(s) data.table(reduction = s$reduction, dims = s$dims))))
  sep <- rbindlist(lapply(seq_len(nrow(embs)), function(i) {
    e <- get_emb(embs$reduction[i], embs$dims[i]); if (is.null(e)) return(NULL)
    pur <- label_purity(e, labels, k = dg$knn_k, n_query = dg$purity_query_cells, seed = dg$seed)
    cen <- centroid_diagnostics(e, labels)$summary
    cbind(data.table(reduction = embs$reduction[i], dims = ncol(e)), merge(pur, cen, by = "label"))
  }))
  fwrite(sep, out("diagnose", "label_separation_by_embedding.csv"))
  if (has_clusters) {
    xw <- data.table(cluster = as.character(md[[cfg$cluster_col]]), celltype = as.character(labels))[, .N, by = .(cluster, celltype)]
    xw[, fraction_of_cluster := N / sum(N), by = cluster]
    fwrite(xw[order(cluster, -N)], out("diagnose", "cluster_by_celltype.csv"))
  }
  # Myeloid cells per mouse (the pooled Fig. 5G is weighted by these counts)
  cm <- md[, .N, by = c(id_cols)][, condition := factor(as.character(condition), levels = cond_levels)]
  fwrite(cm[order(condition, tissue_id)], out("diagnose", "myeloid_cells_per_mouse.csv"))
  message("Diagnostics written for variants: ", paste(done, collapse = ", "))
}

# ---------------------------------------------------------------------------
# 3. Mouse-level summaries of the legacy pseudotime
# ---------------------------------------------------------------------------
if (run("mouse")) {
  cf <- out("reproduce", "cells.csv.gz")
  if (!file.exists(cf)) stop("Run the reproduce mode first")
  cells <- fread(cf)
  cells[, condition := factor(condition, levels = cond_levels)]
  nb <- cfg$legacy$n_bins
  wb <- within_group_bins(cells$pseudotime_legacy, cells$mouse_id, nb)
  setnames(wb, "group", "mouse_id")
  wb <- merge(unique(cells[, id_cols, with = FALSE]), wb, by = "mouse_id")
  fwrite(wb[order(condition, tissue_id, bin_index)], out("mouse", "pseudotime_bins_within_mouse.csv"))
  fwrite(wb[, .(n_mice = .N, mean_fraction = mean(fraction), sd_fraction = sd(fraction)), by = .(condition, bin_index, bin)][order(condition, bin_index)],
         out("mouse", "pseudotime_bins_condition_mean_of_mice.csv"))
  pm <- cells[, .(n_cells = .N, n_with_pseudotime = sum(!is.na(pseudotime_legacy)),
                  median_pseudotime = median(pseudotime_legacy, na.rm = TRUE)), by = c(id_cols, "celltype")]
  pm_all <- cells[, .(celltype = "all myeloid", n_cells = .N, n_with_pseudotime = sum(!is.na(pseudotime_legacy)),
                      median_pseudotime = median(pseudotime_legacy, na.rm = TRUE)), by = id_cols]
  pm <- rbind(pm, pm_all)
  pm[, fraction_of_mouse_myeloid := n_cells / sum(n_cells[celltype != "all myeloid"]), by = mouse_id]
  fwrite(pm[order(celltype, condition, tissue_id)], out("mouse", "median_pseudotime_by_mouse_celltype.csv"))
  message("Mouse-level summaries written (", uniqueN(cells$mouse_id), " mice)")
}


# ---------------------------------------------------------------------------
# 4. Revised (the fit of Fig. 5D-G): the known monocyte -> macrophage path
# ---------------------------------------------------------------------------
if (run("revised")) {
  rc <- cfg$revised
  vf <- out("diagnose", "variants", paste0(rc$variant, ".rds"))
  if (!file.exists(vf)) stop("Fit the variant first: Rscript scripts/13_myeloid_trajectory.R diagnose ", rc$variant)
  fit <- readRDS(vf)
  pt <- fit$pseudotime; w <- fit$weights
  lin_names <- setNames(fit$lineages$path, fit$lineages$lineage)
  # name each lineage by its endpoint cell type (e.g. "to M1 like Macrophages")
  end_of <- function(path) sub(".* -> ", "", path)
  branch_name <- setNames(paste("to", vapply(lin_names, end_of, "")), names(lin_names))
  umap <- get_emb(cfg$legacy$reduction, 2)
  cells <- data.table(cell_id = md$cell_id, md[, id_cols, with = FALSE], celltype = as.character(labels),
                      UMAP_1 = umap[, 1], UMAP_2 = umap[, 2],
                      pseudotime = average_pseudotime(pt, w))
  for (l in colnames(pt)) {
    set(cells, j = paste0("pseudotime_", l), value = unname(pt[, l]))
    set(cells, j = paste0("weight_", l), value = unname(w[, l]))
  }
  # branch assignment: the lineage whose curve is closest (among lineages with weight > 0).
  # Slingshot weights are not probabilities (cells near the shared start carry weight 1 on
  # every lineage), so they are reported but not used to split cells.
  dm <- as.matrix(fit$dist); dm[!(as.matrix(w) > 0)] <- Inf
  cells[, branch := unname(branch_name[colnames(dm)[max.col(-dm, ties.method = "first")]])]
  cells[, on_all_lineages := rowSums(as.matrix(w) > 0) == ncol(w)]
  for (g in colnames(inp$expr)) set(cells, j = paste0("expr_", g), value = unname(inp$expr[md$cell_id, g]))
  cells[, condition := factor(as.character(condition), levels = cond_levels)]
  fwrite(cells, out("revised", "cells.csv.gz"))
  fwrite(cbind(data.table(variant = rc$variant, branch = unname(branch_name[fit$lineages$lineage])), fit$lineages), out("revised", "lineages.csv"))
  fwrite(cells[, .N, by = .(celltype, branch)][, fraction_of_celltype := N / sum(N), by = celltype][order(celltype, branch)],
         out("revised", "branch_by_celltype.csv"))
  # pseudotime by cell type along each branch (cells assigned to the branch)
  bt <- rbindlist(lapply(colnames(pt), function(l) {
    on <- cells$branch == branch_name[[l]] & !is.na(pt[, l])
    data.table(branch = branch_name[[l]], celltype = as.character(labels)[on], pt = pt[on, l])[
      , .(n_cells = .N, median = median(pt), q25 = quantile(pt, 0.25), q75 = quantile(pt, 0.75)), by = .(branch, celltype)]
  }))
  fwrite(bt, out("revised", "pseudotime_by_branch_celltype.csv"))
  # gene trends along each branch
  trend <- rbindlist(lapply(unlist(cfg$legacy$trend_genes), function(g) {
    feat <- inp$gene_map[requested == g, feature]; if (is.na(feat)) return(NULL)
    rbindlist(lapply(colnames(pt), function(l) {
      on <- cells$branch == branch_name[[l]] & !is.na(pt[, l])
      cbind(data.table(gene = g, branch = branch_name[[l]]), gam_trend(pt[on, l], cells[[paste0("expr_", feat)]][on]))
    }))
  }))
  fwrite(trend, out("revised", "gene_trend_by_branch.csv"))
  # mouse level: distribution along the monocyte -> macrophage axis (weighted-average pseudotime)
  nb <- cfg$legacy$n_bins
  wb <- within_group_bins(cells$pseudotime, cells$mouse_id, nb)
  setnames(wb, "group", "mouse_id")
  wb <- merge(unique(cells[, id_cols, with = FALSE]), wb, by = "mouse_id")
  fwrite(wb[order(condition, tissue_id, bin_index)], out("revised", "pseudotime_bins_within_mouse.csv"))
  fwrite(wb[, .(n_mice = .N, mean_fraction = mean(fraction), sd_fraction = sd(fraction)), by = .(condition, bin_index, bin)][order(condition, bin_index)],
         out("revised", "pseudotime_bins_condition_mean_of_mice.csv"))
  early_cut <- quantile(cells$pseudotime, rc$early_quantile, na.rm = TRUE)
  pm <- cells[, .(n_cells = .N, median_pseudotime = median(pseudotime, na.rm = TRUE),
                  fraction_early = mean(pseudotime <= early_cut, na.rm = TRUE),
                  fraction_monocytes = mean(celltype == cfg$root)), by = id_cols]
  pm[, condition := factor(as.character(condition), levels = cond_levels)]
  fwrite(pm[order(condition, tissue_id)], out("revised", "mouse_summary.csv"))
  models <- rbindlist(lapply(c("median_pseudotime", "fraction_early", "fraction_monocytes"), function(r)
    rbindlist(lapply(c("host_marginal", "tumor_marginal", "interaction"), function(e) cbind(data.table(response = r), hc3_contrast(pm, r, e))))))
  fwrite(models, out("revised", "mouse_level_models_HC3.csv"))
  fwrite(data.table(item = c("variant", "early_pseudotime_cutoff", "early_quantile"),
                    value = c(rc$variant, signif(early_cut, 4), rc$early_quantile)), out("revised", "settings.csv"))
  message(sprintf("Revised (%s): %s", rc$variant, paste(fit$lineages$path, collapse = " | ")))
}

write_run_log("13_myeloid_trajectory", root = root,
              extra = list(mode = mode, input = paths$inputs[[cfg$input]],
                           slingshot = as.character(utils::packageVersion("slingshot"))))
