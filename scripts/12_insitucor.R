#!/usr/bin/env Rscript
# Stage 12 - InSituCor spatially correlated gene modules.
#
# Mouse-level replication (modes prepare, analyze, summarize, which `all` runs;
# figS_insitucor_mouse.R; NOT USED IN THE MANUSCRIPT, docs/ANALYSIS_NOTES.md,
# note 1): four modules of the submitted result are frozen (genes and weights),
# then, separately inside each tissue piece taken as a mouse:
#   - a kNN graph (k = 100) built inside each FOV (no edges across FOVs);
#   - conditional spatial gene correlations (conditioning on cell type, FOV,
#     log1p(total counts) and propNegative);
#   - module scores and cell-type attribution.
# Summaries: module coherence (Wilcoxon vs 0, BH over 4 modules), attribution
# similarity to the pooled profile, recurrence of the pooled top-2 cell types,
# pooled-vs-mouse heatmap concordance, and two prespecified niche tests
# (IFN module in T6; antigen-presentation module in T7).
#
# Submitted pooled analysis: `pooled_tables` reads the result object of the
# submitted run; `pooled` re-runs it exactly as executed (all cells;
# conditioning on SampleID; non-default k = 100, module size 2-25, max_cells =
# 1e5, attribution subset 1000; optional and slow). Kept for the record:
# Fig. 7K and Supplementary Fig. 10 come from the corrected all-cells runs below.
#
# Corrected all-cells runs (`allcells`;
# docs/ANALYSIS_NOTES.md, note 7): in the submitted run the cells of
# both slides lay in one coordinate plane, so 28% of cells had neighbours on
# the other slide. Here the 100 nearest neighbours are taken on the same slide.
# With that graph: (1) the submitted modules are re-scored unchanged (`frozen`),
# which shows the effect of the neighbour error alone; (2) modules are
# rediscovered with the submitted conditioning (`group`) and with the
# conditioning the method asks for (`celltype`). `allcells_tables` writes the
# tables and compares each with the submitted result. No mouse assignment is
# used. Run and checked by run_fig7k_insitucor.sh.
#
# Ported from Rscripts/insitucor_mouse_replication_2026.R and the InSituCor
# block of Rscripts/scratch_space_code.R (R1 revision).
#
# Usage:
#   Rscript scripts/12_insitucor.R [prepare|analyze|summarize|all]   # mouse replication (default all)
#   Rscript scripts/12_insitucor.R pooled_tables                    # export the deposited pooled result (submitted Fig. 7K, S8)
#   Rscript scripts/12_insitucor.R pooled                           # optional re-run of the pooled analysis
#   Rscript scripts/12_insitucor.R allcells                         # corrected all-cells runs (long; resumable)
#   Rscript scripts/12_insitucor.R allcells_tables                  # their tables and the comparison with the submission

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(InSituCor)
})

args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[[1]] else "all"
if (!stage %in% c("prepare", "analyze", "summarize", "all", "pooled_tables", "pooled", "allcells", "allcells_tables")) {
  stop("Usage: Rscript scripts/12_insitucor.R [prepare|analyze|summarize|all|pooled_tables|pooled|allcells|allcells_tables]")
}

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "insitucor_helpers.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$insitucor
mc <- cfg$mouse
targets <- unlist(mc$target_modules)
out_root <- dirname(results_path("12_insitucor", "x", root = root, paths = paths))
dirs <- lapply(c(input = "00_prepared_input", objects = "01_mouse_objects", tables = "02_source_data", pooled = "pooled",
                 allcells = "allcells"),
               function(d) { p <- file.path(out_root, d); dir.create(p, recursive = TRUE, showWarnings = FALSE); p })
pooled_file <- legacy_path(paths$inputs$insitucor_result, paths)

# ---------------------------------------------------------------------------
prepare_inputs <- function() {
  obj_file <- legacy_path(paths$inputs[[cfg$input]], paths)
  object <- read_frozen_rds(obj_file)
  md <- as.data.table(object@meta.data, keep.rownames = "cell_id")
  req <- c("cell_id", "fov", "SampleID", "NicheID", "celltype.l2", "x_slide_mm", "y_slide_mm", "nCount_RNA", "propNegative")
  miss <- setdiff(req, names(md))
  if (length(miss)) stop("Missing metadata: ", paste(miss, collapse = ", "))
  md <- md[, ..req]
  md[, SampleID := as.character(SampleID)]
  md[, Fov := as.integer(fov)]
  join_mouse_ids(md, read_fov_map(root))
  md[, `:=`(Tissue_ID = as.character(tissue_id), physical_slide_id = slide_id)]
  md[, BioRep_ID := paste(SampleID, Tissue_ID, sep = "__")]
  md[, FOV_ID := paste(physical_slide_id, Fov, sep = "__FOV")]
  if (anyDuplicated(md$cell_id)) stop("Cell IDs are not unique")

  pooled <- read_frozen_rds(pooled_file)
  weights <- weights_from_result(pooled, targets)
  genes <- unique(unlist(lapply(weights, names), use.names = FALSE))
  assay <- if (cfg$assay %in% names(object@assays)) cfg$assay else stop("Assay absent: ", cfg$assay)
  counts <- SeuratObject::GetAssayData(object, assay = assay, layer = "counts")
  absent <- setdiff(genes, rownames(counts))
  if (length(absent)) stop("Module genes absent: ", paste(absent, collapse = ", "))
  counts <- counts[genes, , drop = FALSE]
  rm(object); invisible(gc())

  md <- md[match(colnames(counts), cell_id)]
  if (!identical(md$cell_id, colnames(counts))) stop("Counts and metadata could not be aligned")
  if (any(!is.finite(md$nCount_RNA)) || any(md$nCount_RNA <= 0)) stop("Non-positive total counts")
  global_mean_total <- mean(md$nCount_RNA)

  manifest <- md[, .(n_cells = .N, n_fovs = uniqueN(FOV_ID), n_niches = uniqueN(NicheID),
                     min_cells_per_fov = min(tabulate(match(FOV_ID, unique(FOV_ID)))),
                     fovs_requiring_reduced_k = sum(tabulate(match(FOV_ID, unique(FOV_ID))) <= mc$k)),
                 by = .(BioRep_ID, SampleID, Tissue_ID, physical_slide_id)]
  setorder(manifest, SampleID, Tissue_ID)
  fwrite(manifest, file.path(dirs$tables, "mouse_input_manifest.csv"))
  fwrite(pooled_attribution(pooled, targets), file.path(dirs$tables, "legacy_target_module_celltype_attribution.csv"))
  fwrite(as.data.table(pooled$modules)[module %chin% targets], file.path(dirs$tables, "frozen_target_module_weights.csv"))

  for (bio in manifest$BioRep_ID) {
    f <- file.path(dirs$input, paste0(safe_name(bio), "_input.rds"))
    if (file.exists(f)) { message("Prepared input exists: ", bio); next }
    idx <- which(md$BioRep_ID == bio)
    m <- md[idx, .(cell_id, BioRep_ID, SampleID, Tissue_ID, physical_slide_id, FOV_ID, Fov, NicheID, celltype.l2,
                   x_slide_mm, y_slide_mm, nCount_RNA, propNegative)]
    norm <- Diagonal(x = global_mean_total / m$nCount_RNA) %*% Matrix::t(counts[, idx, drop = FALSE])
    rownames(norm) <- m$cell_id
    colnames(norm) <- rownames(counts)
    xy <- as.matrix(m[, .(x_slide_mm, y_slide_mm)])
    storage.mode(xy) <- "double"
    dimnames(xy) <- list(m$cell_id, c("x", "y"))
    cond <- data.frame(celltype = as.character(m$celltype.l2), fov_id = as.character(m$FOV_ID),
                       log_totalcounts = log1p(m$nCount_RNA), propNegative = m$propNegative,
                       row.names = m$cell_id, stringsAsFactors = FALSE)
    saveRDS(list(BioRep_ID = bio, counts = norm, metadata = as.data.frame(m), xy = xy, conditionon = cond,
                 celltype = as.character(m$celltype.l2), tissue_boundary = as.character(m$FOV_ID),
                 module_weights = weights, global_mean_total = global_mean_total), f, compress = "gzip")
    message("Prepared: ", bio, " (", nrow(norm), " cells)")
  }
}

# ---------------------------------------------------------------------------
analyze_all <- function() {
  inputs <- sort(list.files(dirs$input, pattern = "_input\\.rds$", full.names = TRUE))
  if (!length(inputs)) stop("No prepared inputs; run 'prepare' first")
  for (f in inputs) {
    p <- readRDS(f)
    out <- file.path(dirs$objects, paste0(safe_name(p$BioRep_ID), "_insitucor.rds"))
    if (file.exists(out)) { message("Mouse checkpoint exists: ", p$BioRep_ID); next }
    message("InSituCor for ", p$BioRep_ID, " (", nrow(p$counts), " cells)")
    nb <- build_fov_knn_graph(p$xy, p$tissue_boundary, mc$k)
    sp <- InSituCor::calcSpatialCor(counts = p$counts, conditionon = p$conditionon, neighbors = nb,
                                    roundcortozero = NULL, max_cells = mc$max_cells, verbose = TRUE)
    sc <- InSituCor::scoreModules(counts = p$counts, weights = p$module_weights, neighbors = sp$neighbors)
    at <- InSituCor::cellTypeAttribution(modulescores = sc$scores_env, weights = p$module_weights, counts = p$counts,
                                         celltype = p$celltype, neighbors = sp$neighbors,
                                         nsub = mc$attribution_subset_size, verbose = TRUE)
    deg <- Matrix::rowSums(nb != 0)
    saveRDS(list(BioRep_ID = p$BioRep_ID, SampleID = unique(p$metadata$SampleID), Tissue_ID = unique(p$metadata$Tissue_ID),
                 neighbor_degree = list(requested_k = mc$k, min_out_degree = min(deg), median_out_degree = median(deg),
                                        max_out_degree = max(deg)),
                 metadata = p$metadata, condcor = sp$condcor, scores_env = sc$scores_env, scores_sc = sc$scores_sc,
                 attributionmats = at$attributionmats, celltypeinvolvement = at$involvescores,
                 module_coherence = module_coherence(sp$condcor, p$module_weights)), out, compress = "gzip")
    rm(p, nb, sp, sc, at); invisible(gc())
  }
}

# ---------------------------------------------------------------------------
summarize_results <- function() {
  files <- sort(list.files(dirs$objects, pattern = "_insitucor\\.rds$", full.names = TRUE))
  if (!length(files)) stop("No per-mouse results; run 'analyze' first")
  res <- lapply(files, readRDS)
  n_expected <- data.table::uniqueN(read_fov_map(root)$mouse_id)
  if (length(res) != n_expected) warning("Expected ", n_expected, " mice; found ", length(res))
  pooled <- read_frozen_rds(pooled_file)
  pa <- pooled_attribution(pooled, targets)
  out <- function(f) file.path(dirs$tables, f)

  coh <- rbindlist(lapply(res, function(x) cbind(data.table(BioRep_ID = x$BioRep_ID, SampleID = x$SampleID,
                                                            Tissue_ID = x$Tissue_ID), as.data.table(x$module_coherence))))
  fwrite(coh, out("module_coherence_per_mouse.csv"))
  coh_sum <- coh[, {
    w <- safe_wilcox(mean_conditional_correlation)
    .(n_mice = sum(is.finite(mean_conditional_correlation)),
      median_mean_correlation = median(mean_conditional_correlation, na.rm = TRUE),
      q1_mean_correlation = quantile(mean_conditional_correlation, 0.25, na.rm = TRUE),
      q3_mean_correlation = quantile(mean_conditional_correlation, 0.75, na.rm = TRUE),
      mice_positive = sum(mean_conditional_correlation > 0, na.rm = TRUE),
      fraction_mice_positive = mean(mean_conditional_correlation > 0, na.rm = TRUE),
      wilcoxon_W = w[["statistic"]], p_value = w[["p_value"]])
  }, by = module]
  coh_sum[, q_value_BH := p.adjust(p_value, method = "BH")]
  fwrite(coh_sum, out("module_coherence_summary.csv"))

  attr <- rbindlist(lapply(res, function(x) {
    t <- as.data.table(as.table(x$celltypeinvolvement))
    setnames(t, c("module", "celltype", "mouse_attribution"))
    t[, mouse_rank := frank(-mouse_attribution, ties.method = "min"), by = module]
    t[, `:=`(BioRep_ID = x$BioRep_ID, SampleID = x$SampleID, Tissue_ID = x$Tissue_ID)]
    merge(t, pa, by = c("module", "celltype"), all.x = TRUE)
  }))
  setcolorder(attr, c("BioRep_ID", "SampleID", "Tissue_ID", "module", "celltype", "mouse_attribution", "mouse_rank",
                      "legacy_attribution", "legacy_rank"))
  fwrite(attr, out("celltype_attribution_per_mouse.csv"))

  sim <- attr[, {
    k <- is.finite(mouse_attribution) & is.finite(legacy_attribution)
    rho <- if (sum(k) >= 5 && sd(mouse_attribution[k]) > 0 && sd(legacy_attribution[k]) > 0)
      suppressWarnings(cor(mouse_attribution[k], legacy_attribution[k], method = "spearman")) else NA_real_
    .(n_shared_celltypes = sum(k), spearman_rho = rho)
  }, by = .(BioRep_ID, SampleID, Tissue_ID, module)]
  fwrite(sim, out("attribution_profile_similarity_per_mouse.csv"))
  fwrite(sim[, .(n_mice = sum(is.finite(spearman_rho)), median_spearman_rho = median(spearman_rho, na.rm = TRUE),
                 q1_spearman_rho = quantile(spearman_rho, 0.25, na.rm = TRUE),
                 q3_spearman_rho = quantile(spearman_rho, 0.75, na.rm = TRUE),
                 mice_positive = sum(spearman_rho > 0, na.rm = TRUE),
                 fraction_mice_positive = mean(spearman_rho > 0, na.rm = TRUE)), by = module],
         out("attribution_profile_similarity_summary.csv"))

  # Pooled heatmaps (submitted Fig. 7K, S8B-D) vs element-wise median/mean of the 17 mouse matrices.
  hv <- rbindlist(lapply(targets, function(m) {
    L <- as.matrix(pooled$attributionmats[[m]])
    arr <- array(NA_real_, dim = c(nrow(L), ncol(L), length(res)),
                 dimnames = list(rownames(L), colnames(L), vapply(res, `[[`, "", "BioRep_ID")))
    for (i in seq_along(res)) {
      M <- as.matrix(res[[i]]$attributionmats[[m]])
      ct <- intersect(rownames(L), rownames(M)); g <- intersect(colnames(L), colnames(M))
      arr[ct, g, i] <- M[ct, g, drop = FALSE]
    }
    o <- as.data.table(as.table(L)); setnames(o, c("celltype", "gene", "legacy_pooled_attribution"))
    md_ <- as.data.table(as.table(apply(arr, c(1, 2), median, na.rm = TRUE)))
    mn_ <- as.data.table(as.table(apply(arr, c(1, 2), mean, na.rm = TRUE)))
    setnames(md_, c("celltype", "gene", "mouse_median_attribution"))
    setnames(mn_, c("celltype", "gene", "mouse_mean_attribution"))
    o <- merge(merge(o, md_, by = c("celltype", "gene"), all = TRUE), mn_, by = c("celltype", "gene"), all = TRUE)
    o[, module := m]
  }))
  setcolorder(hv, c("module", "celltype", "gene", "legacy_pooled_attribution", "mouse_median_attribution",
                    "mouse_mean_attribution"))
  fwrite(hv, out("heatmap_attribution_legacy_vs_mouse_values.csv"))
  fwrite(hv[, {
    top2 <- .SD[, .(f = length(intersect(head(celltype[order(-legacy_pooled_attribution)], 2),
                                         head(celltype[order(-mouse_median_attribution)], 2))) / 2), by = gene]$f
    .(n_celltype_gene_values = sum(is.finite(legacy_pooled_attribution) & is.finite(mouse_median_attribution)),
      spearman_legacy_vs_mouse_median = suppressWarnings(cor(legacy_pooled_attribution, mouse_median_attribution,
                                                             method = "spearman", use = "complete.obs")),
      spearman_legacy_vs_mouse_mean = suppressWarnings(cor(legacy_pooled_attribution, mouse_mean_attribution,
                                                           method = "spearman", use = "complete.obs")),
      fraction_matching_sign_legacy_vs_median = mean(sign(legacy_pooled_attribution) == sign(mouse_median_attribution),
                                                     na.rm = TRUE),
      mean_fraction_overlap_top2_celltypes_per_gene = mean(top2))
  }, by = module], out("heatmap_attribution_concordance_summary.csv"))

  prim <- merge(attr, pa[legacy_rank <= 2, .(module, celltype, prespecified_legacy_rank = legacy_rank)],
                by = c("module", "celltype"))
  prim[, `:=`(positive = mouse_attribution > 0, top3 = mouse_rank <= 3, top5 = mouse_rank <= 5)]
  fwrite(prim, out("prespecified_celltype_recurrence_per_mouse.csv"))
  fwrite(prim[, .(n_mice = .N, median_attribution = median(mouse_attribution, na.rm = TRUE),
                  q1_attribution = quantile(mouse_attribution, 0.25, na.rm = TRUE),
                  q3_attribution = quantile(mouse_attribution, 0.75, na.rm = TRUE),
                  mice_positive = sum(positive, na.rm = TRUE), mice_top3 = sum(top3, na.rm = TRUE),
                  fraction_mice_top3 = mean(top3, na.rm = TRUE), mice_top5 = sum(top5, na.rm = TRUE),
                  fraction_mice_top5 = mean(top5, na.rm = TRUE), median_mouse_rank = median(mouse_rank, na.rm = TRUE)),
              by = .(module, celltype, prespecified_legacy_rank)], out("prespecified_celltype_recurrence_summary.csv"))

  ns <- rbindlist(lapply(res, function(x) {
    s <- as.data.table(x$scores_env, keep.rownames = "cell_id")
    md <- as.data.table(x$metadata)[match(s$cell_id, cell_id)]
    long <- melt(s, id.vars = "cell_id", variable.name = "module", value.name = "environment_score")
    long[, `:=`(BioRep_ID = x$BioRep_ID, SampleID = x$SampleID, Tissue_ID = x$Tissue_ID,
                NicheID = rep(md$NicheID, times = ncol(x$scores_env)))]
    long[, environment_score_z := {
      s <- sd(environment_score, na.rm = TRUE)
      if (is.finite(s) && s > 0) (environment_score - mean(environment_score, na.rm = TRUE)) / s else NA_real_
    }, by = module]
    long[, .(n_cells = .N, mean_environment_score = mean(environment_score, na.rm = TRUE),
             mean_environment_score_z = mean(environment_score_z, na.rm = TRUE),
             median_environment_score_z = median(environment_score_z, na.rm = TRUE)),
         by = .(BioRep_ID, SampleID, Tissue_ID, module, NicheID)]
  }))
  fwrite(ns, out("module_scores_by_mouse_and_niche.csv"))

  nd <- rbindlist(lapply(mc$niche_tests, function(t) {
    x <- ns[module == t$module & grepl("^T[1-8]$", NicheID) & SampleID %chin% unlist(t$conditions)]
    x[, {
      target <- mean_environment_score_z[NicheID == t$target_niche & n_cells >= mc$min_target_niche_cells]
      other <- weighted.mean(mean_environment_score_z[NicheID != t$target_niche],
                             w = n_cells[NicheID != t$target_niche], na.rm = TRUE)
      .(target_niche = t$target_niche, target_niche_cells = sum(n_cells[NicheID == t$target_niche]),
        target_niche_mean_z = if (length(target)) target[[1]] else NA_real_, other_tumor_niches_mean_z = other,
        target_minus_other_z = if (length(target)) target[[1]] - other else NA_real_)
    }, by = .(BioRep_ID, SampleID, Tissue_ID, module)]
  }))
  fwrite(nd, out("prespecified_niche_association_per_mouse.csv"))
  nsum <- nd[, {
    w <- safe_wilcox(target_minus_other_z)
    .(n_eligible_mice = sum(is.finite(target_minus_other_z)),
      median_target_minus_other_z = median(target_minus_other_z, na.rm = TRUE),
      q1_target_minus_other_z = quantile(target_minus_other_z, 0.25, na.rm = TRUE),
      q3_target_minus_other_z = quantile(target_minus_other_z, 0.75, na.rm = TRUE),
      mice_positive = sum(target_minus_other_z > 0, na.rm = TRUE),
      fraction_mice_positive = mean(target_minus_other_z > 0, na.rm = TRUE),
      wilcoxon_W = w[["statistic"]], p_value = w[["p_value"]])
  }, by = .(module, target_niche)]
  nsum[, q_value_BH := p.adjust(p_value, method = "BH")]
  fwrite(nsum, out("prespecified_niche_association_summary.csv"))

  compact <- lapply(res, function(x) { x$scores_env <- NULL; x$scores_sc <- NULL; x$metadata <- NULL; x })
  names(compact) <- vapply(compact, `[[`, "", "BioRep_ID")
  saveRDS(compact, file.path(dirs$objects, "insitucor_mouse_replication_compact_list.rds"), compress = "gzip")
  message("Stage 12 summaries written to ", dirs$tables)
}

# ---------------------------------------------------------------------------
# Pooled result as long tables for the heatmaps of the submitted Fig. 7K and S8 (row/col
# give the matrix order in the deposited object, which pheatmap's clustering
# tie-breaks depend on).
export_pooled_tables <- function() {
  pooled <- read_frozen_rds(pooled_file)
  fwrite(matrix_long(pooled$celltypeinvolvement, "module", "celltype", "involvement"),
         file.path(dirs$tables, "pooled_celltype_involvement.csv"))
  att <- rbindlist(lapply(names(pooled$attributionmats), function(m)
    cbind(module = m, matrix_long(pooled$attributionmats[[m]], "celltype", "gene", "attribution"))))
  fwrite(att, file.path(dirs$tables, "pooled_attribution_all_modules.csv"))
  message("Pooled tables: ", nrow(pooled$celltypeinvolvement), " modules x ", ncol(pooled$celltypeinvolvement),
          " cell types; attribution for ", length(pooled$attributionmats), " modules")
}

# Input of the all-cells analyses, as the submitted run built it: counts of the `assay` scaled to the
# total count of each cell (cells x genes), the cell metadata and the slide coordinates.
load_allcells_input <- function() {
  obj <- read_frozen_rds(legacy_path(paths$inputs[[cfg$input]], paths))
  counts <- SeuratObject::GetAssayData(obj, assay = cfg$assay, layer = "counts")
  metadata <- as.data.frame(obj@meta.data)
  rm(obj); invisible(gc())
  # Coordinate columns: first match in the candidate list used by the original run.
  cand <- list(c("sdimx", "sdimy"), c("x", "y"), c("X", "Y"), c("CenterX", "CenterY"), c("center_x", "center_y"),
               c("CentroidX", "CentroidY"), c("fov_x", "fov_y"), c("x_slide_mm", "y_slide_mm"))
  xy_cols <- Filter(function(cc) all(cc %in% colnames(metadata)), cand)[[1]]
  message("Coordinates: ", paste(xy_cols, collapse = ", "))
  xy <- as.matrix(metadata[, xy_cols, drop = FALSE]); colnames(xy) <- c("x", "y")
  if (!"nCount_RNA" %in% colnames(metadata)) metadata$nCount_RNA <- Matrix::colSums(counts)
  tc <- if ("totalcounts" %in% colnames(metadata)) metadata$totalcounts else metadata$nCount_RNA
  sf <- mean(tc) / tc
  norm <- Matrix::Diagonal(x = sf) %*% t(counts)           # cells x genes, total-count scaled as in the original run
  rownames(norm) <- rownames(metadata)
  stopifnot(identical(colnames(counts), rownames(metadata)))
  list(norm = norm, metadata = metadata, xy = xy, xy_cols = xy_cols)
}

# Optional: re-run the pooled manuscript analysis exactly as executed.
run_pooled <- function() {
  pc <- cfg$pooled
  inp <- load_allcells_input()
  norm <- inp$norm; metadata <- inp$metadata; xy <- inp$xy; rm(inp)
  res_cor <- InSituCor::insitucor(
    counts = norm, conditionon = data.frame(conditionon = metadata[[pc$conditionon]]),
    celltype = metadata$celltype.l2, neighbors = NULL, xy = xy, k = pc$k, radius = NULL, tissue = NULL,
    min_module_size = pc$min_module_size, max_module_size = pc$max_module_size, min_module_cor = pc$min_module_cor,
    gene_weighting_rule = pc$gene_weighting_rule, roundcortozero = pc$roundcortozero, max_cells = pc$max_cells,
    attribution_subset_size = pc$attribution_subset_size, verbose = TRUE)
  saveRDS(res_cor, file.path(dirs$pooled, "InSituCor_result.rds"))
  fwrite(as.data.table(res_cor$modules), file.path(dirs$pooled, "InSituCor_modules.csv"))
  message("Pooled InSituCor re-run written to ", dirs$pooled)
}

# ---------------------------------------------------------------------------
# Corrected all-cells runs: neighbours on the same slide.
run_allcells <- function() {
  ac <- cfg$allcells; pc <- cfg$pooled
  f_frozen <- file.path(dirs$allcells, "frozen_modules_within_slide.rds")
  f_version <- function(v) file.path(dirs$allcells, paste0("InSituCor_result_", v, ".rds"))
  todo <- names(ac$versions)[!file.exists(vapply(names(ac$versions), f_version, ""))]
  if (file.exists(f_frozen) && !length(todo)) { message("All corrected runs exist in ", dirs$allcells); return(invisible()) }

  inp <- load_allcells_input()
  norm <- inp$norm; metadata <- inp$metadata; xy <- inp$xy
  if (!ac$slide_col %in% colnames(metadata)) stop("Metadata lacks the slide column: ", ac$slide_col)
  slide_f <- factor(metadata[[ac$slide_col]])
  slide <- as.integer(slide_f)
  celltype <- as.character(metadata$celltype.l2)
  message(sprintf("%s cells, %d genes, %d slides", format(nrow(norm), big.mark = ","), ncol(norm), nlevels(slide_f)))
  # Everything the long steps need is checked before they start.
  if (anyNA(slide) || anyNA(celltype) || anyNA(xy)) stop("Missing values in the slide column, celltype.l2 or the coordinates")
  if (min(table(slide)) <= pc$k) stop("A slide has no more than k = ", pc$k, " cells")
  cond <- lapply(ac$versions, function(v) conditionon_frame(metadata, unlist(v$conditionon)))
  for (v in names(cond)) {
    bad <- vapply(cond[[v]], function(x) sum(is.na(x) | (is.numeric(x) & !is.finite(x))), 0)
    if (any(bad > 0)) stop("Version `", v, "`: missing or non-finite values in ", paste(sprintf("%s (%d cells)", names(bad)[bad > 0], bad[bad > 0]), collapse = ", "))
  }
  if (!file.exists(pooled_file)) stop("Submitted result object not found: ", pooled_file)

  # How many neighbours of the submitted definition (all cells in one plane) lie on another slide: a random sample of cells
  nc <- min(as.integer(ac$neighbour_check_cells), nrow(xy))
  check <- data.table(definition = "as submitted: 100 nearest cells, slides in one coordinate plane", cells_examined = NA_integer_,
                      pct_neighbour_pairs_on_other_slide = NA_real_, pct_cells_with_such_a_neighbour = NA_real_,
                      pct_cells_with_more_than_half = NA_real_)
  if (requireNamespace("dbscan", quietly = TRUE)) {
    q <- withr::with_seed(1, sample(nrow(xy), nc))
    nn <- dbscan::kNN(xy, k = pc$k + 1L, query = xy[q, , drop = FALSE])$id[, -1L, drop = FALSE]     # first neighbour = the cell itself
    other <- matrix(slide[nn], nrow = nc) != slide[q]
    by_group <- data.table(group = as.character(metadata$SampleID[q]), any = rowSums(other) > 0)[
      , .(cells_examined = .N, pct_cells_with_a_neighbour_on_other_slide = 100 * mean(any)), by = group][order(group)]
    fwrite(by_group, file.path(dirs$allcells, "neighbour_definition_check_by_group.csv"))
    check[, `:=`(cells_examined = nc, pct_neighbour_pairs_on_other_slide = 100 * mean(other),
                 pct_cells_with_such_a_neighbour = 100 * mean(rowSums(other) > 0),
                 pct_cells_with_more_than_half = 100 * mean(rowSums(other) > pc$k / 2))]
    rm(nn, other)
  } else message("Package dbscan not installed: the cross-slide share of the submitted definition is not measured")

  # Corrected graph: the k nearest cells on the same slide (the package's own graph builder with its `subset`)
  message("Building the neighbour graph within slides")
  nb <- InSituCor:::nearestNeighborGraph(x = xy[, 1], y = xy[, 2], N = pc$k, subset = slide)
  dimnames(nb) <- list(rownames(norm), rownames(norm))
  nb <- methods::as(nb, "CsparseMatrix")
  from <- nb@i + 1L; to <- rep.int(seq_len(ncol(nb)), diff(nb@p))        # every stored neighbour pair
  deg <- tabulate(from[nb@x != 0], nbins = nrow(nb))
  cross <- slide[from] != slide[to]
  check <- rbind(check, data.table(definition = "corrected: 100 nearest cells on the same slide", cells_examined = nrow(nb),
                                   pct_neighbour_pairs_on_other_slide = 100 * mean(cross),
                                   pct_cells_with_such_a_neighbour = 100 * length(unique(from[cross])) / nrow(nb),
                                   pct_cells_with_more_than_half = 100 * mean(tabulate(from[cross], nbins = nrow(nb)) > pc$k / 2)))
  fwrite(check, file.path(dirs$allcells, "neighbour_definition_check.csv"))
  fwrite(data.table(n_cells = nrow(nb), n_genes = ncol(norm), k = pc$k, min_neighbours = min(deg), median_neighbours = stats::median(deg),
                    max_neighbours = max(deg), coordinates = paste(inp$xy_cols, collapse = ", "), slide_column = ac$slide_col,
                    cells_per_slide = paste(sprintf("%s: %d", levels(slide_f), tabulate(slide, nlevels(slide_f))), collapse = "; ")),
         file.path(dirs$allcells, "run_summary.csv"))
  if (max(check$pct_neighbour_pairs_on_other_slide[2], 0) > 0 || min(deg) < pc$k) stop("The corrected neighbour graph is not as intended; see run_summary.csv")
  rm(from, to, cross, deg, inp); invisible(gc())

  # Module scores and cell-type attribution for a list of gene weights (the last two steps of InSituCor::insitucor).
  attribute <- function(w) {
    ms <- InSituCor::scoreModules(counts = norm, weights = w, neighbors = nb)$scores_env
    if (ncol(ms) == 1L) ms <- cbind(ms, .none = 0)       # the package drops the matrix to a vector when there is one module
    at <- InSituCor::cellTypeAttribution(modulescores = ms, weights = w, counts = norm, celltype = celltype,
                                         neighbors = nb, nsub = pc$attribution_subset_size, verbose = TRUE)
    list(attributionmats = at$attributionmats, celltypeinvolvement = at$involvescores)
  }

  # (1) The submitted modules, genes and weights unchanged, on the corrected neighbours
  if (!file.exists(f_frozen)) {
    message("Re-scoring the submitted modules on the corrected neighbours")
    submitted <- read_frozen_rds(pooled_file)
    w <- weights_from_result(submitted, unique(as.character(submitted$modules$module)))
    rm(submitted)
    saveRDS(attribute(w), f_frozen)
    invisible(gc())
  }

  # (2) Modules rediscovered on the corrected neighbours, one run per conditioning
  for (v in todo) {
    vars <- unlist(ac$versions[[v]]$conditionon)
    message("InSituCor on the corrected neighbours, conditioned on: ", paste(vars, collapse = ", "))
    set.seed(ac$seed)                 # the gene clustering (Leiden) starts from a random state
    # The steps of InSituCor::insitucor() with the settings of the submitted call, called one by one
    # so that the neighbour graph built above is used and a single module does not stop the run.
    sp <- InSituCor::calcSpatialCor(counts = norm, conditionon = cond[[v]], neighbors = nb,
                                    roundcortozero = pc$roundcortozero, max_cells = pc$max_cells)
    mod <- InSituCor::defineModules(condcor = sp$condcor, env = sp$env, min_module_size = pc$min_module_size,
                                    max_module_size = pc$max_module_size, min_module_cor = pc$min_module_cor,
                                    gene_weighting_rule = pc$gene_weighting_rule)
    message("Modules found: ", length(mod$weights))
    condcor <- sp$condcor; rm(sp); invisible(gc())
    # per-cell module scores are not kept (large; not used by any panel)
    saveRDS(c(list(modules = mod$weightsdf, condcor = condcor), attribute(mod$weights), list(conditionon = vars, seed = ac$seed)), f_version(v))
    rm(mod, condcor); invisible(gc())
  }
  message("Corrected all-cells runs written to ", dirs$allcells)
}

# Tables of the corrected runs and their comparison with the submitted result.
export_allcells_tables <- function() {
  ac <- cfg$allcells
  submitted <- read_frozen_rds(pooled_file)
  sources <- c(list(frozen = readRDS(file.path(dirs$allcells, "frozen_modules_within_slide.rds"))),
               lapply(stats::setNames(names(ac$versions), names(ac$versions)), function(v)
                 readRDS(file.path(dirs$allcells, paste0("InSituCor_result_", v, ".rds")))))
  out <- function(f) file.path(dirs$allcells, "tables", f)
  dir.create(dirname(out("x")), recursive = TRUE, showWarnings = FALSE)
  sub_mod <- as.data.table(submitted$modules)
  for (s in names(sources)) {
    r <- sources[[s]]
    fwrite(matrix_long(r$celltypeinvolvement, "module", "celltype", "involvement"), out(paste0(s, "_celltype_involvement.csv")))
    fwrite(rbindlist(lapply(names(r$attributionmats), function(m)
      cbind(module = m, matrix_long(r$attributionmats[[m]], "celltype", "gene", "attribution")))), out(paste0(s, "_attribution_all_modules.csv")))
    if (!is.null(r$modules)) fwrite(as.data.table(r$modules), out(paste0(s, "_modules.csv")))
  }
  # each submitted module and its counterpart in every source (frozen: the module itself)
  mm <- rbindlist(lapply(names(sources), function(s) {
    m <- if (s == "frozen") sub_mod[, .(n_genes = .N), by = .(module = as.character(module))][
      , `:=`(matched_module = module, matched_n_genes = n_genes, n_shared = n_genes, jaccard = 1)] else
        match_modules(sub_mod, as.data.table(sources[[s]]$modules))
    cmp <- rbindlist(lapply(seq_len(nrow(m)), function(i) {
      B <- if (is.na(m$matched_module[i])) NULL else sources[[s]]$attributionmats[[m$matched_module[i]]]
      if (is.null(B)) return(compare_attribution(matrix(0, 0, 0), matrix(0, 0, 0)))
      compare_attribution(as.matrix(submitted$attributionmats[[m$module[i]]]), as.matrix(B))
    }))
    cbind(source = s, m, cmp)
  }))
  fwrite(mm, out("module_match_and_attribution_agreement.csv"))
  fwrite(rbind(data.table(source = "submitted", n_modules = uniqueN(sub_mod$module), n_genes_in_modules = uniqueN(sub_mod$gene)),
               rbindlist(lapply(names(ac$versions), function(v) {
                 d <- as.data.table(sources[[v]]$modules)
                 data.table(source = v, n_modules = uniqueN(d$module), n_genes_in_modules = uniqueN(d$gene)) }))),
         out("module_counts.csv"))
  # the module of Fig. 7K in the four versions, one long table (cell type x gene of the submitted module)
  k <- params$figures$insitucor$fig7K_module
  A0 <- as.matrix(submitted$attributionmats[[k]])
  long <- rbindlist(c(list(cbind(source = "submitted", module = k, matrix_long(A0, "celltype", "gene", "attribution"))),
    lapply(names(sources), function(s) {
      b <- mm[source == s & module == k, matched_module]
      if (is.na(b)) return(NULL)
      B <- as.matrix(sources[[s]]$attributionmats[[b]])
      cbind(source = s, module = b, matrix_long(B, "celltype", "gene", "attribution"))
    })))
  long[, in_submitted_module := gene %chin% colnames(A0)]
  fwrite(long, out("fig7K_module_all_versions.csv"))
  # cell types ranked in each version: mean over the genes of that version's module, and the largest value (involvement)
  top <- long[, .(n_genes = .N, mean_attribution = mean(attribution), involvement = max(attribution)), by = .(source, module, celltype)]
  top[, rank := frank(-mean_attribution, ties.method = "first"), by = source]
  fwrite(top[order(match(source, c("submitted", names(sources))), rank)], out("fig7K_module_celltype_ranking.csv"))
  message("Tables of the corrected all-cells runs written to ", dirname(out("x")))
}

if (stage == "pooled") run_pooled()
if (stage == "allcells") run_allcells()
if (stage == "allcells_tables") export_allcells_tables()
if (stage %in% c("pooled_tables", "all")) export_pooled_tables()
if (stage %in% c("prepare", "all")) prepare_inputs()
if (stage %in% c("analyze", "all")) analyze_all()
if (stage %in% c("summarize", "all")) summarize_results()
write_run_log(paste0("12_insitucor_", stage), root = root, extra = list(
  InSituCor = as.character(packageVersion("InSituCor")),
  InSituCor_sha = if (is.null(packageDescription("InSituCor")$RemoteSha)) "not recorded" else packageDescription("InSituCor")$RemoteSha))
