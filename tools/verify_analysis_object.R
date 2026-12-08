#!/usr/bin/env Rscript
# Content check of the analysis object (Full_dataset_for_figure_plotting.rds).
#
# Optional QC. On 27 Sep 2026 two reads of this file from the network volume
# failed gzip's checksum; later reads passed (CRC and length match), so the file
# is intact (docs/ANALYSIS_NOTES.md, note 4). The pipeline now stops on any damaged read
# (R/io.R read_frozen_rds). This tool remains as an independent content check:
#   1. every assay's counts: valid sparse structure, finite, non-negative integers;
#   2. every normalized layer reproduces from its counts (LogNormalize, log1p for
#      SCT, or unnormalized); a few mismatching cells would localize the damage;
#   3. metadata: nCount/nFeature agree with the counts; NA / non-finite values;
#   4. reductions and image coordinates are finite;
#   5. counts and shared metadata columns equal those of two intact objects:
#      the upstream post-FastReseg object and the tumor-nodule object.
# Read-only on the legacy tree. Output: results/integrity/*.csv
#
# Usage: Rscript tools/verify_analysis_object.R        (~30-60 min; loads three large objects)
# Reference objects can be changed under `integrity:` in config/paths.yml.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(SeuratObject)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "integrity.R"))
paths <- read_paths(root)
out <- function(f) results_path("integrity", f, root = root, paths = paths)

refs <- if (!is.null(paths$integrity$references)) paths$integrity$references else list(
  upstream = "Integrated/06_rds_outputs/post_fastreseg_integrated_final_revised.rds",
  tumor_object = paths$inputs$tumor_object)
target_file <- legacy_path(paths$inputs$analysis_object, paths)

read_logged <- function(f) {
  warns <- character()
  t0 <- Sys.time()
  obj <- withCallingHandlers(readRDS(f), warning = function(w) {
    warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  message(sprintf("Read %s (%.1f min)%s", basename(f), as.numeric(difftime(Sys.time(), t0, units = "mins")),
                  if (length(warns)) paste0(" - warning: ", paste(warns, collapse = "; ")) else ""))
  list(obj = obj, warnings = paste(warns, collapse = "; "))
}
layer_or_null <- function(assay_obj, layer) tryCatch(LayerData(assay_obj, layer = layer), error = function(e) NULL)
counts_of <- function(obj) {
  res <- list()
  for (a in Assays(obj)) { m <- layer_or_null(obj[[a]], "counts"); if (!is.null(m) && length(m)) res[[a]] <- m }
  res
}

# ---------------------------------------------------------------------------
# 1-4. Target object on its own
# ---------------------------------------------------------------------------
rd <- read_logged(target_file)
obj <- rd$obj
summary_rows <- list(data.table(item = "file", value = target_file),
                     data.table(item = "read_warning", value = rd$warnings),
                     data.table(item = "cells", value = as.character(nrow(obj@meta.data))),
                     data.table(item = "assays", value = paste(Assays(obj), collapse = ", ")),
                     data.table(item = "reductions", value = paste(Reductions(obj), collapse = ", ")),
                     data.table(item = "images", value = paste(Images(obj), collapse = ", ")))

layer_checks <- list(); norm_checks <- list()
for (a in Assays(obj)) {
  ao <- obj[[a]]
  lays <- tryCatch(Layers(ao), error = function(e) c("counts", "data"))
  for (l in intersect(lays, c("counts", "data"))) {
    m <- layer_or_null(ao, l)
    if (is.null(m) || !length(m)) next
    layer_checks[[paste(a, l)]] <- cbind(data.table(assay = a, layer = l), sparse_integrity(m, expect_integer = l == "counts"))
  }
  cnt <- layer_or_null(ao, "counts"); dat <- layer_or_null(ao, "data")
  if (!is.null(cnt) && !is.null(dat) && length(cnt) && length(dat)) {
    res <- rbindlist(lapply(c("LogNormalize", "log1p", "none"), function(mt) normalization_consistency(cnt, dat, mt)))
    norm_checks[[a]] <- cbind(data.table(assay = a), res)
  }
}
layer_checks <- rbindlist(layer_checks, fill = TRUE); fwrite(layer_checks, out("layer_checks.csv"))
norm_checks <- rbindlist(norm_checks, fill = TRUE); fwrite(norm_checks, out("normalization_checks.csv"))

md <- obj@meta.data
tcounts <- counts_of(obj)
meta_checks <- rbindlist(lapply(names(md), function(k) {
  x <- md[[k]]
  data.table(column = k, class = class(x)[1], n_na = sum(is.na(x)),
             n_nonfinite = if (is.numeric(x)) sum(!is.finite(x) & !is.na(x)) else NA_integer_)
}))
for (a in names(tcounts)) {
  for (k in c(paste0("nCount_", a), paste0("nFeature_", a))) {
    if (!k %in% names(md)) next
    expected <- if (startsWith(k, "nCount")) Matrix::colSums(tcounts[[a]]) else Matrix::colSums(tcounts[[a]] > 0)
    meta_checks[column == k, `:=`(recomputed_from_counts = TRUE,
                                  n_mismatch_vs_counts = sum(abs(md[[k]] - expected) > 1e-8, na.rm = TRUE))]
  }
}
fwrite(meta_checks, out("metadata_checks.csv"))

red_checks <- rbindlist(lapply(Reductions(obj), function(r) {
  e <- Embeddings(obj, reduction = r)
  data.table(object = r, kind = "reduction", n_rows = nrow(e), n_cols = ncol(e), n_nonfinite = sum(!is.finite(e)))
}))
img_checks <- rbindlist(lapply(Images(obj), function(i) {
  xy <- tryCatch(GetTissueCoordinates(obj[[i]]), error = function(e) NULL)
  if (is.null(xy)) return(data.table(object = i, kind = "image", n_rows = NA_integer_, n_cols = NA_integer_, n_nonfinite = NA_integer_))
  num <- as.matrix(xy[vapply(xy, is.numeric, TRUE)])
  data.table(object = i, kind = "image", n_rows = nrow(num), n_cols = ncol(num), n_nonfinite = sum(!is.finite(num)))
}))
fwrite(rbind(red_checks, img_checks, fill = TRUE), out("reduction_image_checks.csv"))
rm(obj, rd); invisible(gc())

# ---------------------------------------------------------------------------
# 5. Cross-check against intact objects
# ---------------------------------------------------------------------------
cross_counts <- list(); cross_meta <- list()
for (nm in names(refs)) {
  f <- legacy_path(refs[[nm]], paths)
  r <- read_logged(f)
  summary_rows[[length(summary_rows) + 1L]] <- data.table(item = paste0("reference_", nm), value = f)
  summary_rows[[length(summary_rows) + 1L]] <- data.table(item = paste0("reference_", nm, "_read_warning"), value = r$warnings)
  rc <- counts_of(r$obj)
  for (a in intersect(names(tcounts), names(rc)))
    cross_counts[[paste(nm, a)]] <- cbind(data.table(reference = nm, assay = a), compare_count_matrices(tcounts[[a]], rc[[a]]))
  cross_meta[[nm]] <- cbind(data.table(reference = nm), compare_metadata(md, r$obj@meta.data))
  rm(r, rc); invisible(gc())
}
cross_counts <- rbindlist(cross_counts, fill = TRUE); fwrite(cross_counts, out("crosscheck_counts.csv"))
cross_meta <- rbindlist(cross_meta, fill = TRUE); fwrite(cross_meta, out("crosscheck_metadata.csv"))
fwrite(rbindlist(summary_rows), out("summary.csv"))

# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------
options(width = 200)
cat("\nLayers:\n"); print(layer_checks[, .(assay, layer, n_rows, n_cols, structure_valid, n_na, n_infinite, n_negative, n_non_integer)])
cat("\nNormalized layer reproduced from counts (the matching method should show n_mismatch = 0):\n")
print(norm_checks[, .(assay, method, same_sparsity_pattern, n_compared, n_mismatch, max_abs_diff)])
cat("\nnCount/nFeature vs counts:\n"); print(meta_checks[!is.na(n_mismatch_vs_counts), .(column, n_mismatch_vs_counts)])
cat("\nMetadata columns with NA or non-finite values:\n"); print(meta_checks[n_na > 0 | (!is.na(n_nonfinite) & n_nonfinite > 0), .(column, n_na, n_nonfinite)])
cat("\nCounts vs intact objects (shared genes x cells):\n"); print(cross_counts)
cat("\nMetadata columns that differ from the intact objects:\n"); print(cross_meta[n_mismatch > 0])
problems <- c(
  if (any(!layer_checks$structure_valid | layer_checks$n_na > 0 | layer_checks$n_infinite > 0)) "invalid or non-finite layer values",
  if (any(layer_checks[layer == "counts", n_negative + n_non_integer] > 0)) "counts not non-negative integers",
  if (nrow(norm_checks) && any(norm_checks[, .(ok = any(n_mismatch %in% 0L)), by = assay]$ok == FALSE)) "a normalized layer does not follow from its counts",
  if (any(meta_checks$n_mismatch_vs_counts > 0, na.rm = TRUE)) "nCount/nFeature disagree with counts",
  if (nrow(cross_counts) && any(cross_counts$n_entries_differ > 0, na.rm = TRUE)) "counts differ from an intact object",
  if (any(rbind(red_checks, img_checks, fill = TRUE)$n_nonfinite > 0, na.rm = TRUE)) "non-finite embeddings or coordinates")
cat("\nDetails: ", dirname(out("x")), "\n", sep = "")
if (length(problems)) cat("PROBLEMS FOUND:", paste(problems, collapse = "; "), "\n") else
  cat("No content problems found in counts, normalized data, metadata, reductions or images.\n",
      "Metadata differences from the reference objects (if any, listed above) may be deliberate annotation revisions; review them.\n", sep = "")
