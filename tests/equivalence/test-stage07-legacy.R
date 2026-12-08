#!/usr/bin/env Rscript
# Equivalence check for stage 07 (descriptive tables) against the legacy
# outputs in Integrated/05_csv_outputs:
#   proportions  the legacy-mode composition tables must reproduce the six
#                submitted percent tables; the corrected cell-type-by-niche
#                tables (which the corrections do not touch) must equal the legacy ones. The
#                corrected tumor-nodule tables differ by design and are
#                summarized, not tested.
#   markers      the FindAllMarkers tables for ClusterID, celltype.l2,
#                celltype.l3 and NicheID, and their top-10 gene sets.
#
# Run after: Rscript scripts/07_descriptive.R  (or the matching mode)
# Usage:     Rscript tests/equivalence/test-stage07-legacy.R [proportions|markers|all]
# Override the legacy folder with STAGE07_LEGACY_DIR.

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
paths <- read_paths(root)
args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args)) args[1] else "all"
if (!part %in% c("proportions", "markers", "all")) stop("Part must be proportions, markers or all")
tol <- as.numeric(Sys.getenv("EQUIV_TOL", "1e-6"))
new <- function(...) file.path(dirname(results_path("07_descriptive", "x", root = root, paths = paths)), ...)
leg <- function(f) file.path(Sys.getenv("STAGE07_LEGACY_DIR", file.path(paths$legacy_root, "Integrated/05_csv_outputs")), f)

rows <- list()
add <- function(table, check, n, d) rows[[length(rows) + 1L]] <<- data.table(table, check, n, max_rel_diff = d)
rel_diff <- function(a, b) {
  if (is.character(a) || is.logical(a)) return(if (identical(as.character(a), as.character(b))) 0 else Inf)
  if (!identical(is.na(a), is.na(b))) return(Inf)
  ok <- !is.na(a)
  if (!any(ok)) 0 else max(abs(a[ok] - b[ok]) / pmax(abs(a[ok]), 1e-12))
}
compare <- function(label, old_file, new_file, keys, cols) {
  o <- fread(old_file); n <- fread(new_file)
  for (k in keys) { set(o, j = k, value = as.character(o[[k]])); set(n, j = k, value = as.character(n[[k]])) }
  m <- merge(o, n, by = keys, suffixes = c(".old", ".new"))
  only_old <- nrow(fsetdiff(unique(o[, keys, with = FALSE]), unique(n[, keys, with = FALSE])))
  only_new <- nrow(fsetdiff(unique(n[, keys, with = FALSE]), unique(o[, keys, with = FALSE])))
  add(label, sprintf("rows matched (legacy %d, pipeline %d, only legacy %d, only pipeline %d)",
                     nrow(o), nrow(n), only_old, only_new), nrow(m),
      if (nrow(m) == nrow(o) && nrow(o) == nrow(n)) 0 else Inf)
  for (cl in cols) add(label, cl, nrow(m), rel_diff(m[[paste0(cl, ".old")]], m[[paste0(cl, ".new")]]))
}
same_gene_sets <- function(label, old_file, new_file) {
  o <- fread(old_file); n <- fread(new_file)
  ko <- sort(paste(o$cluster, o$gene)); kn <- sort(paste(n$cluster, n$gene))
  add(label, "same cluster-gene set", length(ko), if (identical(ko, kn)) 0 else Inf)
}

if (part %in% c("proportions", "all")) {
  tumor <- c("Tumor_nodules_only_niche_assignments_percent_by_SampleID.csv" = "Niche",
             "Tumor_nodules_only_celltype.l2_percent_by_SampleID.csv" = "Cell type",
             "Tumor_nodules_only_celltype.l1_percent_by_SampleID.csv" = "Cell type")
  for (f in names(tumor)) compare(f, leg(f), new("proportions", "legacy", f), c("Sample ID", tumor[[f]]), "Percent")
  for (s in c("Integrated", "WTKOM1", "KOKOM1")) {
    f <- paste0(s, "_celltype.l2_percent_by_niche_assignments.csv")
    compare(f, leg(f), new("proportions", "legacy", f), c("Cell type", "Niche"), "Percent")
    compare(paste(f, "(corrected = legacy)"), leg(f), new("proportions", "corrected", f), c("Cell type", "Niche"), "Percent")
  }
}

if (part %in% c("markers", "all")) {
  cols <- c("avg_log2FC", "pct.1", "pct.2", "p_val", "p_val_adj")
  for (s in c("cluster", "celltype.l2", "celltype.l3", "NicheID")) {
    f <- paste0("Integrated_", s, "_markers.csv")
    compare(f, leg(f), new("markers", f), c("cluster", "gene"), cols)
  }
  same_gene_sets("Integrated_cluster_top10_markers.csv (log2FC)", leg("Integrated_cluster_top10_markers.csv"),
                 new("markers", "Integrated_cluster_log2FC_top10.markers.csv"))
  for (s in c("celltype.l2", "celltype.l3", "NicheID")) for (w in c("log2FC", "pct.diff")) {
    f <- paste0("Integrated_", s, "_", w, "_top10.markers.csv")
    same_gene_sets(f, leg(f), new("markers", f))
  }
}

report <- rbindlist(rows)
report[, pass := !is.na(max_rel_diff) & max_rel_diff <= tol]
options(width = 220)
report_file <- results_path("equivalence", paste0("stage07_", part, "_report.csv"), root = root, paths = paths)
fwrite(report[, run_at := format(Sys.time(), "%Y-%m-%d %H:%M")], report_file)
print(report[, !"run_at"], nrows = 200)
if (part %in% c("proportions", "all") && file.exists(new("proportions", "comparison_summary.csv"))) {
  cat("\nLegacy vs corrected tumor-nodule tables (percentage points):\n")
  print(fread(new("proportions", "comparison_summary.csv")))
}
cat(sprintf("%d of %d checks passed; report saved: %s\n", sum(report$pass), nrow(report), report_file))
if (!all(report$pass)) stop("Stage 07 equivalence check failed") else cat("Stage 07 equivalence check passed\n")
