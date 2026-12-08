#!/usr/bin/env Rscript
# Equivalence check for stage 12 (mouse-level InSituCor replication; not used
# in the manuscript, tissue pieces taken as animals): pipeline
# tables must reproduce Integrated/19_InSituCor_revision_20260906 (R1 revision),
# including the values of that revision analysis: all four modules coherent in 17/17 pieces
# (q = 0.00032), T6 IFN-module enrichment q = 0.0285 (8 mice), T7 q = 0.100 (4 mice).
#
# Run after: Rscript scripts/12_insitucor.R
# Usage:     Rscript tests/equivalence/test-stage12-legacy.R

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
paths <- read_paths(root)
tol <- as.numeric(Sys.getenv("EQUIV_TOL", "1e-6"))
new <- function(f) file.path(dirname(results_path("12_insitucor", "x", root = root, paths = paths)), "02_source_data", f)
leg <- function(f) file.path(Sys.getenv("INSITUCOR_LEGACY_DIR",
  file.path(paths$legacy_root, "Integrated/19_InSituCor_revision_20260906")), "02_source_data", f)

rows <- list()
add <- function(table, check, n, d) rows[[length(rows) + 1L]] <<- data.table(table, check, n, max_rel_diff = d)
compare <- function(file, keys, cols) {
  o <- fread(leg(file)); n <- fread(new(file))
  m <- merge(o, n, by = keys, suffixes = c(".old", ".new"))
  add(file, "rows matched", nrow(o), if (nrow(m) == nrow(o) && nrow(o) == nrow(n)) 0 else Inf)
  for (cl in cols) {
    a <- m[[paste0(cl, ".old")]]; b <- m[[paste0(cl, ".new")]]
    d <- if (is.character(a) || is.logical(a)) (if (identical(as.character(a), as.character(b))) 0 else Inf) else {
      if (!identical(is.na(a), is.na(b))) Inf else if (!any(!is.na(a))) 0 else
        max(abs(a[!is.na(a)] - b[!is.na(a)]) / pmax(abs(a[!is.na(a)]), 1e-12))
    }
    add(file, cl, nrow(m), d)
  }
}

compare("mouse_input_manifest.csv", "BioRep_ID", c("n_cells", "n_fovs", "min_cells_per_fov", "fovs_requiring_reduced_k"))
compare("frozen_target_module_weights.csv", c("module", "gene"), "weight")
compare("module_coherence_per_mouse.csv", c("BioRep_ID", "module"), c("n_genes", "mean_conditional_correlation", "fraction_positive"))
compare("module_coherence_summary.csv", "module", c("median_mean_correlation", "mice_positive", "p_value", "q_value_BH"))
compare("celltype_attribution_per_mouse.csv", c("BioRep_ID", "module", "celltype"), c("mouse_attribution", "mouse_rank"))
compare("attribution_profile_similarity_per_mouse.csv", c("BioRep_ID", "module"), "spearman_rho")
compare("heatmap_attribution_legacy_vs_mouse_values.csv", c("module", "celltype", "gene"),
        c("legacy_pooled_attribution", "mouse_median_attribution", "mouse_mean_attribution"))
compare("heatmap_attribution_concordance_summary.csv", "module",
        c("spearman_legacy_vs_mouse_median", "fraction_matching_sign_legacy_vs_median", "mean_fraction_overlap_top2_celltypes_per_gene"))
compare("prespecified_celltype_recurrence_summary.csv", c("module", "celltype"), c("mice_top3", "mice_top5", "median_attribution"))
compare("module_scores_by_mouse_and_niche.csv", c("BioRep_ID", "module", "NicheID"), c("n_cells", "mean_environment_score", "mean_environment_score_z"))
compare("prespecified_niche_association_per_mouse.csv", c("BioRep_ID", "module"), c("target_niche_cells", "target_minus_other_z"))
compare("prespecified_niche_association_summary.csv", "module", c("n_eligible_mice", "median_target_minus_other_z", "p_value", "q_value_BH"))

# Reported results
cs <- fread(new("module_coherence_summary.csv")); ns <- fread(new("prespecified_niche_association_summary.csv"))
add("revision analysis", "all 4 modules positive in 17/17 tissue pieces, q = 0.00032", 4,
    if (all(cs$mice_positive == 17) && all(abs(cs$q_value_BH - 0.000321048) < 1e-6)) 0 else Inf)
add("reported", "T6 IFN module: 8 mice, q = 0.0285; T7: 4 mice, q = 0.100", 2,
    if (identical(as.integer(ns[order(target_niche), n_eligible_mice]), c(8L, 4L)) &&
        all(abs(ns[order(target_niche), q_value_BH] - c(0.0285324, 0.1003482)) < 1e-6)) 0 else Inf)

report <- rbindlist(rows)
report[, pass := !is.na(max_rel_diff) & max_rel_diff <= tol]
options(width = 200)
report_file <- results_path("equivalence", "stage12_report.csv", root = root, paths = paths)
fwrite(report[, run_at := format(Sys.time(), "%Y-%m-%d %H:%M")], report_file)
print(report[pass == FALSE | check == "rows matched" | table == "reported"], nrows = 100)
cat(sprintf("%d of %d checks passed; report saved: %s\n", sum(report$pass), nrow(report), report_file))
if (!all(report$pass)) stop("Stage 12 equivalence check failed") else cat("Stage 12 equivalence check passed\n")
