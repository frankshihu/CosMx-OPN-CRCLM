#!/usr/bin/env Rscript
# Mouse-level analysis (not used in the manuscript; docs/ANALYSIS_NOTES.md, note 1).
# Equivalence check for stages 08 and 11: pipeline outputs must reproduce the
# R1 revision co-localization runs
#   condition: Integrated/15_colocalization_replicate_aware/run_999perm_optimized_20260903
#   niche:     Integrated/16_niche_colocalization_replicate_aware/run_999perm_30_40_50_20260904
# (override with COLOC_LEGACY_CONDITION_DIR / COLOC_LEGACY_NICHE_DIR).
#
# Run after: Rscript scripts/08_niche_reproducibility.R
#            Rscript scripts/11_colocalization.R
# Usage:     Rscript tests/equivalence/test-stage08-11-legacy.R
# Tables are matched on keys, not row order. NA patterns must agree exactly.

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
paths <- read_paths(root)
tol <- as.numeric(Sys.getenv("EQUIV_TOL", "1e-6"))
res <- function(...) file.path(dirname(results_path("11_colocalization", "x", root = root, paths = paths)), ...)
res08 <- function(...) file.path(dirname(results_path("08_niche_reproducibility", "x", root = root, paths = paths)), ...)
leg_c <- Sys.getenv("COLOC_LEGACY_CONDITION_DIR", file.path(paths$legacy_root,
  "Integrated/15_colocalization_replicate_aware/run_999perm_optimized_20260903"))
leg_n <- Sys.getenv("COLOC_LEGACY_NICHE_DIR", file.path(paths$legacy_root,
  "Integrated/16_niche_colocalization_replicate_aware/run_999perm_30_40_50_20260904"))

rows <- list()
compare <- function(label, old_file, new_file, keys, cols, rename = c(BioRep_ID = "mouse_id", SampleID = "condition",
                                                                    omitted_BioRep_ID = "omitted_mouse_id")) {
  if (!file.exists(new_file)) stop("Missing pipeline output: ", new_file)
  o <- fread(old_file); n <- fread(new_file)
  for (k in names(rename)) if (k %in% names(o)) setnames(o, k, rename[[k]])
  n_old <- nrow(o); n_new <- nrow(n)
  m <- merge(o, n, by = keys, suffixes = c(".old", ".new"))
  rows[[length(rows) + 1L]] <<- data.table(table = label, check = "rows matched", n = n_old,
                                           max_rel_diff = if (nrow(m) == n_old && n_old == n_new) 0 else Inf)
  for (cl in cols) {
    a <- m[[paste0(cl, ".old")]]; b <- m[[paste0(cl, ".new")]]
    if (is.logical(a) || is.character(a)) {
      d <- if (identical(as.character(a), as.character(b))) 0 else Inf
    } else {
      na_ok <- identical(is.na(a), is.na(b))
      ok <- !is.na(a)
      d <- if (!na_ok) Inf else if (!any(ok)) 0 else max(abs(a[ok] - b[ok]) / pmax(abs(a[ok]), 1e-12))
    }
    rows[[length(rows) + 1L]] <<- data.table(table = label, check = cl, n = nrow(m), max_rel_diff = d)
  }
}

# --- stage 11, condition-level --------------------------------------------
compare("condition: mouse", file.path(leg_c, "targeted_colocalization_by_mouse.csv"),
        res("condition", "targeted_colocalization_by_mouse.csv"), c("mouse_id", "graph", "null_model", "pair_id"),
        c("nA", "nB", "n_fovs_with_both", "observed_edges", "expected_edges_analytic", "log2_enrichment", "estimable",
          "expected_edges_permutation", "permutation_sd", "permutation_z", "permutation_p_empirical", "permutation_q_BH"))
compare("condition: graph QC", file.path(leg_c, "graph_qc_by_fov.csv"), res("condition", "graph_qc_by_fov.csv"),
        c("mouse_id", "fov_id", "graph"), c("n_cells", "n_edges", "mean_degree", "n_isolated", "median_nearest_neighbor_um"))
compare("condition: factorial", file.path(leg_c, "factorial_model_coefficients.csv"),
        res("condition", "factorial_model_coefficients.csv"), c("graph", "null_model", "pair_id", "term"),
        c("estimate", "std_error", "p_value", "q_value_BH", "n_mice"))
compare("condition: LOMO", file.path(leg_c, "leave_one_mouse_out_coefficients.csv"),
        res("condition", "leave_one_mouse_out_coefficients.csv"), c("null_model", "pair_id", "term", "omitted_mouse_id"),
        c("estimate", "p_value"))
compare("condition: bootstrap", file.path(leg_c, "mouse_bootstrap_contrasts.csv"),
        res("condition", "mouse_bootstrap_contrasts.csv"), c("null_model", "pair_id", "contrast"),
        c("estimate", "bootstrap_median", "bootstrap_conf_low", "bootstrap_conf_high"))
compare("condition: representative FOV", file.path(leg_c, "representative_fovs.csv"),
        res("condition", "representative_fovs.csv"), c("mouse_id", "graph", "null_model", "pair_id"),
        c("fov_id", "distance_from_mouse_effect"))

# --- stage 11, niche-level --------------------------------------------------
compare("niche: all pairs", file.path(leg_n, "mouse_niche_colocalization_all_pairs.csv"),
        res("niche", "mouse_niche_colocalization_all_pairs.csv"), c("mouse_id", "niche_id", "graph", "pair_id"),
        c("nA", "nB", "n_fovs_with_both", "observed_edges", "expected_edges_analytic", "log2_enrichment", "estimable",
          "permutation_z", "permutation_p_empirical", "permutation_q_BH_within_mouse_niche"))
compare("niche: heatmap summary", file.path(leg_n, "niche_colocalization_mouse_summary.csv"),
        res("niche", "niche_colocalization_mouse_summary.csv"), c("niche_id", "pair_id"),
        c("n_mice", "mean_mouse_log2_enrichment", "mean_mouse_permutation_z"))
compare("niche: pair tests", file.path(leg_n, "niche_pair_mouse_level_tests.csv"),
        res("niche", "niche_pair_mouse_level_tests.csv"), c("niche_id", "pair_id"),
        c("n_mice", "p_value_mouse_wilcoxon", "q_value_BH_within_niche"))
compare("niche: vs T1", file.path(leg_n, "niche_pair_differences_vs_T1.csv"),
        res("niche", "niche_pair_differences_vs_T1.csv"), c("contrast_niche", "pair_id"),
        c("n_paired_mice", "mean_difference", "p_value_paired_wilcoxon", "q_value_BH"))
compare("niche: T7 vs T6", file.path(leg_n, "niche_pair_differences_T7_vs_T6.csv"),
        res("niche", "niche_pair_differences_T7_vs_T6.csv"), "pair_id", c("mean_difference", "p_value_paired_wilcoxon"))
compare("niche: T6/T7 targets", file.path(leg_n, "T6_T7_target_pair_mouse_level_tests.csv"),
        res("niche", "T6_T7_target_pair_mouse_level_tests.csv"), c("niche_id", "target_pair"),
        c("n_mice", "mean_mouse_log2_enrichment", "p_value_mouse_wilcoxon", "q_value_BH_within_niche"))

# --- stage 08 ---------------------------------------------------------------
compare("08: prevalence", file.path(leg_n, "niche_prevalence_by_mouse.csv"), res08("niche_prevalence_by_mouse.csv"),
        c("mouse_id", "niche_id"), c("niche_cells", "n_fovs_with_niche", "mouse_total_cells", "niche_fraction"))
compare("08: prevalence models", file.path(leg_n, "niche_prevalence_factorial_models.csv"),
        res08("niche_prevalence_factorial_models.csv"), c("niche_id", "term"), c("estimate_log_odds", "p_value", "q_value_BH"))
compare("08: representative FOVs", file.path(leg_n, "representative_fov_candidates_by_niche.csv"),
        res08("representative_fov_candidates_by_niche.csv"), c("niche_id", "fov_id"), c("niche_cells", "niche_purity"))

report <- rbindlist(rows)
report[, pass := !is.na(max_rel_diff) & max_rel_diff <= tol]
options(width = 200)
report_file <- results_path("equivalence", "stage08_11_report.csv", root = root, paths = paths)
fwrite(report[, run_at := format(Sys.time(), "%Y-%m-%d %H:%M")], report_file)
print(report[pass == FALSE | check == "rows matched"], nrows = 200)
cat(sprintf("%d of %d checks passed; report saved: %s\n", sum(report$pass), nrow(report), report_file))
if (!all(report$pass)) stop("Stage 08/11 equivalence check failed") else cat("Stage 08/11 equivalence check passed\n")
