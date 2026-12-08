#!/usr/bin/env Rscript
# Mouse-level analysis (not used in the manuscript; docs/ANALYSIS_NOTES.md, note 1).
# Equivalence check for stage 10: pipeline CellChat tables must reproduce
# Integrated/17_CellChat_revision_20260905 (R1 revision), and the manuscript
# claims validated there must still hold:
#   - T1 SPP1: High Cycling -> High Cycling is the rank-1 edge
#   - T6 CCL: top three edges are High Cycling / IFN response CC / Monocytes -> Monocytes
#   - mouse recurrence: T1 3 eligible mice, T6 5 eligible mice
#
# Run after: Rscript scripts/10_cellchat.R
# Usage:     Rscript tests/equivalence/test-stage10-legacy.R

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
paths <- read_paths(root)
tol <- as.numeric(Sys.getenv("EQUIV_TOL", "1e-6"))
new <- function(...) file.path(dirname(results_path("10_cellchat", "x", root = root, paths = paths)), ...)
leg <- function(...) file.path(Sys.getenv("CELLCHAT_LEGACY_DIR",
  file.path(paths$legacy_root, "Integrated/17_CellChat_revision_20260905")), ...)

rows <- list()
add <- function(table, check, n, d) rows[[length(rows) + 1L]] <<- data.table(table, check, n, max_rel_diff = d)
compare <- function(label, old_file, new_file, keys, cols) {
  o <- fread(old_file); n <- fread(new_file)
  m <- merge(o, n, by = keys, suffixes = c(".old", ".new"))
  add(label, "rows matched", nrow(o), if (nrow(m) == nrow(o) && nrow(o) == nrow(n)) 0 else Inf)
  for (cl in cols) {
    a <- m[[paste0(cl, ".old")]]; b <- m[[paste0(cl, ".new")]]
    d <- if (is.character(a) || is.logical(a)) (if (identical(as.character(a), as.character(b))) 0 else Inf) else {
      if (!identical(is.na(a), is.na(b))) Inf else if (!any(!is.na(a))) 0 else
        max(abs(a[!is.na(a)] - b[!is.na(a)]) / pmax(abs(a[!is.na(a)]), 1e-12))
    }
    add(label, cl, nrow(m), d)
  }
}

compare("representative FOV manifest", leg("00_prepared_input/representative_fov_manifest.csv"),
        new("00_prepared_input/representative_fov_manifest.csv"), "manuscript_niche",
        c("n_cells", "dominant_niche_cells", "niche_purity", "Tissue_ID"))
compare("mouse eligibility", leg("00_prepared_input/bioreplicate_eligibility.csv"),
        new("00_prepared_input/bioreplicate_eligibility.csv"), c("manuscript_niche", "BioRep_ID"),
        c("n_niche_cells", "n_niche_fovs", "eligible"))
compare("spatial parameters", leg("02_source_data/representative_spatial_parameters.csv"),
        new("02_source_data/representative_spatial_parameters.csv"), "manuscript_niche",
        c("tolerance_um", "minimum_intergroup_distance_um", "scale_distance"))
compare("representative pathway edges", leg("02_source_data/representative_pathway_edges.csv"),
        new("02_source_data/representative_pathway_edges.csv"), c("manuscript_niche", "pathway", "source", "target"),
        c("prob", "rank_within_pathway", "fraction_of_pathway"))
compare("interaction networks", leg("02_source_data/representative_interaction_networks_T1_T8.csv"),
        new("02_source_data/representative_interaction_networks_T1_T8.csv"), c("manuscript_niche", "source", "target"),
        c("interaction_count", "interaction_weight", "source_cell_count"))
compare("signaling roles", leg("02_source_data/representative_signaling_roles_T1_T8.csv"),
        new("02_source_data/representative_signaling_roles_T1_T8.csv"), c("manuscript_niche", "pathway", "celltype"),
        c("outgoing_strength", "incoming_strength"))
compare("mouse focal edges", leg("02_source_data/mouse_level_focal_pathway_edges.csv"),
        new("02_source_data/mouse_level_focal_pathway_edges.csv"), c("manuscript_niche", "BioRep_ID", "source", "target"),
        c("prob", "rank_within_pathway"))
compare("mouse claim support", leg("02_source_data/mouse_level_claim_support.csv"),
        new("02_source_data/mouse_level_claim_support.csv"), c("manuscript_niche", "BioRep_ID"),
        c("focal_probability", "pathway_probability", "focal_fraction", "detected"))
compare("claim recurrence", leg("02_source_data/claim_recurrence_summary.csv"),
        new("02_source_data/claim_recurrence_summary.csv"), "manuscript_niche",
        c("n_eligible_mice", "n_mice_detected", "median_focal_fraction"))

# Manuscript claims (from the R1 validation script)
e <- fread(new("02_source_data/representative_pathway_edges.csv"))
t1 <- e[manuscript_niche == "T1" & pathway == "SPP1"][order(rank_within_pathway)]
t6 <- e[manuscript_niche == "T6" & pathway == "CCL"][order(rank_within_pathway)][1:3]
rec <- fread(new("02_source_data/claim_recurrence_summary.csv"))
add("claims", "T1 SPP1 rank-1 edge High Cycling -> High Cycling", 1,
    if (nrow(t1) && t1$source[1] == "High Cycling" && t1$target[1] == "High Cycling") 0 else Inf)
add("claims", "T6 CCL top-3 edges -> Monocytes from the three senders", 3,
    if (all(t6$target == "Monocytes") && setequal(t6$source, c("High Cycling", "IFN response CC", "Monocytes"))) 0 else Inf)
add("claims", "eligible mice T1 = 3, T6 = 5", 2,
    if (identical(as.integer(rec[order(manuscript_niche), n_eligible_mice]), c(3L, 5L))) 0 else Inf)

report <- rbindlist(rows)
report[, pass := !is.na(max_rel_diff) & max_rel_diff <= tol]
options(width = 200)
report_file <- results_path("equivalence", "stage10_report.csv", root = root, paths = paths)
fwrite(report[, run_at := format(Sys.time(), "%Y-%m-%d %H:%M")], report_file)
print(report[pass == FALSE | check == "rows matched" | table == "claims"], nrows = 100)
cat(sprintf("%d of %d checks passed; report saved: %s\n", sum(report$pass), nrow(report), report_file))
if (!all(report$pass)) stop("Stage 10 equivalence check failed") else cat("Stage 10 equivalence check passed\n")
