#!/usr/bin/env Rscript
# Checks of the all-cells co-localization (stage 11 `pooled`; Fig. 6D and 7G).
#
#   1. Internal consistency of the result table (needs nothing else).
#   2. Agreement with the reference run of 4 Dec 2026
#      (tests/equivalence/reference/pooled_niche_colocalization_20261204.csv:
#      same input, seed and settings, run on another machine). Cell and edge
#      counts and analytic expectations must be equal; z-scores should be
#      identical and must at least agree within Monte Carlo error.
#   3. Agreement with the values of the submitted panels
#      (Integrated/06_rds_outputs/cell_coloc_analysis_results_by_NicheID.rds;
#      skipped if that file is not there). The submitted analysis used the
#      same test on a mis-scaled graph, so the values are close, not equal.
#
# Run after: Rscript scripts/11_colocalization.R pooled
# Usage:     Rscript tests/equivalence/test-stage11-pooled.R
# Writes pooled_checks.csv next to the result; exit status 1 if a check fails.

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
params <- read_params(root); paths <- read_paths(root)
pc <- params$colocalization$pooled
res_dir <- dirname(results_path("11_colocalization", "pooled", "x", root = root, paths = paths))
f_res <- file.path(res_dir, "pooled_niche_colocalization.csv")
if (!file.exists(f_res)) stop("Missing ", f_res, " - run: Rscript scripts/11_colocalization.R pooled")
all_graphs <- fread(f_res)
r <- all_graphs[graph == pc$primary_graph]
info <- fread(file.path(res_dir, "pooled_niche_summary.csv"))
niches <- unlist(params$colocalization$niche$niches)
n_perm <- as.integer(params$colocalization$n_perm)

checks <- list()
check <- function(group, what, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.table(group = group, check = what,
                                               result = if (is.na(ok)) "SKIPPED" else if (ok) "PASS" else "FAIL", detail = detail)
}
near <- function(a, b, tol = 1e-8) all(abs(a - b) <= tol * pmax(1, abs(a), abs(b)))
diff_type <- r$cell_type_A != r$cell_type_B

# ---- 1. internal consistency ----------------------------------------------------
g <- "1 internal"
n_types <- uniqueN(c(r$cell_type_A, r$cell_type_B))
check(g, "one row per niche x pair x graph, all niches present",
      !anyDuplicated(all_graphs[, .(niche_id, graph, pair_id)]) && setequal(r$niche_id, niches) &&
        all(r[, .N, by = niche_id]$N == n_types * (n_types + 1) / 2),
      sprintf("%d niches, %d cell types, %d pairs per niche, %d graphs", uniqueN(r$niche_id), n_types,
              n_types * (n_types + 1) / 2, uniqueN(all_graphs$graph)))
tot <- merge(r[, .(obs = sum(observed_edges), ex = sum(expected_edges_analytic)), by = niche_id], info, by = "niche_id")
check(g, "observed edges of all pairs add up to the edges of the graph", all(tot$obs == tot$n_edges_primary_graph),
      sprintf("%s edges in the %d niches", format(sum(tot$obs), big.mark = ","), nrow(tot)))
check(g, "expected edges (all labels shuffled) add up to the edges of the graph", near(tot$ex, tot$n_edges_primary_graph, 1e-9))
# the mean of the permutations must sit on the analytic expectation (Monte Carlo error only)
zz <- r[permutation_sd > 0, (expected_edges_permutation - expected_edges_analytic) / (permutation_sd / sqrt(n_perm))]
check(g, "permutation mean agrees with the analytic expectation (all labels shuffled)", mean(abs(zz) > 4) < 0.01,
      sprintf("%d pairs; %.2f%% beyond 4 standard errors", length(zz), 100 * mean(abs(zz) > 4)))
check(g, "pairs of a cell type with itself have no index-fixed value", all(is.na(r[!diff_type, index_fixed_z])))
# index-fixed null: the edges of an index type to other types are conserved by the shuffle
long <- rbind(r[diff_type == TRUE, .(niche_id, index = cell_type_A, obs = observed_edges, ex = index_fixed_expected_A_index)],
              r[diff_type == TRUE, .(niche_id, index = cell_type_B, obs = observed_edges, ex = index_fixed_expected_B_index)])
cons <- long[, .(obs = sum(obs), ex = sum(ex), n_na = sum(is.na(ex))), by = .(niche_id, index)][obs > 0]
check(g, "index-fixed expectations of an index type add up to its observed edges to other types",
      all(cons$n_na == 0) && near(cons$obs, cons$ex, 1e-9), sprintf("%d niche x index-type sums", nrow(cons)))
e <- r[estimable == TRUE & diff_type]
check(g, "pair z = mean of the two directions; pair p = the larger p; q = BH within niche",
      near(e$index_fixed_z, (e$index_fixed_z_A_index + e$index_fixed_z_B_index) / 2) &&
        near(e$index_fixed_p, pmax(e$index_fixed_p_A_index, e$index_fixed_p_B_index)) &&
        near(r[, p.adjust(index_fixed_p, "BH"), by = niche_id]$V1[!is.na(r$index_fixed_p)], r$index_fixed_q_BH_within_niche[!is.na(r$index_fixed_p)]))
check(g, "direction flag = the two directional z have the same sign",
      identical(e$index_fixed_same_direction, sign(e$index_fixed_z_A_index) == sign(e$index_fixed_z_B_index)),
      paste(vapply(unique(e$niche_id), function(n) sprintf("%s %d/%d", n, e[niche_id == n, sum(index_fixed_same_direction)], e[niche_id == n, .N]), ""), collapse = ", "))
check(g, "every estimable pair of two cell types has a finite z; no value for the others",
      all(is.finite(e$index_fixed_z)) && all(is.na(r[estimable == FALSE, index_fixed_z])),
      sprintf("%d estimable pairs of two cell types", nrow(e)))
check(g, "empirical p never below 1 / (permutations + 1)", min(e$index_fixed_p) >= 1 / (n_perm + 1) - 1e-12,
      sprintf("smallest p %.4f", min(e$index_fixed_p)))
order_ms <- unlist(params$cellchat$celltype_order)
fig_niches <- unique(c(unlist(params$figures$colocalization$fig6D_niches), params$figures$colocalization$fig7G_niche))
shown <- vapply(fig_niches, function(n) uniqueN(e[niche_id == n, c(cell_type_A, cell_type_B)]), 1L)
check(g, "figure niches show every cell type, and all are in the manuscript order list",
      all(shown == n_types) && all(unique(c(r$cell_type_A, r$cell_type_B)) %in% order_ms),
      paste(sprintf("%s: %d cell types", fig_niches, shown), collapse = "; "))

# ---- 2. reference run -----------------------------------------------------------
g <- "2 reference run"
f_ref <- file.path(root, "tests", "equivalence", "reference", "pooled_niche_colocalization_20261204.csv")
ref <- fread(f_ref)
m <- merge(ref, r, by = c("niche_id", "pair_id"), suffixes = c(".ref", ""))
check(g, "same niches and pairs", nrow(m) == nrow(ref) && nrow(m) == nrow(r), sprintf("%d rows", nrow(m)))
det <- c("nA", "nB", "n_fovs_with_both", "observed_edges")
same_input <- all(vapply(det, function(k) all(m[[k]] == m[[paste0(k, ".ref")]]), TRUE)) && identical(m$estimable, m$estimable.ref)
check(g, "cells, fields and observed edges equal (same input and graph)", same_input,
      if (same_input) "" else "the input cells or the graph differ from the reference run; the checks below are not meaningful")
ex_cols <- c("expected_edges_analytic", "index_fixed_expected_A_index", "index_fixed_expected_B_index")
check(g, "analytic expectations equal", all(vapply(ex_cols, function(k) {
  a <- m[[k]]; b <- m[[paste0(k, ".ref")]]; identical(is.na(a), is.na(b)) && near(a[!is.na(a)], b[!is.na(a)], 1e-9) }, TRUE)))
for (k in c("index_fixed_z", "permutation_z")) {
  a <- m[[k]]; b <- m[[paste0(k, ".ref")]]; ok <- !is.na(a) & !is.na(b)
  same_na <- identical(is.na(a), is.na(b))
  d <- abs(a[ok] - b[ok])
  mc <- 5 * sqrt(2) * sqrt(1 / n_perm + b[ok]^2 / (2 * n_perm))           # two runs of n_perm shuffles
  identical_run <- same_na && near(a[ok], b[ok], 1e-6)
  check(g, paste(k, "agrees with the reference run"), same_na && all(d <= mc),
        if (identical_run) sprintf("identical (%d values; largest difference %.1e)", sum(ok), max(d))
        else sprintf("NOT identical, %s Monte Carlo error: largest difference %.2f (seed, permutations or R differ?)",
                     if (all(d <= mc)) "within" else "beyond", max(d)))
}

# ---- 3. submitted values --------------------------------------------------------
g <- "3 submitted panels"
f_old <- file.path(paths$legacy_root, "Integrated", "06_rds_outputs", "cell_coloc_analysis_results_by_NicheID.rds")
if (!file.exists(f_old)) {
  check(g, "submitted result file", NA, paste("not found:", f_old))
} else {
  old <- readRDS(f_old)$raw
  for (n in fig_niches) {
    o <- as.data.table(old[[n]])[, .(a = pmin(as.character(index_type), as.character(other_type)),
                                     b = pmax(as.character(index_type), as.character(other_type)), z)]
    o <- o[a != b, .(z_submitted = mean(z)), by = .(a, b)]                 # the submitted panel: mean of the two directions
    x <- e[niche_id == n, .(a = pmin(cell_type_A, cell_type_B), b = pmax(cell_type_A, cell_type_B), z = index_fixed_z)]
    mm <- merge(o, x, by = c("a", "b"))
    rho <- stats::cor(mm$z_submitted, mm$z, method = "spearman")
    big <- mm[abs(z_submitted) >= 3]
    check(g, paste(n, "- rank agreement with the submitted z (Spearman >= 0.8)"), rho >= 0.8,
          sprintf("Spearman %.2f over %d pairs; same sign in %d of %d pairs with submitted |z| >= 3; range %.0f to %.0f (submitted %.0f to %.0f)",
                  rho, nrow(mm), big[, sum(sign(z) == sign(z_submitted))], nrow(big), min(mm$z), max(mm$z), min(mm$z_submitted), max(mm$z_submitted)))
    lost <- mm[abs(z_submitted) >= 5 & (sign(z) != sign(z_submitted) | abs(z) < 2)]
    check(g, paste(n, "- no pair with submitted |z| >= 5 changes direction or vanishes"), nrow(lost) == 0,
          if (nrow(lost)) paste(sprintf("%s - %s: %.1f -> %.1f", lost$a, lost$b, lost$z_submitted, lost$z), collapse = "; ") else "")
  }
  # the two statements of the Results that cite these panels
  claims <- list(list(n = "T7", a = "Dendritic Cells", b = "T Cells", text = "Fig. 6E: T cells and DCs in T7"),
                 list(n = "T6", a = "IFN response CC", b = "Monocytes", text = "Fig. 7G: monocytes and IFN-response tumor cells in T6"))
  for (cl in claims) {
    x <- e[niche_id == cl$n & ((cell_type_A == cl$a & cell_type_B == cl$b) | (cell_type_A == cl$b & cell_type_B == cl$a))]
    o <- as.data.table(old[[cl$n]])[(index_type == cl$a & other_type == cl$b) | (index_type == cl$b & other_type == cl$a), mean(z)]
    check(g, cl$text, nrow(x) == 1L && x$index_fixed_z > 0 && x$index_fixed_q_BH_within_niche < 0.05,
          sprintf("z %.1f (submitted %.1f); log2 enrichment %.2f; q %.4f", x$index_fixed_z, o, x$index_fixed_log2_enrichment, x$index_fixed_q_BH_within_niche))
  }
}

out <- rbindlist(checks)
fwrite(out, file.path(res_dir, "pooled_checks.csv"))
for (k in seq_len(nrow(out))) cat(sprintf("[%s] %s: %s%s\n", out$result[k], out$group[k], out$check[k],
                                          if (nzchar(out$detail[k])) paste0("\n         ", out$detail[k]) else ""))
n_fail <- sum(out$result == "FAIL")
cat(sprintf("\n%d checks: %d passed, %d failed, %d skipped. Written to %s\n", nrow(out), sum(out$result == "PASS"), n_fail,
            sum(out$result == "SKIPPED"), file.path(res_dir, "pooled_checks.csv")))
if (n_fail) quit(status = 1)
