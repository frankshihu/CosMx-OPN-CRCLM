#!/usr/bin/env Rscript
# Checks of the corrected all-cells InSituCor runs (stage 12 `allcells` and
# `allcells_tables`; Fig. 7K) and their comparison with the submitted result.
#
#   1. The neighbour definition: no neighbour on another slide, k neighbours
#      for every cell.
#   2. The result objects: the re-scored submitted modules (`frozen`) and each
#      rediscovered version are complete and internally consistent.
#   3. The tables against the objects, and the agreement figures against a
#      recomputation with different code.
#   4. Information for the choice of version (always "PASS"; read the detail):
#      number of modules, what became of the highlighted modules, and which
#      cell types lead the module of Fig. 7K in each version.
#
# There is no reference run for these analyses: they need the count matrix of
# all cells and were first run on the authors' computer.
#
# Run after: Rscript scripts/12_insitucor.R allcells ; Rscript scripts/12_insitucor.R allcells_tables
# Usage:     Rscript tests/equivalence/test-stage12-allcells.R
# Writes allcells_checks.csv next to the tables; exit status 1 if a check fails.

suppressPackageStartupMessages({ library(data.table); library(Matrix) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "io.R"))
params <- read_params(root); paths <- read_paths(root)
cfg <- params$insitucor; ac <- cfg$allcells; pc <- cfg$pooled
k_module <- params$figures$insitucor$fig7K_module
highlighted <- unique(c(k_module, unlist(cfg$mouse$target_modules)))
versions <- names(ac$versions); sources <- c("frozen", versions)
base <- dirname(results_path("12_insitucor", "allcells", "x", root = root, paths = paths))
res <- function(...) file.path(base, ...)
f_obj <- c(frozen = res("frozen_modules_within_slide.rds"), stats::setNames(res(paste0("InSituCor_result_", versions, ".rds")), versions))
need <- c(f_obj, res("neighbour_definition_check.csv"), res("run_summary.csv"),
          res("tables", c("module_match_and_attribution_agreement.csv", "module_counts.csv", "fig7K_module_all_versions.csv",
                          "fig7K_module_celltype_ranking.csv", paste0(sources, "_attribution_all_modules.csv"))))
for (f in need) if (!file.exists(f)) stop("Missing ", f, " - run: bash run_fig7k_insitucor.sh stage tables")
f_sub <- legacy_path(paths$inputs$insitucor_result, paths)
if (!file.exists(f_sub)) stop("Submitted result object not found: ", f_sub)
submitted <- read_frozen_rds(f_sub)
obj <- lapply(f_obj, readRDS)
sub_genes <- split(as.character(submitted$modules$gene), as.character(submitted$modules$module))
if (!k_module %in% names(sub_genes)) stop("The submitted result lacks the module of Fig. 7K: ", k_module)
highlighted <- intersect(highlighted, names(sub_genes))

checks <- list()
check <- function(group, what, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.table(group = group, check = what,
                                               result = if (is.na(ok)) "SKIPPED" else if (ok) "PASS" else "FAIL", detail = detail)
}
near <- function(a, b, tol = 1e-8) length(a) == length(b) && !anyNA(a) && !anyNA(b) && all(abs(a - b) <= tol * pmax(1, abs(a), abs(b)))
big <- function(n) format(n, big.mark = ",", trim = TRUE)

# --- 1. neighbours ---------------------------------------------------------
g <- "1 neighbours"
nd <- fread(res("neighbour_definition_check.csv")); rs <- fread(res("run_summary.csv"))
check(g, "corrected graph: no neighbour on another slide", nd$pct_neighbour_pairs_on_other_slide[2] == 0 && nd$pct_cells_with_such_a_neighbour[2] == 0,
      sprintf("%s cells; %s", big(rs$n_cells), rs$cells_per_slide))
check(g, sprintf("corrected graph: every cell has %d neighbours", pc$k), rs$min_neighbours == pc$k && rs$max_neighbours == pc$k && rs$k == pc$k,
      sprintf("neighbours per cell: %d to %d; coordinates %s; slide column %s", rs$min_neighbours, rs$max_neighbours, rs$coordinates, rs$slide_column))
if (is.na(nd$cells_examined[1])) {
  check(g, "submitted definition: share of neighbours on the other slide", NA, "not measured (package dbscan not installed)")
} else {
  by_group <- if (file.exists(res("neighbour_definition_check_by_group.csv"))) fread(res("neighbour_definition_check_by_group.csv")) else NULL
  check(g, "submitted definition had neighbours on the other slide (information only)", TRUE,
        sprintf("sample of %s cells: %.1f%% of neighbour pairs; %.1f%% of cells with at least one, %.1f%% with more than half of their neighbours%s",
                big(nd$cells_examined[1]), nd$pct_neighbour_pairs_on_other_slide[1], nd$pct_cells_with_such_a_neighbour[1], nd$pct_cells_with_more_than_half[1],
                if (is.null(by_group)) "" else paste0("; cells affected by group: ", paste(sprintf("%s %.0f%%", by_group$group, by_group$pct_cells_with_a_neighbour_on_other_slide), collapse = ", "))))
}

# --- 2. result objects -----------------------------------------------------
g <- "2 objects"
complete <- function(r, genes_by_module) {            # one matrix per module, its genes as columns, values are correlations
  am <- r$attributionmats
  setequal(names(am), names(genes_by_module)) &&
    all(vapply(names(genes_by_module), function(m) setequal(colnames(am[[m]]), genes_by_module[[m]]), TRUE)) &&
    all(vapply(am, function(A) all(is.finite(as.matrix(A))) && all(abs(as.matrix(A)) <= 1 + 1e-9), TRUE))
}
involvement_ok <- function(r) {
  inv <- as.matrix(r$celltypeinvolvement)
  all(vapply(rownames(inv), function(m) {
    A <- as.matrix(r$attributionmats[[m]]); near(unname(inv[m, rownames(A)]), unname(apply(A, 1L, max)))
  }, TRUE))
}
fr <- obj$frozen
check(g, "frozen: the modules of the submitted run, with the same genes and cell types", complete(fr, sub_genes) &&
        all(vapply(names(sub_genes), function(m) identical(dim(fr$attributionmats[[m]]), dim(submitted$attributionmats[[m]])) &&
                     setequal(rownames(fr$attributionmats[[m]]), rownames(submitted$attributionmats[[m]])), TRUE)),
      sprintf("%d modules, %d genes", length(sub_genes), length(unique(unlist(sub_genes)))))
check(g, "frozen: involvement of a cell type = its largest value over the genes of the module", involvement_ok(fr))
for (v in versions) {
  r <- obj[[v]]; md <- as.data.table(r$modules)
  gm <- split(as.character(md$gene), as.character(md$module)); size <- lengths(gm)
  check(g, sprintf("%s: conditioning recorded in the object = the setting", v), identical(as.character(r$conditionon), as.character(unlist(ac$versions[[v]]$conditionon))),
        paste(r$conditionon, collapse = ", "))
  # the package splits a gene cluster larger than max_module_size once; the parts can still be larger, so only the lower limit is strict
  check(g, sprintf("%s: modules found, each of at least %d genes, each gene in one module", v, pc$min_module_size),
        length(gm) > 0 && all(size >= pc$min_module_size) && !anyDuplicated(md$gene),
        sprintf("%d modules, %d genes; sizes %d to %d (%d larger than %d)", length(gm), nrow(md), min(size), max(size),
                sum(size > pc$max_module_size), pc$max_module_size))
  check(g, sprintf("%s: one attribution matrix per module, values are correlations", v), complete(r, gm))
  check(g, sprintf("%s: involvement = largest value over the genes", v), involvement_ok(r))
}

# --- 3. tables against the objects; agreement recomputed -------------------
g <- "3 tables"
for (s in sources) {
  tab <- fread(res("tables", paste0(s, "_attribution_all_modules.csv")))
  am <- obj[[s]]$attributionmats
  val <- vapply(seq_len(nrow(tab)), function(i) as.matrix(am[[tab$module[i]]])[tab$celltype[i], tab$gene[i]], 0)
  check(g, sprintf("%s: attribution table = matrices of the object", s), nrow(tab) == sum(vapply(am, length, 0L)) && near(val, tab$attribution, 1e-10),
        sprintf("%s values", big(nrow(tab))))
}
MM <- fread(res("tables", "module_match_and_attribution_agreement.csv"), na.strings = c("", "NA"))
recomputed <- rbindlist(lapply(sources, function(s) rbindlist(lapply(names(sub_genes), function(m) {
  cand <- if (s == "frozen") sub_genes[m] else split(as.character(obj[[s]]$modules$gene), as.character(obj[[s]]$modules$module))
  shared <- vapply(cand, function(x) sum(x %in% sub_genes[[m]]), 0); jac <- shared / (lengths(cand) + length(sub_genes[[m]]) - shared)
  if (max(jac) == 0) return(data.table(source = s, module = m, matched = NA_character_, jaccard = 0, rho = NA_real_))
  b <- names(jac)[which.max(jac)]
  A <- as.matrix(submitted$attributionmats[[m]]); B <- as.matrix(obj[[s]]$attributionmats[[b]])
  ct <- rownames(A)[rownames(A) %in% rownames(B)]; ge <- colnames(A)[colnames(A) %in% colnames(B)]
  rho <- if (length(ct) >= 3L && length(ge)) suppressWarnings(cor(rank(c(A[ct, ge])), rank(c(B[ct, ge])))) else NA_real_
  data.table(source = s, module = m, matched = b, jaccard = max(jac), rho = rho)
}))))
cmp <- merge(MM, recomputed, by = c("source", "module"), all = TRUE)
check(g, "module matching recomputed: same counterpart and the same share of common genes", nrow(cmp) == nrow(MM) && nrow(cmp) == nrow(recomputed) &&
        identical(is.na(cmp$matched_module), is.na(cmp$matched)) && all(cmp$matched_module == cmp$matched, na.rm = TRUE) && near(cmp$jaccard.x, cmp$jaccard.y),
      sprintf("%d submitted modules x %d versions", length(sub_genes), length(sources)))
check(g, "agreement with the submitted values recomputed (Spearman)", identical(is.na(cmp$spearman), is.na(cmp$rho)) &&
        near(cmp$spearman[!is.na(cmp$rho)], cmp$rho[!is.na(cmp$rho)], 1e-8))
K <- fread(res("tables", "fig7K_module_all_versions.csv"))
A0 <- as.matrix(submitted$attributionmats[[k_module]])
ks <- K[source == "submitted"]
check(g, "Fig. 7K table: the submitted values are those of the submitted object", nrow(ks) == length(A0) &&
        near(ks$attribution, A0[cbind(match(ks$celltype, rownames(A0)), match(ks$gene, colnames(A0)))], 1e-10),
      sprintf("%s: %d cell types x %d genes", k_module, nrow(A0), ncol(A0)))
for (s in setdiff(unique(K$source), "submitted")) {
  f <- results_path("figures", "Fig7", paste0("Fig7K_within_slide_", s, "_source_data.csv"), root = root, paths = paths)
  if (!file.exists(f)) { check(g, sprintf("%s: source data of the panel = the table", s), NA, "panel not drawn yet: Rscript figures/fig7.R K_within_slide"); next }
  a <- fread(f)[order(celltype, gene)]; b <- K[source == s][order(celltype, gene)]
  check(g, sprintf("%s: source data of the panel = the table", s), nrow(a) == nrow(b) && near(a$attribution, b$attribution, 1e-10))
}
# the two manuscript panels (run insitucor$allcells$manuscript_version) against the tables
mv <- ac$manuscript_version
f <- results_path("figures", "Fig7", "Fig7K_R1_source_data.csv", root = root, paths = paths)
if (!file.exists(f)) check(g, "Fig. 7K of the manuscript: source data = the table of the chosen run", NA, "panel not drawn yet: Rscript figures/fig7.R K") else {
  a <- fread(f)[order(celltype, gene)]; b <- K[source == mv][order(celltype, gene)]
  check(g, "Fig. 7K of the manuscript: source data = the table of the chosen run", nrow(a) == nrow(b) && nrow(a) > 0 && near(a$attribution, b$attribution, 1e-10),
        sprintf("run `%s`, module %s: %d cell types x %d genes", mv, unique(b$module), uniqueN(b$celltype), uniqueN(b$gene)))
}
f <- results_path("figures", "FigS8", "FigS8A_R1_source_data.csv", root = root, paths = paths)
if (!file.exists(f)) check(g, "Fig. S8A of the manuscript: source data = involvement of the chosen run", NA, "panel not drawn yet: Rscript figures/figS8.R") else {
  a <- fread(f); inv <- as.matrix(obj[[mv]]$celltypeinvolvement)
  sizes <- table(as.character(obj[[mv]]$modules$module))
  check(g, "Fig. S8A of the manuscript: source data = involvement of the chosen run", nrow(a) == length(inv) &&
          near(a$involvement, inv[cbind(match(a$module, rownames(inv)), match(a$celltype, colnames(inv)))], 1e-10) &&
          all(a$n_genes == as.integer(sizes[a$module])) && all(a$drawn == (a$n_genes >= params$figures$insitucor$figS8A$min_genes)),
        sprintf("%d modules, %d drawn (at least %d genes)", uniqueN(a$module), uniqueN(a[drawn == TRUE, module]), params$figures$insitucor$figS8A$min_genes))
}

# --- 4. information for the choice of version ------------------------------
g <- "4 reading"
MC <- fread(res("tables", "module_counts.csv"))
check(g, "number of modules (information only)", TRUE,
      paste(sprintf("%s: %d modules, %d genes", MC$source, MC$n_modules, MC$n_genes_in_modules), collapse = "; "))
for (m in highlighted) {
  d <- MM[module == m][match(sources, source)]
  check(g, sprintf("module %s in the corrected runs (information only)", m), TRUE,
        paste(sprintf("%s: %s", d$source, ifelse(is.na(d$matched_module), "no module shares a gene with it",
              sprintf("%s, %d of its %d genes are among the submitted %d; values agree with the submitted ones, Spearman %.2f; same two leading cell types for %.0f%% of the common genes",
                      d$matched_module, d$n_shared, d$matched_n_genes, d$n_genes, d$spearman, 100 * d$fraction_genes_same_top2))), collapse = "\n         "))
}
for (s in versions) {
  d <- MM[module == k_module & source == s]
  if (is.na(d$matched_module)) next
  now <- as.character(as.data.table(obj[[s]]$modules)[module == d$matched_module, gene])
  check(g, sprintf("%s: genes of the Fig. 7K module that changed (information only)", s), TRUE,
        sprintf("no longer in the module: %s; new in the module: %s",
                if (length(x <- setdiff(sub_genes[[k_module]], now))) paste(x, collapse = ", ") else "none",
                if (length(x <- setdiff(now, sub_genes[[k_module]]))) paste(x, collapse = ", ") else "none"))
}
RK <- fread(res("tables", "fig7K_module_celltype_ranking.csv"))
lead <- function(s, n) RK[source == s][order(rank)][seq_len(min(n, .N))]
top_sub <- lead("submitted", 2L)$celltype
for (s in c("submitted", sources)) {
  d <- lead(s, 5L)
  if (!nrow(d)) { check(g, sprintf("%s: leading cell types of the Fig. 7K module", s), NA, "no counterpart of the module"); next }
  check(g, sprintf("%s: leading cell types of the Fig. 7K module (mean over its genes; information only)", s), TRUE,
        sprintf("%s%s", paste(sprintf("%s %.2f", d$celltype, d$mean_attribution), collapse = ", "),
                if (s == "submitted") "" else sprintf(" - the two leading cell types of the submitted panel (%s) are %s the two leading ones here",
                                                      paste(top_sub, collapse = ", "), if (setequal(d$celltype[1:2], top_sub)) "also" else "NOT")))
}

out <- rbindlist(checks)
fwrite(out, res("tables", "allcells_checks.csv"))
for (k in seq_len(nrow(out))) cat(sprintf("[%s] %s: %s%s\n", out$result[k], out$group[k], out$check[k],
                                          if (nzchar(out$detail[k])) paste0("\n         ", out$detail[k]) else ""))
n_fail <- sum(out$result == "FAIL")
cat(sprintf("\n%d checks: %d passed, %d failed, %d skipped. Written to %s\n", nrow(out), sum(out$result == "PASS"), n_fail,
            sum(out$result == "SKIPPED"), res("tables", "allcells_checks.csv")))
if (n_fail) quit(status = 1)
