#!/usr/bin/env Rscript
# Checks of Fig. 5E-G on the two-endpoint pseudotime (stage 13 `one_axis`).
#
#   1. Internal consistency: the three tables against a recomputation from the
#      per-cell table with different code (base R tables; ggplot2's own
#      geom_smooth for the trend, which is how the submitted panel F was made).
#   2. Agreement with the reference run of 4 Dec 2026
#      (tests/equivalence/reference/fig5_one_axis_*_20261204.csv).
#   3. The three statements of the Results that cite panels E-G.
#
# Run after: Rscript scripts/13_myeloid_trajectory.R one_axis
# Usage:     Rscript tests/equivalence/test-stage13-one-axis.R
# Writes one_axis_checks.csv next to the tables; exit status 1 if a check fails.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "io.R"))
params <- read_params(root); paths <- read_paths(root)
cfg <- params$myeloid
res <- function(f) results_path("13_myeloid_trajectory", "revised", f, root = root, paths = paths)
for (f in c("cells.csv.gz", "one_axis_pseudotime_by_celltype.csv", "one_axis_gene_trend.csv", "one_axis_bin_composition_pooled.csv"))
  if (!file.exists(res(f))) stop("Missing ", res(f), " - run: Rscript scripts/13_myeloid_trajectory.R one_axis")
x <- fread_gz(res("cells.csv.gz"))
E <- fread(res("one_axis_pseudotime_by_celltype.csv")); Fr <- fread(res("one_axis_gene_trend.csv")); G <- fread(res("one_axis_bin_composition_pooled.csv"))
conds <- unlist(params$study$conditions)

checks <- list()
check <- function(group, what, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.table(group = group, check = what, result = if (ok) "PASS" else "FAIL", detail = detail)
}
near <- function(a, b, tol = 1e-8) length(a) == length(b) && all(abs(a - b) <= tol * pmax(1, abs(a), abs(b)))

# ---- 1. internal consistency ----------------------------------------------------
g <- "1 internal"
check(g, "every myeloid cell has a pseudotime", !anyNA(x$pseudotime) && !anyDuplicated(x$cell_id),
      sprintf("%s cells; %s", format(nrow(x), big.mark = ","), paste(sprintf("%s %d", names(table(x$celltype)), table(x$celltype)), collapse = ", ")))
# the single axis is the weighted mean of the cell's pseudotimes on the two branches
lin <- sub("^pseudotime_", "", grep("^pseudotime_Lineage", names(x), value = TRUE))
num <- den <- numeric(nrow(x))
for (l in lin) { p <- x[[paste0("pseudotime_", l)]]; w <- x[[paste0("weight_", l)]]; ok <- !is.na(p); num[ok] <- num[ok] + w[ok] * p[ok]; den[ok] <- den[ok] + w[ok] }
check(g, "pseudotime = weighted mean over the branches the cell lies on", near(num / den, x$pseudotime),
      sprintf("%d branches; %s cells on more than one", length(lin), format(sum(rowSums(!is.na(x[, paste0("pseudotime_", lin), with = FALSE])) > 1), big.mark = ",")))
e2 <- x[, .(n_cells = .N, median = stats::median(pseudotime), q25 = unname(stats::quantile(pseudotime, 0.25)),
            q75 = unname(stats::quantile(pseudotime, 0.75)), min = min(pseudotime), max = max(pseudotime)), by = celltype]
m <- merge(E, e2, by = "celltype", suffixes = c("", ".re"))
check(g, "panel E table = recomputation from the cells", nrow(m) == nrow(E) && all(vapply(c("n_cells", "median", "q25", "q75", "min", "max"),
      function(k) near(m[[k]], m[[paste0(k, ".re")]]), TRUE)))
n_bins <- cfg$legacy$n_bins
tb <- table(as.integer(cut(x$pseudotime, breaks = n_bins)), x$condition)        # base R, as the submitted script binned
pr <- tb / rowSums(tb)
ij <- cbind(G$bin_index, match(G$sample, colnames(tb)))
check(g, "panel G table = recomputation (cut into equal-width bins; share within the bin)",
      nrow(G) == sum(tb > 0) && all(G$n == tb[ij]) && near(G$prop, pr[ij]) && all(G$n_bin == rowSums(tb)[G$bin_index]),
      sprintf("%d bins of width %.2f; cells per bin %s", n_bins, diff(range(x$pseudotime)) / n_bins, paste(rowSums(tb), collapse = " ")))
check(g, "panel G: shares add up to 1 in every bin; counts add up to the cells",
      near(G[, sum(prop), by = bin_index]$V1, rep(1, uniqueN(G$bin_index))) && sum(G$n) == nrow(x))
genes <- unlist(cfg$legacy$trend_genes)
for (gene in genes) {
  col <- names(x)[names(x) == paste0("expr_", gene) | startsWith(names(x), paste0("expr_", gene, "/"))][1]
  tr <- Fr[Fr$gene == gene]
  sm <- ggplot_build(ggplot(data.frame(x = x$pseudotime, y = x[[col]]), aes(x, y)) +
                       geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, n = nrow(tr)))$data[[1]]
  check(g, paste("panel F table =", gene, "trend as ggplot2::geom_smooth(method = 'gam') draws it"),
        near(sm$x, tr$pseudotime, 1e-6) && near(sm$y, tr$fit, 1e-6) && near(sm$ymin, tr$lower, 1e-6) && near(sm$ymax, tr$upper, 1e-6),
        sprintf("%d points from pseudotime %.1f to %.1f", nrow(tr), min(tr$pseudotime), max(tr$pseudotime)))
}

# ---- 2. reference run -----------------------------------------------------------
g <- "2 reference run"
ref <- function(f) fread(file.path(root, "tests", "equivalence", "reference", f))
rE <- merge(ref("fig5_one_axis_pseudotime_by_celltype_20261204.csv"), E, by = "celltype", suffixes = c(".ref", ""))
check(g, "panel E table equals the reference", nrow(rE) == nrow(E) && all(rE$n_cells == rE$n_cells.ref) &&
        all(vapply(c("median", "q25", "q75", "min", "max"), function(k) near(rE[[k]], rE[[paste0(k, ".ref")]]), TRUE)),
      "if this fails, the per-cell table differs from the one of the reference run")
rG <- merge(ref("fig5_one_axis_bin_composition_pooled_20261204.csv"), G, by = c("bin_index", "sample"), suffixes = c(".ref", ""))
check(g, "panel G table equals the reference", nrow(rG) == nrow(G) && all(rG$n == rG$n.ref) && near(rG$prop, rG$prop.ref))
rF <- ref("fig5_one_axis_gene_trend_20261204.csv")
okF <- nrow(rF) == nrow(Fr) && identical(rF$gene, Fr$gene) && near(rF$pseudotime, Fr$pseudotime)
dF <- if (okF) max(abs(rF$fit - Fr$fit), abs(rF$lower - Fr$lower), abs(rF$upper - Fr$upper)) else Inf
check(g, "panel F trend equals the reference (to 0.001; the fit depends slightly on the mgcv version)", okF && dF <= 1e-3,
      sprintf("largest difference %.1e; mgcv %s", dF, as.character(utils::packageVersion("mgcv"))))

# ---- 3. statements of the Results ------------------------------------------------
g <- "3 statements in the text"
med <- setNames(E$median, E$celltype)
later <- function(a, b) {                                   # probability that a cell of type a lies later than one of type b
  u <- suppressWarnings(stats::wilcox.test(x[celltype == a, pseudotime], x[celltype == b, pseudotime]))$statistic
  unname(u) / (sum(x$celltype == a) * sum(x$celltype == b))
}
check(g, "5E: monocytes early, M2-like intermediate, M1-like at the distal end",
      med[["Monocytes"]] < med[["M2 like Macrophages"]] && med[["M2 like Macrophages"]] < med[["M1 like Macrophages"]],
      sprintf("median pseudotime: monocytes %.1f, M2-like %.1f, M1-like %.1f; a random M2-like cell lies later than a random monocyte with probability %.2f, an M1-like cell later than an M2-like cell %.2f",
              med[["Monocytes"]], med[["M2 like Macrophages"]], med[["M1 like Macrophages"]],
              later("M2 like Macrophages", "Monocytes"), later("M1 like Macrophages", "M2 like Macrophages")))
tr <- Fr[Fr$gene == "Cxcl10"]
pk <- tr[which.max(fit)]; pt_med <- stats::median(x$pseudotime)
at_med <- tr[which.min(abs(pseudotime - pt_med)), fit]
# the Cxcl10-high region: before the trend falls half-way from its peak to its later minimum
low <- tr[pseudotime > pk$pseudotime][which.min(fit)]
t_half <- tr[pseudotime > pk$pseudotime & fit <= (pk$fit + low$fit) / 2][1, pseudotime]
early <- x$pseudotime < t_half
ccol <- names(x)[startsWith(names(x), "expr_Cxcl10")][1]
check(g, "5F: Cxcl10 is highest in early pseudotime", pk$pseudotime < pt_med && pk$fit > 2 * at_med,
      sprintf("trend peaks at %.1f (pseudotime %.1f) and is %.1f at the median pseudotime (%.1f); before pseudotime %.1f lie %s cells (%.1f%%), %.0f%% of which express Cxcl10, against %.0f%% of the later cells",
              pk$fit, pk$pseudotime, at_med, pt_med, t_half, format(sum(early), big.mark = ","), 100 * mean(early),
              100 * mean(x[[ccol]][early] > 0), 100 * mean(x[[ccol]][!early] > 0)))
by <- x[, .(n_early = sum(pseudotime < t_half), pct_own = 100 * mean(pseudotime < t_half)), by = condition]
by[, share := 100 * n_early / sum(n_early)]
ko <- by[condition %in% c("WTt-KOm", "KOt-KOm")]; wt <- by[!condition %in% c("WTt-KOm", "KOt-KOm")]
check(g, "5G: the WTt-KOm and KOt-KOm groups contain the most cells in that region",
      min(ko$share) > max(wt$share) && min(ko$pct_own) > max(wt$pct_own),
      paste0("share of the early cells / share of the group's own cells that are early: ",
             paste(sprintf("%s %.0f%% / %.1f%%", by[match(conds, condition), condition], by[match(conds, condition), share],
                           by[match(conds, condition), pct_own]), collapse = "; ")))
sparse <- unique(G[n_bin < 100, .(bin_index, n_bin)])
check(g, "5G: note on thin bins (information only)", TRUE,
      if (nrow(sparse)) sprintf("bins %s hold fewer than 100 cells (%s); the curve there rests on very few cells",
                                paste(sparse$bin_index, collapse = ", "), paste(sparse$n_bin, collapse = ", ")) else "no bin with fewer than 100 cells")

out <- rbindlist(checks)
fwrite(out, res("one_axis_checks.csv"))
for (k in seq_len(nrow(out))) cat(sprintf("[%s] %s: %s%s\n", out$result[k], out$group[k], out$check[k],
                                          if (nzchar(out$detail[k])) paste0("\n         ", out$detail[k]) else ""))
n_fail <- sum(out$result == "FAIL")
cat(sprintf("\n%d checks: %d passed, %d failed. Written to %s\n", nrow(out), sum(out$result == "PASS"), n_fail, res("one_axis_checks.csv")))
if (n_fail) quit(status = 1)
