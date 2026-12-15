#!/usr/bin/env Rscript
# Checks of the all-cells stellate-cell tables (stage 16 `pooled`; Supplementary Fig. 6).
#
#   1. Internal consistency: every table against a recomputation from the
#      per-cell table with different code (base R), the map selection against
#      its rule, and - where the mouse-level tables of `analyze` exist - the
#      pooled counts against the sums over mice.
#   2. Agreement with the reference run of 4 Dec 2026
#      (tests/equivalence/reference/stellate_*_20261204.csv).
#   3. What the figure is read as showing (the statements of the legend).
#
# Run after: Rscript scripts/16_stellate_cells.R pooled
# Usage:     Rscript tests/equivalence/test-stage16-pooled.R
# Writes pooled_checks.csv next to the tables; exit status 1 if a check fails.

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "io.R"))
params <- read_params(root); paths <- read_paths(root)
cfg <- params$stellate; cp <- params$figures$stellate$compact
res <- function(...) results_path("16_stellate_cells", ..., root = root, paths = paths)
need <- c("subcluster_states.csv", "genes_by_state.csv", "spp1_by_condition_compartment_group.csv", "state_counts_by_condition.csv",
          "liver_hsc_distance_to_tumor.csv", "map_fovs.csv", "map_regions.csv", "counts_source.txt")
for (f in need) if (!file.exists(res("pooled", f))) stop("Missing ", res("pooled", f), " - run: Rscript scripts/16_stellate_cells.R pooled")
src <- readLines(res("pooled", "counts_source.txt"))[1]
genes <- unique(unlist(cfg$genes))
x <- fread_gz(res("00_input", paste0("cells_markers_", src, ".csv.gz")),
              select = c("cell_key", "l2", "subcluster", "niche", "fov_id", "x_mm", "y_mm", "condition", "nCount", genes))
ST <- fread(res("pooled", "subcluster_states.csv")); GS <- fread(res("pooled", "genes_by_state.csv"))
S1 <- fread(res("pooled", "spp1_by_condition_compartment_group.csv")); AB <- fread(res("pooled", "state_counts_by_condition.csv"))
MF <- fread(res("pooled", "map_fovs.csv")); MR <- fread(res("pooled", "map_regions.csv"))
L <- cfg$state_labels; state_levels <- unlist(L)

checks <- list()
check <- function(group, what, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.table(group = group, check = what,
                                               result = if (is.na(ok)) "SKIPPED" else if (ok) "PASS" else "FAIL", detail = detail)
}
near <- function(a, b, tol = 1e-8) length(a) == length(b) && all(abs(a - b) <= tol * pmax(1, abs(a), abs(b)))
big <- function(n) format(n, big.mark = ",", trim = TRUE)

# ---- 1. internal consistency ----------------------------------------------------
g <- "1 internal"
x[, comp := ifelse(niche %in% unlist(cfg$liver_niches), "Liver", "Tumor")]
mes <- x$l2 == cfg$mesenchymal_label
key <- paste(x$comp, x$subcluster)
a10k <- 1e4 * tapply(x$Acta2[mes], key[mes], sum) / tapply(x$nCount[mes], key[mes], sum)        # Acta2 of each sub-cluster
state_of <- ifelse(startsWith(names(a10k), "Liver"), ifelse(a10k >= cfg$acta2_cut, L$liver_high, L$liver_low),
                   ifelse(a10k >= cfg$acta2_cut, L$tumor_high, L$tumor_low))
names(state_of) <- names(a10k)
check(g, "states of the mesenchymal sub-clusters follow the Acta2 rule",
      nrow(ST) == length(state_of) && identical(unname(state_of[paste(ST$compartment, ST$subcluster)]), ST$state),
      sprintf("%s mesenchymal cells in %d sub-clusters; %s", big(sum(mes)), nrow(ST),
              paste(sprintf("%s %s", state_levels, big(as.integer(table(factor(state_of[key[mes]], state_levels))))), collapse = ", ")))
x[, state := NA_character_]; x[mes, state := state_of[key[mes]]]
m <- as.matrix(x[mes, genes, with = FALSE]); st <- x$state[mes]
cnt <- rowsum(m, st); det <- rowsum((m > 0) * 1, st); tot <- tapply(x$nCount[mes], st, sum); n <- table(st)
ij <- cbind(match(GS$state, rownames(cnt)), match(GS$gene, colnames(cnt)))
check(g, "genes by state = recomputation (counts, level per 10,000, cells with a transcript)",
      nrow(GS) == length(cnt) && all(GS$gene_counts == cnt[ij]) && all(GS$n_cells == as.integer(n[GS$state])) &&
        near(GS$per10k, 1e4 * cnt[ij] / tot[GS$state]) && near(GS$fraction_detected, det[ij] / as.integer(n[GS$state])),
      sprintf("%d genes x %d states", ncol(cnt), nrow(cnt)))
sgrp <- cfg$spp1$source_groups
gm <- setNames(rep(names(sgrp), lengths(sgrp)), unlist(sgrp))
x[, grp := ifelse(is.na(state), gm[l2], state)]
k3 <- paste(x$condition, x$comp, x$grp, sep = "|")
sp_cnt <- tapply(x[[cfg$spp1$gene]], k3, sum); sp_tot <- tapply(x$nCount, k3, sum); sp_n <- table(k3)
k_res <- paste(S1$condition, S1$compartment, S1$group, sep = "|")
sp_share <- sp_cnt / tapply(sp_cnt, sub("\\|[^|]*$", "", names(sp_cnt)), sum)[sub("\\|[^|]*$", "", names(sp_cnt))]
check(g, "Spp1 by condition, compartment and cell group = recomputation",
      !anyNA(x$grp) && setequal(k_res, names(sp_cnt)) && all(S1$gene_counts == sp_cnt[k_res]) && all(S1$n_cells == as.integer(sp_n[k_res])) &&
        near(S1$per10k, 1e4 * sp_cnt[k_res] / sp_tot[k_res]) && near(S1$share_of_compartment_spp1, as.numeric(sp_share[k_res])),
      sprintf("%d rows; %s cells; %s Spp1 transcripts", nrow(S1), big(sum(S1$n_cells)), big(sum(S1$gene_counts))))
check(g, "every cell is counted once; shares add up to 1 in each condition and compartment",
      sum(S1$n_cells) == nrow(x) && near(S1[, sum(share_of_compartment_spp1), by = .(condition, compartment)]$V1, rep(1, uniqueN(S1[, .(condition, compartment)]))))
ab2 <- x[mes == TRUE, .N, by = .(condition, state)]
check(g, "state counts by condition = recomputation", {
  mm <- merge(AB, ab2, by = c("condition", "state")); nrow(mm) == nrow(AB) && all(mm$n_cells == mm$N) &&
    near(mm$pct_of_compartment, 100 * mm$n_cells / mm$compartment_cells) })
# distance of each liver HSC to the nearest tumor-niche cell of its FOV, by direct distances (no nearest-neighbour library)
DS <- fread(res("pooled", "liver_hsc_distance_to_tumor.csv"))
hsc <- x$state %in% c(L$liver_low, L$liver_high)
dd <- x[fov_id %in% unique(x$fov_id[hsc]), {
  q <- which(state %in% c(L$liver_low, L$liver_high)); t <- which(comp == "Tumor")
  if (!length(q)) NULL else if (!length(t)) .(state = state[q], d = NA_real_) else
    .(state = state[q], d = 1000 * vapply(q, function(i) sqrt(min((x_mm[t] - x_mm[i])^2 + (y_mm[t] - y_mm[i])^2)), 0))
}, by = fov_id]
d2 <- dd[, .(n = .N, n_t = sum(!is.na(d)), med = stats::median(d, na.rm = TRUE), within = 100 * mean(d <= 100, na.rm = TRUE)), by = state]
mm <- merge(DS, d2, by = "state")
check(g, "distance of liver HSCs to the nearest tumor-niche cell = recomputation",
      nrow(mm) == nrow(DS) && all(mm$n_cells == mm$n) && all(mm$n_with_tumor_in_fov == mm$n_t) && near(mm$median_dist_um, mm$med, 1e-6) &&
        near(mm$pct_within_100um, mm$within, 1e-6),
      paste(sprintf("%s: median %.0f um (%s cells with tumor-niche cells in their FOV)", DS$state, DS$median_dist_um, big(DS$n_with_tumor_in_fov)), collapse = "; "))
# the map: regions are contiguous blocks of FOVs, and the selection follows its rule
lim <- unlist(params$figures$stellate$spatial$interface_liver_share)
ok_reg <- ok_sel <- TRUE; sel_txt <- character()
for (cc in unique(MF$condition)) {
  f <- MF[condition == cc]
  if (nrow(f) > 1L) {
    d <- as.matrix(stats::dist(f[, .(cx, cy)])); join <- 1.5 * stats::median(apply(d + diag(Inf, nrow(d)), 1L, min))
    same <- outer(f$region, f$region, "==")
    ok_reg <- ok_reg && min(d[!same]) > join &&                                    # no two regions close enough to be joined
      all(vapply(which(table(f$region)[as.character(f$region)] > 1L), function(i) any(d[i, same[i, ] & seq_len(nrow(f)) != i] <= join), TRUE))
  }
  r <- f[, .(interface_fovs = sum(liver_share >= lim[1] & liver_share <= lim[2]), n_cells = sum(n_cells)), by = region]
  top <- r[order(-interface_fovs, -n_cells, region)][1, region]
  fr <- f[region == top]; ms <- do.call(pmin, fr[, state_levels, with = FALSE]); ss <- rowSums(fr[, state_levels, with = FALSE])
  best <- fr[order(-ms, -ss, fov_id)][1, fov_id]
  ok_sel <- ok_sel && identical(unique(f[region_shown == TRUE, region]), top) && identical(f[fov_shown == TRUE, fov_id], best)
  if (cc == cp$condition) sel_txt <- sprintf("%s: region of %d FOVs (%d at the tumor-liver border), FOV %s", cc, nrow(fr), r[region == top, interface_fovs], best)
}
fov_n <- x[, .N, by = fov_id]
check(g, "every FOV belongs to one tissue region; regions are separate blocks of neighbouring FOVs",
      ok_reg && nrow(MF) == nrow(fov_n) && all(MF$n_cells == fov_n$N[match(MF$fov_id, fov_n$fov_id)]),
      sprintf("%d FOVs in %d regions", nrow(MF), nrow(MR)))
check(g, "the region and FOV shown follow the selection rule", ok_sel, sel_txt)
# the pooled counts are the sums over mice of the mouse-level tables, where those exist
f_pb <- res("activation", "pseudobulk_by_mouse_state.csv"); f_s1 <- res("spp1", "spp1_by_mouse_compartment_group.csv")
if (file.exists(f_pb) && file.exists(f_s1)) {
  pb <- fread(f_pb)[, .(n = sum(n_cells), cnt = sum(gene_counts), tot = sum(total_counts)), by = .(state, gene)]
  mm <- merge(GS, pb, by = c("state", "gene"))
  sm <- fread(f_s1)[, .(n = sum(n_cells), cnt = sum(gene_counts)), by = .(condition, compartment, group)]
  m2 <- merge(S1, sm, by = c("condition", "compartment", "group"))
  check(g, "all-cells counts = sums over mice of the mouse-level tables (stage 16 analyze)",
        nrow(mm) == nrow(GS) && all(mm$n_cells == mm$n) && all(mm$gene_counts == mm$cnt) && all(mm$total_counts == mm$tot) &&
          nrow(m2) == nrow(S1) && all(m2$n_cells == m2$n) && all(m2$gene_counts == m2$cnt))
} else check(g, "all-cells counts = sums over mice of the mouse-level tables", NA, "mouse-level tables not found (stage 16 analyze not run here)")

# ---- 2. reference run -----------------------------------------------------------
g <- "2 reference run"
ref <- function(f) fread(file.path(root, "tests", "equivalence", "reference", f))
r1 <- merge(ref("stellate_genes_by_state_20261204.csv"), GS, by = c("state", "gene"), suffixes = c(".ref", ""))
check(g, "genes by state equal the reference", nrow(r1) == nrow(GS) && all(r1$n_cells == r1$n_cells.ref) && all(r1$gene_counts == r1$gene_counts.ref) &&
        near(r1$per10k, r1$per10k.ref) && near(r1$fraction_detected, r1$fraction_detected.ref),
      "if this fails, the per-cell table differs from the one of the reference run")
r2 <- merge(ref("stellate_spp1_by_condition_compartment_group_20261204.csv"), S1, by = c("condition", "compartment", "group"), suffixes = c(".ref", ""))
check(g, "Spp1 table equals the reference", nrow(r2) == nrow(S1) && all(r2$n_cells == r2$n_cells.ref) && all(r2$gene_counts == r2$gene_counts.ref) &&
        near(r2$share_of_compartment_spp1, r2$share_of_compartment_spp1.ref))
rd <- merge(ref("stellate_liver_hsc_distance_20261204.csv"), DS, by = "state", suffixes = c(".ref", ""))
check(g, "distance table equals the reference", nrow(rd) == nrow(DS) && all(rd$n_cells == rd$n_cells.ref) && near(rd$median_dist_um, rd$median_dist_um.ref, 1e-6))
r3 <- ref("stellate_map_selection_20261204.csv")
now <- MF[fov_shown == TRUE, .(condition, region, fov_id)]
check(g, "region and FOV shown equal the reference", nrow(merge(r3, now, by = c("condition", "region", "fov_id"))) == nrow(r3) && nrow(now) == nrow(r3),
      paste(sprintf("%s %s", now$condition, now$fov_id), collapse = "; "))

# ---- 3. what the figure shows -----------------------------------------------------
g <- "3 reading of the figure"
caf_states <- state_levels[3:4]
gs <- GS[gene %in% unlist(cp$dot_genes)]
gs[, grp := ifelse(state %in% caf_states, cp$caf_label, state)]
lv <- gs[, .(level = 1e4 * sum(gene_counts) / sum(total_counts), n = sum(n_cells)), by = .(grp, gene)]
top_of <- lv[, .(top = grp[which.max(level)], ratio = max(level) / sort(level, decreasing = TRUE)[2]), by = gene]
want <- c(Hgf = "qHSC", Ngfr = "qHSC", Rgs5 = "qHSC", Cxcl12 = "qHSC", Acta2 = "aHSC", Tagln = "aHSC",
          Col1a1 = cp$caf_label, Col1a2 = cp$caf_label, Timp1 = cp$caf_label)
want <- want[names(want) %in% top_of$gene]
check(g, "B: identity genes are highest in qHSC, Acta2 and Tagln in aHSC, collagen genes and Timp1 in CAF",
      all(top_of$top[match(names(want), top_of$gene)] == want),
      paste(sprintf("%s %s (%.1fx the next group)", top_of$gene, top_of$top, top_of$ratio), collapse = "; "))
s <- S1[condition == cp$condition]
s[, grp := ifelse(group %in% caf_states, cp$caf_label, group)]
s <- s[, .(n_cells = sum(n_cells), spp1 = sum(gene_counts), tot = sum(total_counts)), by = .(compartment, grp)]
s[, `:=`(per10k = 1e4 * spp1 / tot, share = spp1 / sum(spp1)), by = compartment]
v <- function(comp, grp_, col) s[compartment == comp & grp == grp_][[col]]
check(g, "C: Spp1 per cell: qHSC lowest; aHSC far below cholangiocytes; CAF and macrophages below tumor cells",
      v("Liver", "qHSC", "per10k") < v("Liver", "aHSC", "per10k") && v("Liver", "aHSC", "per10k") < 0.25 * v("Liver", "Cholangiocytes", "per10k") &&
        v("Tumor", cp$caf_label, "per10k") < v("Tumor", "Tumor cells", "per10k") && v("Tumor", "Macrophages", "per10k") < v("Tumor", "Tumor cells", "per10k"),
      sprintf("%s, per 10,000 transcripts: metastases, tumor cells %.0f, macrophages %.0f, CAF %.0f; adjacent liver, cholangiocytes %.0f, aHSC %.0f, qHSC %.0f",
              cp$condition, v("Tumor", "Tumor cells", "per10k"), v("Tumor", "Macrophages", "per10k"), v("Tumor", cp$caf_label, "per10k"),
              v("Liver", "Cholangiocytes", "per10k"), v("Liver", "aHSC", "per10k"), v("Liver", "qHSC", "per10k")))
check(g, "D: tumor cells carry most Spp1 transcripts in metastases, cholangiocytes in adjacent liver; CAF and HSC shares are small",
      s[compartment == "Tumor"][which.max(share), grp] == "Tumor cells" && s[compartment == "Liver"][which.max(share), grp] == "Cholangiocytes" &&
        v("Tumor", cp$caf_label, "share") < 0.05 && v("Liver", "aHSC", "share") + v("Liver", "qHSC", "share") < 0.10,
      sprintf("%s, share of Spp1 transcripts: metastases, tumor cells %.1f%%, macrophages %.1f%%, CAF %.1f%%; adjacent liver, cholangiocytes %.1f%%, tumor cells %.1f%%, aHSC %.1f%%, qHSC %.2f%%",
              cp$condition, 100 * v("Tumor", "Tumor cells", "share"), 100 * v("Tumor", "Macrophages", "share"), 100 * v("Tumor", cp$caf_label, "share"),
              100 * v("Liver", "Cholangiocytes", "share"), 100 * v("Liver", "Tumor cells", "share"), 100 * v("Liver", "aHSC", "share"), 100 * v("Liver", "qHSC", "share")))
check(g, "A: activated HSCs lie closer to the tumor than quiescent HSCs",
      DS[state == L$liver_high, median_dist_um] < DS[state == L$liver_low, median_dist_um],
      sprintf("median distance to the nearest tumor-niche cell: aHSC %.0f um, qHSC %.0f um; within 100 um: %.0f%% and %.0f%%",
              DS[state == L$liver_high, median_dist_um], DS[state == L$liver_low, median_dist_um],
              DS[state == L$liver_high, pct_within_100um], DS[state == L$liver_low, pct_within_100um]))
check(g, "cells behind panels C and D (information only)", TRUE,
      sprintf("%s: %s", cp$condition, paste(sprintf("%s %s", c("tumor cells", "macrophages", "CAF", "cholangiocytes", "aHSC", "qHSC"),
              big(c(v("Tumor", "Tumor cells", "n_cells"), v("Tumor", "Macrophages", "n_cells"), v("Tumor", cp$caf_label, "n_cells"),
                    v("Liver", "Cholangiocytes", "n_cells"), v("Liver", "aHSC", "n_cells"), v("Liver", "qHSC", "n_cells")))), collapse = ", ")))

out <- rbindlist(checks)
fwrite(out, res("pooled", "pooled_checks.csv"))
for (k in seq_len(nrow(out))) cat(sprintf("[%s] %s: %s%s\n", out$result[k], out$group[k], out$check[k],
                                          if (nzchar(out$detail[k])) paste0("\n         ", out$detail[k]) else ""))
n_fail <- sum(out$result == "FAIL")
cat(sprintf("\n%d checks: %d passed, %d failed, %d skipped. Written to %s\n", nrow(out), sum(out$result == "PASS"), n_fail,
            sum(out$result == "SKIPPED"), res("pooled", "pooled_checks.csv")))
if (n_fail) quit(status = 1)
