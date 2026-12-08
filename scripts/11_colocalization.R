#!/usr/bin/env Rscript
# Stage 11 - cell-type co-localization.
#
# The manuscript panels (Fig. 6D, 7G) come from mode `pooled` (all cells of a
# niche together). The modes `condition`, `niche` and `radius`, which also run
# by default, are mouse-level (every tissue piece taken as one animal) and are
# NOT USED IN THE MANUSCRIPT (docs/ANALYSIS_NOTES.md, note 1).
#
#   condition  Five prespecified cell-type pairs in all tumor-object cells.
#              Graphs are built inside each physical FOV (20/30/40 um radius,
#              kNN6 <= 40 um). FOV edge counts are summed per mouse, giving
#              log2((obs + 0.5)/(exp + 0.5)). Nulls: labels exchangeable within
#              FOV, or within FOV x tumor/normal area. 999 permutations
#              (primary 40-um graph). Condition effects: mouse-level 2 x 2 OLS
#              (BH across the five pairs per term), leave-one-mouse-out refits,
#              and a condition-stratified mouse bootstrap.
#              -> figures/figS_coloc_niches.R (legacy Integrated/15)
#   niche      All cell-type pairs within each tumor niche T1-T8 per mouse,
#              with graphs built inside each niche-FOV (30/40/50 um, kNN6).
#              Mouse-averaged heatmap values, exploratory per-niche Wilcoxon
#              tests, niche contrasts vs T1 and T7 vs T6, and the five
#              prespecified T6/T7 pairs.
#              -> fig6.R D_mouse, fig7.R G_mouse, figS_coloc_niches.R, figS_coloc_radius.R (legacy Integrated/16)
#   radius     Radius sensitivity (figS_coloc_radius.R) from the niche results: agreement of
#              matched mouse estimates at 30/50 vs 40 um, and the five T6/T7
#              pairs tested at each radius (Wilcoxon vs 0, BH within niche x
#              radius). Runs after `niche`; moved here from the legacy
#              figure script so that figures/ does no statistics.
#
#   pooled     All cell-type pairs within each tumor niche T1-T8 with ALL cells
#              of the niche taken together (authors' decision of 4 Dec 2026:
#              the tissue pieces cannot be assigned to mice, so no mouse-level
#              analysis). Graphs are built inside each field (30/40/50 um), edge
#              counts are summed over all fields that contain the niche, and
#              labels are permuted within field. Per pair: log2(observed /
#              expected), permutation z and empirical p (BH over the pairs of a
#              niche), the same per sample (condition), and how many fields
#              agree in sign. Two nulls on the 40-um graph: all labels shuffled
#              (permutation_*), and the null of the submitted analysis, in
#              which the cells of an index type stay in place and the other
#              labels are shuffled (index_fixed_*; pairs of two different cell
#              types, mean of the two directions; the z of the figure panels).
#              Run and checked by run_pooled_colocalization.sh.
#              The cell, not the animal, is the unit: p values
#              describe the arrangement of cells in this tissue, not
#              reproducibility across animals. Uses no mouse assignment.
#              -> Fig. 6D, 7G (pooled versions)
#
# Ported from Rscripts/cell_colocalization_replicate_aware.R and
# cell_colocalization_niche_replicate_aware.R (R1 revision). Seeds, cell
# ordering and random-number use are unchanged, so results reproduce exactly.
# Plotting moved to figures/.
#
# Usage:
#   Rscript scripts/11_colocalization.R            # all analyses
#   Rscript scripts/11_colocalization.R condition
#   Rscript scripts/11_colocalization.R niche      # also runs radius
#   Rscript scripts/11_colocalization.R radius     # radius sensitivity only (fast)
#   Rscript scripts/11_colocalization.R pooled     # all cells of each niche; not part of the default run
# Per-mouse checkpoints make interrupted runs resumable.

suppressPackageStartupMessages({
  library(data.table)
  library(dbscan)
})

args <- commandArgs(trailingOnly = TRUE)
which_runs <- if (length(args)) intersect(args, c("condition", "niche", "radius", "pooled")) else c("condition", "niche")
if (!length(which_runs)) stop("Argument must be 'condition', 'niche', 'radius', 'pooled', or empty for condition + niche")
if ("niche" %in% which_runs) which_runs <- union(which_runs, "radius")

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "spatial_graph.R", "colocalization.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$colocalization
cond_levels <- unlist(params$study$conditions)
PSEUDO <- cfg$pseudocount_edges
N_PERM <- as.integer(cfg$n_perm)

if (any(c("condition", "niche", "pooled") %in% which_runs)) {
  md <- cached_metadata(cfg$input, cols = unlist(cfg$columns), root = root, paths = paths)
  cells <- prepare_coloc_cells(md, read_fov_map(root, cond_levels), cfg$columns)
  rm(md); invisible(gc())

  # Cell-type coding: base sort(), as in the legacy scripts (locale collation).
  CELLTYPE_LEVELS <- sort(unique(cells$cell_type))
  K <- length(CELLTYPE_LEVELS)
  cells[, cell_type_code := match(cell_type, CELLTYPE_LEVELS)]
  MOUSE_IDS <- sort(unique(cells$mouse_id))
  TARGETS <- target_pair_table(cfg$target_pairs, CELLTYPE_LEVELS)
}

with_checkpoint <- function(dir, mouse_id, fun) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ck <- file.path(dir, paste0(gsub("[^A-Za-z0-9_-]", "_", mouse_id), ".rds"))
  if (file.exists(ck)) { message("  checkpoint: ", mouse_id); return(readRDS(ck)) }
  message("  analyzing: ", mouse_id)
  ans <- fun(mouse_id)
  tmp <- paste0(ck, ".partial")
  saveRDS(ans, tmp, compress = FALSE)
  if (!file.rename(tmp, ck)) stop("Could not finalize checkpoint: ", ck)
  ans
}

id_row <- function(x, mouse_id) data.table(
  mouse_id = mouse_id, condition = as.character(unique(x$condition)), tissue_id = unique(x$tissue_id))

# ===========================================================================
# A. Condition-level analysis of the five target pairs
# ===========================================================================
run_condition <- function() {
  cc <- cfg$condition
  specs <- graph_specs(cc$graphs)
  nulls <- unlist(cc$null_models)
  out_dir <- dirname(results_path("11_colocalization", "condition", "x", root = root, paths = paths))
  out <- function(f) file.path(out_dir, f)
  pair_out <- TARGETS[, .(pair_id, cell_type_A, cell_type_B)]
  n_pairs <- nrow(TARGETS)

  fwrite(cells[, .(condition = unique(as.character(condition)), tissue_id = unique(tissue_id),
                   slide_id = unique(slide_id), tumor_spp1 = as.character(unique(tumor_spp1)),
                   host_spp1 = as.character(unique(host_spp1)), n_cells = .N, n_fovs = uniqueN(fov_id),
                   n_niches = uniqueN(niche_id), n_cell_types = uniqueN(cell_type)),
               by = mouse_id][order(match(condition, cond_levels), tissue_id)], out("sample_manifest.csv"))

  analyze_mouse <- function(mid) {
    mouse_id <- mid
    m <- cells[cells$mouse_id == mid]
    fov_ids <- sort(unique(m$fov_id))
    fovs <- setNames(vector("list", length(fov_ids)), fov_ids)
    qc <- list()
    for (f in fov_ids) {
      x <- m[fov_id == f]
      setorder(x, cell_key)
      xy <- as.matrix(x[, .(x_um, y_um)])
      g <- setNames(lapply(specs, function(s) build_graph(xy, s)), vapply(specs, `[[`, "", "name"))
      for (s in specs) qc[[length(qc) + 1L]] <- cbind(id_row(x, mouse_id), fov_id = f, fov = unique(x$fov),
                                                    graph_qc(g[[s$name]], nrow(x), xy, s$name))
      fovs[[f]] <- list(data = x, graphs = g)
    }
    fov_rows <- list(); mouse_rows <- list()
    for (s in specs) for (null_name in nulls) {
      obs_m <- exp_m <- rep(0, n_pairs); nA_m <- nB_m <- both <- rep(0L, n_pairs)
      for (f in fov_ids) {
        x <- fovs[[f]]$data; e <- fovs[[f]]$graphs[[s$name]]; lab <- x$cell_type_code
        obs <- observed_pair_counts(lab, e, TARGETS, K)
        ex <- expected_pair_counts(lab, null_strata(x, null_name), e, TARGETS)
        nA <- vapply(TARGETS$A_code, function(z) sum(lab == z), integer(1))
        nB <- vapply(TARGETS$B_code, function(z) sum(lab == z), integer(1))
        obs_m <- obs_m + obs; exp_m <- exp_m + ex; nA_m <- nA_m + nA; nB_m <- nB_m + nB
        both <- both + as.integer(nA > 0L & nB > 0L)
        fov_rows[[length(fov_rows) + 1L]] <- cbind(
          id_row(x, mouse_id), fov_id = f, fov = unique(x$fov), graph = s$name, null_model = null_name, pair_out,
          data.table(nA = nA, nB = nB, observed_edges = obs, expected_edges = ex,
                     log2_enrichment = log2((obs + PSEUDO) / (ex + PSEUDO))))
      }
      estimable <- nA_m >= cc$min_cells_per_type_per_mouse & nB_m >= cc$min_cells_per_type_per_mouse &
        both >= cc$min_fovs_with_both_types
      row <- cbind(id_row(m, mouse_id), tumor_spp1 = as.character(unique(m$tumor_spp1)),
                   host_spp1 = as.character(unique(m$host_spp1)), graph = s$name, null_model = null_name, pair_out,
                   data.table(nA = nA_m, nB = nB_m, n_fovs_with_both = both, observed_edges = obs_m,
                              expected_edges_analytic = exp_m,
                              log2_enrichment = ifelse(estimable, log2((obs_m + PSEUDO) / (exp_m + PSEUDO)), NA_real_),
                              estimable = estimable, expected_edges_permutation = NA_real_,
                              permutation_sd = NA_real_, permutation_z = NA_real_, permutation_p_empirical = NA_real_))
      if (s$name == cc$primary_graph) {
        perm <- matrix(0, nrow = N_PERM, ncol = n_pairs)
        set.seed(cc$seed + match(mouse_id, MOUSE_IDS) * 100L + match(null_name, nulls))
        for (p in seq_len(N_PERM)) {
          tot <- rep(0, n_pairs)
          for (f in fov_ids) {
            x <- fovs[[f]]$data
            tot <- tot + observed_pair_counts(permute_within_strata(x$cell_type_code, null_strata(x, null_name)),
                                              fovs[[f]]$graphs[[s$name]], TARGETS, K)
          }
          perm[p, ] <- tot
        }
        mu <- colMeans(perm); sdv <- apply(perm, 2, stats::sd)
        row[, `:=`(expected_edges_permutation = mu, permutation_sd = sdv,
                   permutation_z = ifelse(sdv > 0, (obs_m - mu) / sdv, NA_real_),
                   permutation_p_empirical = empirical_p(perm, obs_m))]
      }
      mouse_rows[[length(mouse_rows) + 1L]] <- row
    }
    list(mouse = rbindlist(mouse_rows, fill = TRUE), fov = rbindlist(fov_rows, fill = TRUE),
         qc = rbindlist(qc, fill = TRUE))
  }

  message("Condition-level co-localization: ", length(MOUSE_IDS), " mice")
  workers <- as.integer(if (is.null(cc$workers)) 1L else cc$workers)
  ck_dir <- out("checkpoints")
  res <- if (workers > 1L) {
    future::plan(future::multisession, workers = workers)
    on.exit(future::plan(future::sequential), add = TRUE)
    future.apply::future_lapply(MOUSE_IDS, function(id) with_checkpoint(ck_dir, id, analyze_mouse), future.seed = TRUE)
  } else lapply(MOUSE_IDS, function(id) with_checkpoint(ck_dir, id, analyze_mouse))

  mouse_res <- rbindlist(lapply(res, `[[`, "mouse"), fill = TRUE)
  fov_res <- rbindlist(lapply(res, `[[`, "fov"), fill = TRUE)
  qc_res <- rbindlist(lapply(res, `[[`, "qc"), fill = TRUE)
  mouse_res[, permutation_q_BH := p.adjust(permutation_p_empirical, method = "BH"), by = .(mouse_id, graph, null_model)]
  fwrite(qc_res, out("graph_qc_by_fov.csv"))
  fwrite(fov_res, out("targeted_colocalization_by_fov.csv"))
  fwrite(mouse_res, out("targeted_colocalization_by_mouse.csv"))

  coefs <- mouse_res[null_model %in% nulls, fit_factorial_enrichment(.SD),
                     by = .(graph, null_model, pair_id, cell_type_A, cell_type_B)]
  if (nrow(coefs)) coefs[, q_value_BH := p.adjust(p_value, method = "BH"), by = .(graph, null_model, term)]
  fwrite(coefs, out("factorial_model_coefficients.csv"))

  loo_in <- mouse_res[graph == cc$primary_graph & null_model %in% nulls & estimable == TRUE & is.finite(log2_enrichment)]
  loo <- rbindlist(lapply(unique(loo_in$null_model), function(nm) rbindlist(lapply(unique(loo_in$pair_id), function(pr) {
    x <- loo_in[null_model == nm & pair_id == pr]
    rbindlist(lapply(x$mouse_id, function(om) {
      fit <- fit_factorial_enrichment(x[mouse_id != om])
      if (!is.null(fit)) fit[, `:=`(graph = cc$primary_graph, null_model = nm, pair_id = pr, omitted_mouse_id = om)]
      fit
    }), fill = TRUE)
  }), fill = TRUE)), fill = TRUE)
  fwrite(loo, out("leave_one_mouse_out_coefficients.csv"))
  full <- coefs[graph == cc$primary_graph, .(graph, null_model, pair_id, term, full_estimate = estimate)]
  loo_sum <- merge(loo, full, by = c("graph", "null_model", "pair_id", "term"), all.x = TRUE)[, .(
    n_refits = .N, full_estimate = unique(full_estimate),
    min_loo_estimate = min(estimate), max_loo_estimate = max(estimate),
    proportion_same_sign = mean(sign(estimate) == sign(unique(full_estimate))),
    min_loo_p = min(p_value), max_loo_p = max(p_value)
  ), by = .(graph, null_model, pair_id, term)]
  fwrite(loo_sum, out("leave_one_mouse_out_summary.csv"))

  # Condition-stratified mouse bootstrap (group sizes preserved).
  boot_contrasts <- function(x, n_boot, seed) {
    groups <- c("WTt-WTm", "KOt-WTm", "WTt-KOm", "KOt-KOm")
    if (!all(groups %in% x$condition)) return(NULL)
    vals <- split(x$log2_enrichment, x$condition)
    from_means <- function(z) c(
      tumor_effect_host_WT = unname(z["KOt-WTm"] - z["WTt-WTm"]),
      tumor_effect_host_KO = unname(z["KOt-KOm"] - z["WTt-KOm"]),
      host_effect_tumor_WT = unname(z["WTt-KOm"] - z["WTt-WTm"]),
      host_effect_tumor_KO = unname(z["KOt-KOm"] - z["KOt-WTm"]),
      interaction = unname(z["KOt-KOm"] - z["KOt-WTm"] - z["WTt-KOm"] + z["WTt-WTm"]))
    point <- from_means(vapply(groups, function(g) mean(vals[[g]]), numeric(1)))
    set.seed(seed)
    boot <- replicate(n_boot, from_means(vapply(groups, function(g)
      mean(sample(vals[[g]], length(vals[[g]]), replace = TRUE)), numeric(1))))
    data.table(contrast = names(point), estimate = as.numeric(point),
               bootstrap_median = apply(boot, 1, stats::median),
               bootstrap_conf_low = apply(boot, 1, stats::quantile, probs = 0.025),
               bootstrap_conf_high = apply(boot, 1, stats::quantile, probs = 0.975),
               n_boot = n_boot, n_mice = nrow(x))
  }
  b_in <- mouse_res[graph == cc$primary_graph & estimable == TRUE & is.finite(log2_enrichment)]
  b_rows <- list(); bi <- 0L
  for (nm in unique(b_in$null_model)) for (pr in unique(b_in$pair_id)) {
    bi <- bi + 1L
    ans <- boot_contrasts(b_in[null_model == nm & pair_id == pr], cc$n_boot, cc$seed + 10000L + bi)
    if (!is.null(ans)) b_rows[[length(b_rows) + 1L]] <- ans[, `:=`(graph = cc$primary_graph, null_model = nm, pair_id = pr)]
  }
  fwrite(rbindlist(b_rows, fill = TRUE), out("mouse_bootstrap_contrasts.csv"))

  fwrite(mouse_res[estimable == TRUE, .(
    n_mice = .N, mean_log2_enrichment = mean(log2_enrichment, na.rm = TRUE),
    sd_log2_enrichment = stats::sd(log2_enrichment, na.rm = TRUE),
    median_log2_enrichment = stats::median(log2_enrichment, na.rm = TRUE)
  ), by = .(graph, null_model, pair_id, cell_type_A, cell_type_B, condition)], out("condition_summaries.csv"))

  # Representative FOV: closest to its mouse's effect, never the maximum.
  rep_fov <- merge(fov_res, mouse_res[, .(mouse_id, graph, null_model, pair_id,
                                          mouse_log2_enrichment = log2_enrichment, estimable)],
                   by = c("mouse_id", "graph", "null_model", "pair_id")
                   )[estimable == TRUE & is.finite(log2_enrichment) & is.finite(mouse_log2_enrichment)]
  rep_fov[, distance_from_mouse_effect := abs(log2_enrichment - mouse_log2_enrichment)]
  setorder(rep_fov, mouse_id, graph, null_model, pair_id, distance_from_mouse_effect, -nA, -nB)
  fwrite(rep_fov[, .SD[1], by = .(mouse_id, graph, null_model, pair_id)], out("representative_fovs.csv"))
  message("Condition-level analysis written to ", out_dir)
}

# ===========================================================================
# B. Niche-level analysis of all cell-type pairs
# ===========================================================================
run_niche <- function() {
  nc <- cfg$niche
  specs <- graph_specs(nc$graphs)
  niches <- unlist(nc$niches)
  PAIRS <- all_pair_table(CELLTYPE_LEVELS)
  out_dir <- dirname(results_path("11_colocalization", "niche", "x", root = root, paths = paths))
  out <- function(f) file.path(out_dir, f)
  if (!all(niches %in% unique(cells$niche_id))) stop("Not all niche labels are present")

  analyze_mouse <- function(mid) {
    mouse_id <- mid
    mdt <- cells[cells$mouse_id == mid]
    pos <- match(mouse_id, MOUSE_IDS)
    rows <- list(); qc <- list()
    for (niche in niches) {
      ndt <- mdt[niche_id == niche]
      if (!nrow(ndt)) next
      fov_ids <- sort(unique(ndt$fov_id))
      fovs <- setNames(vector("list", length(fov_ids)), fov_ids)
      for (f in fov_ids) {
        x <- copy(ndt[fov_id == f])
        setorder(x, cell_key)
        xy <- as.matrix(x[, .(x_um, y_um)])
        g <- setNames(lapply(specs, function(s) build_graph(xy, s)), vapply(specs, `[[`, "", "name"))
        for (s in specs) {
          e <- g[[s$name]]
          deg <- if (nrow(e)) tabulate(c(e$i, e$j), nbins = nrow(xy)) else integer(nrow(xy))
          qc[[length(qc) + 1L]] <- cbind(id_row(x, mouse_id), niche_id = niche, fov_id = f, fov = unique(x$fov),
                                         graph = s$name, n_cells = nrow(xy), n_edges = nrow(e),
                                         mean_degree = mean(deg), median_degree = median(deg),
                                         n_isolated = sum(deg == 0L))
        }
        fovs[[f]] <- list(labels = x$cell_type_code, graphs = g)
      }
      tot <- tabulate(ndt$cell_type_code, nbins = K)
      nA <- tot[PAIRS$A_code]; nB <- tot[PAIRS$B_code]
      both <- vapply(seq_len(nrow(PAIRS)), function(k) {
        A <- PAIRS$A_code[k]; B <- PAIRS$B_code[k]
        sum(vapply(fovs, function(z) if (A == B) sum(z$labels == A) >= 2L else any(z$labels == A) && any(z$labels == B),
                   logical(1)))
      }, integer(1))
      niche_ok <- nrow(ndt) >= nc$min_niche_cells_per_mouse && length(fov_ids) >= nc$min_niche_fovs_per_mouse
      pair_ok <- niche_ok & nA >= nc$min_cells_per_type_per_mouse_niche & nB >= nc$min_cells_per_type_per_mouse_niche &
        both >= nc$min_fovs_with_both_types
      for (s in specs) {
        obs <- ex <- rep(0, nrow(PAIRS))
        for (f in fov_ids) {
          lab <- fovs[[f]]$labels; e <- fovs[[f]]$graphs[[s$name]]
          obs <- obs + observed_pair_counts(lab, e, PAIRS, K)
          ex <- ex + expected_all_pairs(lab, nrow(e), PAIRS, K)
        }
        pm <- psd <- pz <- pp <- rep(NA_real_, nrow(PAIRS))
        if (s$name == nc$primary_graph && niche_ok) {
          perm <- matrix(0, nrow = N_PERM, ncol = nrow(PAIRS))
          set.seed(nc$seed + 1000L * pos + match(niche, niches))
          for (p in seq_len(N_PERM)) {
            t <- rep(0, nrow(PAIRS))
            for (f in fov_ids) {
              lab <- fovs[[f]]$labels
              shuffled <- if (length(lab) > 1L) sample(lab, replace = FALSE) else lab
              t <- t + observed_pair_counts(shuffled, fovs[[f]]$graphs[[s$name]], PAIRS, K)
            }
            perm[p, ] <- t
          }
          pm <- colMeans(perm); psd <- apply(perm, 2L, stats::sd)
          pz <- ifelse(psd > 0, (obs - pm) / psd, NA_real_)
          pp <- empirical_p(perm, obs)
        }
        rows[[length(rows) + 1L]] <- cbind(
          id_row(mdt, mouse_id), tumor_spp1 = as.character(unique(mdt$tumor_spp1)),
          host_spp1 = as.character(unique(mdt$host_spp1)), niche_id = niche, graph = s$name,
          niche_cells = nrow(ndt), n_fovs_with_niche = length(fov_ids),
          PAIRS[, .(pair_id, cell_type_A, cell_type_B)],
          data.table(nA = nA, nB = nB, n_fovs_with_both = both, observed_edges = obs, expected_edges_analytic = ex,
                     log2_enrichment = ifelse(pair_ok, log2((obs + PSEUDO) / (ex + PSEUDO)), NA_real_),
                     estimable = pair_ok, expected_edges_permutation = pm, permutation_sd = psd,
                     permutation_z = ifelse(pair_ok, pz, NA_real_),
                     permutation_p_empirical = ifelse(pair_ok, pp, NA_real_)))
      }
    }
    list(results = rbindlist(rows, fill = TRUE), qc = rbindlist(qc, fill = TRUE))
  }

  message("Niche-level co-localization: ", length(MOUSE_IDS), " mice x ", length(niches), " niches")
  res <- lapply(MOUSE_IDS, function(id) with_checkpoint(out("checkpoints"), id, analyze_mouse))
  mr <- rbindlist(lapply(res, `[[`, "results"), fill = TRUE)
  mr[, permutation_q_BH_within_mouse_niche := p.adjust(permutation_p_empirical, method = "BH"),
     by = .(mouse_id, niche_id, graph)]
  fwrite(mr, out("mouse_niche_colocalization_all_pairs.csv"))
  fwrite(rbindlist(lapply(res, `[[`, "qc"), fill = TRUE), out("graph_qc_by_mouse_niche_fov.csv"))

  prim <- mr[graph == nc$primary_graph]
  safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  summ <- prim[estimable == TRUE, .(
    n_mice = uniqueN(mouse_id),
    mean_mouse_log2_enrichment = safe_mean(log2_enrichment),
    sd_mouse_log2_enrichment = stats::sd(log2_enrichment, na.rm = TRUE),
    mean_mouse_permutation_z = safe_mean(permutation_z),
    median_mouse_log2_enrichment = stats::median(log2_enrichment, na.rm = TRUE)
  ), by = .(niche_id, pair_id, cell_type_A, cell_type_B)]
  summ[n_mice < nc$min_mice_per_heatmap_pair,
       c("mean_mouse_log2_enrichment", "mean_mouse_permutation_z", "median_mouse_log2_enrichment") := NA_real_]
  fwrite(summ, out("niche_colocalization_mouse_summary.csv"))

  tests <- prim[estimable == TRUE, {
    v <- log2_enrichment[is.finite(log2_enrichment)]
    .(n_mice = length(v), mean_mouse_log2_enrichment = mean(v), median_mouse_log2_enrichment = median(v),
      n_positive_mice = sum(v > 0), n_negative_mice = sum(v < 0), p_value_mouse_wilcoxon = wilcox_vs_zero(v))
  }, by = .(niche_id, pair_id, cell_type_A, cell_type_B)]
  tests[, q_value_BH_within_niche := p.adjust(p_value_mouse_wilcoxon, method = "BH"), by = niche_id]
  fwrite(tests, out("niche_pair_mouse_level_tests.csv"))

  # Heatmap matrices (symmetric; plotting is done in figures/)
  hm_dir <- file.path(out_dir, "heatmap_matrices")
  dir.create(hm_dir, showWarnings = FALSE)
  for (niche in niches) for (val in c("mean_mouse_log2_enrichment", "mean_mouse_permutation_z")) {
    mat <- matrix(NA_real_, K, K, dimnames = list(CELLTYPE_LEVELS, CELLTYPE_LEVELS))
    x <- summ[niche_id == niche]
    if (nrow(x)) {
      i <- match(x$cell_type_A, CELLTYPE_LEVELS); j <- match(x$cell_type_B, CELLTYPE_LEVELS)
      mat[cbind(i, j)] <- x[[val]]; mat[cbind(j, i)] <- x[[val]]
    }
    write.csv(mat, file.path(hm_dir, paste0(niche, "_", val, ".csv")))
  }
  wide <- dcast(summ[n_mice >= nc$min_mice_per_heatmap_pair], pair_id ~ niche_id, value.var = "mean_mouse_log2_enrichment")
  avail <- intersect(niches, names(wide))
  write.csv(stats::cor(as.matrix(wide[, ..avail]), use = "pairwise.complete.obs"),
            out("niche_colocalization_correlation.csv"))

  compare <- function(ref, alt) {
    r <- prim[niche_id == ref & estimable, .(mouse_id, pair_id, cell_type_A, cell_type_B, reference_value = log2_enrichment)]
    a <- prim[niche_id == alt & estimable, .(mouse_id, pair_id, contrast_value = log2_enrichment)]
    j <- merge(r, a, by = c("mouse_id", "pair_id"))
    if (!nrow(j)) return(data.table())
    j[, difference := contrast_value - reference_value]
    j[, {
      v <- difference[is.finite(difference)]
      .(reference_niche = ref, contrast_niche = alt, n_paired_mice = length(v),
        mean_difference = if (length(v)) mean(v) else NA_real_,
        median_difference = if (length(v)) median(v) else NA_real_,
        p_value_paired_wilcoxon = wilcox_vs_zero(v))
    }, by = .(pair_id, cell_type_A, cell_type_B)]
  }
  vs_t1 <- rbindlist(lapply(setdiff(niches, "T1"), function(n) compare("T1", n)), fill = TRUE)
  if (nrow(vs_t1)) vs_t1[, q_value_BH := p.adjust(p_value_paired_wilcoxon, method = "BH"), by = contrast_niche]
  fwrite(vs_t1, out("niche_pair_differences_vs_T1.csv"))
  t7_t6 <- compare("T6", "T7")
  if (nrow(t7_t6)) t7_t6[, q_value_BH := p.adjust(p_value_paired_wilcoxon, method = "BH")]
  fwrite(t7_t6, out("niche_pair_differences_T7_vs_T6.csv"))

  tl <- copy(TARGETS)[, code := pair_code(A_code, B_code, K)]
  tl <- merge(tl[, .(target_pair = pair_id, code)], PAIRS[, .(code = pair_code, pair_id)], by = "code")
  tgt <- merge(prim, tl[, .(target_pair, pair_id)], by = "pair_id")[niche_id %in% c("T6", "T7")]
  fwrite(tgt, out("T6_T7_target_pairs_by_mouse.csv"))
  tgt_tests <- tgt[estimable == TRUE, {
    v <- log2_enrichment[is.finite(log2_enrichment)]
    .(n_mice = length(v), mean_mouse_log2_enrichment = mean(v), median_mouse_log2_enrichment = median(v),
      n_positive_mice = sum(v > 0), n_negative_mice = sum(v < 0), p_value_mouse_wilcoxon = wilcox_vs_zero(v))
  }, by = .(niche_id, target_pair)]
  tgt_tests[, q_value_BH_within_niche := p.adjust(p_value_mouse_wilcoxon, method = "BH"), by = niche_id]
  fwrite(tgt_tests, out("T6_T7_target_pair_mouse_level_tests.csv"))
  paired <- dcast(tgt[estimable == TRUE, .(mouse_id, niche_id, target_pair, log2_enrichment)],
                  mouse_id + target_pair ~ niche_id, value.var = "log2_enrichment")
  paired_sum <- if (all(c("T6", "T7") %in% names(paired))) {
    ps <- paired[is.finite(T6) & is.finite(T7)][, {
      d <- T7 - T6
      .(n_paired_mice = .N, mean_T6 = mean(T6), mean_T7 = mean(T7), mean_T7_minus_T6 = mean(d),
        p_value_paired_wilcoxon = wilcox_vs_zero(d))
    }, by = target_pair]
    ps[, q_value_BH := p.adjust(p_value_paired_wilcoxon, method = "BH")]
  } else data.table()
  fwrite(paired_sum, out("T6_T7_target_pair_paired_tests.csv"))
  message("Niche-level analysis written to ", out_dir)
}

# ===========================================================================
# D. Pooled niche analysis: all cells of a niche taken together
# ===========================================================================
run_pooled <- function() {
  pc <- cfg$pooled
  specs <- graph_specs(pc$graphs)
  niches <- unlist(cfg$niche$niches)
  out_dir <- dirname(results_path("11_colocalization", "pooled", "x", root = root, paths = paths))
  out <- function(f) file.path(out_dir, f)
  # cell types in a fixed order on every platform (the mouse-level modes keep the legacy locale order)
  LV <- unique(cells$cell_type); LV <- LV[order(tolower(LV), LV, method = "radix")]
  KP <- length(LV)
  PAIRS <- all_pair_table(LV)
  n_pairs <- nrow(PAIRS)
  log2e <- function(o, e) log2((o + PSEUDO) / (e + PSEUDO))

  res <- list(); by_sample <- list(); niche_info <- list()
  for (niche in niches) {
    ndt <- cells[niche_id == niche]
    ndt[, code := match(cell_type, LV)]
    setorder(ndt, fov_id, cell_key)
    fov_ids <- unique(ndt$fov_id)
    idx_by_fov <- split(seq_len(nrow(ndt)), factor(ndt$fov_id, levels = fov_ids))
    sample_of_fov <- ndt[, .(SampleID = SampleID[1]), by = fov_id][match(fov_ids, fov_id), SampleID]
    lab <- ndt$code
    nA_f <- nB_f <- matrix(0L, length(fov_ids), n_pairs)
    for (k in seq_along(fov_ids)) {
      tot <- tabulate(lab[idx_by_fov[[k]]], nbins = KP)
      nA_f[k, ] <- tot[PAIRS$A_code]; nB_f[k, ] <- tot[PAIRS$B_code]
    }
    both_f <- (nA_f > 0L & nB_f > 0L & PAIRS$A_code[col(nA_f)] != PAIRS$B_code[col(nA_f)]) |
      (nA_f >= 2L & PAIRS$A_code[col(nA_f)] == PAIRS$B_code[col(nA_f)])
    tot <- tabulate(lab, nbins = KP); nA <- tot[PAIRS$A_code]; nB <- tot[PAIRS$B_code]
    ok <- nA >= pc$min_cells_per_type & nB >= pc$min_cells_per_type & colSums(both_f) >= pc$min_fovs_with_both_types
    message(sprintf("  %s: %d cells, %d fields", niche, nrow(ndt), length(fov_ids)))
    for (s in specs) {
      primary <- s$name == pc$primary_graph
      edges <- lapply(idx_by_fov, function(ix) build_graph(as.matrix(ndt[ix, .(x_um, y_um)]), s))   # indices within the field
      obs_f <- exp_f <- matrix(0, length(fov_ids), n_pairs)
      for (k in seq_along(fov_ids)) {
        l <- lab[idx_by_fov[[k]]]
        obs_f[k, ] <- observed_pair_counts(l, edges[[k]], PAIRS, KP)
        exp_f[k, ] <- expected_all_pairs(l, nrow(edges[[k]]), PAIRS, KP)
      }
      obs <- colSums(obs_f); ex <- colSums(exp_f)
      pm <- psd <- pz <- pp <- n_inf <- frac_pos <- med_fov <- rep(NA_real_, n_pairs)
      ix <- as.list(stats::setNames(rep(list(rep(NA_real_, n_pairs)), 8L),
                                    c("eA", "eB", "zA", "zB", "pA", "pB", "lA", "lB")))
      if (primary) {
        perm <- matrix(0, nrow = N_PERM, ncol = n_pairs)
        set.seed(pc$seed + match(niche, niches))
        for (p in seq_len(N_PERM)) {
          t <- rep(0, n_pairs)
          for (k in seq_along(fov_ids)) {
            l <- lab[idx_by_fov[[k]]]
            if (length(l) > 1L) l <- sample(l, replace = FALSE)
            t <- t + observed_pair_counts(l, edges[[k]], PAIRS, KP)
          }
          perm[p, ] <- t
        }
        pm <- colMeans(perm); psd <- apply(perm, 2L, stats::sd)
        pz <- ifelse(psd > 0, (obs - pm) / psd, NA_real_)
        pp <- empirical_p(perm, obs)
        # The null of the submitted analysis: index cells fixed, the other labels shuffled within the field.
        # Pairs of two different cell types only; A and B of a pair take turns as the index type.
        set.seed(pc$seed + 1000L + match(niche, niches))
        field <- rep(seq_along(fov_ids), lengths(idx_by_fov))
        eg <- do.call(rbind, lapply(seq_along(fov_ids), function(k)
          cbind(idx_by_fov[[k]][edges[[k]]$i], idx_by_fov[[k]][edges[[k]]$j])))
        cn <- index_fixed_null(lab, field, eg, KP, N_PERM)
        ab <- cbind(PAIRS$A_code, PAIRS$B_code); ba <- ab[, 2:1]
        stopifnot(isTRUE(all.equal(cn$observed[ab][PAIRS$A_code != PAIRS$B_code & nA > 0 & nB > 0 & is.finite(cn$observed[ab])],
                                   obs[PAIRS$A_code != PAIRS$B_code & nA > 0 & nB > 0 & is.finite(cn$observed[ab])])))
        ix <- list(eA = cn$expected[ab], eB = cn$expected[ba], zA = cn$z[ab], zB = cn$z[ba], pA = cn$p[ab], pB = cn$p[ba],
                   lA = log2e(obs, cn$expected[ab]), lB = log2e(obs, cn$expected[ba]))
        # agreement across fields: fields with enough cells of both types
        inf <- nA_f >= pc$min_cells_per_type_per_fov & nB_f >= pc$min_cells_per_type_per_fov
        lf <- log2e(obs_f, exp_f); lf[!inf] <- NA_real_
        n_inf <- colSums(inf)
        frac_pos <- ifelse(n_inf > 0, colSums(lf > 0, na.rm = TRUE) / n_inf, NA_real_)
        med_fov <- apply(lf, 2L, function(v) if (all(is.na(v))) NA_real_ else stats::median(v, na.rm = TRUE))
        # the same statistic within each sample (condition)
        for (smp in unique(sample_of_fov)) {
          r <- sample_of_fov == smp
          o <- colSums(obs_f[r, , drop = FALSE]); e <- colSums(exp_f[r, , drop = FALSE])
          a <- colSums(nA_f[r, , drop = FALSE]); b <- colSums(nB_f[r, , drop = FALSE])
          by_sample[[length(by_sample) + 1L]] <- cbind(
            data.table(niche_id = niche, graph = s$name, SampleID = smp, n_fovs = sum(r)), PAIRS[, .(pair_id, cell_type_A, cell_type_B)],
            data.table(nA = a, nB = b, observed_edges = o, expected_edges_analytic = e,
                       log2_enrichment = ifelse(ok & a >= pc$min_cells_per_type & b >= pc$min_cells_per_type, log2e(o, e), NA_real_)))
        }
        niche_info[[length(niche_info) + 1L]] <- data.table(niche_id = niche, n_cells = nrow(ndt), n_fovs = length(fov_ids),
                                                             n_edges_primary_graph = sum(vapply(edges, nrow, 1L)))
      }
      res[[length(res) + 1L]] <- cbind(
        data.table(niche_id = niche, graph = s$name, niche_cells = nrow(ndt), n_fovs_with_niche = length(fov_ids)),
        PAIRS[, .(pair_id, cell_type_A, cell_type_B)],
        data.table(nA = nA, nB = nB, n_fovs_with_both = colSums(both_f), observed_edges = obs, expected_edges_analytic = ex,
                   log2_enrichment = ifelse(ok, log2e(obs, ex), NA_real_), estimable = ok,
                   expected_edges_permutation = pm, permutation_sd = psd,
                   permutation_z = ifelse(ok, pz, NA_real_), permutation_p_empirical = ifelse(ok, pp, NA_real_),
                   n_fovs_informative = n_inf, fraction_fovs_positive = ifelse(ok, frac_pos, NA_real_),
                   median_fov_log2_enrichment = ifelse(ok, med_fov, NA_real_),
                   # index-fixed null: "_A_index" = cell_type_A fixed; the pair value is the mean of the two
                   # directions (z, log2) and the larger of the two p-values
                   index_fixed_expected_A_index = ix$eA, index_fixed_expected_B_index = ix$eB,
                   index_fixed_z_A_index = ifelse(ok, ix$zA, NA_real_), index_fixed_z_B_index = ifelse(ok, ix$zB, NA_real_),
                   index_fixed_p_A_index = ifelse(ok, ix$pA, NA_real_), index_fixed_p_B_index = ifelse(ok, ix$pB, NA_real_),
                   index_fixed_z = ifelse(ok, (ix$zA + ix$zB) / 2, NA_real_),
                   index_fixed_same_direction = ifelse(ok, sign(ix$zA) == sign(ix$zB), NA),
                   index_fixed_log2_enrichment = ifelse(ok, (ix$lA + ix$lB) / 2, NA_real_),
                   index_fixed_p = ifelse(ok, pmax(ix$pA, ix$pB), NA_real_)))
    }
  }
  pr <- rbindlist(res)
  pr[graph == pc$primary_graph, permutation_q_BH_within_niche := p.adjust(permutation_p_empirical, method = "BH"), by = niche_id]
  pr[graph == pc$primary_graph, index_fixed_q_BH_within_niche := p.adjust(index_fixed_p, method = "BH"), by = niche_id]
  fwrite(pr, out("pooled_niche_colocalization.csv"))
  fwrite(rbindlist(by_sample), out("pooled_niche_colocalization_by_sample.csv"))
  fwrite(rbindlist(niche_info), out("pooled_niche_summary.csv"))
  # the five prespecified pairs (either order of the two cell types), BH over the five within a niche
  tg <- rbindlist(lapply(cfg$target_pairs, function(t) cbind(target_pair = t$id, pr[
    graph == pc$primary_graph & ((cell_type_A == t$A & cell_type_B == t$B) | (cell_type_A == t$B & cell_type_B == t$A))])))
  tg[, q_BH_five_pairs_within_niche := p.adjust(permutation_p_empirical, method = "BH"), by = niche_id]
  fwrite(tg, out("pooled_target_pairs.csv"))
  message(sprintf("Pooled niche analysis written to %s (%d cells; smallest attainable p = %.4f)", out_dir, nrow(cells), 1 / (N_PERM + 1)))
}

# ===========================================================================
# C. Radius sensitivity, from the niche results
# ===========================================================================
run_radius <- function() {
  out_dir <- dirname(results_path("11_colocalization", "niche", "x", root = root, paths = paths))
  out <- function(f) file.path(out_dir, f)
  for (f in c("mouse_niche_colocalization_all_pairs.csv", "T6_T7_target_pairs_by_mouse.csv"))
    if (!file.exists(out(f))) stop("Missing ", out(f), " - run the 'niche' analysis first")
  radii <- c("radius_30um", "radius_40um", "radius_50um")
  mr <- fread(out("mouse_niche_colocalization_all_pairs.csv"))[graph %chin% radii & estimable == TRUE]

  matched <- dcast(mr, mouse_id + condition + tissue_id + niche_id + pair_id + cell_type_A + cell_type_B ~ graph,
                   value.var = "log2_enrichment")
  matched <- matched[is.finite(radius_30um) & is.finite(radius_40um) & is.finite(radius_50um)]
  fwrite(matched, out("radius_matched_estimates.csv"))
  sc <- rbind(matched[, .(comparison = "30 um vs 40 um", primary_40um = radius_40um, sensitivity_value = radius_30um)],
              matched[, .(comparison = "50 um vs 40 um", primary_40um = radius_40um, sensitivity_value = radius_50um)])
  fwrite(sc[, .(n_matched = .N, spearman_rho = stats::cor(primary_40um, sensitivity_value, method = "spearman"),
                median_absolute_difference = stats::median(abs(sensitivity_value - primary_40um))), by = comparison],
         out("radius_agreement_metrics.csv"))

  tp <- unique(fread(out("T6_T7_target_pairs_by_mouse.csv"))[, .(target_pair, pair_id)])
  foc <- merge(mr[niche_id %chin% c("T6", "T7")], tp, by = "pair_id")
  foc[, radius_um := as.integer(sub("radius_([0-9]+)um", "\\1", graph))]
  fwrite(foc, out("radius_target_pairs_by_mouse.csv"))
  tests <- foc[, {
    v <- log2_enrichment[is.finite(log2_enrichment)]
    .(n_mice = length(v), mean_mouse_log2_enrichment = mean(v), median_mouse_log2_enrichment = stats::median(v),
      n_positive_mice = sum(v > 0), p_value_mouse_wilcoxon = wilcox_vs_zero(v))
  }, by = .(niche_id, graph, radius_um, target_pair)]
  tests[, q_value_BH_within_niche_radius := p.adjust(p_value_mouse_wilcoxon, method = "BH"), by = .(niche_id, graph)]
  fwrite(tests, out("radius_target_pair_tests.csv"))
  message("Radius sensitivity written to ", out_dir, " (", nrow(matched), " matched estimates)")
}

if ("condition" %in% which_runs) run_condition()
if ("niche" %in% which_runs) run_niche()
if ("radius" %in% which_runs) run_radius()
if ("pooled" %in% which_runs) run_pooled()

write_run_log("11_colocalization", root = root, extra = list(
  runs = which_runs, input = paths$inputs[[cfg$input]], n_perm = N_PERM,
  n_cell_types = if (exists("K")) K else NA, n_mice = if (exists("MOUSE_IDS")) length(MOUSE_IDS) else NA, dbscan = as.character(packageVersion("dbscan"))))
