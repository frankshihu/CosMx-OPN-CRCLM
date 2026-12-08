#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Stage 08 - niche reproducibility across mice (Reviewer 3, minor points 2-3).
#
# For each mouse (n = 17) and tumor niche T1-T8: niche cells, FOVs containing
# the niche, and the fraction of the mouse's cells assigned to the niche.
# Condition summaries, the dominant condition per niche, and a mouse-level
# 2 x 2 factorial model on the empirical logit of niche prevalence
# (BH across niches within each model term). Also writes representative-FOV
# candidates per niche chosen by a prespecified purity rule (highest niche
# purity), never by the size of a result.
#
# Ported from the niche-prevalence block of
# Rscripts/cell_colocalization_niche_replicate_aware.R (R1 revision).
# Output: results/08_niche_reproducibility/ (figures/figS_niche_prevalence_mouse.R; not in the manuscript).
#
# Usage: Rscript scripts/08_niche_reproducibility.R

suppressPackageStartupMessages(library(data.table))

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "colocalization.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$colocalization
niches <- unlist(cfg$niche$niches)
cond_levels <- unlist(params$study$conditions)
out <- function(f) results_path("08_niche_reproducibility", f, root = root, paths = paths)

md <- cached_metadata(cfg$input, cols = unlist(cfg$columns), root = root, paths = paths)
cells <- prepare_coloc_cells(md, read_fov_map(root, cond_levels), cfg$columns)
rm(md)
if (!all(niches %in% unique(cells$niche_id))) stop("Not all niche labels are present: ", paste(niches, collapse = ", "))

id_cols <- c("mouse_id", "condition", "tissue_id", "tumor_spp1", "host_spp1")
mouse_totals <- cells[, .(mouse_total_cells = .N), by = id_cols]
prev <- cells[niche_id %in% niches, .(niche_cells = .N, n_fovs_with_niche = uniqueN(fov_id)),
              by = c("mouse_id", "niche_id")]
grid <- CJ(mouse_id = mouse_totals$mouse_id, niche_id = niches)
prev <- merge(grid, prev, by = c("mouse_id", "niche_id"), all.x = TRUE)
prev <- merge(prev, mouse_totals, by = "mouse_id", all.x = TRUE)
prev[is.na(niche_cells), `:=`(niche_cells = 0L, n_fovs_with_niche = 0L)]
prev[, niche_fraction := niche_cells / mouse_total_cells]
prev[, condition := factor(as.character(condition), levels = cond_levels)]
setcolorder(prev, c(id_cols, "niche_id", "niche_cells", "n_fovs_with_niche", "mouse_total_cells", "niche_fraction"))
setorder(prev, niche_id, condition, mouse_id)
fwrite(prev, out("niche_prevalence_by_mouse.csv"))

cond_summary <- prev[, .(
  n_mice = .N,
  mean_mouse_fraction = mean(niche_fraction), sd_mouse_fraction = sd(niche_fraction),
  median_mouse_fraction = median(niche_fraction),
  mice_ge_1pct = sum(niche_fraction >= 0.01), mice_ge_5pct = sum(niche_fraction >= 0.05),
  mice_ge_10pct = sum(niche_fraction >= 0.10)
), by = .(niche_id, condition)]
fwrite(cond_summary, out("niche_prevalence_condition_summary.csv"))

dominant <- cond_summary[order(niche_id, -mean_mouse_fraction), .SD[1], by = niche_id]
setnames(dominant, "condition", "dominant_condition_by_mean_mouse_fraction")
fwrite(dominant, out("niche_dominant_condition.csv"))

fit_prevalence <- function(x) {
  x[, logit_fraction := log((niche_cells + 0.5) / (mouse_total_cells - niche_cells + 0.5))]
  x[, tumor_spp1 := factor(as.character(tumor_spp1), levels = c("WT", "KO"))]
  x[, host_spp1 := factor(as.character(host_spp1), levels = c("WT", "KO"))]
  model <- lm(logit_fraction ~ tumor_spp1 * host_spp1, data = x)
  sm <- summary(model)$coefficients
  ci <- confint(model)
  keep <- setdiff(rownames(sm), "(Intercept)")
  data.table(term = keep, estimate_log_odds = sm[keep, "Estimate"],
             conf_low = ci[keep, 1], conf_high = ci[keep, 2], p_value = sm[keep, "Pr(>|t|)"],
             n_mice = nrow(x), residual_df = df.residual(model))
}
models <- prev[, fit_prevalence(copy(.SD)), by = niche_id]
models[, q_value_BH := p.adjust(p_value, method = "BH"), by = term]
fwrite(models, out("niche_prevalence_factorial_models.csv"))

rf <- cfg$niche$representative_fov
fov_total <- cells[, .(fov_total_cells = .N), by = .(mouse_id, condition, tissue_id, slide_id, fov_id, fov)]
fov_niche <- cells[, .(niche_cells = .N), by = .(mouse_id, fov_id, niche_id)]
fov_niche <- merge(fov_niche, fov_total, by = c("mouse_id", "fov_id"))
fov_niche[, niche_purity := niche_cells / fov_total_cells]
candidates <- fov_niche[fov_total_cells >= rf$min_fov_cells & niche_cells >= rf$min_niche_cells
                        ][order(niche_id, -niche_purity, -niche_cells), head(.SD, rf$n_candidates), by = niche_id]
fwrite(candidates, out("representative_fov_candidates_by_niche.csv"))

message(sprintf("Stage 08: %d mice x %d niches; results in %s", uniqueN(prev$mouse_id), length(niches),
                dirname(out("x"))))
write_run_log("08_niche_reproducibility", root = root,
              extra = list(input = paths$inputs[[cfg$input]], niches = niches))
