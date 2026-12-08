#!/usr/bin/env Rscript
# Stage 16 - hepatic stellate cells (HSC) and Spp1 (Reviewer 2, comment 2).
#
# Questions: (1) are HSCs present in the liver and in the tumor nodules of the
# four groups; (2) are they activated; (3) do activated HSCs express Spp1, and
# how does that compare with tumor cells and macrophages.
#
#   extract        per-cell table of the marker genes (raw Updated_RNA counts)
#                  from the analysis object (~16 GB; run on the workstation)
#   extract_atomx  the same table from the AtoMx exprMat flat files (original
#                  segmentation counts; no object load, ~10 min). Quick check only
#   analyze        all mouse-level tables, from whichever per-cell table exists
#                  (NOT USED IN THE MANUSCRIPT; docs/ANALYSIS_NOTES.md, note 1)
#                  (Updated_RNA preferred)
#   all            extract + analyze (default)
#   pooled         the tables of the manuscript figure (Supplementary Fig. S3;
#                  figures/figS_stellate_compact.R), with all cells of a group
#                  taken together and no mouse assignment (authors' decision of
#                  4 Dec 2026): genes by cell state, Spp1 by condition x
#                  compartment x cell group, state counts by condition, the
#                  distance of liver HSCs to the tumor, and the tissue region
#                  and field shown on the map. Reads the per-cell
#                  table only. Run and checked by run_figS3_stellate.sh.
#
# Mesenchymal cells = celltype.l2 "Fibroblasts" (the only mesenchymal label).
# Their sub-clusters (Sub_Cluter) are assigned to states by one rule
# (params.yml stellate$acta2_cut): liver-niche clusters (L1/L2) -> qHSC / aHSC,
# tumor-niche clusters (T1-T8) -> Acta2-low / Acta2-high CAF. In `analyze` the
# mouse is the unit of every test; host-genotype effects are tested within the
# tumor-genotype stratum (= slide) only. `pooled` makes no test.
#
# Usage:
#   Rscript scripts/16_stellate_cells.R extract
#   Rscript scripts/16_stellate_cells.R analyze
#   Rscript scripts/16_stellate_cells.R pooled

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "all"
modes <- c("extract", "extract_atomx", "analyze", "all", "pooled")
if (!mode %in% modes) stop("Mode must be one of: ", paste(modes, collapse = ", "))

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "stellate.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$stellate
C <- cfg$columns
cond_levels <- unlist(params$study$conditions)
fov_map <- read_fov_map(root, cond_levels)
out <- function(...) results_path("16_stellate_cells", ..., root = root, paths = paths)
genes <- unique(unlist(cfg$genes))
input_file <- function(src) out("00_input", paste0("cells_markers_", src, ".csv.gz"))

# Cell metadata shared by both extract modes
cell_metadata <- function(md) {
  need <- unlist(C[c("l1", "l2", "subcluster", "niche", "fov", "sample", "x_mm", "y_mm")])
  miss <- setdiff(need, names(md))
  if (length(miss)) stop("Cell metadata lacks: ", paste(miss, collapse = ", "))
  cells <- md[, c("cell_key", need), with = FALSE]
  setnames(cells, need, names(need))
  invisible(join_mouse_ids(cells, fov_map, sample_col = "sample", fov_col = "fov"))
  cells[, sample := NULL]
  cells[]
}

# ---------------------------------------------------------------------------
# Extract
# ---------------------------------------------------------------------------
if (mode %in% c("extract", "all")) {
  suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
  obj <- read_frozen_rds(legacy_path(paths$inputs[[cfg$input]], paths))
  md <- as.data.table(obj@meta.data, keep.rownames = "cell_key")
  counts <- LayerData(obj[[cfg$assay]], layer = "counts")
  absent <- setdiff(genes, rownames(counts))
  if (length(absent)) stop("Genes absent from ", cfg$assay, ": ", paste(absent, collapse = ", "))
  if (!identical(colnames(counts), md$cell_key)) stop("Count matrix and metadata cells differ")
  cells <- cell_metadata(md)
  cells[, nCount := as.numeric(Matrix::colSums(counts))]
  if (!isTRUE(all.equal(cells$nCount, as.numeric(md[[C$nCount]])))) stop("Column sums differ from ", C$nCount)
  x <- as.matrix(Matrix::t(counts[genes, , drop = FALSE]))
  cells[, (genes) := as.data.table(x)]
  rm(obj, counts, x, md); invisible(gc())
  fwrite(cells, input_file("updated_rna"))
  message("Wrote ", input_file("updated_rna"))
}

if (mode == "extract_atomx") {
  md <- cached_metadata(cfg$input, root = root, paths = paths)
  cells <- cell_metadata(md); rm(md)
  slide_num <- unlist(params$descriptive$slide_numeric)
  tx <- rbindlist(lapply(names(slide_num), function(s) {
    message("Reading AtoMx counts of ", s)
    atomx_counts(legacy_path(paths$inputs$atomx_exprmat[[s]], paths), slide_num[[s]], genes)
  }))
  cells <- merge(cells, tx, by = "cell_key", all.x = TRUE, sort = FALSE)
  if (anyNA(cells$nCount)) stop(sum(is.na(cells$nCount)), " analysis cells are missing from the exprMat files")
  fwrite(cells, input_file("atomx"))
  message("Wrote ", input_file("atomx"))
}

# ---------------------------------------------------------------------------
# Analyze
# ---------------------------------------------------------------------------
if (mode %in% c("analyze", "all")) {
  src <- if (file.exists(input_file("updated_rna"))) "updated_rna" else if (file.exists(input_file("atomx"))) "atomx" else
    stop("No per-cell input: run the extract (or extract_atomx) mode first")
  message("Counts: ", src)
  cells <- fread(input_file(src))
  cells[, `:=`(condition = factor(condition, levels = cond_levels),
               tumor_spp1 = factor(tumor_spp1, levels = c("WT", "KO")),
               host_spp1 = factor(host_spp1, levels = c("WT", "KO")),
               compartment = fifelse(niche %in% unlist(cfg$liver_niches), "Liver", "Tumor"),
               x_um = 1000 * x_mm, y_um = 1000 * y_mm)]
  mice <- unique(fov_map[, .(mouse_id, condition, tumor_spp1, host_spp1, slide_id)])
  writeLines(src, out("counts_source.txt"))

  # 1. States of the mesenchymal cells -------------------------------------
  mes <- cells[l2 == cfg$mesenchymal_label]
  st <- assign_states(mes, cfg$acta2_cut, cfg$state_labels)
  state_levels <- unlist(cfg$state_labels)
  st[, state := factor(state, levels = state_levels)]
  prof <- mouse_pseudobulk(copy(mes)[, mouse_id := "pooled"], genes, by = c("mouse_id", "compartment", "subcluster"))
  prof <- dcast(prof, compartment + subcluster ~ gene, value.var = "per10k")
  fwrite(merge(st, prof, by = c("compartment", "subcluster"))[order(compartment, -n_cells)],
         out("states", "subcluster_profiles_and_states.csv"))
  cells[, state := as.character(NA)]
  cells[l2 == cfg$mesenchymal_label, state := as.character(st$state[match(paste(compartment, subcluster), paste(st$compartment, st$subcluster))])]
  if (anyNA(cells[l2 == cfg$mesenchymal_label, state])) stop("Mesenchymal cell without a state")
  mes <- cells[l2 == cfg$mesenchymal_label]

  # 2. Abundance per mouse --------------------------------------------------
  tot <- cells[, .(compartment_cells = .N), by = .(mouse_id, compartment)]
  ab <- CJ(mouse_id = mice$mouse_id, state = state_levels)
  ab[, compartment := fifelse(state %in% unlist(cfg$state_labels[c("liver_low", "liver_high")]), "Liver", "Tumor")]
  ab <- merge(ab, mes[, .(n_cells = .N), by = .(mouse_id, state)], by = c("mouse_id", "state"), all.x = TRUE)
  ab[is.na(n_cells), n_cells := 0L]
  ab <- merge(ab, tot, by = c("mouse_id", "compartment"), all.x = TRUE)
  ab[is.na(compartment_cells), compartment_cells := 0L]
  ab[, pct_of_compartment := fifelse(compartment_cells > 0, 100 * n_cells / compartment_cells, NA_real_)]
  ab[, pct_of_mesenchymal := 100 * n_cells / sum(n_cells), by = .(mouse_id, compartment)]
  ab <- merge(mice, ab, by = "mouse_id")
  ab[, state := factor(state, levels = state_levels)]
  setorder(ab, condition, mouse_id, state)
  fwrite(ab, out("abundance", "state_counts_by_mouse.csv"))
  fwrite(ab[, .(n_mice = .N, n_mice_with_cells = sum(n_cells > 0), total_cells = sum(n_cells),
                mean_pct_of_compartment = mean(pct_of_compartment, na.rm = TRUE),
                min_pct = min(pct_of_compartment, na.rm = TRUE), max_pct = max(pct_of_compartment, na.rm = TRUE),
                mean_pct_of_mesenchymal = mean(pct_of_mesenchymal, na.rm = TRUE)),
            by = .(state, condition)][order(state, condition)],
         out("abundance", "state_counts_condition_summary.csv"))

  # host genotype within tumor genotype, per state (% of compartment cells)
  fwrite(ab[compartment_cells >= cfg$min_cells, {
    r <- host_permutation_test(.SD, "pct_of_compartment")
    .(n_mice = .N, hostKO_minus_WT_tumorWT = r$by_stratum["WT"], hostKO_minus_WT_tumorKO = r$by_stratum["KO"],
      hostKO_minus_WT = r$estimate, p_exact = r$p, n_perm = r$n_perm)
  }, by = state], out("abundance", "state_abundance_host_tests.csv"))

  # 3. Identity: each state vs all non-mesenchymal cells of its compartment --
  cells[, ident_group := fifelse(is.na(state), "non-mesenchymal", state)]
  pb_ident <- mouse_pseudobulk(cells, genes, by = c("mouse_id", "condition", "compartment", "ident_group"))
  ident <- rbindlist(lapply(state_levels, function(s) {
    comp <- unique(mes[state == s, compartment])
    x <- pb_ident[compartment == comp]
    r <- paired_mouse_test(x, "ident_group", s, "non-mesenchymal", cfg$min_cells)
    r$summary[, compartment := comp]
  }))
  fwrite(ident, out("identity", "state_vs_nonmesenchymal_cells.csv"))

  # 4. Activation: mouse-level pseudobulk per state, paired comparisons -----
  pb <- mouse_pseudobulk(mes, genes, by = c("mouse_id", "condition", "tumor_spp1", "host_spp1", "state"))
  pb[, gene_set := fcase(gene %in% cfg$genes$hsc_identity, "hsc_identity",
                         gene %in% cfg$genes$activation_core, "activation_core",
                         gene %in% cfg$genes$activation_extra, "activation_extra", default = "other")]
  fwrite(pb, out("activation", "pseudobulk_by_mouse_state.csv"))
  L <- cfg$state_labels
  comparisons <- list(c(L$liver_high, L$liver_low), c(L$tumor_high, L$liver_low), c(L$tumor_low, L$liver_low),
                      c(L$tumor_high, L$liver_high), c(L$tumor_high, L$tumor_low))
  cmp <- lapply(comparisons, function(ab2) paired_mouse_test(pb, "state", ab2[1], ab2[2], cfg$min_cells))
  fwrite(rbindlist(lapply(cmp, `[[`, "summary")), out("activation", "paired_state_comparisons.csv"))
  fwrite(rbindlist(lapply(cmp, `[[`, "per_mouse")), out("activation", "paired_state_comparisons_per_mouse.csv"))
  fwrite(pb[n_cells >= cfg$min_cells, .(n_mice = .N, mean_per10k = mean(per10k), sd_per10k = stats::sd(per10k),
                                        mean_fraction_detected = mean(fraction_detected)),
            by = .(state, condition, gene, gene_set)][order(state, gene, condition)],
         out("activation", "state_condition_summary.csv"))

  # 5. Position of liver HSCs relative to the tumor ------------------------
  liver_hsc <- cells$state %in% c(L$liver_low, L$liver_high)
  d <- nearest_target_distance(cells, liver_hsc, cells$compartment == "Tumor")
  dist <- cbind(cells[liver_hsc, .(mouse_id, condition, state)], dist_um = d$dist_um)
  dm <- dist[, .(n_cells = .N, n_with_tumor_in_fov = sum(!is.na(dist_um)),
                 median_dist_um = stats::median(dist_um, na.rm = TRUE),
                 pct_within_100um = 100 * mean(dist_um <= 100, na.rm = TRUE)), by = .(mouse_id, condition, state)]
  fwrite(dm, out("spatial", "liver_hsc_distance_to_tumor_by_mouse.csv"))
  w <- dcast(dm[n_with_tumor_in_fov >= cfg$min_cells], mouse_id + condition ~ state, value.var = "median_dist_um")
  setnames(w, c(L$liver_high, L$liver_low), c("A", "B"))
  w <- w[!is.na(A) & !is.na(B)]
  fwrite(data.table(comparison = paste(L$liver_high, "vs", L$liver_low, "median distance to nearest tumor-niche cell"),
                    n_mice = nrow(w), median_A_um = median(w$A), median_B_um = median(w$B),
                    n_mice_A_closer = sum(w$A < w$B),
                    p_wilcoxon = stats::wilcox.test(w$A, w$B, paired = TRUE, exact = TRUE)$p.value),
         out("spatial", "liver_hsc_distance_test.csv"))

  # 6. Spp1 ------------------------------------------------------------------
  sp <- cfg$spp1
  grp_map <- rbindlist(lapply(names(sp$source_groups), function(g) data.table(l2 = unlist(sp$source_groups[[g]]), group = g)))
  cells[, group := fifelse(!is.na(state), state, grp_map$group[match(l2, grp_map$l2)])]
  if (anyNA(cells$group)) stop("Cell types without a Spp1 source group: ", paste(unique(cells[is.na(group), l2]), collapse = ", "))
  s1 <- mouse_pseudobulk(cells, sp$gene, by = c("mouse_id", "condition", "tumor_spp1", "host_spp1", "compartment", "group"))
  s1[, share_of_compartment_spp1 := gene_counts / sum(gene_counts), by = .(mouse_id, compartment)]
  fwrite(s1, out("spp1", "spp1_by_mouse_compartment_group.csv"))

  # 6a-6d. EXPLORATORY, mouse level, NOT USED IN THE MANUSCRIPT. These sections treat
  #     the Spp1 signal of host cells in host-KO mice as background (spill-over
  #     from neighbouring cells + probe background). CAUTION: the knock-out
  #     removes the protein, but part of the mRNA can remain detectable in
  #     knock-out cells (docs/ANALYSIS_NOTES.md, note 2), so that assumption is
  #     not safe and the "intrinsic" estimates below must not be read as fact.
  # 6a. Host genotype within tumor genotype.
  ht <- s1[n_cells >= cfg$min_cells, {
    r <- host_permutation_test(.SD, "per10k")
    .(n_mice = .N, mean_hostWT = mean(per10k[host_spp1 == "WT"]), mean_hostKO = mean(per10k[host_spp1 == "KO"]),
      hostKO_minus_WT_tumorWT = r$by_stratum["WT"], hostKO_minus_WT_tumorKO = r$by_stratum["KO"],
      hostKO_minus_WT = r$estimate, p_exact = r$p, n_perm = r$n_perm)
  }, by = .(compartment, group)]
  ht[, q_BH := p.adjust(p_exact, method = "BH")]
  fwrite(ht[order(compartment, group)], out("spp1", "host_genotype_tests.csv"))

  # 6b. Share of cells with many Spp1 transcripts (spill-over adds few per cell)
  hx <- cells[, .(n_cells = .N, frac_high = mean(get(sp$gene) >= sp$high_expresser_min)),
              by = .(mouse_id, condition, tumor_spp1, host_spp1, compartment, group)]
  fwrite(hx, out("spp1", "spp1_high_expressers_by_mouse.csv"))
  hxt <- hx[n_cells >= cfg$min_cells, {
    r <- host_permutation_test(.SD, "frac_high")
    .(n_mice = .N, min_transcripts = sp$high_expresser_min,
      mean_hostWT = mean(frac_high[host_spp1 == "WT"]), mean_hostKO = mean(frac_high[host_spp1 == "KO"]),
      hostKO_minus_WT_tumorWT = r$by_stratum["WT"], hostKO_minus_WT_tumorKO = r$by_stratum["KO"],
      hostKO_minus_WT = r$estimate, p_exact = r$p, n_perm = r$n_perm)
  }, by = .(compartment, group)]
  fwrite(hxt[order(compartment, group)], out("spp1", "spp1_high_expressers_host_tests.csv"))

  # 6c. Spp1 at matched neighbourhood Spp1 (spill-over check). Neighbourhood
  #     = all other cells within the radius in the same FOV (cells without
  #     neighbours fall in the lowest bin). Tumor cells are the negative
  #     control: within a tumor-genotype stratum they have the same genotype
  #     in host-WT and host-KO mice, so a host difference in tumor cells at
  #     matched neighbourhood levels is not intrinsic expression.
  nb <- neighbour_load(cells, rep(TRUE, nrow(cells)), sp$gene, sp$neighbour_radius_um)
  if (!identical(nb$row, seq_len(nrow(cells)))) stop("Neighbourhood rows out of order")
  cells[, nbr_per10k := fifelse(nb$nbr_total > 0, 1e4 * nb$nbr_gene / nb$nbr_total, 0)]
  cells[, nbr_bin := cut(nbr_per10k, as.numeric(unlist(sp$neighbour_bins)), right = FALSE, include.lowest = TRUE)]
  nbt <- cells[, .(n_cells = .N, total_counts = sum(nCount), gene_counts = sum(get(sp$gene)),
                   per10k = 1e4 * sum(get(sp$gene)) / sum(nCount), fraction_detected = mean(get(sp$gene) > 0)),
               by = .(mouse_id, condition, tumor_spp1, host_spp1, compartment, group, nbr_bin)]
  fwrite(nbt[order(compartment, group, nbr_bin, condition, mouse_id)], out("spp1", "spp1_by_neighbourhood_by_mouse.csv"))
  show <- c(state_levels, unlist(sp$neighbour_comparators))
  nbh <- nbt[group %in% show & n_cells >= cfg$min_cells, {
    r <- host_permutation_test(.SD, "per10k")
    .(n_mice = .N, mean_hostWT = mean(per10k[host_spp1 == "WT"]), mean_hostKO = mean(per10k[host_spp1 == "KO"]),
      hostKO_minus_WT_tumorWT = r$by_stratum["WT"], hostKO_minus_WT_tumorKO = r$by_stratum["KO"],
      hostKO_minus_WT = r$estimate, p_exact = r$p, n_perm = r$n_perm)
  }, by = .(compartment, group, nbr_bin)]
  fwrite(nbh[order(compartment, group, nbr_bin)], out("spp1", "spp1_by_neighbourhood_host_tests.csv"))

  # 6d. Host-intrinsic Spp1 in host-WT mice. For each host cell group and
  #     neighbourhood bin: level minus the mean level of the same group, bin
  #     and tumor genotype (slide) in host-KO mice, times the group's
  #     transcripts (negative excess = 0). Bins without a host-KO reference
  #     use the group's unmatched host-KO level (flagged). Tumor-cell
  #     transcripts are reported as observed (tumor-KO tumors carry the
  #     non-functional KO allele transcript).
  bgb <- nbt[host_spp1 == "KO" & n_cells >= cfg$min_cells, .(bg_bin = mean(per10k)), by = .(tumor_spp1, compartment, group, nbr_bin)]
  bgg <- s1[host_spp1 == "KO" & n_cells >= cfg$min_cells, .(bg_group = mean(per10k)), by = .(tumor_spp1, compartment, group)]
  ex <- merge(nbt[host_spp1 == "WT"], bgb, by = c("tumor_spp1", "compartment", "group", "nbr_bin"), all.x = TRUE)
  ex <- merge(ex, bgg, by = c("tumor_spp1", "compartment", "group"), all.x = TRUE)
  ex[, `:=`(background_matched = !is.na(bg_bin), bg = fifelse(is.na(bg_bin), bg_group, bg_bin))]
  ex[, intrinsic := fifelse(group == "Tumor cells", gene_counts, pmax(per10k - bg, 0) * total_counts / 1e4)]
  intr <- ex[, .(spp1_transcripts = sum(gene_counts), intrinsic_estimate = sum(intrinsic),
                 pct_transcripts_with_matched_background = 100 * sum(gene_counts[background_matched]) / sum(gene_counts)),
             by = .(mouse_id, condition, tumor_spp1, host_spp1, compartment, group)]
  intr[, `:=`(share_of_all_spp1 = spp1_transcripts / sum(spp1_transcripts),
              intrinsic_share_of_all_spp1 = intrinsic_estimate / sum(spp1_transcripts)), by = .(mouse_id, compartment)]
  fwrite(intr[order(compartment, condition, mouse_id, -intrinsic_estimate)], out("spp1", "spp1_intrinsic_estimate_by_mouse.csv"))
  fwrite(intr[, .(n_mice = .N, mean_share_of_all_spp1 = mean(share_of_all_spp1),
                  mean_intrinsic_share = mean(intrinsic_share_of_all_spp1, na.rm = TRUE),
                  min_intrinsic_share = min(intrinsic_share_of_all_spp1, na.rm = TRUE),
                  max_intrinsic_share = max(intrinsic_share_of_all_spp1, na.rm = TRUE)),
              by = .(compartment, condition, group)][order(compartment, condition, -mean_intrinsic_share)],
         out("spp1", "spp1_intrinsic_estimate_condition_summary.csv"))

  write_run_log("16_stellate_cells", list(mode = mode, counts = src, genes = genes, acta2_cut = cfg$acta2_cut), root = root)
  message("Done")
}

# ---------------------------------------------------------------------------
# Pooled: all cells of a group together (no mouse assignment)
# ---------------------------------------------------------------------------
if (mode == "pooled") {
  src <- if (file.exists(input_file("updated_rna"))) "updated_rna" else if (file.exists(input_file("atomx"))) "atomx" else
    stop("No per-cell input: run the extract (or extract_atomx) mode first")
  message("Counts: ", src)
  cells <- fread_gz(input_file(src), select = c("cell_key", "l2", "subcluster", "niche", "fov_id", "x_mm", "y_mm", "condition", "nCount", genes))
  cells[, `:=`(condition = factor(condition, levels = cond_levels),
               compartment = fifelse(niche %in% unlist(cfg$liver_niches), "Liver", "Tumor"))]
  writeLines(src, out("pooled", "counts_source.txt"))
  state_levels <- unlist(cfg$state_labels)

  # states of the mesenchymal sub-clusters (the same rule as `analyze`)
  is_mes <- cells$l2 == cfg$mesenchymal_label
  st <- assign_states(cells[is_mes], cfg$acta2_cut, cfg$state_labels)
  fwrite(st, out("pooled", "subcluster_states.csv"))
  cells[, state := NA_character_]
  cells[is_mes, state := st$state[match(paste(compartment, subcluster), paste(st$compartment, st$subcluster))]]
  if (anyNA(cells$state[is_mes])) stop("Mesenchymal cell without a state")

  # genes by state: all mesenchymal cells of the four conditions
  gs <- mouse_pseudobulk(cells[is_mes], genes, by = "state")
  gs[, gene_set := fcase(gene %in% cfg$genes$hsc_identity, "hsc_identity",
                         gene %in% cfg$genes$activation_core, "activation_core",
                         gene %in% cfg$genes$activation_extra, "activation_extra", default = "other")]
  gs[, state := factor(state, levels = state_levels)]
  fwrite(gs[order(state, gene)], out("pooled", "genes_by_state.csv"))

  # state counts by condition
  ab <- cells[is_mes, .(n_cells = .N), by = .(condition, compartment, state)]
  ab <- merge(ab, cells[, .(compartment_cells = .N), by = .(condition, compartment)], by = c("condition", "compartment"))
  ab[, `:=`(pct_of_compartment = 100 * n_cells / compartment_cells, state = factor(state, levels = state_levels))]
  fwrite(ab[order(state, condition)], out("pooled", "state_counts_by_condition.csv"))

  # Spp1 by condition, compartment and cell group (mesenchymal cells by state)
  sp <- cfg$spp1
  grp_map <- rbindlist(lapply(names(sp$source_groups), function(g) data.table(l2 = unlist(sp$source_groups[[g]]), group = g)))
  cells[, group := fifelse(!is.na(state), state, grp_map$group[match(l2, grp_map$l2)])]
  if (anyNA(cells$group)) stop("Cell types without a Spp1 source group: ", paste(unique(cells[is.na(group), l2]), collapse = ", "))
  s1 <- mouse_pseudobulk(cells, sp$gene, by = c("condition", "compartment", "group"))
  s1[, share_of_compartment_spp1 := gene_counts / sum(gene_counts), by = .(condition, compartment)]
  fwrite(s1[order(condition, compartment, -gene_counts)], out("pooled", "spp1_by_condition_compartment_group.csv"))

  # Position of the liver HSCs: distance to the nearest tumor-niche cell in the same FOV, all cells together
  liver_hsc <- cells$state %in% unlist(cfg$state_labels[c("liver_low", "liver_high")])
  cells[, `:=`(x_um = 1000 * x_mm, y_um = 1000 * y_mm)]
  dd <- nearest_target_distance(cells, liver_hsc, cells$compartment == "Tumor")
  dist <- cbind(cells[liver_hsc, .(state)], dist_um = dd$dist_um)
  fwrite(dist[, .(n_cells = .N, n_with_tumor_in_fov = sum(!is.na(dist_um)), median_dist_um = stats::median(dist_um, na.rm = TRUE),
                  q25_dist_um = stats::quantile(dist_um, 0.25, na.rm = TRUE), q75_dist_um = stats::quantile(dist_um, 0.75, na.rm = TRUE),
                  pct_within_100um = 100 * mean(dist_um <= 100, na.rm = TRUE)), by = state][order(match(state, state_levels))],
         out("pooled", "liver_hsc_distance_to_tumor.csv"))

  # Map: tissue regions = contiguous blocks of FOVs (geometry only). Per condition, the region with the
  # most tumor-liver interface FOVs is shown, and in it the FOV where the rarest of the four states is
  # most abundant (rule and limits: params figures$stellate$spatial).
  lim <- unlist(params$figures$stellate$spatial$interface_liver_share)
  fov <- cells[, c(list(n_cells = .N, cx = mean(x_mm), cy = mean(y_mm), liver_share = mean(compartment == "Liver")),
                   setNames(lapply(state_levels, function(s) sum(state == s, na.rm = TRUE)), state_levels)), by = .(condition, fov_id)]
  setorder(fov, condition, fov_id)
  fov[, region := fov_regions(cx, cy), by = condition]
  fov[, interface := liver_share >= lim[1] & liver_share <= lim[2]]
  fov[, `:=`(min_state = do.call(pmin, .SD), sum_state = Reduce(`+`, .SD)), .SDcols = state_levels]
  reg <- fov[, .(n_fovs = .N, n_cells = sum(n_cells), interface_fovs = sum(interface)), by = .(condition, region)]
  reg[, shown := seq_len(.N) == order(-interface_fovs, -n_cells, region)[1L], by = condition]
  fov <- merge(fov, reg[, .(condition, region, region_shown = shown)], by = c("condition", "region"))
  fov[, fov_shown := FALSE]
  fov[region_shown == TRUE, fov_shown := seq_len(.N) == order(-min_state, -sum_state, fov_id)[1L], by = condition]
  fwrite(fov[order(condition, region, fov_id)], out("pooled", "map_fovs.csv"))
  fwrite(reg[order(condition, region)], out("pooled", "map_regions.csv"))

  write_run_log("16_stellate_cells_pooled", list(mode = mode, counts = src, genes = genes, acta2_cut = cfg$acta2_cut), root = root)
  message(sprintf("Pooled tables written to %s (%s cells; %s mesenchymal)", dirname(out("pooled", "x")),
                  format(nrow(cells), big.mark = ","), format(sum(is_mes), big.mark = ",")))
}
