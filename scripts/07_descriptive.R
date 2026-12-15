#!/usr/bin/env Rscript
# Stage 07 - descriptive tables from the analysis object.
#
# This stage also writes mouse-level tables (every tissue piece taken as one
# animal). They are NOT USED IN THE MANUSCRIPT (docs/ANALYSIS_NOTES.md, note 1);
# the manuscript panels read the all-cells tables only.
#
#   proportions  cell-type and niche composition (Fig. 2E, 3D-E, 4A, 4F,
#                6A-B, 7A-B), in two versions:
#                  legacy/     the submitted tables, reproduced exactly
#                  corrected/  one consistent cell set for the tumor-nodule
#                              tables (docs/ANALYSIS_NOTES.md, note 3)
#                plus a legacy-vs-corrected comparison, a cell accounting
#                table and per-mouse compositions (folder per_mouse/) with condition
#                summaries; and niche identity across mice: is the cell-type
#                composition of a niche the same in every mouse (each mouse
#                compared with the mean of the others). Figures use the corrected tables
#                (params.yml descriptive$tumor_nodules$figures_use).
#   source       Spp1 transcripts by cell type per FOV, niche and mouse
#                (not in the final figures: the Spp1-source pie of an earlier
#                Fig. 4, figures/fig4.R SPP1_SOURCE, uses the niche table of all cells).
#   markers      FindAllMarkers tables for clusters, cell types (l2, l3) and
#                niches (S1B-C, Fig. 7C), with top-10 tables.
#   expression   expression of chosen genes summarised by group of cells, for
#                the dot plots (Fig. 6E, 6O, 7C, 7D, 7F, S1B-C), the bar chart
#                of Fig. 6J and the violins of Supplementary Fig. 7A. Gene sets, cells and
#                groups: params.yml descriptive$expression$sets. Statistics as
#                Seurat::DotPlot computes them (R/descriptive.R
#                expression_summary()). Sets that take their genes from the
#                marker tables need `markers` to have run.
#   signature    gene-signature score of every cancer cell (Fig. 4O: the MAPK
#                Pathway Activity Score genes) with Seurat::AddModuleScore,
#                computed in the cancer-cell object as the legacy figure script
#                did, and Wilcoxon tests of each group against WTt-WTm
#                (params.yml descriptive$signature).
#   embeddings   per-cell plotting table: UMAP (harmony_umap), slide
#                coordinates, labels and the normalized expression of a few
#                genes (Fig. 2C-D, 3A-C, S2), so figure scripts never load
#                the 16-GB object.
#
# Ported from the descriptive part of
# Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R. Plots are drawn
# in figures/; the legacy manual row patch of the top-2 marker table and
# the write-back to the frozen object are not carried over.
#
# Usage:
#   Rscript scripts/07_descriptive.R proportions   # metadata only (cached after first read)
#   Rscript scripts/07_descriptive.R source        # loads the analysis object (~16 GB)
#   Rscript scripts/07_descriptive.R markers       # loads the object; long (presto recommended)
#   Rscript scripts/07_descriptive.R embeddings    # loads the object; a few minutes
#   Rscript scripts/07_descriptive.R expression    # loads the object; a few minutes
#   Rscript scripts/07_descriptive.R signature     # loads the cancer-cell object (~9 GB); a few minutes
#   Rscript scripts/07_descriptive.R all           # default: each object read once, all modes

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "all"
modes <- c("proportions", "source", "markers", "embeddings", "expression", "signature", "all")
if (!mode %in% modes) stop("Mode must be one of: ", paste(modes, collapse = ", "))
run <- function(m) mode %in% c(m, "all")

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "descriptive.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$descriptive
C <- cfg$columns
lv <- cfg$levels
cond_levels <- unlist(params$study$conditions)
fov_map <- read_fov_map(root, cond_levels)
out <- function(...) results_path("07_descriptive", ..., root = root, paths = paths)
id_cols <- c("mouse_id", "condition", "tissue_id", "tumor_spp1", "host_spp1")
mouse_ids <- unique(fov_map[, id_cols, with = FALSE])

# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------
obj <- NULL
if (run("source") || run("markers") || run("embeddings") || run("expression")) {
  suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
  obj_file <- legacy_path(paths$inputs[[cfg$input]], paths)
  obj <- read_frozen_rds(obj_file)
  md_all <- as.data.table(obj@meta.data, keep.rownames = "cell_key")
} else {
  md_all <- cached_metadata(cfg$input, root = root, paths = paths)
}
meta_cols <- unlist(C[c("sample", "fov", "niche", "l1", "l2", "slide_numeric")])
missing <- setdiff(meta_cols, names(md_all))
if (length(missing)) stop("Cell metadata lacks: ", paste(missing, collapse = ", "))
cells <- md_all[, c("cell_key", meta_cols), with = FALSE]
rm(md_all); invisible(gc())
invisible(join_mouse_ids(cells, fov_map, sample_col = C$sample, fov_col = C$fov))

# The legacy sample label is the condition; slide_ID_numeric must agree with the FOV map.
if (!identical(as.character(cells[[C$sample]]), as.character(cells$condition)))
  stop(C$sample, " does not equal the condition from fov_map")
slide_from_numeric <- names(cfg$slide_numeric)[match(as.integer(cells[[C$slide_numeric]]), unlist(cfg$slide_numeric))]
if (!identical(slide_from_numeric, as.character(cells$slide_id)))
  stop(C$slide_numeric, " disagrees with the slide in fov_map")

# ---------------------------------------------------------------------------
# 1. Composition tables
# ---------------------------------------------------------------------------
if (run("proportions")) {
  tn_cfg <- cfg$tumor_nodules
  l2_all <- column_levels(cells[[C$l2]])
  niche_all <- column_levels(cells[[C$niche]])
  write_both <- function(tab, dir, file) fwrite(tab, out("proportions", dir, file))

  # 1a. Cell-type composition of every niche, whole dataset and per slide
  #     (legacy margin = 2 tables).
  niche_composition <- function(x) {
    tab <- within_group_composition(x, cat_col = C$l2, group_col = C$niche,
                                    cat_levels = l2_all, group_levels = niche_all)
    res <- tab[, .(`Cell type` = category, Niche = get(C$niche), Percent = percent)]
    list(legacy = res, counts = tab)
  }
  # legacy: slides split by slide_ID_numeric; corrected: by the FOV map (identical, checked above)
  subsets_legacy <- list(Integrated = cells,
                         WTKOM1 = cells[get(C$slide_numeric) == cfg$slide_numeric$WTKOM1],
                         KOKOM1 = cells[get(C$slide_numeric) == cfg$slide_numeric$KOKOM1])
  subsets_new <- list(Integrated = cells, WTKOM1 = cells[slide_id == "WTKOM1"], KOKOM1 = cells[slide_id == "KOKOM1"])
  for (nm in names(subsets_legacy)) {
    f <- paste0(nm, "_celltype.l2_percent_by_niche_assignments.csv")
    write_both(niche_composition(subsets_legacy[[nm]])$legacy, "legacy", f)
    nc <- niche_composition(subsets_new[[nm]])
    write_both(nc$legacy, "corrected", f)
    fwrite(nc$counts[, .(celltype.l2 = category, NicheID = get(C$niche), n_cells = n, niche_total = total, fraction = percent)],
           out("proportions", "corrected", paste0(nm, "_celltype.l2_counts_by_niche.csv")))
  }
  rm(subsets_legacy, subsets_new)

  # 1b. "Tumor nodules only" tables by condition.
  tumor_tables <- function(tn, group_col, rule) {
    lvl <- list(niche = unlist(lv$niche),
                l2 = unlist(tn_cfg[[rule]]$celltype.l2_levels),
                l1 = unlist(tn_cfg[[rule]]$celltype.l1_levels))
    if (rule == "corrected") {   # no cell may be dropped silently by a level list
      for (k in names(lvl)) {
        extra <- setdiff(unique(as.character(tn[[C[[k]]]])), lvl[[k]])
        if (length(extra)) stop("Corrected tumor-nodule cells have ", C[[k]], " outside the level list: ",
                                paste(extra, collapse = ", "), " (edit params.yml descriptive$tumor_nodules)")
      }
    }
    gl <- stats::setNames(list(column_levels(tn[[group_col]])), group_col)
    list(
      niche = composition_table(tn, group_col, C$niche, lvl$niche, gl),
      celltype.l2 = composition_table(tn, group_col, C$l2, lvl$l2, gl),
      celltype.l1 = composition_table(tn, group_col, C$l1, lvl$l1, gl))
  }
  tumor_file <- c(niche = "Tumor_nodules_only_niche_assignments_percent_by_SampleID.csv",
                  celltype.l2 = "Tumor_nodules_only_celltype.l2_percent_by_SampleID.csv",
                  celltype.l1 = "Tumor_nodules_only_celltype.l1_percent_by_SampleID.csv")
  cat_name <- c(niche = "Niche", celltype.l2 = "Cell type", celltype.l1 = "Cell type")

  tn_legacy <- tumor_nodule_cells(cells, C$niche, C$l2, unlist(cfg$liver_niches),
                                  unlist(tn_cfg$legacy$exclude_celltype.l2), strict = FALSE)
  tn_corr <- tumor_nodule_cells(cells, C$niche, C$l2, unlist(cfg$liver_niches),
                                unlist(tn_cfg$corrected$exclude_celltype.l2), strict = TRUE)
  # corrected: keep the listed tumor niches explicitly (the legacy filter also kept any unassigned niche)
  n_other <- sum(!as.character(tn_corr[[C$niche]]) %chin% unlist(lv$niche))
  if (n_other) message(n_other, " cell(s) outside the listed tumor niches removed from the corrected tables")
  tn_corr <- tn_corr[as.character(get(C$niche)) %chin% unlist(lv$niche)]
  cells[, condition := factor(as.character(condition), levels = cond_levels)]
  tn_corr[, condition := factor(as.character(condition), levels = cond_levels)]
  tab_legacy <- tumor_tables(tn_legacy, C$sample, "legacy")
  tab_corr <- tumor_tables(tn_corr, "condition", "corrected")
  cmp <- list()
  for (k in names(tumor_file)) {
    write_both(legacy_columns(tab_legacy[[k]], C$sample, "Sample ID", cat_name[[k]]), "legacy", tumor_file[[k]])
    write_both(legacy_columns(tab_corr[[k]], "condition", "Sample ID", cat_name[[k]]), "corrected", tumor_file[[k]])
    a <- tab_legacy[[k]][, .(condition = as.character(get(C$sample)), category, legacy_n = n,
                             legacy_total = total, legacy_percent = percent)]
    b <- tab_corr[[k]][, .(condition = as.character(condition), category, corrected_n = n,
                           corrected_total = total, corrected_percent = percent)]
    m <- merge(a, b, by = c("condition", "category"), all = TRUE)
    m[, `:=`(table = k, difference_percentage_points = 100 * (corrected_percent - legacy_percent))]
    cmp[[k]] <- m
  }
  cmp <- rbindlist(cmp)
  cmp[, condition := factor(condition, levels = cond_levels)]
  setcolorder(cmp, c("table", "condition", "category"))
  setorder(cmp, table, condition, category)
  fwrite(cmp, out("proportions", "comparison_legacy_vs_corrected.csv"))
  cmp_summary <- cmp[, .(n_rows = .N, max_abs_difference_pp = max(abs(difference_percentage_points), na.rm = TRUE),
                         category_with_max = category[which.max(abs(difference_percentage_points))],
                         condition_with_max = as.character(condition)[which.max(abs(difference_percentage_points))]),
                     by = table]
  fwrite(cmp_summary, out("proportions", "comparison_summary.csv"))

  # 1c. Accounting of the cells in tumor niches under each rule.
  in_tumor_niche <- !(as.character(cells[[C$niche]]) %chin% unlist(cfg$liver_niches))
  acc <- data.table(condition = cells$condition, celltype.l2 = as.character(cells[[C$l2]]),
                    celltype.l1 = as.character(cells[[C$l1]]))[in_tumor_niche, .(n_cells = .N), by = .(condition, celltype.l2, celltype.l1)]
  acc[, `:=`(
    legacy_niche_table = !celltype.l2 %chin% unlist(tn_cfg$legacy$exclude_celltype.l2),
    legacy_celltype.l2_table = !celltype.l2 %chin% unlist(tn_cfg$legacy$exclude_celltype.l2) &
      celltype.l2 %chin% unlist(tn_cfg$legacy$celltype.l2_levels),
    legacy_celltype.l1_table = !celltype.l2 %chin% unlist(tn_cfg$legacy$exclude_celltype.l2) &
      celltype.l1 %chin% unlist(tn_cfg$legacy$celltype.l1_levels),
    corrected_tables = !celltype.l2 %chin% unlist(tn_cfg$corrected$exclude_celltype.l2))]
  acc[, condition_total_in_tumor_niches := sum(n_cells), by = condition]
  setorder(acc, condition, celltype.l2)
  fwrite(acc, out("proportions", "tumor_niche_cell_accounting.csv"))
  fwrite(unique(data.table(celltype.l2 = as.character(cells[[C$l2]]), celltype.l1 = as.character(cells[[C$l1]])))[order(celltype.l1, celltype.l2)],
         out("proportions", "celltype_l2_to_l1_map.csv"))

  # 1d. Per-mouse compositions (corrected cell set) and condition summaries.
  add_ids <- function(tab) {
    tab <- merge(tab, mouse_ids, by = "mouse_id", all.x = TRUE)
    tab[, condition := factor(as.character(condition), levels = cond_levels)]
    tab
  }
  mouse_tabs <- tumor_tables(tn_corr, "mouse_id", "corrected")
  for (k in names(mouse_tabs)) {
    tab <- add_ids(mouse_tabs[[k]])
    kc <- c(niche = "NicheID", celltype.l2 = "celltype.l2", celltype.l1 = "celltype.l1")[[k]]
    setnames(tab, c("category", "n", "total", "percent"), c(kc, "n_cells", "mouse_total_cells", "fraction"))
    setcolorder(tab, c(id_cols, kc))
    setorderv(tab, c(kc, "condition", "mouse_id"))
    fwrite(tab, out("per_mouse", paste0("tumor_nodules_", k, "_fraction_by_mouse.csv")))
    fwrite(setorderv(summarize_mouse_values(tab, by = c(kc, "condition"), value = "fraction"), c(kc, "condition")),
           out("per_mouse", paste0("tumor_nodules_", k, "_fraction_condition_summary.csv")))
  }
  mn <- composition_table(cells, c("mouse_id", C$niche), C$l2, cat_levels = l2_all,
                          group_levels = stats::setNames(list(sort(unique(cells$mouse_id)), niche_all),
                                                         c("mouse_id", C$niche)))
  mn <- add_ids(mn)
  setnames(mn, c(C$niche, "category", "n", "total", "percent"),
           c("NicheID", "celltype.l2", "n_cells", "niche_total_cells", "fraction"))
  setcolorder(mn, c(id_cols, "NicheID", "celltype.l2"))
  setorder(mn, NicheID, celltype.l2, condition, mouse_id)
  fwrite(mn, out("per_mouse", "celltype.l2_fraction_by_niche_and_mouse.csv"))
  fwrite(summarize_mouse_values(mn, by = c("NicheID", "celltype.l2", "condition"), value = "fraction")[order(NicheID, celltype.l2, condition)],
         out("per_mouse", "celltype.l2_fraction_by_niche_condition_summary.csv"))

  # Niche identity across mice (tumor niches; all cells of the niche)
  ni <- niche_identity(mn, niches = unlist(lv$niche), min_cells = cfg$niche_identity$min_cells)
  fwrite(add_ids(ni$by_mouse)[order(NicheID, condition, mouse_id), c(id_cols, setdiff(names(ni$by_mouse), "mouse_id")), with = FALSE],
         out("per_mouse", "niche_identity_by_mouse.csv"))
  fwrite(ni$reference, out("per_mouse", "niche_identity_reference.csv"))
  fwrite(ni$summary, out("per_mouse", "niche_identity_summary.csv"))

  message(sprintf("Proportions: %d cells; %d in tumor nodules (legacy filter), %d (corrected). Max change: %s",
                  nrow(cells), nrow(tn_legacy), nrow(tn_corr),
                  paste(sprintf("%s %.3f pp", cmp_summary$table, cmp_summary$max_abs_difference_pp), collapse = "; ")))
  rm(tn_legacy, tn_corr)
}

# ---------------------------------------------------------------------------
# 2. Transcript source by cell type (Spp1)
# ---------------------------------------------------------------------------
if (run("source")) {
  ts <- cfg$transcript_source
  counts <- LayerData(obj[[ts$assay]], layer = "counts")
  if (!identical(colnames(counts), cells$cell_key)) stop("Count matrix and metadata cells differ")
  missing_genes <- setdiff(unlist(ts$genes), rownames(counts))
  if (length(missing_genes)) stop("Genes absent from ", ts$assay, ": ", paste(missing_genes, collapse = ", "))
  total_counts <- Matrix::colSums(counts)
  by_fov <- c(id_cols, "slide_id", "fov_id", C$niche, C$l1, C$l2)
  for (g in unlist(ts$genes)) {
    gc_ <- as.numeric(counts[g, ])
    fov_tab <- transcript_source_table(cells, gc_, total_counts, by = by_fov)
    setnames(fov_tab, c(C$niche, C$l1, C$l2), c("NicheID", "celltype.l1", "celltype.l2"))
    for (k in c("NicheID", "celltype.l1", "celltype.l2")) set(fov_tab, j = k, value = as.character(fov_tab[[k]]))
    fov_tab[, condition := factor(as.character(condition), levels = cond_levels)]
    setorder(fov_tab, condition, mouse_id, fov_id, NicheID, celltype.l2)
    fwrite(fov_tab, out("transcript_source", paste0(g, "_counts_by_fov_niche_celltype.csv")))

    agg <- function(by) fov_tab[, .(n_cells = sum(n_cells), n_cells_detected = sum(n_cells_detected),
                                    gene_counts = sum(gene_counts), total_counts = sum(total_counts)), by = by]
    pooled <- add_source_shares(agg(c("NicheID", "celltype.l2")), share_within = "NicheID")
    fwrite(pooled[order(NicheID, -share_of_gene_counts)], out("transcript_source", paste0(g, "_source_by_niche_celltype.csv")))

    by_mouse_niche <- add_source_shares(agg(c(id_cols, "NicheID", "celltype.l2")), share_within = c("mouse_id", "NicheID"))
    fwrite(by_mouse_niche[order(NicheID, celltype.l2, condition, mouse_id)],
           out("transcript_source", paste0(g, "_source_by_mouse_niche_celltype.csv")))

    # Spp1 source among all cells of a niche, mouse by mouse (not in the manuscript)
    pmn <- ts$per_mouse_niche
    grp <- if (pmn$group_by == "celltype.l1") "celltype.l1" else "celltype.l2"
    grp_levels <- column_levels(cells[[C[[if (grp == "celltype.l1") "l1" else "l2"]]]])
    for (nch in unlist(pmn$niches)) {
      x <- fov_tab[NicheID == nch, .(n_cells = sum(n_cells), n_cells_detected = sum(n_cells_detected),
                                     gene_counts = sum(gene_counts), total_counts = sum(total_counts)),
                   by = c("mouse_id", grp)]
      grid <- CJ(mouse_id = mouse_ids$mouse_id, group = grp_levels)
      setnames(grid, "group", grp)
      x <- merge(grid, x, by = c("mouse_id", grp), all.x = TRUE)
      for (k in c("n_cells", "n_cells_detected", "gene_counts", "total_counts")) set(x, which(is.na(x[[k]])), k, 0)
      x[, `:=`(niche_cells = sum(n_cells), niche_detected_cells = sum(n_cells_detected),
               niche_gene_counts = sum(gene_counts)), by = mouse_id]
      x[, `:=`(share_of_gene_counts = gene_counts / niche_gene_counts,
               share_of_detected_cells = n_cells_detected / niche_detected_cells,
               share_of_niche_cells = n_cells / niche_cells,
               below_min_niche_cells = niche_cells < pmn$min_niche_cells)]
      x <- merge(mouse_ids, x, by = "mouse_id")
      x[, `:=`(NicheID = nch, condition = factor(as.character(condition), levels = cond_levels))]
      setcolorder(x, c(id_cols, "NicheID", grp))
      setorderv(x, c("condition", "tissue_id", grp))
      fwrite(x, out("transcript_source", paste0(g, "_", nch, "_source_by_mouse_", grp, ".csv")))
      flagged <- unique(x[below_min_niche_cells == TRUE, .(mouse_id, niche_cells)])
      if (nrow(flagged)) message(g, " in ", nch, ": mice below ", pmn$min_niche_cells, " niche cells: ",
                                 paste(sprintf("%s (%d)", flagged$mouse_id, as.integer(flagged$niche_cells)), collapse = ", "))
    }

    tumor_niches <- unlist(lv$niche)
    scoped <- rbind(
      agg(c(id_cols, "celltype.l2"))[, scope := "all_cells"],
      fov_tab[NicheID %chin% tumor_niches, .(n_cells = sum(n_cells), n_cells_detected = sum(n_cells_detected),
              gene_counts = sum(gene_counts), total_counts = sum(total_counts)),
              by = c(id_cols, "celltype.l2")][, scope := "tumor_niches_T1_T8"])
    scoped <- add_source_shares(scoped, share_within = c("scope", "mouse_id"))
    setcolorder(scoped, c("scope", id_cols, "celltype.l2"))
    fwrite(scoped[order(scope, celltype.l2, condition, mouse_id)],
           out("transcript_source", paste0(g, "_by_mouse_celltype.csv")))
    summ <- rbindlist(lapply(c("cpm", "fraction_detected", "share_of_gene_counts"), function(v)
      summarize_mouse_values(scoped, by = c("scope", "celltype.l2", "condition"), value = v)[, metric := v]))
    setcolorder(summ, c("scope", "celltype.l2", "metric", "condition"))
    fwrite(summ[order(scope, celltype.l2, metric, condition)],
           out("transcript_source", paste0(g, "_by_celltype_condition_summary.csv")))
  }
  rm(counts, total_counts); invisible(gc())
  message("Transcript source tables written for: ", paste(unlist(ts$genes), collapse = ", "))
}

# ---------------------------------------------------------------------------
# 3. Marker tables
# ---------------------------------------------------------------------------
if (run("markers")) {
  mk <- cfg$markers
  if (!requireNamespace("presto", quietly = TRUE))
    message("Note: the 'presto' package is not installed; FindAllMarkers will use the much slower base Wilcoxon test.")
  DefaultAssay(obj) <- mk$assay
  timings <- list()
  for (nm in names(mk$sets)) {
    col <- mk$sets[[nm]]
    if (!col %in% colnames(obj@meta.data)) stop("Identity column absent: ", col)
    Idents(obj) <- col
    t0 <- Sys.time()
    res <- FindAllMarkers(obj, only.pos = isTRUE(mk$only_pos), min.pct = mk$min_pct,
                          logfc.threshold = mk$logfc_threshold, verbose = FALSE)
    timings[[nm]] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
    res <- as.data.table(res)
    res[, cluster := as.character(cluster)]
    res[, pct.diff := pct.1 - pct.2]
    fwrite(res, out("markers", paste0("Integrated_", nm, "_markers.csv")))
    fwrite(top_markers(res, mk$top_n, "avg_log2FC"), out("markers", paste0("Integrated_", nm, "_log2FC_top10.markers.csv")))
    fwrite(top_markers(res, mk$top_n, "pct.diff"), out("markers", paste0("Integrated_", nm, "_pct.diff_top10.markers.csv")))
    message(sprintf("Markers %s: %d rows, %.1f min", nm, nrow(res), timings[[nm]]))
  }
}

# ---------------------------------------------------------------------------
# 4. Per-cell plotting table (UMAP, slide coordinates, expression)
# ---------------------------------------------------------------------------
if (run("embeddings")) {
  em <- cfg$embeddings
  if (!em$reduction %in% names(obj@reductions)) stop("Reduction absent: ", em$reduction)
  E <- Embeddings(obj, reduction = em$reduction)[, 1:2]
  if (!identical(rownames(E), cells$cell_key)) stop("Embedding and metadata cells differ")
  md <- as.data.table(obj@meta.data, keep.rownames = "cell_key")
  keep <- unlist(em$columns)
  if (length(miss <- setdiff(keep, names(md)))) stop("Cell metadata lacks: ", paste(miss, collapse = ", "))
  tab <- cbind(cells[, .(cell_key, mouse_id, condition, tissue_id, tumor_spp1, host_spp1, slide_id, fov_id)],
               md[, ..keep], UMAP_1 = E[, 1], UMAP_2 = E[, 2])
  for (k in names(tab)) if (is.factor(tab[[k]])) set(tab, j = k, value = as.character(tab[[k]]))
  X <- LayerData(obj[[em$assay]], layer = em$layer)
  Y <- LayerData(obj[[em$assay]], layer = "counts")
  if (length(miss <- setdiff(unlist(em$genes), rownames(X)))) stop("Genes absent: ", paste(miss, collapse = ", "))
  # Which normalization the data layer holds (reported; the figures show the layer as stored).
  j <- head(which(Matrix::colSums(Y) > 0), 2000L)
  ref <- log1p(t(t(as.matrix(Y[unlist(em$genes), j, drop = FALSE])) / Matrix::colSums(Y[, j]) * 1e4))
  norm_note <- if (isTRUE(all.equal(unname(as.matrix(X[unlist(em$genes), j, drop = FALSE])), unname(ref), tolerance = 1e-6)))
    "LogNormalize (scale 1e4)" else "not LogNormalize(1e4); shown as stored"
  for (g in unlist(em$genes)) {
    set(tab, j = paste0(g, "_data"), value = as.numeric(X[g, ]))
    set(tab, j = paste0(g, "_counts"), value = as.numeric(Y[g, ]))
  }
  dir.create(dirname(out("embeddings", "x")), recursive = TRUE, showWarnings = FALSE)
  fwrite(tab, out("embeddings", "cells_umap_spatial_expression.csv.gz"))
  fwrite(data.table(item = c("reduction", "assay", "layer", "normalization_check", "n_cells"),
                    value = c(em$reduction, em$assay, em$layer, norm_note, nrow(tab))),
         out("embeddings", "embedding_manifest.csv"))
  message("Per-cell plotting table: ", nrow(tab), " cells; ", em$assay, "/", em$layer, ": ", norm_note)
  rm(X, Y, E, md, tab); invisible(gc())
}

# ---------------------------------------------------------------------------
# 5. Expression summaries (dot plots, bars, violins)
# ---------------------------------------------------------------------------
if (run("expression")) {
  ex <- cfg$expression
  X <- LayerData(obj[[ex$assay]], layer = ex$layer)
  md <- obj@meta.data
  if (!identical(rownames(md), colnames(X))) stop("Expression matrix and metadata cells differ")
  dir.create(dirname(out("expression", "x")), recursive = TRUE, showWarnings = FALSE)
  manifest <- list()
  for (id in names(ex$sets)) {
    s <- ex$sets[[id]]
    need <- c(s$group_by, s$split_by, names(s$cells))
    if (length(miss <- setdiff(need, colnames(md)))) stop("Set ", id, ": cell metadata lacks ", paste(miss, collapse = ", "))
    keep <- rep(TRUE, nrow(md))
    for (col in names(s$cells)) {
      vals <- as.character(unlist(s$cells[[col]]))
      if (length(miss <- setdiff(vals, unique(as.character(md[[col]])))))      # a misspelled value must not select fewer cells silently
        stop("Set ", id, ": no cell has ", col, " = ", paste(miss, collapse = ", "))
      keep <- keep & as.character(md[[col]]) %chin% vals
    }
    if (!is.null(s$in_object))                 # only the cells that are also in another object (e.g. the tumor object)
      keep <- keep & rownames(md) %chin% cached_metadata(s$in_object, root = root, paths = paths)$cell_key
    unlabelled <- keep & (is.na(md[[s$group_by]]) | (if (is.null(s$split_by)) FALSE else is.na(md[[s$split_by]])))
    if (any(unlabelled)) {
      message(sprintf("Set %s: %d cells without a value of %s left out", id, sum(unlabelled), paste(c(s$group_by, s$split_by), collapse = " or ")))
      keep <- keep & !unlabelled
    }
    if (!any(keep)) stop("Set ", id, ": no cells")
    genes <- if (!is.null(s$markers)) {
      f <- out("markers", paste0("Integrated_", s$markers$set, "_markers.csv"))
      if (!file.exists(f)) stop("Set ", id, " takes its genes from ", f, " - run mode `markers` first")
      marker_genes(fread(f), s$markers$top_n, s$markers$by)
    } else unlist(s$genes)
    if (length(miss <- setdiff(genes, rownames(X)))) stop("Set ", id, ": genes absent from ", ex$assay, ": ", paste(miss, collapse = ", "))
    grp <- droplevels(factor(md[[s$group_by]][keep])); spl <- if (!is.null(s$split_by)) droplevels(factor(md[[s$split_by]][keep]))
    Xs <- X[genes, keep, drop = FALSE]
    tab <- expression_summary(Xs, grp, spl)
    setnames(tab, c("group", if (!is.null(spl)) "split"), c(s$group_by, s$split_by))
    fwrite(tab, out("expression", paste0(id, ".csv")))
    if (isTRUE(s$per_cell)) {                  # values of every cell, for violins
      pc <- data.table(cell_key = colnames(Xs)); pc[, (s$group_by) := as.character(grp)]
      if (!is.null(spl)) pc[, (s$split_by) := as.character(spl)]
      for (g in genes) set(pc, j = g, value = as.numeric(Xs[g, ]))
      fwrite(pc, out("expression", paste0(id, "_cells.csv.gz")))
    }
    manifest[[id]] <- data.table(set = id, n_cells = sum(keep), n_groups = nlevels(grp), n_genes = length(genes),
                                 group_by = s$group_by, split_by = if (is.null(s$split_by)) "" else s$split_by,
                                 in_object = if (is.null(s$in_object)) "" else s$in_object, assay = ex$assay, layer = ex$layer)
    message(sprintf("Expression set %s: %s cells, %d groups, %d genes", id, format(sum(keep), big.mark = ","), nlevels(grp), length(genes)))
  }
  fwrite(rbindlist(manifest), out("expression", "expression_sets_manifest.csv"))
  rm(X); invisible(gc())
}

# ---------------------------------------------------------------------------
# 6. Gene-signature scores of the cancer cells (Fig. 4O)
# ---------------------------------------------------------------------------
# As Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R computed them:
# the cancer-cell object (Tumor_filtered_09_16_25.rds), NormalizeData on its
# Updated_RNA counts, then AddModuleScore with that assay. The control genes of
# AddModuleScore are drawn from the genes of the object binned by their mean
# expression over its cells, so the score depends on the object: it is computed
# in the same object as in the submitted figure.
if (run("signature")) {
  sg <- cfg$signature
  if (!is.null(obj)) { rm(obj); invisible(gc()) }        # the analysis object is not used here
  suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
  so <- read_frozen_rds(legacy_path(paths$inputs[[sg$input]], paths))
  so@images <- list()                                     # images are not needed (memory)
  DefaultAssay(so) <- sg$assay
  so <- NormalizeData(so, assay = sg$assay, verbose = FALSE)
  grp <- as.character(so@meta.data[[sg$group_by]])
  if (is.null(grp) || anyNA(grp)) stop("Signature: cells without ", sg$group_by)
  if (length(bad <- setdiff(unique(grp), cond_levels))) stop("Signature: unknown ", sg$group_by, " ", paste(bad, collapse = ", "))
  dir.create(dirname(out("signature", "x")), recursive = TRUE, showWarnings = FALSE)
  manifest <- list()
  for (id in names(sg$sets)) {
    s <- sg$sets[[id]]
    genes <- unlist(s$genes)
    used <- intersect(genes, rownames(so[[sg$assay]]))
    if (!length(used)) stop("Signature ", id, ": none of its genes is in ", sg$assay)
    if (length(miss <- setdiff(genes, used))) message("Signature ", id, ": genes not in the panel, left out: ", paste(miss, collapse = ", "))
    so <- AddModuleScore(so, features = list(used), assay = sg$assay, ctrl = s$ctrl, seed = s$seed, name = "signature_score_")
    pc <- data.table(cell_key = colnames(so), group = grp, score = so$signature_score_1)
    so$signature_score_1 <- NULL
    setnames(pc, "group", sg$group_by)
    fwrite(pc, out("signature", paste0(id, "_cells.csv.gz")))
    tests <- signature_tests(pc$score, pc[[sg$group_by]], sg$reference, cond_levels)
    setnames(tests, "group", sg$group_by)
    fwrite(tests, out("signature", paste0(id, "_tests.csv")))
    manifest[[id]] <- data.table(set = id, name = s$name, n_cells = nrow(pc), genes_requested = paste(genes, collapse = ";"),
                                 genes_used = paste(used, collapse = ";"), ctrl = s$ctrl, seed = s$seed, assay = sg$assay,
                                 input = paths$inputs[[sg$input]], seurat = as.character(packageVersion("Seurat")))
    message(sprintf("Signature %s: %s cells, %d of %d genes", id, format(nrow(pc), big.mark = ","), length(used), length(genes)))
  }
  fwrite(rbindlist(manifest), out("signature", "signature_sets_manifest.csv"))
  rm(so); invisible(gc())
}

write_run_log("07_descriptive", root = root,
              extra = c(list(mode = mode, input = paths$inputs[[cfg$input]],
                             figures_use = cfg$tumor_nodules$figures_use,
                             presto = requireNamespace("presto", quietly = TRUE)),
                        if (exists("timings")) list(marker_minutes = paste(names(timings), unlist(timings), sep = "=")) else list()))
