#!/usr/bin/env Rscript
# Stage 10 - CellChat: predicted ligand-receptor communication.
#
# This stage also writes mouse-level tables (every tissue piece taken as one
# animal). They are NOT USED IN THE MANUSCRIPT (docs/ANALYSIS_NOTES.md, note 1);
# the manuscript panels read the all-cells tables only.
#
#   Representative FOVs (Fig. 4B-E, 7E, Supplementary Figs. 3-5): the manuscript's
#   prespecified FOVs for T1-T8, all cells, spatially constrained CellChat with
#   coordinates in um (250-um secreted range, 10-um contact range, tolerance
#   = median equivalent cell radius), population.size = TRUE, 100 bootstraps.
#   Mouse-level support (figS_cellchat_mouse.R; not used in the manuscript):
#   every mouse of the niche's dominant condition
#   with >= 100 niche cells in >= 2 FOVs; expression-based CellChat restricted
#   to SPP1/CCL, population.size = FALSE, fixed-seed cap of 1,000 cells per
#   cell type. Recurrence is descriptive; CellChat bootstrap P values are not
#   P values across animals.
#
# Ported from Rscripts/cellchat_analysis_revision_2026.R (R1 revision).
#
#   Centrality (Fig. 4F): sender, receiver, mediator and influencer scores of
#   the cell types in the focal pathways of the representative FOVs, computed
#   from the saved edge table as CellChat computes them (R/cellchat_helpers.R
#   pathway_centrality()). Needs igraph and sna, not CellChat.
#
# Usage:
#   Rscript scripts/10_cellchat.R prepare      # loads the analysis object (~16 GB); extracts selected cells
#   Rscript scripts/10_cellchat.R analyze      # CellChat on the prepared input (resumable)
#   Rscript scripts/10_cellchat.R centrality   # from the tables of `analyze`; seconds
#   Rscript scripts/10_cellchat.R              # all three

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1]] else "all"
if (!mode %in% c("prepare", "analyze", "centrality", "all")) stop("Mode must be prepare, analyze, centrality or all")
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  if (mode != "centrality") { library(CellChat); library(Seurat); library(SeuratObject) }
})
options(stringsAsFactors = FALSE)

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "cellchat_helpers.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$cellchat
out_root <- dirname(results_path("10_cellchat", "x", root = root, paths = paths))
dirs <- lapply(c(input = "00_prepared_input", objects = "01_cellchat_objects", tables = "02_source_data"),
               function(d) { p <- file.path(out_root, d); dir.create(p, recursive = TRUE, showWarnings = FALSE); p })
ck_dir <- file.path(dirs$objects, "mouse_checkpoints"); dir.create(ck_dir, showWarnings = FALSE)
prepared_rds <- file.path(dirs$input, "cellchat_input.rds")

rep_spec <- rbindlist(lapply(cfg$representative, function(r) data.table(
  manuscript_niche = r$niche, SampleID = r$condition, fov = as.character(r$fov), manuscript_panels = r$panels,
  focal_pathway = if (is.null(r$focal_pathway)) NA_character_ else r$focal_pathway)))
sup_spec <- rbindlist(lapply(cfg$support$claims, function(r) data.table(
  manuscript_niche = r$niche, SampleID = r$condition, focal_pathway = r$pathway)))

# ---------------------------------------------------------------------------
prepare_input <- function() {
  obj_file <- legacy_path(paths$inputs[[cfg$input]], paths)
  seu <- read_frozen_rds(obj_file)
  req <- c("SampleID", "fov", "celltype.l2", "NicheID", "x_slide_mm", "y_slide_mm")
  miss <- setdiff(req, colnames(seu@meta.data))
  if (length(miss)) stop("Missing metadata: ", paste(miss, collapse = ", "))

  meta <- seu@meta.data
  meta$cell_id_revision <- rownames(meta)
  for (k in c("SampleID", "fov", "NicheID", "celltype.l2")) meta[[k]] <- as.character(meta[[k]])
  fm <- read_fov_map(root)
  idx <- match(paste(meta$SampleID, meta$fov, sep = "__"), paste(fm$Sample_ID, fm$fov, sep = "__"))
  meta$Tissue_ID <- as.character(fm$tissue_id[idx])
  meta$Slide_ID <- fm$slide_id[idx]
  meta$BioRep_ID <- ifelse(is.na(meta$Tissue_ID), NA_character_, paste(meta$SampleID, meta$Tissue_ID, sep = "__"))
  meta$x_um <- as.numeric(meta$x_slide_mm) * 1000
  meta$y_um <- as.numeric(meta$y_slide_mm) * 1000

  is_rep <- Reduce(`|`, lapply(seq_len(nrow(rep_spec)), function(i)
    meta$SampleID == rep_spec$SampleID[[i]] & meta$fov == rep_spec$fov[[i]]))
  is_sup <- Reduce(`|`, lapply(seq_len(nrow(sup_spec)), function(i)
    meta$SampleID == sup_spec$SampleID[[i]] & meta$NicheID == sup_spec$manuscript_niche[[i]]))
  keep_cells <- rownames(meta)[is_rep | is_sup]
  if (!length(keep_cells)) stop("No cells matched the prespecified CellChat scope")
  if (anyNA(meta[keep_cells, "BioRep_ID"])) stop("Selected cells could not be mapped to a mouse")

  message("Extracting ", cfg$assay, " ", cfg$layer, " for ", length(keep_cells), " cells")
  if (!cfg$layer %in% Layers(seu[[cfg$assay]])) stop(cfg$assay, " has no ", cfg$layer, " layer")
  expr <- LayerData(seu, assay = cfg$assay, layer = cfg$layer)[, keep_cells, drop = FALSE]
  cols <- intersect(c("cell_id_revision", "SampleID", "fov", "celltype.l2", "NicheID", "Tissue_ID", "Slide_ID",
                      "BioRep_ID", "x_um", "y_um", "Area.um2"), colnames(meta))
  md <- meta[keep_cells, cols, drop = FALSE]
  rm(seu, meta); invisible(gc())
  md$celltype.l2 <- factor(md$celltype.l2, levels = intersect(unlist(cfg$celltype_order), unique(md$celltype.l2)))

  rep_inputs <- list()
  rep_manifest <- as.data.frame(rep_spec)
  rep_manifest[, c("n_cells", "dominant_niche_cells", "niche_purity", "Tissue_ID")] <- list(NA_integer_, NA_integer_, NA_real_, NA_character_)
  for (i in seq_len(nrow(rep_spec))) {
    s <- rep_spec[i]
    m <- md[md$SampleID == s$SampleID & md$fov == s$fov, , drop = FALSE]
    rep_inputs[[s$manuscript_niche]] <- list(expression = expr[, rownames(m), drop = FALSE], meta = m)
    rep_manifest$n_cells[[i]] <- nrow(m)
    rep_manifest$dominant_niche_cells[[i]] <- sum(m$NicheID == s$manuscript_niche)
    rep_manifest$niche_purity[[i]] <- mean(m$NicheID == s$manuscript_niche)
    rep_manifest$Tissue_ID[[i]] <- paste(unique(m$Tissue_ID), collapse = "|")
  }

  # Eligibility fixed before CellChat is run: >= min cells in >= min FOVs.
  elig <- list(); sup_inputs <- list()
  set.seed(cfg$seed)
  for (i in seq_len(nrow(sup_spec))) {
    s <- sup_spec[i]
    m0 <- md[md$SampleID == s$SampleID & md$NicheID == s$manuscript_niche, , drop = FALSE]
    by_mouse <- split(m0, m0$BioRep_ID)
    sup_inputs[[s$manuscript_niche]] <- list()
    for (mid in names(by_mouse)) {
      m <- by_mouse[[mid]]
      n_cells <- nrow(m); n_fovs <- length(unique(m$fov))
      ok <- n_cells >= cfg$support$min_niche_cells & n_fovs >= cfg$support$min_niche_fovs
      elig[[length(elig) + 1L]] <- data.frame(manuscript_niche = s$manuscript_niche, focal_pathway = s$focal_pathway,
                                              SampleID = s$SampleID, BioRep_ID = mid,
                                              Tissue_ID = paste(unique(m$Tissue_ID), collapse = "|"),
                                              n_niche_cells = n_cells, n_niche_fovs = n_fovs, eligible = ok)
      if (!ok) next
      ids <- unlist(lapply(split(rownames(m), droplevels(m$celltype.l2)), function(v)
        if (length(v) > cfg$support$max_cells_per_type) sample(v, cfg$support$max_cells_per_type) else v), use.names = FALSE)
      ms <- m[ids, , drop = FALSE]
      sup_inputs[[s$manuscript_niche]][[mid]] <- list(expression = expr[, rownames(ms), drop = FALSE], meta = ms,
                                                      original_cell_count = n_cells, analyzed_cell_count = nrow(ms),
                                                      original_fov_count = n_fovs)
    }
  }
  elig <- do.call(rbind, elig)
  saveRDS(list(created = format(Sys.time()), source = obj_file, assay = cfg$assay, layer = cfg$layer,
               representative_spec = rep_spec, support_spec = sup_spec, representative = rep_inputs,
               support = sup_inputs, eligibility = elig), prepared_rds, compress = TRUE)
  fwrite(rep_manifest, file.path(dirs$input, "representative_fov_manifest.csv"))
  fwrite(elig, file.path(dirs$input, "bioreplicate_eligibility.csv"))
  message("Prepared input: ", prepared_rds)
}

# ---------------------------------------------------------------------------
analyze_input <- function() {
  if (!file.exists(prepared_rds)) stop("Run 'prepare' first: ", prepared_rds)
  prep <- readRDS(prepared_rds)
  rep_objs <- list(); edges <- list(); nets <- list(); roles <- list(); spatial <- list()
  for (niche in names(prep$representative)) {
    f <- file.path(dirs$objects, paste0("representative_", niche, "_cellchat.rds"))
    obj <- if (file.exists(f)) readRDS(f) else {
      message("Representative-FOV CellChat: ", niche)
      o <- build_representative_cellchat(prep$representative[[niche]], niche, cfg)
      saveRDS(o, f, compress = TRUE); o
    }
    rep_objs[[niche]] <- obj
    for (pw in intersect(unlist(cfg$support$pathways), obj@netP$pathways)) {
      edges[[length(edges) + 1L]] <- pathway_edge_table(obj, pw, niche, "spatial_representative_FOV",
                                                        paste0(niche, "_representative"))
    }
    nets[[length(nets) + 1L]] <- interaction_network_table(obj, niche)
    roles[[length(roles) + 1L]] <- signaling_role_table(obj, niche)
    r <- obj@options$revision; p <- obj@options$parameter
    spatial[[length(spatial) + 1L]] <- data.frame(
      manuscript_niche = niche, ratio = r$ratio, tolerance_um = r$tol, minimum_intergroup_distance_um = r$d_min,
      scale_distance = r$scale_distance, interaction_range_um = p$interaction.range,
      contact_range_um = p$contact.range, population_size = p$population.size, distance_use = p$distance.use,
      nboot = p$nboot)
  }
  saveRDS(rep_objs, file.path(dirs$objects, "representative_T1_T8_cellchat_list.rds"), compress = TRUE)
  fwrite(do.call(rbind, edges), file.path(dirs$tables, "representative_pathway_edges.csv"))
  fwrite(do.call(rbind, nets), file.path(dirs$tables, "representative_interaction_networks_T1_T8.csv"))
  fwrite(do.call(rbind, roles), file.path(dirs$tables, "representative_signaling_roles_T1_T8.csv"))
  fwrite(do.call(rbind, spatial), file.path(dirs$tables, "representative_spatial_parameters.csv"))

  sup_objs <- list(); sup_edges <- list()
  for (niche in names(prep$support)) {
    pw <- prep$support_spec$focal_pathway[match(niche, prep$support_spec$manuscript_niche)]
    sup_objs[[niche]] <- list()
    for (mid in names(prep$support[[niche]])) {
      ck <- file.path(ck_dir, paste0(niche, "__", mid, ".rds"))
      obj <- if (file.exists(ck)) readRDS(ck) else {
        message("Mouse-level CellChat: ", niche, " / ", mid)
        o <- build_mouse_support_cellchat(prep$support[[niche]][[mid]], niche, mid, cfg)
        saveRDS(o, ck, compress = TRUE); o
      }
      sup_objs[[niche]][[mid]] <- obj
      sup_edges[[length(sup_edges) + 1L]] <- pathway_edge_table(obj, pw, niche, "mouse_level_expression_support", mid)
    }
  }
  saveRDS(sup_objs, file.path(dirs$objects, "mouse_level_T1_T6_cellchat_list.rds"), compress = TRUE)
  se <- if (length(sup_edges)) do.call(rbind, sup_edges) else data.frame()
  fwrite(se, file.path(dirs$tables, "mouse_level_focal_pathway_edges.csv"))
  claims <- summarize_claims(se, cfg$support$claims)
  fwrite(claims, file.path(dirs$tables, "mouse_level_claim_support.csv"))
  rec <- if (nrow(claims)) do.call(rbind, lapply(split(claims, claims$manuscript_niche), function(d) data.frame(
    manuscript_niche = unique(d$manuscript_niche), claim = unique(d$claim), n_eligible_mice = nrow(d),
    n_mice_detected = sum(d$detected), recurrence_fraction = mean(d$detected),
    median_focal_fraction = median(d$focal_fraction, na.rm = TRUE),
    min_focal_fraction = min(d$focal_fraction, na.rm = TRUE), max_focal_fraction = max(d$focal_fraction, na.rm = TRUE),
    interpretation = "descriptive recurrence across tissue pieces taken as mice; no cell-level inferential test"))) else data.frame()
  fwrite(rec, file.path(dirs$tables, "claim_recurrence_summary.csv"))
  message("Stage 10 analysis complete: ", out_root)
}

# Centrality of the cell types in the saved pathway networks of the representative FOVs.
pathway_centrality_tables <- function() {
  f <- file.path(dirs$tables, c("representative_pathway_edges.csv", "representative_signaling_roles_T1_T8.csv"))
  if (!all(file.exists(f))) stop("Missing ", paste(f[!file.exists(f)], collapse = ", "), " - run mode `analyze` first")
  edges <- fread(f[1]); roles <- fread(f[2])
  out <- rbindlist(lapply(split(edges, by = c("manuscript_niche", "pathway")), function(e) {
    nodes <- ordered_labels(unique(roles[manuscript_niche == e$manuscript_niche[1], celltype]), unlist(cfg$celltype_order))
    cbind(manuscript_niche = e$manuscript_niche[1], pathway = e$pathway[1], pathway_centrality(e, as.character(nodes)))
  }))
  fwrite(out, file.path(dirs$tables, "representative_pathway_centrality.csv"))
  message("Pathway centrality: ", uniqueN(out[, .(manuscript_niche, pathway)]), " networks")
}

if (mode %in% c("prepare", "all")) prepare_input()
if (mode %in% c("analyze", "all")) analyze_input()
if (mode %in% c("centrality", "all")) pathway_centrality_tables()
write_run_log(paste0("10_cellchat_", mode), root = root, extra = list(
  CellChat = if (requireNamespace("CellChat", quietly = TRUE)) as.character(packageVersion("CellChat")) else "not installed",
  seed = cfg$seed, nboot = cfg$nboot))
