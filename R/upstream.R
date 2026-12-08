# Helpers of the upstream steps (scripts/01_reference.R ... 06c_myeloid_object.R):
# the steps that built the analysis objects from the AtoMx exports. Settings are
# in config/upstream.yml; docs/UPSTREAM.md describes the chain.
# Functions only: sourcing this file has no side effects. The functions in the
# first part need base R and data.table only (unit-tested); those in the second
# part call Seurat, harmony or FastReseg and are loaded with them.

# ---- settings, inputs, outputs ---------------------------------------------------

#' Read config/upstream.yml.
upstream_settings <- function(root = pipeline_root()) {
  yaml::read_yaml(file.path(root, "config", "upstream.yml"))
}

#' Output file of an upstream step: results/upstream/<step>/<file>. An existing
#' file is never replaced: the step stops instead (delete or rename it first).
upstream_out <- function(step, file, root = pipeline_root(), paths = read_paths(root), overwrite = FALSE) {
  p <- results_path("upstream", step, file, root = root, paths = paths)
  if (!overwrite && file.exists(p)) {
    stop("Output exists, not replaced: ", p, ". Move it away to run this step again.", call. = FALSE)
  }
  p
}

#' Options of an upstream script: `--check` (inputs and packages only),
#' `--from-legacy` (start from the existing objects named under legacy_objects:),
#' plus the positional arguments.
upstream_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  flags <- args[startsWith(args, "--")]
  known <- c("--check", "--from-legacy", "--recompute-labels")
  bad <- setdiff(flags, known)
  if (length(bad)) stop("Unknown option(s): ", paste(bad, collapse = ", "), ". Known: ", paste(known, collapse = ", "))
  list(check = "--check" %in% flags, from_legacy = "--from-legacy" %in% flags,
       recompute_labels = "--recompute-labels" %in% flags,
       positional = args[!startsWith(args, "--")])
}

#' Report whether the inputs and packages of a step are there; with `write`, the
#' table goes to results/upstream/<step>/input_check.csv. Returns TRUE if all are.
#' @param files named character vector of absolute paths
#' @param pkgs character vector of package names
upstream_check <- function(step, files, pkgs = character(), write = TRUE, root = pipeline_root(), paths = read_paths(root)) {
  tab <- data.frame(
    kind = c(rep("input", length(files)), rep("package", length(pkgs))),
    name = c(names(files), pkgs),
    location = c(unname(files), rep("", length(pkgs))),
    present = c(file.exists(files), vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)),
    stringsAsFactors = FALSE
  )
  tab$size_GB <- ifelse(tab$kind == "input" & tab$present, round(file.size(tab$location) / 1e9, 3), NA)
  print(tab[, c("kind", "name", "present", "size_GB", "location")], row.names = FALSE)
  if (write) {
    out <- results_path("upstream", step, "input_check.csv", root = root, paths = paths)
    utils::write.csv(tab, out, row.names = FALSE)
    message("Written: ", out)
  }
  ok <- all(tab$present)
  message(step, ": ", if (ok) "all inputs and packages present" else
    paste("MISSING:", paste(tab$name[!tab$present], collapse = ", ")))
  invisible(ok)
}

#' Stop with a clear message unless the packages are installed.
need_packages <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("Missing R package(s): ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

# ---- pure helpers (unit-tested) -------------------------------------------------

#' Factor with numerically sorted levels ("0","1","2",...,"10"), as in the original scripts.
factor_numeric <- function(x) {
  x <- as.character(x)
  factor(x, levels = as.character(sort(unique(as.numeric(x)))))
}

#' Tissue piece of each cell from its FOV, given inclusive FOV ranges per piece.
#' Unlike the original ifelse() (which put every other FOV in the second piece), a
#' FOV outside all ranges is an error.
#' @param ranges named list: piece -> c(first FOV, last FOV)
tissue_from_fov <- function(fov, ranges) {
  f <- as.integer(as.character(fov))
  rr <- lapply(ranges, function(r) as.integer(unlist(r)))
  if (any(vapply(rr, function(r) length(r) != 2L || r[1] > r[2], TRUE))) stop("Each FOV range must be c(first, last)")
  lo <- vapply(rr, `[`, 1L, 1L); hi <- vapply(rr, `[`, 1L, 2L)
  o <- order(lo)
  if (length(o) > 1L && any(lo[o][-1] <= hi[o][-length(o)])) stop("FOV ranges overlap")
  out <- rep(NA_character_, length(f))
  for (nm in names(rr)) out[!is.na(f) & f >= rr[[nm]][1] & f <= rr[[nm]][2]] <- nm
  if (anyNA(out)) stop("FOV(s) outside every range: ", paste(utils::head(unique(fov[is.na(out)]), 10), collapse = ", "))
  out
}

#' Remove metadata columns by position and report which ones were removed.
#' The original scripts removed and renamed the AtoMx columns by position; the
#' names removed are returned in attribute "dropped" so a run records them.
drop_columns_by_position <- function(df, positions) {
  positions <- as.integer(unlist(positions))
  if (any(positions < 1L | positions > ncol(df))) {
    stop("Column position(s) outside 1..", ncol(df), ": ", paste(positions[positions < 1L | positions > ncol(df)], collapse = ", "),
         ". The metadata layout differs from the one the original script was written for.")
  }
  dropped <- names(df)[positions]
  out <- df[, -positions, drop = FALSE]
  attr(out, "dropped") <- dropped
  out
}

#' Rename metadata columns by position (after drop_columns_by_position).
rename_columns_by_position <- function(df, positions, new_names) {
  positions <- as.integer(unlist(positions)); new_names <- as.character(unlist(new_names))
  if (length(positions) != length(new_names)) stop("positions and names differ in length")
  if (any(positions > ncol(df))) stop("Column position(s) outside 1..", ncol(df))
  old <- names(df)[positions]
  names(df)[positions] <- new_names
  attr(df, "renamed") <- stats::setNames(new_names, old)
  df
}

#' Replace values through a named map (names = old values); other values stay.
#' Applied to a character vector, the result is character.
relabel <- function(x, map) {
  map <- unlist(map)
  x <- as.character(x)
  if (!length(map)) return(x)
  hit <- x %in% names(map)
  x[hit] <- unname(map[x[hit]])
  x
}

#' Merge cluster ids in steps, as consecutive RenameIdents() calls did
#' (e.g. list(c("21"="5", ...), c("23"="21")): 23 becomes 21 after 21 became 5).
merge_clusters <- function(x, steps) {
  x <- as.character(x)
  for (m in steps) x <- relabel(x, m)
  x
}

#' Subcluster overrides of the cell-type annotation.
#' For each cluster named in `overrides`, cells of the listed subclusters get the
#' given label; all other cells keep `base`.
#' @param overrides named list: cluster -> named list/vector subcluster -> label
apply_subcluster_overrides <- function(base, cluster, subcluster, overrides) {
  out <- as.character(base); cluster <- as.character(cluster); subcluster <- as.character(subcluster)
  if (length(cluster) != length(out) || length(subcluster) != length(out)) stop("base, cluster and subcluster differ in length")
  for (cl in names(overrides)) {
    rule <- unlist(overrides[[cl]])
    hit <- cluster == cl & subcluster %in% names(rule)
    out[hit] <- unname(rule[subcluster[hit]])
  }
  out
}

#' Sequential fixed-text replacements (the original gsub("cells", "Cells") etc.).
text_replace <- function(x, map) {
  x <- as.character(x)
  for (k in names(map)) x <- gsub(k, map[[k]], x, fixed = TRUE)
  x
}

#' Label table of one compartment (rows = cells), as saved by the annotation
#' scripts: cell_id, slide_ID_numeric, celltype.l1, celltype.l2, Area_N_T,
#' Sub_Cluter (sic; holds the cluster with a T. or N. prefix). Order: text
#' replacements, label fixes, celltype.l1 from celltype.l2, final renames of celltype.l2.
label_table <- function(meta, cluster, l2, settings, common) {
  l2 <- text_replace(l2, common$l2_text_replace)
  l2 <- relabel(l2, settings$label_fixes)
  l1 <- relabel(l2, common$l1_from_l2)
  l2 <- relabel(l2, settings$l2_final_rename)
  cluster <- as.character(cluster)
  tab <- data.frame(
    cell_id = meta$cell_id,
    slide_ID_numeric = meta$slide_ID_numeric,
    celltype.l1 = l1,
    celltype.l2 = l2,
    Area_N_T = ifelse(cluster %in% unlist(settings$interface_clusters), "Tumor-Liver Interface", settings$area_default),
    Sub_Cluter = paste0(settings$subcluster_prefix, cluster),
    row.names = rownames(meta), stringsAsFactors = FALSE
  )
  tab[, unlist(common$label_columns), drop = FALSE]
}

#' Niche names T1-T8, L1-L2 from the AtoMx niches.
niche_ids <- function(niche, map, levels) {
  out <- relabel(niche, map)
  if (!all(out %in% levels)) stop("Unmapped niche(s): ", paste(unique(out[!out %in% levels]), collapse = ", "))
  factor(out, levels = unlist(levels))
}

#' Compartment of each cell: "liver" for the AtoMx niches of normal liver, else "tumor".
compartment_of <- function(niche, liver_niches) {
  ifelse(as.character(niche) %in% unlist(liver_niches), "liver", "tumor")
}

#' Cell type kept in the tumor object: a cell keeps its celltype.l2 when its
#' cluster (ClusterID) is one listed for that type, and is "Mixed" otherwise.
true_celltype <- function(l2, cluster, rules) {
  l2 <- as.character(l2); cluster <- as.character(cluster)
  out <- rep("Mixed", length(l2))
  for (ct in names(rules)) {
    hit <- !is.na(l2) & l2 == ct & cluster %in% unlist(rules[[ct]])
    out[hit] <- ct
  }
  out
}

#' Cells of the tumor object, from the metadata of the final integrated object.
tumor_object_cells <- function(meta, rules) {
  keep <- meta$Area_N_T %in% unlist(rules$areas) & !(as.character(meta$NicheID) %in% unlist(rules$drop_niches))
  tc <- true_celltype(meta$celltype.l2, meta$ClusterID, rules$celltype_clusters)
  keep <- keep & tc != "Mixed" & !(as.character(meta$celltype.l2) %in% unlist(rules$drop_celltypes))
  rownames(meta)[keep]
}

#' celltype.l3 of the analysis object: the cancer-cell types of celltype.l2 joined.
celltype_l3 <- function(l2, cancer_subtypes, joined = "Colon Cancer Cells") {
  lv <- if (is.factor(l2)) levels(l2) else sort(unique(as.character(l2)))
  x <- relabel(l2, stats::setNames(rep(joined, length(cancer_subtypes)), cancer_subtypes))
  lv <- unique(c(joined, setdiff(lv, cancer_subtypes)))
  droplevels(factor(x, levels = lv))
}

#' Write one transcript file per FOV for FastReseg and return its file table.
#' @param tx data.table with columns transcript_id, cell, x_global_px, y_global_px, z, target, fov
write_per_fov_transcripts <- function(tx, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  fovs <- unique(tx[["fov"]])
  info <- lapply(fovs, function(f) {
    p <- file.path(dir, paste0("fov_", f, "_tx_data.csv"))
    data.table::fwrite(tx[tx[["fov"]] == f, ], p)
    data.frame(file_path = p, slide = 1, fov = f, stage_X = 0, stage_Y = 0, stringsAsFactors = FALSE)
  })
  do.call(rbind, info)
}

#' KOKOM1: drop the transcripts of SVM class 0 from the files written by
#' fastReseg_flag_all_errors(), which names them <row>_flagged_transDF.csv after
#' the row of the file table. Returns the file table pointing at the filtered files.
#' The original script pointed row i at <FOV id>_flagged_transDF.csv; this is the
#' same file only when the FOV id equals the row number, which the result records
#' in attribute "fov_equals_row".
filter_svm_class0 <- function(info, flag_dir, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- info
  for (i in seq_len(nrow(info))) {
    src <- file.path(flag_dir, paste0(i, "_flagged_transDF.csv"))
    if (!file.exists(src)) stop("Not found: ", src)
    dt <- data.table::fread(src, colClasses = list(character = "UMI_transID"))
    dst <- file.path(out_dir, paste0(i, "_flagged_transDF.csv"))
    data.table::fwrite(dt[dt[["SVM_class"]] != 0, ], dst)
    out$file_path[i] <- dst
  }
  attr(out, "fov_equals_row") <- isTRUE(all(as.character(info$fov) == as.character(seq_len(nrow(info)))))
  out
}

#' Gene x cell count matrix from FastReseg's <n>_updated_transDF.csv files
#' (one transcript per row). Ported from the WTKOM1 script (make_gene_by_cell_stream).
gene_by_cell_from_transcripts <- function(folder, pattern = "^[0-9]+_updated_transDF\\.csv$",
                                          cell_col = "updated_cellID", gene_col = "target") {
  files <- list.files(folder, pattern = pattern, full.names = TRUE)
  if (!length(files)) stop("No files matching ", pattern, " in ", folder)
  parts <- lapply(files, function(f) {
    dt <- data.table::fread(f, select = c(cell_col, gene_col), colClasses = "character", showProgress = FALSE)
    data.table::setnames(dt, c(cell_col, gene_col), c("Cell", "Gene"))
    dt[!(is.na(Cell) | is.na(Gene) | Cell == "" | Gene == ""), .N, by = .(Gene, Cell)]
  })
  all <- data.table::rbindlist(parts)[, .(N = sum(N)), by = .(Gene, Cell)]
  genes <- unique(all$Gene); cells <- unique(all$Cell)
  Matrix::sparseMatrix(i = match(all$Gene, genes), j = match(all$Cell, cells), x = all$N,
                       dims = c(length(genes), length(cells)), dimnames = list(genes, cells))
}

#' Mean counts per cell type (genes in columns), the profile FastReseg derives.
mean_profiles <- function(counts_cells_by_genes, celltype) {
  ct <- as.character(celltype)
  levs <- unique(ct)
  out <- t(vapply(levs, function(k) Matrix::colMeans(counts_cells_by_genes[ct == k, , drop = FALSE]),
                  numeric(ncol(counts_cells_by_genes))))
  dimnames(out) <- list(levs, colnames(counts_cells_by_genes))
  out
}

# ---- Seurat steps (need Seurat, SeuratObject, harmony) -----------------------------

#' The processing used at every stage of the original scripts: NormalizeData and
#' ScaleData on `assay`, SCTransform of `assay` (all genes returned), PCA on all
#' genes, Harmony, neighbours, clusters at several resolutions, UMAP; cluster
#' columns as numerically ordered factors.
#' @param s settings with npcs, dims, harmony_by, resolutions, umap$method, umap$repulsion_strength
seurat_standard <- function(obj, assay, s, umap = TRUE) {
  Seurat::DefaultAssay(obj) <- assay
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, features = rownames(obj), verbose = FALSE)
  obj <- Seurat::SCTransform(obj, assay = assay, clip.range = c(-10, 10), return.only.var.genes = FALSE, verbose = FALSE)
  seurat_cluster(obj, s, umap = umap)
}

#' PCA, Harmony, clusters and UMAP on the SCT assay already in `obj`
#' (the subclustering of the annotation scripts).
seurat_cluster <- function(obj, s, umap = TRUE, resolutions = s$resolutions) {
  Seurat::DefaultAssay(obj) <- "SCT"
  obj <- Seurat::RunPCA(obj, npcs = s$npcs, features = rownames(obj), verbose = FALSE)
  obj <- harmony::RunHarmony(obj, group.by.vars = s$harmony_by, verbose = FALSE)
  dims <- seq_len(s$dims)
  obj <- Seurat::FindNeighbors(obj, dims = dims, reduction = "harmony", verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = unlist(resolutions), verbose = FALSE)
  for (r in unlist(resolutions)) {
    col <- paste0("SCT_snn_res.", r)
    obj@meta.data[[col]] <- factor_numeric(obj@meta.data[[col]])
  }
  if (umap) {
    obj <- Seurat::RunUMAP(obj, dims = dims, reduction = "harmony", reduction.name = "harmony_umap",
                           umap.method = s$umap$method, repulsion.strength = s$umap$repulsion_strength, verbose = FALSE)
  }
  obj
}

#' Counts of an assay (Seurat 5 `layer`; Seurat 4 `slot`).
assay_counts <- function(obj, assay) {
  tryCatch(Seurat::GetAssayData(obj, assay = assay, layer = "counts"),
           error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = "counts"))
}

#' Keep a subset of cells (by name) of a Seurat object, checking they all exist.
subset_cells <- function(obj, cells) {
  miss <- setdiff(cells, colnames(obj))
  if (length(miss)) stop(length(miss), " cell(s) not in the object, e.g. ", miss[1])
  subset(obj, cells = cells)
}

#' Save an object of an upstream step (never over an existing file) and log it.
upstream_save <- function(obj, step, file, root = pipeline_root(), paths = read_paths(root)) {
  p <- upstream_out(step, file, root = root, paths = paths)
  message("Saving ", p)
  saveRDS(obj, p)
  invisible(p)
}
