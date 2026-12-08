#!/usr/bin/env Rscript
# Checks that the existing objects were made the way the upstream steps
# (scripts/01-06c) describe, in particular the RECONSTRUCTED steps, for which no
# saved script exists. Reads the existing objects one at a time (read-only) and
# compares their cells and metadata with what the rules of config/upstream.yml
# give. Nothing is recomputed with Seurat; no object is changed.
#
# Each object is read once: its metadata, assay and reduction names are cached in
# results/upstream/verify/cache/ (reused while the object file is unchanged). The
# first run reads about 13 large objects and can take one to two hours; later runs
# take seconds.
#
# Usage:
#   Rscript tools/verify_upstream_lineage.R              all checks
#   Rscript tools/verify_upstream_lineage.R labels final only the named checks
# Checks: reference slides integrated compartments labels final tumor analysis myeloid
# Result: results/upstream/verify/lineage_checks.csv (check, item, status, detail);
# status PASS, FAIL, or NOTE (an input is missing or a fact worth knowing).
# Exit status 1 if a check FAILs.

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("io.R", "upstream.R")) source(file.path(root, "R", f))
paths <- read_paths(root)
u <- upstream_settings(root)
all_checks <- c("reference", "slides", "integrated", "compartments", "labels", "final", "tumor", "analysis", "myeloid")
todo <- commandArgs(trailingOnly = TRUE)
if (!length(todo)) todo <- all_checks
bad <- setdiff(todo, all_checks)
if (length(bad)) stop("Unknown check(s): ", paste(bad, collapse = ", "), ". Known: ", paste(all_checks, collapse = " "))
vout <- function(...) results_path("upstream", "verify", ..., root = root, paths = paths)
lo <- u$legacy_objects

# ---- reading objects (cached) -------------------------------------------------------
obj_info <- function(key, rel) {
  file <- legacy_path(rel, paths, must_exist = FALSE)
  if (!file.exists(file)) return(NULL)
  fi <- file.info(file)
  stamp <- list(size = fi$size, mtime = format(fi$mtime, "%Y-%m-%d %H:%M:%S"))
  cache <- vout("cache", paste0(key, ".rds"))
  if (file.exists(cache)) {
    hit <- readRDS(cache)
    if (identical(hit$stamp, stamp)) return(hit)
  }
  obj <- read_frozen_rds(file)
  info <- list(stamp = stamp, file = file,
               meta = as.data.table(obj@meta.data, keep.rownames = "cell"),
               assays = names(obj@assays), reductions = names(obj@reductions),
               images = tryCatch(names(obj@images), error = function(e) character()))
  rm(obj); invisible(gc())
  saveRDS(info, cache, compress = FALSE)
  info
}
res <- list()
add <- function(check, item, ok, detail = "") {
  status <- if (is.na(ok)) "NOTE" else if (isTRUE(ok)) "PASS" else "FAIL"
  res[[length(res) + 1L]] <<- data.table(check = check, item = item, status = status, detail = detail)
  message(sprintf("[%s] %s / %s %s", status, check, item, if (nzchar(detail)) paste0("- ", detail) else ""))
}
missing_input <- function(check, what) add(check, what, NA, "object not found; check left out")
same_set <- function(a, b) {
  a <- unique(a); b <- unique(b)
  sprintf("%d vs %d cells; %d only in the first, %d only in the second", length(a), length(b),
          length(setdiff(a, b)), length(setdiff(b, a)))
}
chr <- function(x) as.character(x)

# ---- reference ----------------------------------------------------------------------
if ("reference" %in% todo) {
  ref_file <- legacy_path(u$inputs$reference, paths, must_exist = FALSE)
  if (!file.exists(ref_file)) missing_input("reference", "label-transfer reference") else {
    cache <- vout("cache", "reference_celltypes.rds")
    types <- if (file.exists(cache)) readRDS(cache) else {
      r <- read_frozen_rds(ref_file); x <- table(r$celltype); rm(r); invisible(gc()); saveRDS(x, cache); x
    }
    fwrite(data.table(celltype = names(types), cells = as.integer(types)), vout("reference_celltypes.csv"))
    usable <- setdiff(names(types), unlist(u$import$label_transfer$exclude_reference_types))
    add("reference", "cell types", NA, paste(length(types), "types; listed in reference_celltypes.csv"))
    for (sl in names(lo$import)) {
      im <- obj_info(paste0("import_", sl), lo$import[[sl]])
      if (is.null(im)) { missing_input("reference", sl); next }
      pred <- unique(chr(im$meta$predicted.celltype.l1))
      add("reference", paste(sl, "predicted types are reference types"), all(pred %in% usable),
          paste(sum(!pred %in% usable), "predicted type(s) not among the usable reference types",
                if (any(!pred %in% usable)) paste0("(", paste(pred[!pred %in% usable], collapse = ", "), ")") else ""))
    }
  }
}

# ---- slides: import and FastReseg objects ---------------------------------------------
if ("slides" %in% todo) {
  for (sl in names(lo$import)) {
    im <- obj_info(paste0("import_", sl), lo$import[[sl]])
    fr <- obj_info(paste0("fastreseg_", sl), lo$fastreseg[[sl]])
    if (is.null(im)) missing_input("slides", paste(sl, "import")) else {
      tis <- tryCatch(tissue_from_fov(im$meta$fov, u$import$slides[[sl]]$tissue_fovs), error = function(e) conditionMessage(e))
      add("slides", paste(sl, "tissue.id from FOV ranges"), length(tis) == nrow(im$meta) && all(tis == chr(im$meta$tissue.id)),
          paste(sum(tis != chr(im$meta$tissue.id)), "cells differ"))
      add("slides", paste(sl, "label transfer present"), all(c("predicted.celltype.l1", "predicted.celltype.l1.score") %in% names(im$meta)))
    }
    if (is.null(fr)) missing_input("slides", paste(sl, "FastReseg")) else {
      add("slides", paste(sl, "FastReseg assays"), all(c("RNA", "Updated_RNA") %in% fr$assays), paste(fr$assays, collapse = ", "))
      add("slides", paste(sl, "FastReseg cell types"), "updated_celltype" %in% names(fr$meta))
      if (!is.null(im)) add("slides", paste(sl, "FastReseg cells are imported cells"), all(fr$meta$cell %in% im$meta$cell),
                            paste(nrow(fr$meta), "of", nrow(im$meta), "cells kept;", sum(!fr$meta$cell %in% im$meta$cell), "not in the import object"))
    }
  }
}

# ---- integrated object (reconstructed) ---------------------------------------------
integrated <- NULL
if (any(c("integrated", "compartments", "labels", "final") %in% todo)) integrated <- obj_info("integrated", lo$integrated)
if ("integrated" %in% todo) {
  if (is.null(integrated)) missing_input("integrated", "post_fastreseg_revised") else {
    add("integrated", "assays RNA and Updated_RNA", all(c("RNA", "Updated_RNA") %in% integrated$assays), paste(integrated$assays, collapse = ", "))
    res_cols <- paste0("SCT_snn_res.", u$integrate$resolutions)
    add("integrated", "cluster resolutions 0.4-1", all(res_cols %in% names(integrated$meta)),
        paste("missing:", paste(setdiff(res_cols, names(integrated$meta)), collapse = ", ")))
    expect <- character()
    for (sl in names(u$integrate$cell_prefixes)) {
      fr <- obj_info(paste0("fastreseg_", sl), lo$fastreseg[[sl]])
      if (!is.null(fr)) {
        ok <- fr$meta$nCount_Updated_RNA >= u$integrate$min_count_updated_rna
        expect <- c(expect, paste0(u$integrate$cell_prefixes[[sl]], "_", fr$meta$cell[ok]))
      }
    }
    if (length(expect)) add("integrated", paste0("cells = FastReseg cells with >= ", u$integrate$min_count_updated_rna, " resegmented counts, prefixed"),
                            setequal(expect, integrated$meta$cell), same_set(integrated$meta$cell, expect))
    add("integrated", "merge order", identical(sub("_.*", "", integrated$meta$cell[1]), unname(unlist(u$integrate$cell_prefixes))[1]),
        paste("first cell:", integrated$meta$cell[1]))
    add("integrated", "SampleID = tissue.id", all(chr(integrated$meta$SampleID) == chr(integrated$meta$tissue.id)))
  }
}

# ---- compartments (reconstructed) ------------------------------------------------------
if ("compartments" %in% todo && !is.null(integrated)) {
  comp <- compartment_of(integrated$meta$AtoMx_niche_assignments, u$integrate$liver_niches)
  for (cp in c("tumor", "liver")) {
    x <- obj_info(paste0(cp, "_compartment"), lo[[paste0(cp, "_compartment")]])
    if (is.null(x)) { missing_input("compartments", cp); next }
    want <- integrated$meta$cell[comp == cp]
    add("compartments", paste(cp, "= integrated cells of its niches"), setequal(x$meta$cell, want), same_set(x$meta$cell, want))
    add("compartments", paste(cp, "has RNA"), "RNA" %in% x$assays, paste(x$assays, collapse = ", "))
  }
}

# ---- label tables ----------------------------------------------------------------------
read_subcluster_csvs <- function(prefix) {
  dir <- legacy_path(u$inputs$annotation_tables, paths, must_exist = FALSE)
  subdirs <- list.dirs(dir, recursive = FALSE)
  subdirs <- subdirs[grepl(paste0("^", prefix, "_Cluster_[0-9]+$"), basename(subdirs))]
  rbindlist(lapply(subdirs, function(d) {
    k <- sub(".*_Cluster_", "", basename(d))
    f <- file.path(d, paste0(basename(d), "_meta_data.csv"))
    if (!file.exists(f)) return(NULL)
    x <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    data.table(cell = x[[1]], cluster = k, subcluster = chr(x$SCT_snn_res.0.6), label = chr(x$updated_celltype))
  }))
}
if ("labels" %in% todo) {
  common <- u$annotate$common
  for (cp in c("tumor", "liver")) {
    s <- utils::modifyList(common, u$annotate[[cp]])
    f <- legacy_path(u$inputs$label_tables[[cp]], paths, must_exist = FALSE)
    if (!file.exists(f)) { missing_input("labels", paste(cp, "label table")); next }
    tab <- readRDS(f)
    add("labels", paste(cp, "columns"), identical(names(tab), unlist(common$label_columns)), paste(names(tab), collapse = ", "))
    x <- obj_info(paste0(cp, "_compartment"), lo[[paste0(cp, "_compartment")]])
    if (!is.null(x)) add("labels", paste(cp, "rows = compartment cells"), setequal(rownames(tab), x$meta$cell), same_set(rownames(tab), x$meta$cell))
    sub <- read_subcluster_csvs(if (cp == "tumor") "Colon_Cancer" else "Normal")
    if (!nrow(sub)) { missing_input("labels", paste(cp, "subcluster tables")); next }
    # every override of config/upstream.yml is what the subcluster tables hold
    n_bad <- character(); n_absent <- character()
    for (cl in names(s$overrides)) for (sc in names(s$overrides[[cl]])) {
      lab <- sub[cluster == cl & subcluster == sc, unique(label)]
      if (!length(lab)) n_absent <- c(n_absent, paste0(cl, "/", sc))
      else if (!identical(lab, s$overrides[[cl]][[sc]])) n_bad <- c(n_bad, paste0(cl, "/", sc))
    }
    add("labels", paste(cp, "overrides match the subcluster tables"), !length(n_bad),
        paste(length(n_bad), "subcluster(s) differ", if (length(n_bad)) paste0("(cluster/subcluster ", paste(n_bad, collapse = ", "), ")") else ""))
    if (length(n_absent)) add("labels", paste(cp, "overrides of subclusters not in the tables"), NA, paste(n_absent, collapse = ", "))
    # the label table follows from the subcluster tables
    sub <- sub[match(rownames(tab), cell)]
    add("labels", paste(cp, "every cell in one subcluster table"), !anyNA(sub$cell), paste(sum(is.na(sub$cell)), "cells without one"))
    rebuilt <- label_table(data.frame(cell_id = tab$cell_id, slide_ID_numeric = tab$slide_ID_numeric, row.names = rownames(tab)),
                           sub$cluster, sub$label, s, common)
    for (col in c("celltype.l1", "celltype.l2", "Area_N_T", "Sub_Cluter")) {
      d <- sum(chr(rebuilt[[col]]) != chr(tab[[col]]), na.rm = TRUE) + sum(xor(is.na(rebuilt[[col]]), is.na(tab[[col]])))
      add("labels", paste(cp, col, "follows from the subcluster tables"), d == 0L, paste(d, "cells differ"))
    }
    off <- setdiff(unique(chr(tab$celltype.l2)), unlist(u$finalize$celltype_l2_levels))
    add("labels", paste(cp, "labels within the celltype.l2 levels"), !length(off),
        if (length(off)) paste(paste(off, table(chr(tab$celltype.l2))[off], sep = " = ", collapse = ", "), "cells; step 06 stops on these") else "none outside")
  }
}

# ---- final integrated object --------------------------------------------------------
final <- NULL
if (any(c("final", "tumor", "analysis") %in% todo)) final <- obj_info("integrated_final", lo$integrated_final)
if ("final" %in% todo) {
  s <- u$finalize
  if (is.null(final)) missing_input("final", "post_fastreseg_integrated_final_revised") else {
    if (!is.null(integrated)) {
      want <- integrated$meta$cell[chr(integrated$meta[[s$qc_column]]) == "TRUE"]
      add("final", "cells = integrated cells passing QC", setequal(final$meta$cell, want), same_set(final$meta$cell, want))
    }
    nid <- tryCatch(niche_ids(final$meta$AtoMx_niche_assignments, s$niche_map, s$niche_levels), error = function(e) NULL)
    add("final", "NicheID from AtoMx niches", !is.null(nid) && all(chr(nid) == chr(final$meta$NicheID)))
    cid <- relabel(final$meta[[paste0("SCT_snn_res.", s$cluster_resolution)]], s$cluster_merges)
    add("final", "ClusterID from resolution 0.6", all(cid == chr(final$meta$ClusterID)), paste(sum(cid != chr(final$meta$ClusterID)), "cells differ"))
    tabs <- lapply(u$inputs$label_tables, function(rel) { f <- legacy_path(rel, paths, must_exist = FALSE); if (file.exists(f)) readRDS(f) })
    if (all(!vapply(tabs, is.null, TRUE))) {
      lab <- do.call(rbind, unname(tabs))[final$meta$cell, ]
      for (col in c("celltype.l1", "celltype.l2", "Area_N_T")) {
        lv <- if (col == "celltype.l2") unlist(s$celltype_l2_levels) else if (col == "celltype.l1") unlist(s$celltype_l1_levels) else NULL
        want <- if (is.null(lv)) chr(lab[[col]]) else chr(factor(lab[[col]], levels = lv))
        got <- chr(final$meta[[col]])
        d <- sum(xor(is.na(want), is.na(got))) + sum(want != got, na.rm = TRUE)
        add("final", paste(col, "= label tables"), d == 0L, paste(d, "cells differ;", sum(is.na(got)), "NA in the object"))
      }
    }
  }
}

# ---- tumor object and cancer cells ---------------------------------------------------
if ("tumor" %in% todo) {
  s <- u$finalize
  tum <- obj_info("tumor_object", lo$tumor_object)
  if (is.null(final) || is.null(tum)) missing_input("tumor", "final or tumor object") else {
    md <- as.data.frame(final$meta); rownames(md) <- md$cell
    want <- tumor_object_cells(md, s$tumor_object)
    add("tumor", "tumor object = rule on the final object", setequal(tum$meta$cell, want), same_set(tum$meta$cell, want))
    if ("True_cell_type" %in% names(tum$meta)) {
      tc <- true_celltype(tum$meta$celltype.l2, tum$meta$ClusterID, s$tumor_object$celltype_clusters)
      add("tumor", "True_cell_type rule", all(tc == chr(tum$meta$True_cell_type)))
    }
    cc <- obj_info("cancer_cell_object", lo$cancer_cell_object)
    if (is.null(cc)) missing_input("tumor", "cancer-cell object") else {
      want <- md$cell[chr(md$celltype.l1) == s$cancer_cell_object$celltype_l1 & chr(md$ClusterID) %in% unlist(s$cancer_cell_object$clusters)]
      add("tumor", "cancer-cell object = rule on the final object", setequal(cc$meta$cell, want), same_set(cc$meta$cell, want))
    }
  }
}

# ---- analysis object (reconstructed) ---------------------------------------------------
an <- NULL
if (any(c("analysis", "myeloid") %in% todo)) an <- obj_info("analysis_object", lo$analysis_object)
if ("analysis" %in% todo) {
  s <- u$finalize
  if (is.null(an) || is.null(final)) missing_input("analysis", "analysis or final object") else {
    add("analysis", "cells = final integrated object", setequal(an$meta$cell, final$meta$cell), same_set(an$meta$cell, final$meta$cell))
    extra <- setdiff(names(an$meta), names(final$meta)); gone <- setdiff(names(final$meta), names(an$meta))
    add("analysis", "metadata column added", identical(extra, "celltype.l3"), paste("added:", paste(extra, collapse = ", ")))
    drop <- unlist(s$analysis_object$drop_columns)
    add("analysis", "metadata columns removed = config list", setequal(gone, drop),
        paste(length(gone), "removed;", "not in the list:", paste(setdiff(gone, drop), collapse = ", "), "; listed but present:", paste(setdiff(drop, gone), collapse = ", ")))
    m <- match(an$meta$cell, final$meta$cell)
    shared <- setdiff(intersect(names(an$meta), names(final$meta)), "cell")
    diff_cols <- shared[vapply(shared, function(k) !identical(chr(an$meta[[k]]), chr(final$meta[[k]][m])), TRUE)]
    add("analysis", "shared metadata identical", !length(diff_cols), paste(length(diff_cols), "column(s) differ", if (length(diff_cols)) paste0("(", paste(diff_cols, collapse = ", "), ")") else ""))
    add("analysis", "assays", NA, paste(an$assays, collapse = ", "))
    l3 <- celltype_l3(an$meta$celltype.l2, unlist(s$cancer_subtypes), s$analysis_object$l3_join)
    add("analysis", "celltype.l3 rule", identical(chr(l3), chr(an$meta$celltype.l3)), paste(sum(chr(l3) != chr(an$meta$celltype.l3), na.rm = TRUE), "cells differ"))
    add("analysis", "celltype.l3 levels", identical(levels(l3), levels(an$meta$celltype.l3)), paste(levels(an$meta$celltype.l3), collapse = " | "))
  }
}

# ---- myeloid objects (subset reconstructed) ----------------------------------------------
if ("myeloid" %in% todo) {
  s <- u$myeloid
  ms <- obj_info("myeloid_subset", lo$myeloid_subset)
  mo <- obj_info("myeloid_object", lo$myeloid_object)
  if (is.null(ms)) missing_input("myeloid", "Myeloid_subset") else {
    if (!is.null(an)) {
      want <- an$meta$cell[chr(an$meta$celltype.l2) %in% unlist(s$celltypes)]
      add("myeloid", "subset = myeloid types of the analysis object", setequal(ms$meta$cell, want), same_set(ms$meta$cell, want))
    }
    tum <- obj_info("tumor_object", lo$tumor_object)
    if (!is.null(tum)) {
      want <- tum$meta$cell[chr(tum$meta$celltype.l2) %in% unlist(s$celltypes)]
      add("myeloid", "subset = myeloid types of the tumor object", if (setequal(ms$meta$cell, want)) TRUE else NA, same_set(ms$meta$cell, want))
    }
  }
  if (is.null(mo)) missing_input("myeloid", "Myeloid_cleaned") else {
    if (!is.null(ms)) add("myeloid", "cleaned cells are subset cells", all(mo$meta$cell %in% ms$meta$cell), paste(nrow(mo$meta), "of", nrow(ms$meta)))
    kc <- s$keep_clusters_column
    if (kc %in% names(mo$meta)) add("myeloid", "cleaned = kept clusters at resolution 0.4", all(chr(mo$meta[[kc]]) %in% unlist(s$keep_clusters)),
                                    paste("clusters present:", paste(sort(unique(chr(mo$meta[[kc]]))), collapse = ", ")))
    add("myeloid", "Slingshot columns", any(grepl("Lineage|slingshot|Slingshot", names(mo$meta))),
        paste(grep("Lineage|slingshot|Slingshot", names(mo$meta), value = TRUE), collapse = ", "))
  }
}

out <- rbindlist(res)
fwrite(out, vout("lineage_checks.csv"))
cat("\n"); print(out[, .N, by = status])
message("PASS = as the upstream steps say; FAIL = differs; NOTE = information only (a fact worth knowing, or an input not found).")
message("Written: ", vout("lineage_checks.csv"))
if (any(out$status == "FAIL")) quit(status = 1)
