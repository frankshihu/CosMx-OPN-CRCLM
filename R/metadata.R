# Sample metadata: FOV -> tissue piece (mouse_id) -> condition.
# Functions only: sourcing this file has no side effects.
#
# Identifier conventions (identical to the R1 revision scripts, so results
# can be compared one-to-one with Integrated/15-23):
#   mouse_id = paste(Sample_ID, Tissue_ID, sep = "__")   (legacy BioRep_ID)
#   fov_id   = paste(slide_id, fov, sep = "__")
# Seurat metadata is joined on Sample_ID + fov, because the fov number is
# unique within a slide and each slide carries two conditions.

#' Parse a condition label such as "KOt-WTm" into tumor/host Spp1 status.
parse_condition <- function(condition) {
  ok <- grepl("^(WT|KO)t-(WT|KO)m$", condition)
  if (!all(ok)) {
    stop("Unrecognized condition label(s): ",
         paste(unique(condition[!ok]), collapse = ", "))
  }
  data.table::data.table(
    condition = condition,
    tumor_spp1 = sub("^(WT|KO)t-.*$", "\\1", condition),
    host_spp1 = sub("^.*-(WT|KO)m$", "\\1", condition)
  )
}

#' Read one AtoMx FOV mapping file (Fov, Tissue_ID, Sample_ID, Slide_ID).
#'
#' The physical slide is taken from `slide_id`, not from the file's Slide_ID
#' column: an earlier version of WTKOM1_fov_mapping.csv changed Slide_ID on
#' every FOV. Disagreement is reported, not silently accepted.
read_fov_mapping <- function(path, slide_id) {
  x <- data.table::fread(path, colClasses = "character")
  required <- c("Fov", "Tissue_ID", "Sample_ID")
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(path, " lacks column(s): ", paste(missing, collapse = ", "))

  file_slide <- if ("Slide_ID" %in% names(x)) unique(x$Slide_ID) else NA_character_
  slide_id_consistent <- length(file_slide) == 1L && identical(file_slide, slide_id)
  if (!slide_id_consistent) {
    warning(basename(path), ": Slide_ID column (", paste(utils::head(file_slide, 3), collapse = ", "),
            if (length(file_slide) > 3) ", ..." else "",
            ") does not equal the physical slide '", slide_id, "'; using '", slide_id, "'.",
            call. = FALSE)
  }

  data.table::data.table(
    slide_id = slide_id,
    fov = as.integer(x$Fov),
    Sample_ID = x$Sample_ID,
    tissue_id = as.integer(x$Tissue_ID),
    slide_id_in_file_consistent = slide_id_consistent
  )
}

#' Combine per-slide mappings into the FOV map (one row per physical FOV).
build_fov_map <- function(mapping_files, condition_levels) {
  stopifnot(is.character(mapping_files), length(names(mapping_files)) == length(mapping_files))
  fm <- data.table::rbindlist(Map(read_fov_mapping, unname(mapping_files), names(mapping_files)))
  cond <- parse_condition(fm$Sample_ID)
  fm[, `:=`(
    condition = factor(Sample_ID, levels = condition_levels),
    tumor_spp1 = factor(cond$tumor_spp1, levels = c("WT", "KO")),
    host_spp1 = factor(cond$host_spp1, levels = c("WT", "KO")),
    mouse_id = paste(Sample_ID, tissue_id, sep = "__"),
    fov_id = paste(slide_id, fov, sep = "__")
  )]
  if (anyNA(fm$condition)) {
    stop("Condition(s) not in params.yml study$conditions: ",
         paste(unique(fm$Sample_ID[is.na(fm$condition)]), collapse = ", "))
  }
  data.table::setorder(fm, slide_id, fov)
  data.table::setcolorder(fm, c("fov_id", "slide_id", "fov", "mouse_id", "Sample_ID",
                                "tissue_id", "condition", "tumor_spp1", "host_spp1"))
  fm[]
}

#' One row per mouse, with FOV coverage.
build_samples <- function(fov_map) {
  s <- fov_map[, .(
    slide_id = unique(slide_id),
    n_fov = .N,
    fov_min = min(fov),
    fov_max = max(fov)
  ), by = .(mouse_id, Sample_ID, tissue_id, condition, tumor_spp1, host_spp1)]
  data.table::setorder(s, condition, tissue_id)
  data.table::setcolorder(s, c("mouse_id", "condition", "tumor_spp1", "host_spp1",
                               "slide_id", "Sample_ID", "tissue_id"))
  s[]
}

#' Validate the design. Returns a character vector of problems (empty = pass).
validate_design <- function(fov_map, samples, params) {
  problems <- character(0)
  add <- function(...) problems <<- c(problems, paste0(...))

  dup <- fov_map[duplicated(fov_id), fov_id]
  if (length(dup)) add("Duplicate FOVs: ", paste(utils::head(dup, 5), collapse = ", "))

  multi <- fov_map[, data.table::uniqueN(mouse_id), by = fov_id][V1 > 1L, fov_id]
  if (length(multi)) add("FOVs mapped to >1 mouse: ", paste(multi, collapse = ", "))

  slides_per_mouse <- samples[, .(n = data.table::uniqueN(slide_id)), by = mouse_id][n > 1L]
  if (nrow(slides_per_mouse)) add("Mice spanning >1 slide: ", paste(slides_per_mouse$mouse_id, collapse = ", "))

  for (sl in names(params$study$slides)) {
    got <- sort(unique(as.character(fov_map[slide_id == sl, Sample_ID])))
    want <- sort(unlist(params$study$slides[[sl]]))
    if (!identical(got, want)) {
      add("Slide ", sl, " carries ", paste(got, collapse = "/"), "; expected ", paste(want, collapse = "/"))
    }
  }

  exp_fov <- unlist(params$study$expected_fovs_per_slide)
  got_fov <- fov_map[, .N, by = slide_id]
  for (sl in names(exp_fov)) {
    n <- got_fov[slide_id == sl, N]
    if (!length(n) || n != exp_fov[[sl]]) add("Slide ", sl, ": ", if (length(n)) n else 0, " FOVs; expected ", exp_fov[[sl]])
  }
  for (sl in unique(fov_map$slide_id)) {
    f <- sort(fov_map[slide_id == sl, fov])
    gaps <- setdiff(seq_len(max(f)), f)
    if (length(gaps)) add("Slide ", sl, ": FOV numbers missing: ", paste(utils::head(gaps, 10), collapse = ", "))
  }

  exp_mice <- unlist(params$study$expected_mice_per_condition)
  got_mice <- samples[, .N, by = condition]
  for (cn in names(exp_mice)) {
    n <- got_mice[condition == cn, N]
    if (!length(n) || n != exp_mice[[cn]]) add(cn, ": ", if (length(n)) n else 0, " mice; expected ", exp_mice[[cn]])
  }
  problems
}

#' Read the committed FOV map with proper types (config/fov_map.csv, or
#' config/fov_map_<name>.csv for design <name>; see active_design()).
read_fov_map <- function(root = pipeline_root(), condition_levels = NULL) {
  f <- design_file("fov_map.csv", root)
  if (!file.exists(f)) stop(f, " not found - run scripts/00_setup_metadata.R first")
  fm <- data.table::fread(f,
                          colClasses = list(character = c("fov_id", "slide_id", "mouse_id", "Sample_ID"),
                                            integer = c("fov", "tissue_id")))
  if (is.null(condition_levels)) condition_levels <- unlist(read_params(root)$study$conditions)
  fm[, `:=`(
    condition = factor(condition, levels = condition_levels),
    tumor_spp1 = factor(tumor_spp1, levels = c("WT", "KO")),
    host_spp1 = factor(host_spp1, levels = c("WT", "KO"))
  )]
  fm[]
}

#' Attach mouse/FOV identifiers to cell metadata.
#'
#' `md` is a data.table of cell metadata (e.g. from a Seurat object) with the
#' condition label in `sample_col` and the per-slide FOV number in `fov_col`.
#' The join key is Sample_ID + fov, as in the R1 revision scripts. Every cell
#' must map to exactly one FOV; otherwise the function stops.
join_mouse_ids <- function(md, fov_map, sample_col = "SampleID", fov_col = "fov") {
  stopifnot(data.table::is.data.table(md), all(c(sample_col, fov_col) %in% names(md)))
  key_md <- paste(as.character(md[[sample_col]]), as.integer(md[[fov_col]]), sep = "||")
  key_fm <- paste(fov_map$Sample_ID, fov_map$fov, sep = "||")
  if (anyDuplicated(key_fm)) stop("fov_map has duplicate Sample_ID + fov keys")
  idx <- match(key_md, key_fm)
  if (anyNA(idx)) {
    stop(sum(is.na(idx)), " cell(s) have a Sample_ID/FOV absent from fov_map, e.g. ",
         paste(utils::head(unique(key_md[is.na(idx)]), 3), collapse = ", "))
  }
  cols <- c("mouse_id", "fov_id", "slide_id", "tissue_id", "condition", "tumor_spp1", "host_spp1")
  clash <- intersect(cols, names(md))
  if (length(clash)) stop("Cell metadata already has column(s): ", paste(clash, collapse = ", "))
  md[, (cols) := lapply(cols, function(k) fov_map[[k]][idx])]
  md[]
}
