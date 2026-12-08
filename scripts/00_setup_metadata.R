#!/usr/bin/env Rscript
# Stage 00 - sample and field-of-view tables.
#
# Builds, once, the two tables every later stage joins from:
#   config/fov_map.csv  one row per physical FOV (544): slide, FOV, mouse, condition
#   config/samples.csv  one row per mouse (17): condition, genotype factors, FOV coverage
#
# mouse_id = Sample_ID__Tissue_ID names a tissue piece. The mouse-level
# analyses take every piece as one animal; that assignment could not be
# established with certainty, so the manuscript does not use it and analyses
# all cells of a condition together (docs/ANALYSIS_NOTES.md, note 1).
#
# Replaces the FOV-mapping code previously copied into ten revision scripts.
#
# Usage:
#   Rscript scripts/00_setup_metadata.R           # build and write
#   Rscript scripts/00_setup_metadata.R --check   # rebuild and compare with the committed tables

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "metadata.R"))

params <- read_params(root)
paths <- read_paths(root)
mapping_files <- vapply(paths$inputs$fov_mapping, legacy_path, character(1), paths = paths)

fov_map <- build_fov_map(mapping_files, condition_levels = unlist(params$study$conditions))
samples <- build_samples(fov_map)

problems <- validate_design(fov_map, samples, params)
if (length(problems)) {
  stop("Design validation failed:\n  - ", paste(problems, collapse = "\n  - "), call. = FALSE)
}

out_fov <- design_file("fov_map.csv", root)       # fov_map_<name>.csv for a design
out_samples <- design_file("samples.csv", root)

if (check_only) {
  same <- function(new, file) {
    if (!file.exists(file)) return(FALSE)
    old <- fread(file, colClasses = "character")
    new_chr <- new[, lapply(.SD, as.character)]
    isTRUE(all.equal(as.data.frame(old), as.data.frame(new_chr), check.attributes = FALSE))
  }
  ok <- c(fov_map = same(fov_map, out_fov), samples = same(samples, out_samples))
  if (!all(ok)) stop("Committed tables differ from a fresh build: ",
                     paste(names(ok)[!ok], collapse = ", "), call. = FALSE)
  message("Stage 00 check passed: committed config tables match a fresh build.")
} else {
  fwrite(fov_map, out_fov)
  fwrite(samples, out_samples)
  message(sprintf("Wrote %s (%d FOVs) and %s (%d mice).",
                  basename(out_fov), nrow(fov_map), basename(out_samples), nrow(samples)))
}

print(samples[, .(mice = .N, fovs = sum(n_fov)), by = .(condition, slide_id)])

# For a design: list the FOVs whose mouse differs from the default design.
if (nzchar(active_design())) {
  base <- fread(file.path(root, "config", "fov_map.csv"), colClasses = "character")
  ch <- merge(base[, .(fov_id, default_mouse_id = mouse_id)],
              fov_map[, .(fov_id, slide_id, fov, design_mouse_id = mouse_id)], by = "fov_id", all = TRUE)
  ch <- ch[is.na(default_mouse_id) | is.na(design_mouse_id) | default_mouse_id != design_mouse_id]
  setorder(ch, slide_id, fov)
  if (!check_only) fwrite(ch, results_path("00_setup_metadata", "fovs_reassigned_vs_default.csv", root = root, paths = paths))
  message(sprintf("Design '%s': %d of %d FOVs are assigned to a different mouse ID than in the default design.",
                  active_design(), nrow(ch), nrow(fov_map)))
  print(ch[, .(fovs = .N, first_fov = min(fov), last_fov = max(fov)), by = .(slide_id, default_mouse_id, design_mouse_id)])
}

write_run_log("00_setup_metadata", root = root, extra = list(
  mode = if (check_only) "check" else "build",
  mapping_files = mapping_files,
  mapping_md5 = unname(tools::md5sum(mapping_files)),
  n_fov = nrow(fov_map),
  n_mice = nrow(samples)
))
