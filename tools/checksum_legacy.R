#!/usr/bin/env Rscript
# Record size, modification time and MD5 of the frozen legacy objects listed
# under `provenance:` in config/paths.yml. Read-only on the legacy tree.
#
# Several objects are 5-16 GB, so a full run can take 30+ minutes on a
# network volume. Existing rows whose size and mtime are unchanged are reused.
#
# Usage: Rscript tools/checksum_legacy.R

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
paths <- read_paths(root)
out <- file.path(root, "docs", "provenance.csv")

targets <- unlist(paths$provenance)
if (!length(targets)) stop("No `provenance:` entries in config/paths.yml")

old <- if (file.exists(out)) fread(out, colClasses = "character") else NULL

rows <- lapply(targets, function(rel) {
  f <- file.path(paths$legacy_root, rel)
  if (!file.exists(f)) {
    warning("Missing: ", rel, call. = FALSE)
    return(data.table(file = rel, bytes = NA_character_, mtime = NA_character_, md5 = NA_character_))
  }
  info <- file.info(f)
  sz <- format(info$size, scientific = FALSE)
  mt <- format(info$mtime, "%Y-%m-%d %H:%M:%S")
  if (!is.null(old)) {
    hit <- old[old$file == rel & old$bytes == sz & old$mtime == mt]
    if (nrow(hit) == 1L && nzchar(hit$md5)) return(hit)
  }
  message(sprintf("md5 %-80s %6.1f GB", rel, info$size / 1024^3))
  data.table(file = rel, bytes = sz, mtime = mt, md5 = unname(tools::md5sum(f)))
})
res <- rbindlist(rows)
fwrite(res, out)
message("Wrote ", out, " (", sum(!is.na(res$md5)), "/", nrow(res), " files hashed)")
