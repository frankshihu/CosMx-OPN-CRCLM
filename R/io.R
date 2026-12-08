# Reading the frozen Seurat objects.
# Functions only: sourcing this file has no side effects.

#' readRDS() for the frozen objects, failing on a damaged read.
#'
#' R checks the gzip checksum while reading an .rds file but only warns
#' ("invalid or incomplete compressed data") and returns the object anyway.
#' On the lab's network volume a read of the 16 GB analysis object once
#' delivered wrong bytes (27 Sep 2026; the file itself is intact, see
#' docs/ANALYSIS_NOTES.md, note 4), so any such warning stops the stage instead of
#' letting the analysis continue on possibly altered data.
read_frozen_rds <- function(file) {
  message("Reading ", file)
  withCallingHandlers(readRDS(file), warning = function(w) {
    if (grepl("compressed data", conditionMessage(w), fixed = TRUE)) {
      stop("Damaged read of ", file, " (", conditionMessage(w), "). The bytes R received do not match ",
           "the file's checksum. Re-run the stage; if it recurs, check the file with `gzip -t` or ",
           "copy it to a local disk and point config/paths.yml at the copy.", call. = FALSE)
    }
  })
}

#' Cell metadata of a frozen object, cached as a compact table.
#'
#' Loading a 10-16 GB Seurat object only to read `meta.data` is slow, so the
#' first call saves the metadata (all columns, `cell_key` = cell name) to
#' results/cache/<key>_meta.rds together with the object's size and mtime.
#' Later calls reuse the cache while the object is unchanged.
#'
#' @param key name of the object under `inputs:` in paths.yml (e.g. "tumor_object").
#' @param cols optional subset of columns to return (cell_key always kept).
cached_metadata <- function(key, cols = NULL, root = pipeline_root(), paths = read_paths(root)) {
  obj_file <- legacy_path(paths$inputs[[key]], paths)
  info <- file.info(obj_file)
  # reader = "strict": caches written before read_frozen_rds() existed are rebuilt once
  stamp <- list(file = obj_file, size = info$size, mtime = format(info$mtime, "%Y-%m-%d %H:%M:%S"), reader = "strict")
  cache <- results_path("cache", paste0(key, "_meta.rds"), root = root, paths = paths)
  md <- NULL
  if (file.exists(cache)) {
    hit <- readRDS(cache)
    if (identical(hit$stamp[c("size", "mtime", "reader")], stamp[c("size", "mtime", "reader")])) md <- hit$meta
  }
  if (is.null(md)) {
    message("Metadata will be cached after this read")
    obj <- read_frozen_rds(obj_file)
    md <- data.table::as.data.table(obj@meta.data, keep.rownames = "cell_key")
    rm(obj); invisible(gc())
    saveRDS(list(stamp = stamp, meta = md), cache, compress = FALSE)
  }
  if (!is.null(cols)) {
    missing <- setdiff(cols, names(md))
    if (length(missing)) stop(key, " metadata lacks: ", paste(missing, collapse = ", "))
    md <- md[, unique(c("cell_key", cols)), with = FALSE]
  }
  md[]
}

#' fread() for a gzip-compressed table. data.table needs R.utils for .gz files;
#' without it the file is piped through gzip (macOS and Linux have it).
fread_gz <- function(file, ...) {
  if (requireNamespace("R.utils", quietly = TRUE)) return(data.table::fread(file, ...))
  data.table::fread(cmd = paste("gzip -dc", shQuote(file)), ...)
}
