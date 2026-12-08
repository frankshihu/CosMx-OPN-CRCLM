# Configuration helpers shared by every stage.
# Functions only: sourcing this file has no side effects.

#' Locate the pipeline root: the nearest parent folder containing
#' config/params.yml. COSMX_PIPELINE_ROOT overrides the search.
pipeline_root <- function(start = getwd()) {
  env <- Sys.getenv("COSMX_PIPELINE_ROOT", unset = "")
  if (nzchar(env)) return(normalizePath(env, mustWork = TRUE))
  dir <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(dir, "config", "params.yml"))) return(dir)
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Cannot find config/params.yml above ", start,
           ". Run from inside the pipeline or set COSMX_PIPELINE_ROOT.")
    }
    dir <- parent
  }
}

#' Name of the active design ("" = the default design).
#'
#' A design is an alternative FOV -> mouse assignment analysed side by side
#' with the default one. With COSMX_DESIGN=<name>, every stage
#'   - reads config/design_<name>.yml, whose `params:` and `paths:` blocks
#'     replace the matching entries of params.yml and paths.yml (the mapping
#'     files, the expected number of mice and a separate `results_dir`);
#'   - uses config/fov_map_<name>.csv and config/samples_<name>.csv.
#' Nothing of the default design is read from or written to its results.
active_design <- function() {
  d <- Sys.getenv("COSMX_DESIGN", unset = "")
  if (nzchar(d) && !grepl("^[A-Za-z0-9_]+$", d)) {
    stop("COSMX_DESIGN may contain letters, digits and '_' only: '", d, "'")
  }
  d
}

#' The overrides of the active design (an empty list for the default design).
read_design <- function(root = pipeline_root()) {
  d <- active_design()
  if (!nzchar(d)) return(list())
  f <- file.path(root, "config", paste0("design_", d, ".yml"))
  if (!file.exists(f)) stop("COSMX_DESIGN=", d, ", but ", f, " does not exist")
  x <- yaml::read_yaml(f)
  unknown <- setdiff(names(x), c("description", "params", "paths"))
  if (length(unknown)) stop(basename(f), ": unknown block(s): ", paste(unknown, collapse = ", "))
  x
}

#' Path of a design-specific config table: config/fov_map.csv for the default
#' design, config/fov_map_<name>.csv for design <name>.
design_file <- function(name, root = pipeline_root()) {
  d <- active_design()
  if (nzchar(d)) name <- sub("(\\.[A-Za-z]+)$", paste0("_", d, "\\1"), name)
  file.path(root, "config", name)
}

#' Read config/params.yml (plus the `params:` overrides of the active design).
read_params <- function(root = pipeline_root()) {
  p <- yaml::read_yaml(file.path(root, "config", "params.yml"))
  ov <- read_design(root)$params
  if (length(ov)) p <- utils::modifyList(p, ov)
  p
}

#' Read config/paths.yml (machine-specific; copied from paths.example.yml).
read_paths <- function(root = pipeline_root()) {
  f <- file.path(root, "config", "paths.yml")
  if (!file.exists(f)) {
    stop("config/paths.yml not found. Copy config/paths.example.yml to ",
         "config/paths.yml and set legacy_root for this machine.")
  }
  p <- yaml::read_yaml(f)
  ov <- read_design(root)$paths
  if (nzchar(active_design())) {
    # a design must write to its own folder, never into the default results
    if (is.null(ov$results_dir) || identical(ov$results_dir, p$results_dir)) {
      stop("config/design_", active_design(), ".yml must set paths$results_dir to a folder other than '",
           p$results_dir, "'")
    }
    p <- utils::modifyList(p, ov)
  }
  p
}

#' Absolute path of a legacy input given its relative path in paths.yml.
legacy_path <- function(rel, paths = read_paths(), must_exist = TRUE) {
  p <- file.path(paths$legacy_root, rel)
  if (must_exist && !file.exists(p)) stop("Input not found: ", p)
  p
}

#' Results directory for a stage, created on demand.
results_path <- function(..., root = pipeline_root(), paths = read_paths(root)) {
  base <- paths$results_dir
  if (!grepl("^(/|[A-Za-z]:)", base)) base <- file.path(root, base)
  p <- file.path(base, ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

#' Write sessionInfo() and a short run record for a stage.
write_run_log <- function(stage, extra = list(), root = pipeline_root()) {
  log_file <- results_path("logs", paste0(stage, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"),
                           root = root)
  lines <- c(
    paste("stage:", stage),
    paste("design:", if (nzchar(active_design())) active_design() else "default"),
    paste("time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("R:", R.version.string),
    vapply(names(extra), function(k) paste0(k, ": ", paste(extra[[k]], collapse = ", ")), ""),
    "",
    utils::capture.output(utils::sessionInfo())
  )
  writeLines(lines, log_file)
  invisible(log_file)
}
