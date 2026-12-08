#!/usr/bin/env Rscript
# Run the unit tests: Rscript tests/testthat.R
suppressPackageStartupMessages({
  library(testthat)
  library(data.table)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
Sys.setenv(COSMX_PIPELINE_ROOT = pipeline_root(script_dir))
res <- test_dir(file.path(script_dir, "testthat"), reporter = "summary", stop_on_failure = TRUE)
