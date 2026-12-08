source(file.path(pipeline_root(), "R", "metadata.R"))

write_map <- function(dir, name, rows) {
  f <- file.path(dir, name)
  data.table::fwrite(data.table::as.data.table(rows), f)
  f
}

toy_params <- list(study = list(
  conditions = c("WTt-WTm", "WTt-KOm", "KOt-WTm", "KOt-KOm"),
  slides = list(S1 = c("WTt-WTm", "WTt-KOm")),
  expected_mice_per_condition = list(`WTt-WTm` = 2, `WTt-KOm` = 1),
  expected_fovs_per_slide = list(S1 = 4)
))

toy_rows <- list(Fov = 1:4, Tissue_ID = c(1, 1, 2, 3),
                 Sample_ID = c("WTt-WTm", "WTt-WTm", "WTt-WTm", "WTt-KOm"),
                 Slide_ID = "S1")

test_that("parse_condition splits tumor and host genotype", {
  x <- parse_condition(c("WTt-KOm", "KOt-WTm"))
  expect_equal(x$tumor_spp1, c("WT", "KO"))
  expect_equal(x$host_spp1, c("KO", "WT"))
  expect_error(parse_condition("WT-KO"), "Unrecognized")
})

test_that("identifiers match the legacy BioRep_ID convention", {
  d <- withr::local_tempdir()
  fm <- build_fov_map(c(S1 = write_map(d, "m.csv", toy_rows)), toy_params$study$conditions)
  expect_equal(fm$mouse_id, c("WTt-WTm__1", "WTt-WTm__1", "WTt-WTm__2", "WTt-KOm__3"))
  expect_equal(fm$fov_id[1], "S1__1")
  s <- build_samples(fm)
  expect_equal(nrow(s), 3L)
  expect_equal(sum(s$n_fov), 4L)
  expect_length(validate_design(fm, s, toy_params), 0L)
})

test_that("a per-FOV Slide_ID column is overridden with a warning", {
  d <- withr::local_tempdir()
  bad <- toy_rows; bad$Slide_ID <- paste0("S", 1:4)
  expect_warning(fm <- build_fov_map(c(S1 = write_map(d, "m.csv", bad)), toy_params$study$conditions),
                 "does not equal the physical slide")
  expect_true(all(fm$slide_id == "S1"))
  expect_false(any(fm$slide_id_in_file_consistent))
})

test_that("validation catches duplicate FOVs, gaps and wrong mouse counts", {
  d <- withr::local_tempdir()
  bad <- toy_rows; bad$Fov <- c(1, 1, 3, 5)
  fm <- build_fov_map(c(S1 = write_map(d, "m.csv", bad)), toy_params$study$conditions)
  p <- validate_design(fm, build_samples(fm), toy_params)
  expect_true(any(grepl("Duplicate FOVs", p)))
  expect_true(any(grepl("missing", p)))

  p2 <- toy_params; p2$study$expected_mice_per_condition$`WTt-KOm` <- 5
  fm2 <- build_fov_map(c(S1 = write_map(d, "m2.csv", toy_rows)), toy_params$study$conditions)
  expect_true(any(grepl("WTt-KOm: 1 mice; expected 5", validate_design(fm2, build_samples(fm2), p2))))
})
