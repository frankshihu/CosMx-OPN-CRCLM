# Design overlays (COSMX_DESIGN): an alternative FOV -> mouse assignment must
# read its own config tables and write to its own results folder.

make_root <- function() {
  root <- file.path(tempfile("design_root_")); dir.create(file.path(root, "config"), recursive = TRUE)
  yaml::write_yaml(list(seed = 1L, study = list(expected_mice_per_condition = list(A = 4L, B = 5L), conditions = c("A", "B"))),
                   file.path(root, "config", "params.yml"))
  yaml::write_yaml(list(legacy_root = root, results_dir = "results",
                        inputs = list(fov_mapping = list(S1 = "map.csv"), analysis_object = "obj.rds")),
                   file.path(root, "config", "paths.yml"))
  root
}
with_design <- function(name, code) {
  old <- Sys.getenv("COSMX_DESIGN", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("COSMX_DESIGN") else Sys.setenv(COSMX_DESIGN = old))
  if (is.null(name)) Sys.unsetenv("COSMX_DESIGN") else Sys.setenv(COSMX_DESIGN = name)
  force(code)
}

test_that("the default design ignores design files", {
  root <- make_root()
  yaml::write_yaml(list(paths = list(results_dir = "results_x")), file.path(root, "config", "design_x.yml"))
  with_design(NULL, {
    expect_equal(read_paths(root)$results_dir, "results")
    expect_equal(basename(design_file("fov_map.csv", root)), "fov_map.csv")
    expect_equal(read_params(root)$study$expected_mice_per_condition$A, 4L)
  })
})

test_that("a design overrides only the entries it names", {
  root <- make_root()
  yaml::write_yaml(list(description = "test",
                        paths = list(results_dir = "results_x", inputs = list(fov_mapping = list(S1 = "map_revised.csv"))),
                        params = list(study = list(expected_mice_per_condition = list(A = 3L)))),
                   file.path(root, "config", "design_x.yml"))
  with_design("x", {
    p <- read_paths(root); q <- read_params(root)
    expect_equal(p$results_dir, "results_x")
    expect_equal(p$inputs$fov_mapping$S1, "map_revised.csv")
    expect_equal(p$inputs$analysis_object, "obj.rds")              # untouched
    expect_equal(q$study$expected_mice_per_condition, list(A = 3L, B = 5L))
    expect_equal(q$study$conditions, c("A", "B"))
    expect_equal(basename(design_file("fov_map.csv", root)), "fov_map_x.csv")
    expect_match(results_path("08", "t.csv", root = root), "results_x/08/t.csv$")
  })
})

test_that("a design cannot write into the default results or be misnamed", {
  root <- make_root()
  yaml::write_yaml(list(params = list(seed = 2L)), file.path(root, "config", "design_a.yml"))
  yaml::write_yaml(list(paths = list(results_dir = "results")), file.path(root, "config", "design_b.yml"))
  yaml::write_yaml(list(paths = list(results_dir = "r"), extra = 1), file.path(root, "config", "design_c.yml"))
  with_design("a", expect_error(read_paths(root), "results_dir"))
  with_design("b", expect_error(read_paths(root), "results_dir"))
  with_design("c", expect_error(read_paths(root), "unknown block"))
  with_design("missing", expect_error(read_params(root), "does not exist"))
  with_design("../x", expect_error(read_params(root), "letters, digits"))
})
