# Unit tests: expression summaries (dot plots), marker gene choice, the image
# manifest and field selection, pathway centrality, and the plot builders that
# go with them.
root <- Sys.getenv("COSMX_PIPELINE_ROOT")
for (f in c("config.R", "descriptive.R", "fov_images.R", "cellchat_helpers.R", "plotting.R", "plot_descriptive.R", "plot_cellchat.R"))
  source(file.path(root, "R", f))

toy_matrix <- function(seed = 1, genes = 6, cells = 300) {
  set.seed(seed)
  counts <- matrix(rpois(genes * cells, rep(c(0.2, 1, 3), length.out = genes)), genes, cells,
                   dimnames = list(paste0("g", seq_len(genes)), paste0("c", seq_len(cells))))
  X <- log1p(1e4 * sweep(counts, 2, pmax(colSums(counts), 1), "/"))
  Matrix::Matrix(X, sparse = TRUE)
}

test_that("expression_summary gives the statistics of a dot plot", {
  X <- toy_matrix(); grp <- factor(rep(c("a", "b", "c"), each = 100), levels = c("c", "a", "b"))
  s <- expression_summary(X, grp)
  expect_equal(nrow(s), 18L)
  expect_false("split" %in% names(s))
  dense <- as.matrix(X)
  one <- s[group == "b" & gene == "g3"]
  expect_equal(one$avg_exp, mean(expm1(dense["g3", 101:200])))
  expect_equal(one$pct_exp, 100 * mean(dense["g3", 101:200] > 0))
  expect_equal(one$mean_data, mean(dense["g3", 101:200]))
  expect_equal(one$n_cells, 100L)
  z <- as.numeric(scale(log1p(s[gene == "g3"][order(group_order)]$avg_exp)))
  expect_equal(s[gene == "g3"][order(group_order)]$avg_exp_scaled, pmax(pmin(z, 2.5), -2.5))
  expect_equal(unique(s[order(group_order)]$group), c("c", "a", "b"))          # the order of the factor levels
  expect_equal(unique(s[order(gene_order)]$gene), rownames(X))
})

test_that("expression_summary scales within the levels of split and copes with one group", {
  X <- toy_matrix(2); grp <- rep(c("a", "b"), 150); spl <- rep(c("n1", "n2", "n3"), each = 100)
  s <- expression_summary(X, grp, spl)
  expect_equal(nrow(s), 6L * 2L * 3L)
  expect_equal(s[, sum(n_cells), by = .(split, gene)]$V1, rep(100L, 18L))
  expect_true(all(abs(s[, sum(avg_exp_scaled), by = .(split, gene)]$V1) < 1e-9))   # two groups: z-scores +a and -a
  one <- expression_summary(X[, 1:50], rep("a", 50))
  expect_equal(one$avg_exp_scaled, log1p(one$avg_exp))
  expect_error(expression_summary(X, grp[-1]))
  expect_error(expression_summary(X, replace(grp, 3, NA)), "without a group")
  expect_error(expression_summary(X, grp, replace(spl, 5, NA)), "without a group")
})

test_that("expression_summary agrees with Seurat's DotPlot", {
  skip_if_not_installed("Seurat")
  X <- toy_matrix(3, genes = 8, cells = 240); grp <- rep(c("a", "b", "c", "d"), 60)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(round(expm1(as.matrix(X))), sparse = TRUE)))
  obj <- SeuratObject::SetAssayData(obj, layer = "data", new.data = X)
  obj$grp <- grp
  ref <- data.table::as.data.table(suppressWarnings(Seurat::DotPlot(obj, features = rownames(X), group.by = "grp"))$data)
  s <- expression_summary(X, grp)
  m <- merge(s, ref[, .(gene = as.character(features.plot), group = as.character(id), avg.exp, pct.exp, avg.exp.scaled)], by = c("gene", "group"))
  expect_equal(nrow(m), 32L)
  expect_equal(m$avg_exp, m$avg.exp); expect_equal(m$pct_exp, m$pct.exp); expect_equal(m$avg_exp_scaled, m$avg.exp.scaled)
})

test_that("marker_genes takes the top genes of every cluster, each gene once", {
  mk <- data.table::data.table(cluster = rep(c("0", "1"), each = 4), gene = c("A", "B", "C", "D", "C", "E", "F", "A"),
                               avg_log2FC = c(3, 2, 1, 0.5, 4, 3, 2, 1))
  expect_equal(marker_genes(mk, 2), c("A", "B", "C", "E"))
  expect_equal(marker_genes(mk, 3), c("A", "B", "C", "E", "F"))
})

test_that("niche_field_candidates ranks the fields by their share of a niche", {
  md <- data.frame(SampleID = rep(c("s1", "s1", "s2"), c(100, 50, 100)), fov = rep(c(1, 2, 1), c(100, 50, 100)),
                   NicheID = c(rep(c("T1", "T2"), c(90, 10)), rep("T1", 50), rep(c("T1", "T2"), c(40, 60))))
  x <- niche_field_candidates(md, "SampleID", "fov", "NicheID", min_cells = 80, n = 2)
  expect_equal(x[niche == "T1" & rank == 1L, .(sample, fov, share)], data.table::data.table(sample = "s1", fov = 1L, share = 0.9))
  expect_equal(x[niche == "T2" & rank == 1L, .(sample, fov)], data.table::data.table(sample = "s2", fov = 1L))
  expect_false(any(x$sample == "s1" & x$fov == 2L))                     # 50 cells: below the minimum
  all_fields <- niche_field_candidates(md, "SampleID", "fov", "NicheID", n = 1)
  expect_equal(all_fields[niche == "T1", .(sample, fov)], data.table::data.table(sample = "s1", fov = 2L))   # 100% T1
})

test_that("the image manifest is read and checked", {
  expect_equal(split_list("a; b;c"), c("a", "b", "c"))
  expect_equal(split_list(""), character()); expect_equal(split_list(NA), character())
  m <- read_fov_manifest(file.path(root, "config", "fov_images.csv"))
  expect_true(nrow(m) > 0 && !anyDuplicated(m$panel) && is.numeric(m$width_mm))
  expect_true(all(m$group_by %in% c("celltype.l1", "celltype.l2", "celltype.l3", "NicheID")))
  f <- tempfile(fileext = ".csv")
  data.table::fwrite(rbind(m[1], m[1]), f); expect_error(read_fov_manifest(f), "duplicated")
  bad <- data.table::copy(m[1]); bad[, fov := "x61"]
  data.table::fwrite(bad, f); expect_error(read_fov_manifest(f), "must be a number")
  bad <- data.table::copy(m[1]); bad[, `:=`(fov = "top_niche", niche = "")]
  data.table::fwrite(bad, f); expect_error(read_fov_manifest(f), "needs a niche")
})

test_that("fov_colours keeps the colours of the focus and greys the rest", {
  pal <- list(color.l2 = c(A = "red", B = "blue", C = "green"), color.niche = c("#111111", "#222222"))
  expect_equal(fov_colours(pal, "celltype.l2", c("B", "A"), c("A", "B", "C")), c(A = "red", B = "blue"))
  expect_equal(fov_colours(pal, "celltype.l2", c("B", "A"), c("A", "B", "C"), focus = "B", other_colour = "grey"), c(Others = "grey", B = "blue"))
  expect_equal(fov_colours(pal, "NicheID", "T2", c("T1", "T2")), c(T2 = "#222222"))     # palette without names: order of the levels
  expect_error(fov_colours(pal, "celltype.l2", "Z", c("A", "B", "C")), "No colour")
})

test_that("pathway_centrality: sender and receiver are the summed edge weights", {
  skip_if_not_installed("igraph"); skip_if_not_installed("sna")
  nodes <- c("a", "b", "c", "d")
  edges <- data.table::data.table(source = c("a", "a", "b", "c"), target = c("b", "c", "c", "c"), prob = c(0.4, 0.1, 0.2, 0.3))
  x <- pathway_centrality(edges, nodes)
  expect_equal(nrow(x), 16L)
  expect_equal(x[role == "Sender"]$value, c(0.5, 0.2, 0.3, 0))
  expect_equal(x[role == "Receiver"]$value, c(0, 0.4, 0.6, 0))
  expect_equal(x[role == "Sender"]$relative, c(1, 0.4, 0.6, 0))
  net <- matrix(0, 4, 4, dimnames = list(nodes, nodes)); net[cbind(match(edges$source, nodes), match(edges$target, nodes))] <- edges$prob
  expect_equal(x[role == "Mediator"]$value, as.numeric(sna::flowbet(net)))
  expect_true(all(x$relative >= 0 & x$relative <= 1))
  expect_error(pathway_centrality(data.table::data.table(source = "z", target = "a", prob = 1), nodes), "not a node")
})

test_that("the plot builders of the expression panels return plots", {
  X <- toy_matrix(4); grp <- rep(c("a", "b", "c"), 100)
  s <- expression_summary(X, grp)
  expect_s3_class(dot_plot(s, "group", group_levels = c("a", "b", "c")), "ggplot")
  expect_s3_class(expression_bars(s, "group", c("a", "b", "c")), "ggplot")
  cells <- data.table::data.table(grp = grp, g1 = as.numeric(X["g1", ]), g2 = as.numeric(X["g2", ]))
  expect_s3_class(stacked_violins(cells, "grp", c("g1", "g2"), c(a = "red", b = "blue", c = "green"), c("a", "b", "c")), "ggplot")
  comp <- data.table::data.table(Sample = rep(c("s1", "s2"), each = 3), Type = rep(c("T", "B", "M"), 2), Percent = c(0.1, 0.2, 0.7, 0.3, 0.3, 0.4))
  p <- focus_bar(comp, "Sample", "Type", keep = "T", colours = c(T = "red"), x_levels = c("s1", "s2"), y_title = "Share")
  d <- data.table::as.data.table(p$data)
  expect_equal(d[fill == "T"][order(x)]$Percent, c(0.1, 0.3))
  expect_equal(d[, sum(Percent), by = x]$V1, c(1, 1))                       # the rest is summed, nothing is lost
  expect_s3_class(share_pie(data.table::data.table(category = c("x", "y"), share = c(0.25, 0.75)), c(x = "red", y = "grey")), "ggplot")
})

test_that("highlight_grid draws without error", {
  set.seed(5)
  d <- data.table::data.table(SampleID = rep(c("s1", "s2"), each = 50), x_slide_mm = runif(100), y_slide_mm = runif(100),
                              UMAP_1 = rnorm(100), UMAP_2 = rnorm(100), type = rep(c("A", "B"), 50))
  p <- highlight_grid(d, "type", c(A = "Type A", B = "Type B"), c("s1", "s2"))
  expect_s3_class(p, "patchwork")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())               # no file is written
  expect_error(print(p), NA)
})

test_that("spread_apart keeps the order and enforces the gap", {
  y <- c(0.50, 0.52, 0.10, 0.51, -0.4)
  v <- spread_apart(y, 0.1)
  expect_equal(order(v), order(y))
  expect_true(all(diff(sort(v)) >= 0.1 - 1e-8))
  expect_equal(v[c(3, 5)], y[c(3, 5)])                 # values that were far enough apart do not move
  expect_equal(spread_apart(1, 0.1), 1)
})
