#!/usr/bin/env Rscript
# Checks of the tables behind the dot plots, bars and violins (stage 07
# `expression` and `signature`), of the pathway centrality (stage 10 `centrality`) and of the
# images of single fields of view (stage 14).
#
#   1. Expression tables: one table per set of config/params.yml with the
#      configured genes and groups and valid values.
#   2. Against Seurat: where a set groups all cells by the identity of a marker
#      table (S1B, S1C, 7C), the percent of cells expressing and the log2 fold
#      change of every gene are recomputed from the expression table and
#      compared with the values Seurat's FindAllMarkers wrote for the same
#      gene and group (stage 07 `markers`).
#   3. Against the cells: the summary of the set with a per-cell table (S7A) is
#      recomputed from that table with different code.
#   4. Centrality: sender and receiver scores against the outgoing and incoming
#      strengths CellChat computed (mediator and influencer have no reference
#      here: they would need the CellChat object).
#   5. Images: every panel of config/fov_images.csv was drawn; the cells in
#      the piece cut out of the slide image are the cells of the field named
#      there; the share of the named niche in the field is reported.
#   6. Signature score (Fig. 4O): every gene of the set was found, one score per
#      cell of the cancer-cell object, and the tests recomputed from the scores.
# A part whose tables do not exist is reported as SKIPPED.
#
# Run after: bash run_expression_and_images.sh
# Usage:     Rscript tests/equivalence/test-expression-images.R
# Writes results/logs/expression_images_checks.csv; exit status 1 if a check fails.

suppressPackageStartupMessages(library(data.table))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("io.R", "descriptive.R", "fov_images.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
res <- function(...) results_path(..., root = root, paths = paths)
ex <- params$descriptive$expression

checks <- list()
check <- function(group, what, ok, detail = "") {
  checks[[length(checks) + 1L]] <<- data.table(group = group, check = what,
                                               result = if (is.na(ok)) "SKIPPED" else if (ok) "PASS" else "FAIL", detail = detail)
}
big <- function(n) format(n, big.mark = ",", trim = TRUE)

# ---- 1. expression tables -------------------------------------------------------
g <- "1 expression tables"
manifest_file <- res("07_descriptive", "expression", "expression_sets_manifest.csv")
have_expr <- file.exists(manifest_file)
tabs <- list()
if (!have_expr) {
  check(g, "expression tables exist", NA, "run: Rscript scripts/07_descriptive.R expression")
} else {
  man <- fread(manifest_file)
  check(g, "one table per set of config/params.yml", setequal(man$set, names(ex$sets)),
        sprintf("%d sets: %s", nrow(man), paste(man$set, collapse = ", ")))
  for (id in intersect(names(ex$sets), man$set)) {
    s <- ex$sets[[id]]; t <- fread(res("07_descriptive", "expression", paste0(id, ".csv"))); tabs[[id]] <- t
    genes <- if (!is.null(s$markers)) {
      f <- res("07_descriptive", "markers", paste0("Integrated_", s$markers$set, "_markers.csv"))
      if (file.exists(f)) marker_genes(fread(f), s$markers$top_n, s$markers$by) else NULL
    } else unlist(s$genes)
    by <- c(if (!is.null(s$split_by)) s$split_by, s$group_by)
    t[, n_groups := .N, by = c(if (!is.null(s$split_by)) s$split_by, "gene")]       # one group: not scaled
    valid <- all(t$pct_exp >= 0 & t$pct_exp <= 100) && all(t$avg_exp >= 0) && all(t$n_cells > 0) &&
      all(abs(t$avg_exp_scaled[t$n_groups > 1L]) <= 2.5 + 1e-9) && !anyDuplicated(t[, c(by, "gene"), with = FALSE])
    if (!is.null(s$cells[[s$group_by]])) valid <- valid && all(as.character(t[[s$group_by]]) %in% unlist(s$cells[[s$group_by]]))
    check(g, sprintf("%s: configured genes, one row per gene and group, valid values", id),
          !is.null(genes) && identical(unique(t[order(gene_order)]$gene), genes) && valid,
          sprintf("%s cells, %d genes, %d groups of %s%s", big(man[set == id]$n_cells), uniqueN(t$gene), uniqueN(t[[s$group_by]]), s$group_by,
                  if (!is.null(s$split_by)) paste0(" within ", uniqueN(t[[s$split_by]]), " levels of ", s$split_by) else ""))
  }
}

# ---- 2. against Seurat's marker tables ---------------------------------------------
g <- "2 against Seurat (FindAllMarkers)"
for (id in names(ex$sets)) {
  s <- ex$sets[[id]]
  if (is.null(s$markers) || !is.null(s$cells) || !is.null(s$in_object) || !is.null(s$split_by)) next
  f <- res("07_descriptive", "markers", paste0("Integrated_", s$markers$set, "_markers.csv"))
  if (is.null(tabs[[id]]) || !file.exists(f)) { check(g, paste0(id, ": percent expressing and log2 fold change"), NA, "tables missing"); next }
  t <- copy(tabs[[id]]); setnames(t, s$group_by, "cluster"); t[, cluster := as.character(cluster)]
  mk <- fread(f)[, .(cluster = as.character(cluster), gene, pct.1, pct.2, avg_log2FC)]
  # the other cells of each gene: all groups but the one in question
  t[, `:=`(N = sum(n_cells), sum_all = sum(n_cells * avg_exp), pos_all = sum(n_cells * pct_exp / 100)), by = gene]
  t[, `:=`(avg_rest = (sum_all - n_cells * avg_exp) / (N - n_cells), pct_rest = (pos_all - n_cells * pct_exp / 100) / (N - n_cells))]
  t[, `:=`(fc_mean = log2(avg_exp + 1) - log2(avg_rest + 1),                                        # Seurat 4
           fc_sum = log2((n_cells * avg_exp + 1) / n_cells) - log2(((N - n_cells) * avg_rest + 1) / (N - n_cells)))]   # Seurat 5
  m <- merge(t, mk, by = c("cluster", "gene"))
  d_pct <- max(abs(m$pct_exp / 100 - m$pct.1), abs(m$pct_rest - m$pct.2))
  d_fc <- c(`Seurat 4 formula` = max(abs(m$fc_mean - m$avg_log2FC)), `Seurat 5 formula` = max(abs(m$fc_sum - m$avg_log2FC)))
  check(g, paste0(id, ": percent of cells expressing equals pct.1 and pct.2 of the marker table"), nrow(m) > 0 && d_pct <= 5.1e-4,
        sprintf("%d gene-group pairs; largest difference %.4f (the marker table is rounded to 3 digits)", nrow(m), d_pct))
  check(g, paste0(id, ": log2 fold change recomputed from the average expression equals avg_log2FC"), nrow(m) > 0 && min(d_fc) <= 1e-6,
        sprintf("%d pairs; largest difference %.2g (%s)", nrow(m), min(d_fc), names(which.min(d_fc))))
}

# ---- 3. against the per-cell table ---------------------------------------------------
g <- "3 against the cells"
for (id in names(ex$sets)) {
  s <- ex$sets[[id]]
  if (!isTRUE(s$per_cell)) next
  f <- res("07_descriptive", "expression", paste0(id, "_cells.csv.gz"))
  if (is.null(tabs[[id]]) || !file.exists(f)) { check(g, paste0(id, ": summary recomputed from the per-cell table"), NA, "tables missing"); next }
  pc <- as.data.frame(fread_gz(f)); t <- tabs[[id]]
  genes <- setdiff(names(pc), c("cell_key", s$group_by, s$split_by))
  key <- if (is.null(s$split_by)) pc[[s$group_by]] else paste(pc[[s$split_by]], pc[[s$group_by]], sep = "\r")
  tk <- if (is.null(s$split_by)) as.character(t[[s$group_by]]) else paste(t[[s$split_by]], t[[s$group_by]], sep = "\r")
  d <- 0
  for (gn in genes) {
    avg <- tapply(expm1(pc[[gn]]), key, mean); pct <- 100 * tapply(pc[[gn]] > 0, key, mean); n <- tapply(pc[[gn]], key, length)
    i <- which(t$gene == gn)
    d <- max(d, abs(avg[tk[i]] - t$avg_exp[i]) / pmax(1, t$avg_exp[i]), abs(pct[tk[i]] - t$pct_exp[i]), abs(n[tk[i]] - t$n_cells[i]))
  }
  check(g, paste0(id, ": average, percent expressing and cell numbers recomputed from the per-cell table"), is.finite(d) && d <= 1e-6,
        sprintf("%s cells, %d genes, %d groups; largest difference %.2g", big(nrow(pc)), length(genes), uniqueN(key), d))
}

# ---- 4. pathway centrality -------------------------------------------------------------
g <- "4 centrality"
cdir <- res("10_cellchat", "02_source_data")
fc <- file.path(cdir, "representative_pathway_centrality.csv"); fr <- file.path(cdir, "representative_signaling_roles_T1_T8.csv")
if (!all(file.exists(c(fc, fr)))) {
  check(g, "centrality table exists", NA, "run: Rscript scripts/10_cellchat.R centrality")
} else {
  ce <- fread(fc); ro <- fread(fr)
  m <- merge(dcast(ce, manuscript_niche + pathway + celltype ~ role, value.var = "value"), ro, by = c("manuscript_niche", "pathway", "celltype"))
  near <- function(a, b) max(abs(a - b) / pmax(1e-12, abs(a), abs(b)) * (abs(a - b) > 1e-12))
  d <- max(near(m$Sender, m$outgoing_strength), near(m$Receiver, m$incoming_strength))
  check(g, "sender and receiver scores equal CellChat's outgoing and incoming strengths", nrow(m) > 0 && d <= 1e-6,
        sprintf("%d networks, %d cell type entries; largest relative difference %.2g", uniqueN(m[, .(manuscript_niche, pathway)]), nrow(m), d))
  rel <- ce[, .(ok = all(abs(relative - if (max(value) > 0) value / max(value) else 0) <= 1e-9) && all(value >= -1e-12)), by = .(manuscript_niche, pathway, role)]
  check(g, "table complete: four roles per network, no negative score, relative = score / largest score of the role",
        all(rel$ok) && all(ce[, uniqueN(role), by = .(manuscript_niche, pathway)]$V1 == 4L),
        paste(sort(unique(ce$role)), collapse = ", "))
  fd <- params$figures$descriptive
  for (p in list(c(fd$fig4A_niche, fd$fig4_pathway, "Fig. 4E"), c(params$figures$colocalization$fig7G_niche, fd$fig7_pathway, "Fig. 7E"))) {
    top <- ce[manuscript_niche == p[1] & pathway == p[2] & role %chin% c("Sender", "Receiver")][order(-value), .SD[1], by = role]
    check(g, sprintf("%s: the %s network of niche %s is in the table", p[3], p[2], p[1]), nrow(top) == 2L,
          if (nrow(top)) paste(sprintf("largest %s: %s", tolower(top$role), top$celltype), collapse = "; ") else "")
  }
}

# ---- 5. images of single fields of view ------------------------------------------------------
g <- "5 images"
man_f <- read_fov_manifest(file.path(root, "config", "fov_images.csv"))
fd_ <- res("14_fov_images", "fov_images_drawn.csv")
if (!file.exists(fd_)) {
  check(g, "images drawn", NA, "run: Rscript scripts/14_fov_images.R draw")
} else {
  dr <- fread(fd_)
  check(g, "every panel of config/fov_images.csv was drawn", all(man_f$panel %chin% dr$panel),
        sprintf("%d of %d panels%s", sum(man_f$panel %chin% dr$panel), nrow(man_f),
                if (length(miss <- setdiff(man_f$panel, dr$panel))) paste0("; missing: ", paste(miss, collapse = ", ")) else ""))
  m <- merge(man_f[, .(panel, figure, sample_m = sample, fov_m = fov)], dr, by = c("panel", "figure"))
  fixed <- m[fov_m != "top_niche"]
  check(g, "panels with a named field are logged with that field",
        all(fixed$sample_m == fixed$sample & as.integer(fixed$fov_m) == fixed$fov) && all(m$n_cells > 0),
        sprintf("%d panels; %s to %s cells per field", nrow(fixed), big(min(m$n_cells)), big(max(m$n_cells))))
  # the cut-out of the slide image against the cell table: do the cells of the image belong to the field?
  if (all(c("n_cells_image", "n_cells_image_in_field") %in% names(m))) {
    found <- m$n_cells_image_in_field / m$n_cells; own <- m$n_cells_image_in_field / pmax(1, m$n_cells_image)
    check(g, "the image cut out of the slide holds the cells of the field (at least 95% of them; at most 10% others)",
          all(found >= 0.95 & own >= 0.90),
          sprintf("cells of the field found in the image: %.1f%% to %.1f%%; cells of the image that belong to the field: %.1f%% to %.1f%%",
                  100 * min(found), 100 * max(found), 100 * min(own), 100 * max(own)))
  } else check(g, "the image cut out of the slide holds the cells of the field", NA, "draw the images again: Rscript scripts/14_fov_images.R draw")
  fig_base <- file.path(dirname(res("figures", "x")), m$figure, m$panel)          # results_path() takes one path at a time
  files <- file.exists(paste0(fig_base, ".pdf")) & file.exists(paste0(fig_base, ".png"))
  check(g, "a PDF and a PNG file exist for every drawn panel", all(files), sprintf("%d panels", nrow(m)))
  wn <- m[!is.na(share_of_requested_niche)]
  low <- wn[share_of_requested_niche < 0.5]
  check(g, "share of the named niche among the cells of each field (for information)", TRUE,
        sprintf("median %.0f%%; below 50%%: %s", 100 * median(wn$share_of_requested_niche),
                if (nrow(low)) paste(sprintf("%s (%s FOV %d, %.0f%%)", low$panel, low$sample, low$fov, 100 * low$share_of_requested_niche), collapse = ", ") else "none"))
  check(g, "fields still to be confirmed by the authors against the published panels (for information)", TRUE,
        sprintf("%d of %d panels are marked TO CONFIRM in config/fov_images.csv", sum(grepl("TO CONFIRM", m$fov_source)), nrow(m)))
}

# ---- 6. signature score (Fig. 4O) -----------------------------------------------------------
g <- "6 signature"
sg <- params$descriptive$signature
sman_f <- res("07_descriptive", "signature", "signature_sets_manifest.csv")
if (!file.exists(sman_f)) {
  check(g, "signature tables exist", NA, "run: Rscript scripts/07_descriptive.R signature")
} else {
  sman <- fread(sman_f)
  check(g, "one score per set of config/params.yml", setequal(sman$set, names(sg$sets)), paste(sman$set, collapse = ", "))
  for (id in intersect(names(sg$sets), sman$set)) {
    req <- unlist(sg$sets[[id]]$genes); used <- strsplit(sman[set == id, genes_used], ";")[[1]]
    check(g, sprintf("%s: all genes of the set are in the panel", id), setequal(req, used),
          sprintf("%d of %d genes used", length(used), length(req)))
    sc <- fread(cmd = paste("gzip -dc", shQuote(res("07_descriptive", "signature", paste0(id, "_cells.csv.gz")))))
    check(g, sprintf("%s: one finite score per cell, cells unique", id),
          nrow(sc) == sman[set == id, n_cells] && !anyDuplicated(sc$cell_key) && all(is.finite(sc$score)),
          sprintf("%s cells", big(nrow(sc))))
    tt <- fread(res("07_descriptive", "signature", paste0(id, "_tests.csv")))
    re <- signature_tests(sc$score, sc[[sg$group_by]], sg$reference, unlist(params$study$conditions))
    # (the scores in the CSV file are rounded to 15 digits, which can create ties: P agrees to 0.1%)
    check(g, sprintf("%s: tests recomputed from the scores agree (n, medians, P, labels)", id),
          isTRUE(all.equal(tt$n_cells, re$n_cells)) && isTRUE(all.equal(tt$median, re$median)) &&
            isTRUE(all.equal(tt$p_value, re$p_value, tolerance = 1e-3)) && identical(fifelse(is.na(tt$label), "", as.character(tt$label)), re$label),
          paste(sprintf("%s %s", re$group, ifelse(nzchar(re$label), re$label, "ref")), collapse = "; "))
  }
}

out <- rbindlist(checks)
dir.create(res("logs"), recursive = TRUE, showWarnings = FALSE)
fwrite(out, res("logs", "expression_images_checks.csv"))
print(out[, .(group, check, result)], nrows = 200)
cat(sprintf("\n%d checks: %d PASS, %d FAIL, %d SKIPPED\nTable: %s\n", nrow(out), sum(out$result == "PASS"), sum(out$result == "FAIL"),
            sum(out$result == "SKIPPED"), res("logs", "expression_images_checks.csv")))
if (any(out$result == "FAIL")) quit(status = 1)
