#!/usr/bin/env bash
# The tables and images that the remaining panels of the R1 figures need, their
# figures, and checks:
#   dot plots, bars and violins   Fig. 6E, 6J, 6O, 7C, 7D, 7F, S1B, S1C, S7A
#   MAPK signature score          Fig. 4O
#   pathway centrality            Fig. 4E
#   images of fields of view      Fig. 3F, 4G-J, 6C, 6M, 7H-J, S2C
#
# Needs the analysis, tumor and cancer-cell objects named in config/paths.yml, the
# marker tables and CellChat tables of earlier runs (scripts/07_descriptive.R
# markers; scripts/10_cellchat.R) and the R packages Seurat, SeuratObject, sf,
# igraph and sna.
#
# Usage:
#   bash run_expression_and_images.sh                all steps, in this order
#   bash run_expression_and_images.sh images check   only the named steps
# Steps:
#   unit        unit tests of the function library (left out if testthat is missing)
#   expression  scripts/07_descriptive.R expression   reads the object of all
#               cells (a 16 GB file, about 37 GB in memory; several minutes)
#   signature   scripts/07_descriptive.R signature    reads the cancer-cell object (a
#               9 GB file; several minutes)
#   centrality  scripts/10_cellchat.R centrality      from saved CellChat tables; seconds
#               (left out, with Fig. 4E, while those tables do not exist)
#   select      scripts/14_fov_images.R select        the fields with the largest
#               share of each niche (a table to choose fields from)
#   images      scripts/14_fov_images.R draw          reads the object again; the
#               fields are listed in config/fov_images.csv
#   fig         the figure scripts of the panels above
#   check       tests/equivalence/test-expression-images.R
# Results: results/07_descriptive/expression/ (one CSV per panel),
# results/07_descriptive/signature/ (scores of every cancer cell and tests),
# results/10_cellchat/02_source_data/representative_pathway_centrality.csv,
# results/14_fov_images/ and the figure files in results/figures/<figure>/
# (PDF, SVG, PNG, TIFF). `bash run_r1_panels.sh collect` then copies all panels
# of the manuscript into results/figures/R1_panels/.
# A log and a status table are written to results/logs/. Exit status 1 if a
# step fails. No existing table of another analysis is changed.

set -u
cd "$(dirname "$0")"
all_steps=(unit expression signature centrality select images fig check)
. tools/run_common.sh
parse_steps "$@"
pick_r "data.table yaml Matrix ggplot2 patchwork scales"
start_log run_expression_and_images
# steps whose packages are missing are left out (SKIPPED, with the install command); the others run
want unit && unit_step
if want expression && pkgs_for expression "Seurat SeuratObject"; then run expression scripts/07_descriptive.R expression; fi
if want signature && pkgs_for signature "Seurat SeuratObject"; then run signature scripts/07_descriptive.R signature; fi
edges="$res/10_cellchat/02_source_data/representative_pathway_edges.csv"       # written by scripts/10_cellchat.R
if want centrality; then
  if [ ! -f "$edges" ]; then skip centrality "no CellChat tables yet; run Rscript scripts/10_cellchat.R first"
  elif pkgs_for centrality "igraph sna"; then run centrality scripts/10_cellchat.R centrality; fi
fi
want select && run select scripts/14_fov_images.R select
if want images && pkgs_for images "Seurat SeuratObject sf"; then run images scripts/14_fov_images.R draw; fi
if want fig; then
  if [ -f "$res/10_cellchat/02_source_data/representative_pathway_centrality.csv" ]; then run fig figures/fig4.R E
  else skip "fig 4E" "no centrality table"; fi
  if [ -f "$res/07_descriptive/signature/fig4O_cells.csv.gz" ]; then run fig figures/fig4.R O
  else skip "fig 4O" "no signature table; run the step signature"; fi
  run fig figures/fig6.R E J O
  run fig figures/fig7.R C D F
  run fig figures/figS1.R
  run fig figures/figS7.R
fi
want check && run check tests/equivalence/test-expression-images.R
finish
