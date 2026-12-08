#!/usr/bin/env bash
# Run and check Supplementary Fig. S3 (hepatic stellate cells and CAFs as a
# source of Spp1; Reviewer 2, comment 2) with all cells of a group taken
# together and no mouse assignment (authors' decision of 4 Dec 2026).
#
# Needs the per-cell table of stage 16,
# results/16_stellate_cells/00_input/cells_markers_updated_rna.csv.gz, written by
#   Rscript scripts/16_stellate_cells.R extract
# (reads the analysis object; not repeated here).
#
# Usage:
#   bash run_figS3_stellate.sh              all steps, in this order
#   bash run_figS3_stellate.sh check fig    only the named steps
# Steps:
#   unit    unit tests of the function library (tests/testthat.R; left out if
#           the testthat package is not installed)
#   stage   scripts/16_stellate_cells.R pooled        (under a minute)
#   check   tests/equivalence/test-stage16-pooled.R: recomputation of the tables,
#           agreement with the reference run, the reading of the figure
#   fig     figures/figS_stellate_compact.R           (the all-cells version)
# Results: results/16_stellate_cells/pooled/ and results/figures/FigS3/
# (FigS3 = whole figure; FigS3A ... FigS3D = single panels; PDF, SVG, PNG,
# TIFF). A log and a status table are written to results/logs/. Exit status 1
# if a step fails. The mouse-level version of the figure is drawn by
# `Rscript figures/figS_stellate_compact.R mouse` (run_design.sh).

set -u
cd "$(dirname "$0")"
all_steps=(unit stage check fig)
. tools/run_common.sh
parse_steps "$@"
pick_r "data.table yaml dbscan ggplot2 patchwork scales"
start_log run_figS3_stellate

cells="$res/16_stellate_cells/00_input/cells_markers_updated_rna.csv.gz"
if [ ! -f "$cells" ]; then
  echo "STOPPED: $cells not found. Run the command named at the top of this script first."
  exit 2
fi
want unit && unit_step
if want stage; then
  run stage scripts/16_stellate_cells.R pooled || { echo "STOPPED: the analysis failed; see $log"; exit 1; }
fi
want check && run check tests/equivalence/test-stage16-pooled.R
if want fig; then
  run fig figures/figS_stellate_compact.R
  fig_name="$("$R" -e 'source("R/config.R"); cat(read_params(getwd())$figures$stellate$compact$figure_name)' 2>/dev/null | tail -n 1)"
  echo "Figure files:"; ls -1 "$res/figures/$fig_name"/*.pdf 2>/dev/null | sed 's/^/  /'
fi
finish
