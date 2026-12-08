#!/usr/bin/env bash
# Re-run and check the InSituCor analysis behind Fig. 7K with the neighbour
# error of the submitted run corrected, in both versions, and compare them with
# the submitted result (docs/ANALYSIS_NOTES.md, note 7).
#
# In the submitted run the cells of both slides lay in one coordinate plane, so
# cells of different slides were taken as neighbours. Here the 100 nearest
# neighbours of a cell are cells of the same slide; all other settings are those
# of the submitted run. All cells are analysed together; no mouse assignment.
#   frozen    the submitted modules (genes and weights), re-scored
#   group     modules rediscovered, conditioned on the group (as submitted)
#   celltype  modules rediscovered, conditioned on cell type, group, total
#             counts and background (what the method asks for)
#
# Needs the analysis object and the submitted result object named in
# config/paths.yml (inputs: analysis_object, insitucor_result) and the R
# packages InSituCor, SeuratObject, spatstat.geom and dbscan.
#
# Usage:
#   bash run_fig7k_insitucor.sh               all steps, in this order
#   bash run_fig7k_insitucor.sh check fig     only the named steps
# Steps:
#   unit    unit tests of the function library (left out if testthat is missing)
#   stage   scripts/12_insitucor.R allcells   LONG (reads the object of all
#           cells, builds the neighbour graph, two InSituCor runs). A result
#           that already exists is not computed again, so an interrupted run
#           can simply be started again.
#   tables  scripts/12_insitucor.R allcells_tables
#   fig     figures/fig7.R K K_within_slide K_compare  and  figures/figS8.R
#           (K and S8A = the manuscript panels, from the run named in
#           config/params.yml insitucor$allcells$manuscript_version)
#   check   tests/equivalence/test-stage12-allcells.R: the neighbour graph, the
#           result objects, the tables and panel data, and the numbers for the
#           choice of version
# Results: results/12_insitucor/allcells/ (objects; tables/ = CSV tables and
# allcells_checks.csv), results/figures/Fig7/ (Fig7K_R1 = the manuscript panel;
# Fig7K_compare = the four versions side by side; Fig7K_within_slide_<version>
# = single panels) and results/figures/FigS8/FigS8A_R1 (PDF, SVG, PNG, TIFF).
# A log and a status table are written to results/logs/. Exit status 1 if a
# step fails. Nothing of the submitted result is changed: the file Fig7K_submitted
# (figures/fig7.R K_submitted) still shows the submitted run.

set -u
cd "$(dirname "$0")"
all_steps=(unit stage tables fig check)
. tools/run_common.sh
parse_steps "$@"
need="data.table yaml Matrix withr ggplot2 patchwork scales pheatmap gtable RColorBrewer"
if want stage || want tables; then need="$need InSituCor SeuratObject spatstat.geom dbscan"; fi
pick_r "$need"
start_log run_fig7k_insitucor

inputs="$("$R" -e 'source("R/config.R"); source("R/io.R"); p <- read_paths(getwd()); cfg <- read_params(getwd())$insitucor
  f <- c(legacy_path(p$inputs[[cfg$input]], p), legacy_path(p$inputs$insitucor_result, p)); cat(f[!file.exists(f)], sep = "\n")' 2>&1 | tail -n 2)"
if [ -n "$inputs" ]; then
  echo "STOPPED: input not found (config/paths.yml):"; echo "$inputs" | sed 's/^/  /'
  exit 2
fi
want unit && unit_step
if want stage; then
  run stage scripts/12_insitucor.R allcells || { echo "STOPPED: the analysis failed; see $log. Finished parts are kept: start the script again to continue."; finish; }
fi
if want tables; then
  run tables scripts/12_insitucor.R allcells_tables || { echo "STOPPED: the tables could not be written; see $log"; finish; }
fi
if want fig; then
  run fig figures/fig7.R K K_within_slide K_compare
  run fig figures/figS8.R
  echo "Figure files:"; ls -1 "$res/figures/Fig7"/Fig7K_R1.pdf "$res/figures/FigS8"/FigS8A_R1.pdf "$res/figures/Fig7"/Fig7K_compare.pdf "$res/figures/Fig7"/Fig7K_within_slide_*.pdf 2>/dev/null | sed 's/^/  /'
fi
want check && run check tests/equivalence/test-stage12-allcells.R
finish
