#!/usr/bin/env bash
# Run and check Fig. 5E-G on the two-endpoint pseudotime (the value that
# colours Fig. 5D of the R1 figure), with the geoms and colours of the submitted
# panels and at final size for one row of the figure: pseudotime
# by cell type, the Cxcl10 trend, and the share of each bin's cells by
# condition with all cells taken together. Uses no mouse assignment.
#
# Needs the per-cell table of the two-endpoint fit,
# results/13_myeloid_trajectory/revised/cells.csv.gz, written by
#   Rscript scripts/13_myeloid_trajectory.R diagnose harmony10_labels_known_ends
#   Rscript scripts/13_myeloid_trajectory.R revised
# (both read the myeloid object and take long; they are not repeated here).
#
# Usage:
#   bash run_fig5_efg.sh              all steps, in this order
#   bash run_fig5_efg.sh check fig    only the named steps
# Steps:
#   unit    unit tests of the function library (tests/testthat.R; left out if
#           the testthat package is not installed)
#   stage   scripts/13_myeloid_trajectory.R one_axis     (under a minute)
#   check   tests/equivalence/test-stage13-one-axis.R: recomputation of the three
#           tables, agreement with the reference run, the statements of the Results
#   fig     figures/fig5.R R1_one_axis
# Results: results/13_myeloid_trajectory/revised/one_axis_*.csv and
# results/figures/Fig5/Fig5E_R1_one_axis, Fig5F_R1_one_axis,
# Fig5G_R1_one_axis_pooled (single panels at final size, to be placed at 100%;
# same height, axes aligned) and Fig5EFG_R1_one_axis_row (the three side by
# side). A log and a status table are written to results/logs/. Exit status 1
# if a step fails.

set -u
cd "$(dirname "$0")"
all_steps=(unit stage check fig)
. tools/run_common.sh
parse_steps "$@"
pick_r "data.table yaml Matrix mgcv ggplot2 patchwork gtable scales"
start_log run_fig5_efg

cells="$res/13_myeloid_trajectory/revised/cells.csv.gz"
if [ ! -f "$cells" ]; then
  echo "STOPPED: $cells not found. Run the two commands named at the top of this script first."
  exit 2
fi
want unit && unit_step
if want stage; then
  run stage scripts/13_myeloid_trajectory.R one_axis || { echo "STOPPED: the analysis failed; see $log"; exit 1; }
fi
want check && run check tests/equivalence/test-stage13-one-axis.R
if want fig; then
  run fig figures/fig5.R R1_one_axis
  echo "Panels:"; ls -1 "$res"/figures/Fig5/Fig5[EFG]_R1_one_axis*.pdf "$res"/figures/Fig5/Fig5EFG_R1_one_axis_row.pdf 2>/dev/null | grep -v "by_mouse\|early" | sed 's/^/  /'
fi
finish
