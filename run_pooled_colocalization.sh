#!/usr/bin/env bash
# Run and check the co-localization analysis of the manuscript (Fig. 6D, 7G):
# all cells of each tumor niche taken together, no mouse-level structure
# (authors' decision of 4 Dec 2026). The mouse-level analyses are separate
# (run_design.sh) and are not touched.
#
# Usage:
#   bash run_pooled_colocalization.sh              all steps, in this order
#   bash run_pooled_colocalization.sh check fig    only the named steps
# Steps:
#   unit    unit tests of the function library (tests/testthat.R; left out if
#           the testthat package is not installed)
#   stage   scripts/11_colocalization.R pooled      (5-20 min)
#   check   tests/equivalence/test-stage11-pooled.R: internal consistency,
#           agreement with the reference run, agreement with the submitted panels
#   fig     figures/fig6.R D  and  figures/fig7.R G
# Results: results/11_colocalization/pooled/ and results/figures/Fig6, Fig7
# (files Fig6D_*, Fig7G_pooled_*). A log and a status table are written
# to results/logs/. Exit status 1 if a step fails.

set -u
cd "$(dirname "$0")"
all_steps=(unit stage check fig)
. tools/run_common.sh
parse_steps "$@"
pick_r "data.table yaml dbscan ggplot2 patchwork scales pheatmap gtable RColorBrewer"
start_log run_pooled_colocalization

want unit && unit_step
if want stage; then
  run stage scripts/11_colocalization.R pooled || { echo "STOPPED: the analysis failed; see $log"; exit 1; }
fi
want check && run check tests/equivalence/test-stage11-pooled.R
if want fig; then
  run fig figures/fig6.R D
  run fig figures/fig7.R G
  echo "Panels:"; ls -1 "$res"/figures/Fig6/Fig6D_T*.pdf "$res"/figures/Fig7/Fig7G_pooled_*.pdf 2>/dev/null | sed 's/^/  /'
fi
finish
