#!/usr/bin/env bash
# Draw every CosMx panel of the R1 figures that is drawn by code and collect
# the panels in one folder under the names of the manuscript panels.
#
# Figures only: every panel is drawn from tables that the analysis scripts
# have already written. No analysis is repeated, so this takes a few minutes
# (most of it for the panels with one point per cell: Fig. 2C-D, 3A-C and
# S2A-B). A step whose tables are missing is reported as FAILED with the script
# to run; the others are still drawn. (Fig. 5 is the exception: its panels
# B-D are skipped with a message when their tables do not exist.)
#
# Tables come from:
#   scripts/07_descriptive.R        Fig. 2C-E, 3A-E, 4A, 4F, 6A-B, 7A-B, S2A-B
#   run_expression_and_images.sh    Fig. 4E, 4O, 6E, 6J, 6O, 7C, 7D, 7F, S1B-C, S7A and the images
#                                   of single fields of view (3F, 4G-J, 6C, 6M, 7H-J, S2C)
#   scripts/10_cellchat.R           Fig. 4B, 4C, 4D, 7E, S3A-B, S4, S5
#   run_fig5_efg.sh                 Fig. 5E-G   (scripts/13_myeloid_trajectory.R: 5B-D)
#   run_pooled_colocalization.sh    Fig. 6D, 7G
#   run_fig7k_insitucor.sh          Fig. 7K, S10
#   run_figS6_stellate.sh           Supplementary Fig. S6
#
# Usage:
#   bash run_r1_panels.sh                 all figures, then the collection
#   bash run_r1_panels.sh fig7 collect    only the named steps
# Steps (each runs the figure script of that name with its manuscript panels):
#   fig2 fig3 fig4 fig5 fig6 fig7 figS1 figS2
#   figS3     figures/figS3_S5.R (Supplementary Figs. 3, 4 and 5: CellChat)
#   figS6 figS7 figS10
#   collect   copies of the panels in results/figures/R1_panels/ (PDF, SVG, PNG,
#             TIFF), named by the panel of the final figures (manuscript and
#             supplement of 11 and 9 Dec 2026): Fig2C ... FigS10.
#             docs/figure_panel_inventory.csv lists every panel and the script
#             that draws it. A list of what was collected is
#             printed. Files with the same name in that folder are replaced.
#             Panels whose tables come from run_expression_and_images.sh (Fig.
#             4E, 4O, 6E, 6J, 6O, 7C, 7D, 7F, S1B, S1C, S7A and the images of single
#             fields of view) and Fig. 5A-D are collected when they have been
#             drawn, and listed as "not drawn yet" otherwise: run
#             run_expression_and_images.sh first. A figure script skips a panel
#             whose tables are missing and still draws its other panels.
#             A missing panel of a figure step of this run makes the step
#             FAILED; panels of steps that were not asked for are only listed.
# Fig. 5H (scVI) is not drawn by this pipeline.
# A log and a status table are written to results/logs/. Exit status 1 if a
# step fails.

set -u
cd "$(dirname "$0")"
all_steps=(fig2 fig3 fig4 fig5 fig6 fig7 figS1 figS2 figS3 figS6 figS7 figS10 collect)
. tools/run_common.sh
parse_steps "$@"
pick_r "data.table yaml ggplot2 patchwork gtable scales pheatmap RColorBrewer"
start_log run_r1_panels

want fig2  && run fig2  figures/fig2.R
want fig3  && run fig3  figures/fig3.R
want fig4  && run fig4  figures/fig4.R
want fig5  && run fig5  figures/fig5.R A B CD R1 R1_one_axis
want fig6  && run fig6  figures/fig6.R
want fig7  && run fig7  figures/fig7.R
want figS1 && run figS1 figures/figS1.R
want figS2 && run figS2 figures/figS2.R
want figS3 && run figS3 figures/figS3_S5.R
want figS6 && run figS6 figures/figS6.R
want figS7 && run figS7 figures/figS7.R
want figS10 && run figS10 figures/figS10.R

if want collect; then
  out="$res/figures/R1_panels"
  mkdir -p "$out" || { echo "STOPPED: cannot create $out"; exit 2; }
  echo "=== collect: $out" | tee -a "$log"
  n=0; missing=""; later=""; other=""
  # pipeline file (under results/figures) | name in the collection | opt = collected only if it has been drawn
  while IFS='|' read -r src dst opt; do
    [ -n "$src" ] || continue
    found=0
    for ext in pdf svg png tiff; do
      if [ -f "$res/figures/$src.$ext" ]; then cp -p "$res/figures/$src.$ext" "$out/$dst.$ext" && found=1; fi
    done
    dir="${src%%/*}"; step="fig${dir#Fig}"                       # the step that draws this panel: Fig2 -> fig2, FigS1 -> figS1
    case "$dir" in FigS4|FigS5) step=figS3 ;; esac               # figures/figS3_S5.R draws Supplementary Figs. 3-5
    if [ "$found" -eq 1 ]; then n=$((n + 1)); printf '  %-14s <- %s\n' "$dst" "$src" | tee -a "$log"
    elif [ "$opt" = opt ]; then later="$later $dst"
    elif ! want "$step"; then other="$other $dst"
    else missing="$missing $dst"; fi
  done <<'LIST'
Fig2/Fig2C|Fig2C|
Fig2/Fig2D|Fig2D|
Fig2/Fig2E|Fig2E|
Fig3/Fig3A|Fig3A|
Fig3/Fig3B|Fig3B|
Fig3/Fig3C|Fig3C|
Fig3/Fig3D|Fig3D|
Fig3/Fig3E|Fig3E|
Fig3/Fig3F_T1|Fig3F_T1|opt
Fig3/Fig3F_T2|Fig3F_T2|opt
Fig3/Fig3F_T3|Fig3F_T3|opt
Fig3/Fig3F_T4|Fig3F_T4|opt
Fig3/Fig3F_T5|Fig3F_T5|opt
Fig3/Fig3F_T6|Fig3F_T6|opt
Fig3/Fig3F_T7|Fig3F_T7|opt
Fig3/Fig3F_T8|Fig3F_T8|opt
Fig4/Fig4A|Fig4A|
Fig4/Fig4B|Fig4B|
Fig4/Fig4C|Fig4C|
Fig4/Fig4D|Fig4D|
Fig4/Fig4E|Fig4E|opt
Fig4/Fig4F|Fig4F|
Fig4/Fig4G|Fig4G|opt
Fig4/Fig4H|Fig4H|opt
Fig4/Fig4I|Fig4I|opt
Fig4/Fig4J|Fig4J|opt
Fig4/Fig4O|Fig4O|opt
Fig5/Fig5A|Fig5A|opt
Fig5/Fig5B|Fig5B|opt
Fig5/Fig5C|Fig5C|opt
Fig5/Fig5D_R1|Fig5D|opt
Fig5/Fig5E_R1_one_axis|Fig5E|
Fig5/Fig5F_R1_one_axis|Fig5F|
Fig5/Fig5G_R1_one_axis_pooled|Fig5G|
Fig5/Fig5EFG_R1_one_axis_row|Fig5EFG_row|
Fig6/Fig6A|Fig6A|
Fig6/Fig6B|Fig6B|
Fig6/Fig6C_T6|Fig6C_T6|opt
Fig6/Fig6C_T7|Fig6C_T7|opt
Fig6/Fig6D_T6_z|Fig6D_T6|
Fig6/Fig6D_T7_z|Fig6D_T7|
Fig6/Fig6E|Fig6E|opt
Fig6/Fig6J|Fig6J|opt
Fig6/Fig6M|Fig6M|opt
Fig6/Fig6O|Fig6O|opt
Fig7/Fig7A|Fig7A|
Fig7/Fig7B|Fig7B|
Fig7/Fig7C|Fig7C|opt
Fig7/Fig7D|Fig7D|opt
Fig7/Fig7E|Fig7E|
Fig7/Fig7F|Fig7F|opt
Fig7/Fig7G_pooled_z|Fig7G|
Fig7/Fig7H|Fig7H|opt
Fig7/Fig7I|Fig7I|opt
Fig7/Fig7J|Fig7J|opt
Fig7/Fig7K_R1|Fig7K|
FigS1/FigS1B|FigS1B|opt
FigS1/FigS1C|FigS1C|opt
FigS2/FigS2A|FigS2A|
FigS2/FigS2B|FigS2B|
FigS2/FigS2C_T1|FigS2C_T1|opt
FigS2/FigS2C_T2|FigS2C_T2|opt
FigS2/FigS2C_T3|FigS2C_T3|opt
FigS2/FigS2C_T4|FigS2C_T4|opt
FigS2/FigS2C_T5|FigS2C_T5|opt
FigS2/FigS2C_T6|FigS2C_T6|opt
FigS2/FigS2C_T7|FigS2C_T7|opt
FigS2/FigS2C_T8|FigS2C_T8|opt
FigS3/FigS3A|FigS3A|
FigS3/FigS3B|FigS3B|
FigS4/FigS4|FigS4|
FigS5/FigS5|FigS5|
FigS6/FigS6|FigS6|
FigS6/FigS6A|FigS6A|
FigS6/FigS6B|FigS6B|
FigS6/FigS6C|FigS6C|
FigS6/FigS6D|FigS6D|
FigS7/FigS7A|FigS7A|opt
FigS10/FigS10|FigS10|
LIST
  note=""
  if [ "$failed" -ne 0 ]; then
    note="; a figure step FAILED, so its panels here are from an earlier run"
    echo "  NOTE: a figure step failed in this run; its panels in the collection are from an earlier run." | tee -a "$log"
  fi
  [ -n "$later" ] && echo "  not drawn yet - their tables come from bash run_expression_and_images.sh (Fig. 4E, 4O, 6E, 6J, 6O, 7C, 7D, 7F, S1B, S1C, S7A and all images) or scripts/13_myeloid_trajectory.R (Fig. 5B-D):$later" | tee -a "$log"
  [ -n "$other" ] && echo "  not there, and their figure step was not asked for in this run:$other" | tee -a "$log"
  if [ -n "$missing" ]; then
    echo "  not found:$missing" | tee -a "$log"
    printf 'collect\t%s\tFAILED (not found:%s)\t0\n' "$out" "$missing" >> "$status"; failed=1
  else
    n_later=0; for x in $later; do n_later=$((n_later + 1)); done
    [ "$n_later" -gt 0 ] && note="$note; $n_later not drawn yet, see the list above"
    printf 'collect\t%s\tok (%d panels%s)\t0\n' "$out" "$n" "$note" >> "$status"
  fi
fi
finish
