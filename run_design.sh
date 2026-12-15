#!/bin/bash
# Run the mouse-level (sample-wise) analyses and their figures for one design.
# NOT USED IN THE MANUSCRIPT: these analyses take every tissue piece as one
# animal, an assignment that could not be established with certainty
# (docs/ANALYSIS_NOTES.md, note 1). Kept for studies with identified animals.
#
# A design is an alternative FOV -> mouse assignment (config/design_<name>.yml;
# see active_design() in R/config.R). Everything is written to the design's own
# results folder; the default results/ folder is not touched. Stages whose
# results do not depend on the mouse assignment (pooled composition, markers,
# representative-FOV CellChat, pooled InSituCor) are not repeated.
#
# Usage:
#   bash run_design.sh <design>              all steps
#   bash run_design.sh <design> 09 11 fig    only the named steps
#   bash run_design.sh <design> check        only check R and its packages; run nothing
# Steps: 00 08 07 16 09 11 12 10 13 fig
# The script first looks for an R installation that can run the steps
# (tools/check_design_packages.R). A step whose packages are missing is left
# out and listed as SKIPPED; the other steps run.

set -u
design="${1:?Usage: bash run_design.sh <design> [step ...]}"; shift
steps=("$@"); [ ${#steps[@]} -eq 0 ] && steps=(00 08 07 16 09 11 12 10 13 fig)

cd "$(dirname "$0")"
[ -f "config/design_${design}.yml" ] || { echo "config/design_${design}.yml not found"; exit 1; }
export COSMX_DESIGN="$design"

# --- R: use the first Rscript that can run the requested steps -----------------
# tools/check_design_packages.R reports, per step, packages that are missing or
# do not load. A step with such a problem is left out (and listed as skipped).
all_steps=(00 08 07 16 09 11 12 10 13 fig)
if [ "${steps[0]}" = "check" ]; then check_only=1; steps=("${all_steps[@]}"); else check_only=0; fi

# Where to look for R: RSCRIPT=..., then `rscript:` in config/paths.yml, then the usual places.
cfg_r="$(sed -n 's/^rscript:[[:space:]]*"\{0,1\}\([^"#]*\)"\{0,1\}.*$/\1/p' config/paths.yml 2>/dev/null | sed 's/[[:space:]]*$//' | head -n 1)"
report_file="design_check_report.txt"
R=""; report=""; seen=""; best=999; skipped=""
for cand in "${RSCRIPT:-}" "$cfg_r" /Library/Frameworks/R.framework/Resources/bin/Rscript \
            /opt/homebrew/bin/Rscript /usr/local/bin/Rscript /opt/R/*/bin/Rscript \
            $(which -a Rscript 2>/dev/null); do
  [ -n "$cand" ] && [ -x "$cand" ] || continue
  case "$seen" in *"|$cand|"*) continue;; esac; seen="$seen|$cand|"
  out="$("$cand" tools/check_design_packages.R "${steps[@]}" 2>&1)"; rc=$?
  report="$report$cand"$'\n'"$(printf '%s\n' "$out" | grep -v '^SKIPSTEP')"$'\n'
  [ $rc -eq 0 ] || continue
  n=$(printf '%s\n' "$out" | grep -c '^SKIPSTEP')
  # keep the R that can run the most steps; stop at the first that runs them all
  if [ "$n" -lt "$best" ]; then best=$n; R="$cand"; skipped="$(printf '%s\n' "$out" | grep '^SKIPSTEP' | sed 's/^SKIPSTEP //')"; fi
  [ "$n" -eq 0 ] && break
done
{
  echo "run_design.sh environment check  $(date '+%Y-%m-%d %H:%M:%S')"
  echo "machine: $(uname -sm)  $(sw_vers -productVersion 2>/dev/null)"
  echo "RSCRIPT variable: ${RSCRIPT:-<not set>}   rscript in config/paths.yml: ${cfg_r:-<not set>}"
  echo; echo "R installations checked:"; printf '%s' "$report"
  if [ -z "$R" ]; then
    # extra detail, only when no R passed, to find where the packages went
    echo; echo "--- Rscript / R on PATH"; which -a Rscript R 2>/dev/null
    echo "--- R framework versions"; ls -l /Library/Frameworks/R.framework/Versions 2>/dev/null
    echo "--- user libraries (~/Library/R)"
    for d in "$HOME"/Library/R/*/*/library "$HOME"/Library/R/*/library "$HOME"/R/*/library; do
      [ -d "$d" ] || continue
      echo "$d: $(ls "$d" | wc -l | tr -d ' ') packages; has: $(for p in yaml data.table Seurat edgeR CellChat InSituCor; do [ -d "$d/$p" ] && printf '%s ' "$p"; done)"
    done
    echo "--- library settings in ~/.Renviron and ~/.Rprofile"
    grep -n -i "R_LIBS\|libPaths" "$HOME/.Renviron" "$HOME/.Rprofile" 2>/dev/null || echo "none"
    echo "--- RStudio R override: ${RSTUDIO_WHICH_R:-<not set>}"
    command -v conda >/dev/null 2>&1 && { echo "--- conda environments"; conda env list 2>/dev/null; }
    command -v rig >/dev/null 2>&1 && { echo "--- rig"; rig list 2>/dev/null; }
  fi
} > "$report_file" 2>&1
cat "$report_file"
if [ -z "$R" ]; then
  echo
  echo "STOPPED: no R installation found here has data.table and yaml, which every step needs."
  echo "Nothing was run. The report above is saved as $(pwd)/$report_file."
  exit 2
fi
echo "Using: $R" | tee -a "$report_file"
if [ -n "$skipped" ]; then
  { echo; echo "These steps CANNOT run with this R and will be left out (step, then the packages to install):"
    printf '%s\n' "$skipped" | sed 's/^/  /'; } | tee -a "$report_file"
  keep=()
  for st in "${steps[@]}"; do printf '%s\n' "$skipped" | grep -q "^$st " || keep+=("$st"); done
  [ ${#keep[@]} -gt 0 ] || { echo "STOPPED: no step can run."; exit 2; }
  steps=("${keep[@]}")
fi
if [ "$check_only" = 1 ]; then
  [ -z "$skipped" ] && echo "Environment check passed: every step can run. Nothing was run."
  [ -n "$skipped" ] && echo "Environment check: the other steps can run (${steps[*]}). Nothing was run."
  exit 0
fi

res="$("$R" -e 'source("R/config.R"); cat(results_path(".", root = getwd()))' 2>&1 | tail -n 1)"
res="${res%/.}"
case "$res" in
  /*) ;;
  *) echo "STOPPED: could not determine the results folder of design '$design' (got: '$res')."; exit 2;;
esac
mkdir -p "$res/logs" "$res/cache" || { echo "STOPPED: cannot create $res"; exit 2; }
stamp="$(date +%Y%m%d_%H%M%S)"
log="$res/logs/run_design_${stamp}.log"
status="$res/logs/run_design_${stamp}_status.tsv"
printf 'step\tcommand\tstatus\tminutes\n' > "$status" || { echo "STOPPED: cannot write $status"; exit 2; }
[ -n "$skipped" ] && printf '%s\n' "$skipped" | while read -r st why; do printf '%s\t-\tSKIPPED %s\t0\n' "$st" "$why" >> "$status"; done

# The cached cell metadata holds no mouse assignment, so the default cache is reused.
for f in results/cache/*_meta.rds; do
  [ -f "$f" ] && [ ! -f "$res/cache/$(basename "$f")" ] && cp "$f" "$res/cache/"
done

run() {   # run <step> <script> [args...]
  local step="$1"; shift
  local t0=$SECONDS
  echo "=== [$(date '+%H:%M:%S')] $step: Rscript $*" | tee -a "$log"
  if "$R" "$@" >> "$log" 2>&1; then s=ok; else s=FAILED; fi
  printf '%s\t%s\t%s\t%d\n' "$step" "$*" "$s" $(( (SECONDS - t0) / 60 )) >> "$status"
  echo "    $s ($(( (SECONDS - t0) / 60 )) min)" | tee -a "$log"
}
want() { local s; for s in "${steps[@]}"; do [ "$s" = "$1" ] && return 0; done; return 1; }

echo "Design: $design   results: $res   log: $log" | tee -a "$log"

want 00  && run 00 scripts/00_setup_metadata.R
want 08  && run 08 scripts/08_niche_reproducibility.R
want 07  && { run 07 scripts/07_descriptive.R proportions; run 07 scripts/07_descriptive.R source
             run 07 scripts/07_descriptive.R embeddings; }
want 16  && run 16 scripts/16_stellate_cells.R all
want 09  && run 09 scripts/09_pseudobulk_genes.R
want 11  && run 11 scripts/11_colocalization.R
want 12  && run 12 scripts/12_insitucor.R all
want 10  && run 10 scripts/10_cellchat.R
if want 13; then      # each mode reads what the one before it saved
  run 13 scripts/13_myeloid_trajectory.R reproduce
  run 13 scripts/13_myeloid_trajectory.R diagnose "$("$R" -e 'source("R/config.R"); cat(read_params(getwd())$myeloid$revised$variant)' 2>/dev/null | tail -n 1)"
  run 13 scripts/13_myeloid_trajectory.R mouse
  run 13 scripts/13_myeloid_trajectory.R revised
  run 13 scripts/13_myeloid_trajectory.R one_axis
fi
if want fig; then
  run fig figures/figS_niche_prevalence_mouse.R
  run fig figures/figS_cellchat_mouse.R
  run fig figures/figS_coloc_radius.R
  run fig figures/figS_coloc_niches.R B C
  run fig figures/fig6.R D_mouse apoptosis_mouse      # the mouse-level panels (the manuscript's 6D and 7G use all cells:
  run fig figures/fig7.R G_mouse        # run_pooled_colocalization.sh)
  run fig figures/figS_insitucor_mouse.R
  run fig figures/figS_pseudobulk_genes.R
  run fig figures/fig4.R G_mouse
  run fig figures/fig5.R A_mouse R1_one_axis_mouse
  run fig figures/figS_stellate.R
  run fig figures/figS_stellate_spatial.R
  run fig figures/figS6.R mouse                      # the manuscript's Fig. S6 uses all cells: run_figS6_stellate.sh
  # the supplementary set (drafted during the revision; not in the manuscript)
  run fig figures/figS_niches.R
  run fig figures/figS_cellchat.R
  run fig figures/figS_myeloid_mouse.R
  run fig figures/figS_mouse_support.R
  run fig figures/figS_ifn_module.R
fi

echo; echo "Summary ($status):"; column -t -s $'\t' "$status" 2>/dev/null || cat "$status"
if grep -q FAILED "$status"; then echo "At least one step FAILED; see $log"; exit 1; fi
if grep -q SKIPPED "$status"; then echo "Finished, but some steps were SKIPPED (packages missing; see above)."; exit 0; fi
echo "All steps finished without error."
