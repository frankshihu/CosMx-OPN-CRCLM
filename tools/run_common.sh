# Shared by the run_*.sh scripts (sourced, not run).
# The calling script sets `all_steps`, has changed to the pipeline folder and
# passes its own arguments to parse_steps. Written for the bash of macOS (3.2).
#
#   parse_steps "$@"       steps to run (default: all); `want <step>` tests one
#   pick_r "<packages>"    R = first Rscript that has the packages (RSCRIPT=...,
#                          then `rscript:` in config/paths.yml, then the usual
#                          places); stops if none has them
#   has_pkg <package>      does that R have the package?
#   start_log <name>       res = default results folder; log and status table in res/logs
#   run <step> <script> [args]   run with R; output to the screen and the log
#   skip <step> <reason>   record a step that was left out
#   finish                 print the status table; exit 1 if a step failed

unset COSMX_DESIGN            # these analyses use no mouse assignment; always the default results folder
# Figures contain non-ASCII characters (µ, en dash): make sure R runs in a UTF-8 locale.
case "${LC_ALL:-${LC_CTYPE:-${LANG:-}}}" in
  *[Uu][Tt][Ff]-8*|*[Uu][Tt][Ff]8*) ;;
  *) utf8_locale="$(locale -a 2>/dev/null | grep -i -m 1 -E '^(en_US|C)\.utf-?8$')"
     [ -n "$utf8_locale" ] && export LC_ALL="$utf8_locale";;
esac
failed=0

parse_steps() {
  steps=("$@"); [ ${#steps[@]} -eq 0 ] && steps=("${all_steps[@]}")
  local s
  for s in "${steps[@]}"; do
    case " ${all_steps[*]} " in *" $s "*) ;; *) echo "Unknown step: $s (steps: ${all_steps[*]})"; exit 2;; esac
  done
}
want() { local s; for s in "${steps[@]}"; do [ "$s" = "$1" ] && return 0; done; return 1; }

pick_r() {
  local need="$1" cand miss seen="" report="" cfg_r
  cfg_r="$(sed -n 's/^rscript:[[:space:]]*"\{0,1\}\([^"#]*\)"\{0,1\}.*$/\1/p' config/paths.yml 2>/dev/null | sed 's/[[:space:]]*$//' | head -n 1)"
  R=""
  for cand in "${RSCRIPT:-}" "$cfg_r" /Library/Frameworks/R.framework/Resources/bin/Rscript \
              /opt/homebrew/bin/Rscript /usr/local/bin/Rscript $(which -a Rscript 2>/dev/null); do
    [ -n "$cand" ] && [ -x "$cand" ] || continue
    case "$seen" in *"|$cand|"*) continue;; esac; seen="$seen|$cand|"
    miss="$("$cand" -e 'p <- strsplit(commandArgs(TRUE), " ")[[1]]; cat(p[!vapply(p, requireNamespace, TRUE, quietly = TRUE)])' "$need" 2>/dev/null | tail -n 1)"
    if [ -z "$miss" ]; then R="$cand"; break; fi
    report="$report  $cand: missing $miss"$'\n'
  done
  if [ -z "$R" ]; then
    echo "STOPPED: no R installation found here has the packages needed ($need)."
    printf '%s' "$report"
    mkdir -p results/logs 2>/dev/null && {                   # leave a note on disk (no log exists yet)
      echo "$(date '+%Y-%m-%d %H:%M:%S') $(basename "$0"): no R found with the packages needed ($need)"
      printf '%s' "$report"; } > "results/logs/$(basename "$0" .sh)_$(date +%Y%m%d_%H%M%S)_STOPPED_no_R.txt"
    exit 2
  fi
  echo "Using: $R ($("$R" -e 'cat(R.version.string)' 2>/dev/null | tail -n 1))"
}
has_pkg() { [ "$("$R" -e 'cat(requireNamespace(commandArgs(TRUE), quietly = TRUE))' "$1" 2>/dev/null | tail -n 1)" = "TRUE" ]; }
pkgs_for() {                  # pkgs_for <step> "<packages>": true if all are installed; otherwise the step is SKIPPED
  local p miss=""
  for p in $2; do has_pkg "$p" || miss="$miss $p"; done
  [ -z "$miss" ] && return 0
  skip "$1" "R package(s) missing:$miss. Install in R, then run this step again: bash $(basename "$0") $1"
  echo "    To install:  $R -e 'install.packages(c($(echo $miss | sed 's/\([^ ]*\)/\"\1\"/g; s/ /, /g')), repos = \"https://cloud.r-project.org\")'" | tee -a "$log"
  return 1
}

start_log() {
  res="$("$R" -e 'source("R/config.R"); cat(results_path(".", root = getwd()))' 2>&1 | tail -n 1)"
  res="${res%/.}"
  case "$res" in /*) ;; *) echo "STOPPED: could not determine the results folder (got: '$res')."; exit 2;; esac
  mkdir -p "$res/logs" || { echo "STOPPED: cannot create $res/logs"; exit 2; }
  local stamp; stamp="$(date +%Y%m%d_%H%M%S)"
  log="$res/logs/$1_${stamp}.log"
  status="$res/logs/$1_${stamp}_status.tsv"
  printf 'step\tcommand\tstatus\tminutes\n' > "$status" || { echo "STOPPED: cannot write $status"; exit 2; }
  echo "Results: $res   log: $log" | tee -a "$log"
}

run() {
  local step="$1"; shift
  local t0=$SECONDS s
  echo "=== [$(date '+%H:%M:%S')] $step: Rscript $*" | tee -a "$log"
  "$R" "$@" 2>&1 | tee -a "$log"
  if [ "${PIPESTATUS[0]}" -eq 0 ]; then s=ok; else s=FAILED; failed=1; fi
  printf '%s\t%s\t%s\t%d\n' "$step" "$*" "$s" $(( (SECONDS - t0) / 60 )) >> "$status"
  echo "    $s ($(( (SECONDS - t0) / 60 )) min)" | tee -a "$log"
  [ "$s" = ok ]
}
skip() {
  echo "=== $1: SKIPPED ($2)" | tee -a "$log"
  printf '%s\t-\tSKIPPED (%s)\t0\n' "$1" "$2" >> "$status"
}
unit_step() {                 # the unit tests need testthat; without it the step is left out, not failed
  if has_pkg testthat; then run unit tests/testthat.R
  else skip unit "testthat is not installed; install.packages(\"testthat\") to run the unit tests"; fi
}

finish() {
  echo; echo "Summary ($status):"; column -t -s $'\t' "$status" 2>/dev/null || cat "$status"
  if [ "$failed" -ne 0 ]; then echo "At least one step FAILED; see $log"; exit 1; fi
  if grep -q SKIPPED "$status"; then echo "Finished; a step was SKIPPED (see above)."; exit 0; fi
  echo "All steps finished without error."
}
