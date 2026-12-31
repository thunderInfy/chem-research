#!/bin/bash
# The counted runs of CAPD on methane: 48 variables, then 29, one after the other in one process at a time.
#
#   nice -n 10 bash experiments/vign1/capd_long.sh BIN48 BIN29 LOG_DIRECTORY
#
# BIN48 and BIN29 are builds of capd_run.cpp (capd_build.sh, double) with the headers of
#   capd_export.py MODEL.h --case gri30 --scaled --finer 10 --shared --from-start      and the same with --case gri30-c2.
# The settings and the budgets are the rules in notes/prior-art-ignition.md. Nothing here may change after the start.
# Each run writes LOG_DIRECTORY/CASE.log; an existing log is not overwritten. The end of each run also goes to the output of this script.
# A crash of the machine is no result: start again from the beginning with another LOG_DIRECTORY.
if [ $# -ne 3 ]; then sed -n '2,11p' "$0"; exit 2; fi
mkdir -p "$3" || exit 1
common="rel=1e-13 smallest=9.094947017729282e-13 widest=10 once=1 log=100 widths=1000 frame=1000"
run() {
  local name=$1 binary=$2 order=$3 abs=$4 budget=$5 log=$dir/$1.log
  if [ -e "$log" ]; then echo "$log exists, not overwritten"; return 1; fi
  { echo "# $name order $order abs=$abs $common budget=$budget"; echo "# program $(sha256sum < "$binary" | cut -c1-64)"
    echo "# started $(date -u +%FT%TZ), load $(cut -d' ' -f1-3 /proc/loadavg)"; } > "$log"
  echo "$name started $(date -u +%FT%TZ)"
  "$binary" cross 0 "$order" "abs=$abs" $common "budget=$budget" >> "$log" 2>&1
  local code=$?
  echo "# exit code $code at $(date -u +%FT%TZ)" >> "$log"
  echo "$name ended $(date -u +%FT%TZ) with exit code $code:"
  grep -E '^(LIMIT|STOP|END|EXCEPTION|BEFORE|PASSED|CROSSING|Poincare)' "$log" | cut -c1-300
  grep '^step ' "$log" | tail -n 1
}
dir=$3
run gri30 "$1" 10 1e-7 86400
run gri30-c2 "$2" 12 1e-9 43200
echo "both runs are over"
