#!/bin/sh
# The numbers of notes/no-gap-route.md, except those of extra.sh and separation.py. usage: sh experiments/nogap_float/run.sh si   (or na); one thread, from the repository root.
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ "$1" = si ]; then
    M=8; cuts="12 24"
else
    M=16; cuts="10 20"
fi
run="uv run experiments/nogap_float/nogap.py"
[ -f "experiments/nogap_float/results/constants-$1.json" ] || $run constants "$1"
for e in $cuts; do
    $run cells "$1" "$e" $M 4,8,16,32
    $run frames "$1" "$e" $M 2,4,6,8
    $run fermi "$1" "$e" $M 2,4,8
done
