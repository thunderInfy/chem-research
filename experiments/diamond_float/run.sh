#!/bin/sh
# The commands behind the tables of README.md, by part and in order, from the top of the repository: sh experiments/diamond_float/run.sh PART
# Commands joined by & run side by side with one thread each, so that no part uses more than two threads.
set -e
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"
D="uv run python experiments/diamond_float/diamond.py"

case "$1" in
density)
    $D run 12 12 4
    $D run 24 24 6
    $D run 24 24 8 c-24-24-6
    $D run 28 24 6 c-24-24-6
    $D run 20 24 6 c-24-24-6
    $D run 24 24 10 c-24-24-8
    $D run 24 24 g5 c-24-24-8
    $D compare c-24-24-6 c-24-24-8 c-24-24-10 c-24-24-g5
    $D compare c-20-24-6 c-24-24-6 c-28-24-6
    $D tail c-24-24-6 ;;
edges)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    $D edges c-24-24-g5 &
    { $D edges c-20-24-6 2; $D edges c-24-24-6 2; } &
    wait ;;
*) echo "usage: run.sh density|edges"; exit 2 ;;
esac
