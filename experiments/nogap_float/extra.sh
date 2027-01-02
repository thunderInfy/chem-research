#!/bin/sh
# More points per cell and a finer mesh for the window frames, at the lower cutoff; after run.sh. usage: sh experiments/nogap_float/extra.sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run="uv run experiments/nogap_float/nogap.py"
$run frames na 10 16 4,8 6
$run frames si 12 8 4,8 6
$run frames na 10 16 12,16 4
$run frames si 12 8 12,16 4
