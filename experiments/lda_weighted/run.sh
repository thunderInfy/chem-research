#!/bin/sh
# Every run of README.md. `run.sh weights` and `run.sh layers` can run side by side (one thread each). Densities are kept in cache/.
weights() { uv run experiments/lda_weighted/weights.py "$@" || echo "FAILED weights $*"; }
layers() { uv run experiments/lda_weighted/layers.py "$@" || echo "FAILED layers $*"; }
if [ "$1" = weights ]; then
    weights he-fcc 20 4 12
    weights ar 15 4 12
    weights c 15 4 25
    weights si 10 4 25
    weights he-fcc 20 6 12
    weights ar 15 6 12
    weights c 15 6 12
    weights si 10 6 12
    weights he-fcc 30 4 12
    weights ar 20 4 12
    weights c 25 4 12
    weights si 16 4 12
else                                       # the last number: how many values of k are scanned, smallest first
    layers he-fcc 20 4 8 5
    layers ar 15 4 8 5
    layers si 10 4 8 2
    layers c 15 4 8 2
    layers he-fcc 20 6 12 1
    layers he-fcc 30 4 12 1
    layers ar 20 4 8 1
    layers ar 15 6 8 1
fi
echo "all runs done"
