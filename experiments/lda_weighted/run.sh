#!/bin/sh
# Every run of README.md: `run.sh weights`, then `run.sh rest` (radius reads the results of weights). One thread each; densities are kept in cache/.
run() {
    uv run experiments/lda_weighted/"$@" || echo "FAILED $*"
}
if [ "$1" = weights ]; then                # the last number: steps of the optimisation; from 10 on also the best margin
    run weights.py he-fcc 20 4 12
    run weights.py c 15 4 15
    run weights.py si 10 4 15
    run weights.py c 15 6 5
    run weights.py si 10 6 5
    run weights.py c 25 4 5
    run weights.py si 16 4 5
    run weights.py he-fcc 20 6 3
    run weights.py ar 15 4 5
    run weights.py ar 15 6 3
    run weights.py he-fcc 30 4 3
    run weights.py ar 20 4 3
else
    run counterexample.py
    run layer.py
    run plain.py gaps si 10 4
    run plain.py gaps si 16 4
    run plain.py gaps si 10 6
    run plain.py gaps he-fcc 20 6
    run plain.py gaps ar 15 6
    run plain.py gaps c 15 6
    run plain.py response si 10 4
    run plain.py response si 16 4
    run layers.py he-fcc 20 4 8 5          # the last number: how many values of k are scanned, smallest first
    run layers.py ar 15 4 8 5
    run layers.py si 10 4 8 5
    run layers.py c 15 4 8 5
    run layers.py he-fcc 20 6 12 1
    run layers.py he-fcc 30 4 40 1
    run layers.py ar 20 4 8 1
    run layers.py ar 15 6 8 1
    run pairs.py c 15 4 15
    run pairs.py si 10 4 40
    run pairs.py he-fcc 20 4 15
    run pairs.py ar 15 4 15
    run pairs.py c 25 4 15
    run radius.py c 15 4
    run radius.py si 10 4
    run radius.py he-fcc 20 4
    run radius.py ar 15 4
fi
echo "all runs done"
