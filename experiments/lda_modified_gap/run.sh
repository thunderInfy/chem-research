#!/bin/sh
# Every run of README.md, one after the other (one process, one thread, nice 19). Densities are kept in cache/.
set -e
study() { uv run experiments/lda_modified_gap/study.py "$@"; }
filling() { uv run experiments/lda_modified_gap/filling.py "$@"; }
study gaps he-fcc 20 4
study gaps he-fcc 30 4
study gaps c 15 4
study gaps c 25 4
study gaps ar 15 4
study gaps ar 20 4
study response he-fcc 20 2
study response c 20 2
study response ar 15 2
filling he-fcc 20 4
filling he-fcc 20 4 weak
filling he-fcc 20 6
filling he-fcc 30 4
filling ar 15 4
study radius he-fcc 30 4
