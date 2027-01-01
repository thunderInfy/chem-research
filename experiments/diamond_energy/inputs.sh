#!/bin/sh
# The float density and the columns behind the trial file, in scratch-diamond/, from the top of the repository. K: 23 rehearsal, 24 fine run.
# The density is made as in ../diamond_float/run.sh density. A file that is there is not made again.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
F="uv run python experiments/diamond_energy/floats.py"
K="${1:-23}"
S=scratch-diamond
[ -f $S/c-24-24-6.npz ] || $F run 24 24 6
[ -f $S/c-24-24-8.npz ] || $F run 24 24 8 c-24-24-6
[ -f $S/c-24-24-g5.npz ] || $F run 24 24 g5 c-24-24-8
[ -f $S/columns-c-24-24-g5-$K-240-4.npz ] || $F columns c-24-24-g5 "$K" 240 4
sha256sum $S/c-24-24-g5.npz $S/columns-c-24-24-g5-$K-240-4.npz
