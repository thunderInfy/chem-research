#!/bin/sh
# Every command behind the tables of README.md, in order; from the top of the repository. Hours in all, minutes each: run lines singly.
# Self-consistent runs that were killed go on where they stopped. One or two threads.
set -e
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"
S="uv run python experiments/argon_float/scf.py"
F="uv run python experiments/argon_float/frame.py"
L="uv run python experiments/argon_float/lemma7.py"
T="uv run python experiments/argon_float/timing.py"

# checks: the general note at 60 Ry, and helium
$S run ar 7.745966692414834 15 4
$S run he-fcc 30 37 4
$S run he-fcc 30 37 6 he-fcc-30-37-4
$S run he-fcc 30 37 8 he-fcc-30-37-6
$S run he-fcc 34 37 8 he-fcc-30-37-8
$S run he-fcc 30 37 g5 he-fcc-30-37-8

# 1, 2: density, energy, gap
$S run ar 15 21 4
$S run ar 18 21 4 ar-15-21-4
$S run ar 21 21 4 ar-18-21-4
$S run ar 21 21 6 ar-21-21-4
$S run ar 21 21 8 ar-21-21-6
$S run ar 21 21 10 ar-21-21-8
$S run ar 21 21 g5 ar-21-21-8
$S compare ar-15-21-4 ar-18-21-4 ar-21-21-4 ar-21-21-6 ar-21-21-8 ar-21-21-10 ar-21-21-g5
$S levels ar-21-21-8
$S tail ar-21-21-4

# 3: columns, R, density of the frame
$F columns ar-21-21-8 21 300 4
$F columns ar-21-21-8 18 300 4
$F columns ar-21-21-8 19 160 2
$F columns ar-21-21-8 19 160 4
$F columns ar-21-21-8 15 160 2
$F R ar-21-21-8 21 300 4 4 60,80,100,130,160,200,260 exact
$F R ar-21-21-8 18 300 4 4 60,80,100,130 exact
$F R ar-21-21-8 15 160 2 4 100 exact
$F R ar-21-21-8 21 300 4 6 130,200 exact
$F R ar-21-21-8 21 300 4 6 110,130,160 8-6-6,10-8-6,10-8-8
$F R ar-21-21-8 21 300 4 6 130 12-8-6,10-10-6,12-10-8
$F R ar-21-21-8 21 300 4 8 130 10-8-6
$F R ar-21-21-8 21 300 4 10 130 12-8-6
$F R ar-21-21-8 18 300 4 6 70,80,100 6-6-4,8-6-4
$F R ar-21-21-8 18 300 4 8 80 8-6-4
$F R ar-21-21-8 19 160 2 6 70,80,90 8-6-4
$F R ar-21-21-8 19 160 4 6 70,80 8-6-4
$F R ar-21-21-8 19 160 4 10 80 8-6-4
$F density ar-21-21-8 21 300 4 5 130 12-8-6 ar-21-21-g5
$F density ar-21-21-8 21 300 4 8 130 12-8-6 ar-21-21-8
$F density ar-21-21-8 19 160 4 5 80 8-6-4 ar-21-21-g5
$F density ar-21-21-8 19 160 4 8 80 8-6-4 ar-21-21-8

# 4: Lemma 7
$L scan ar-21-21-6 2 62 15 0.03 0.5 note 0,0.3,0.6,0.8,1
$L scan ar-21-21-6 2 80 15 0.01,0.02 0.5 note 0.8
$L scan ar-21-21-6 2 62 15 0.02,0.03 0.5 ball 0.8
$L scan ar-21-21-6 3 62 15 0.03,0.06 0.5 note 0,0.8
$L scan ar-21-21-8 2 45,50 15 0.03,0.06,0.12 0.5 note 1
$L ar-21-21-8 2 62 15 0.03 0.5 note 0.8,1
$L ar-21-21-8 3 62 15 0.03 0.5 note 0.8

# 5: times
$T 46 9 60 3
$T 80 9 60 3
$T 130 9 40 3
$T 160 9 40 3
$T gram 500
$T gram 1000
$T whole 160
uv run python experiments/argon_float/estimate.py
