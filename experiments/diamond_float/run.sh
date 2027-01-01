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
frame)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    L=c-24-24-g5
    { for K in 21 23; do $D columns $L $K 240 4; done
      $D R $L 21 240 4 5 80,120 exact
      $D R $L 23 240 4 5 90,100,110,120 exact
      $D R $L 23 240 4 8 110 12-8-6
      $D R $L 23 240 4 10 110 12-8-6; } &
    { for K in 24 22; do $D columns $L $K 240 4; done
      $D R $L 22 240 4 5 90,100,110,120 exact
      $D R $L 24 240 4 5 120,130,140,150,160,200,240 exact
      $D R $L 24 240 4 8 120 exact,10-8-6
      $D density $L 24 240 4 8 120 exact $L
      uv run python experiments/diamond_float/degrees.py $L 24 240 4 8 120 \
        10-8-6,10-10-6,10-8-8,11-8-6,12-6-4,12-6-6,12-8-4,12-8-6,12-10-8,13-8-6,14-8-6,14-10-6,14-10-8,16-8-6,16-10-8
      $D R $L 24 240 4 8 140 16-10-8,14-10-8,14-10-6
      $D R $L 24 240 4 10 140 16-10-8; } &
    wait ;;
lemma7)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    M="uv run python experiments/diamond_float/mesh.py c-24-24-g5"
    { for s in 0.5 0.25; do $M 2 60 15 $s 0.03 ball; done
      $M 2 90 15 0.5 0.03 ball
      $M 3 60 15 0.5 0.03 ball; $M 3 60 15 0.5 0.03 note; $M 3 60 25 0.5 0.03 ball
      $M 3 50 15 0.5 0.03 ball; $M 3 90 15 0.5 0.03 note; $M 3 60 15 0.7 0.03 ball; } &
    { for s in 0.5 0.7 0.8; do $M 4 60 15 $s 0.03 ball; done
      $M 4 60 15 0.5 0.03 note
      $M 6 60 15 0.7 0.03 note; } &
    wait ;;
timing)
    # One thread, and nothing else running.
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    T="uv run python experiments/diamond_float/timing.py"
    $T 110 8 40 3
    $T 140 9 40 3
    $T gram 1000 ;;
estimate) uv run python experiments/diamond_float/estimate.py ;;
*) echo "usage: run.sh density|edges|frame|lemma7|timing|estimate"; exit 2 ;;
esac
