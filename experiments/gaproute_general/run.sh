#!/bin/sh
# All numbers of notes/gap-route-general.md, one after the other: sh experiments/gaproute_general/run.sh PART >> LOG
F="uv run python experiments/gaproute_general/floats.py"
say() { echo "\$ $*"; $F "$@"; }
case "$1" in
bands)
    for x in "he-fcc 300 4" "c 60 4" "c 100 4" "c 100 6" "ar 40 4" "ar 60 4" "h2-hcp-half 60 4" "h2-hcp-half 150 4" "lih 100 4"; do
        say bands $x
    done ;;
frame)                                                # about 1 to 5 minutes each
    say frame he-fcc 300 4 20 25 25,35,46,60 4-4-2,6-4-4,8-6-4,10-8-6
    say frame c 100 4 15 18 80,120,160,200 4-4-2,6-4-4,8-6-4,10-8-6
    say frame c 100 4 15 18 160 12-10-8,14-12-10
    say frame h2-hcp-half 150 4 20 25 40,70,100 4-4-2,6-4-4,8-6-4,10-8-6
    say frame h2-hcp-half 150 4 20 25 70,100,140 10-8-6 4                      # more snapshots: 104 vectors were too few
    say frame lih 100 4 14 20 60,100,140 4-4-2,6-4-4,8-6-4,10-8-6
    say frame ar 60 4 12 14 80,120,160,200 4-4-2,6-4-4,8-6-4,10-8-6 ;;
mesh)
    for x in "he-fcc 300 4" "c 100 4" "ar 60 4" "h2-hcp-half 150 4" "lih 100 4"; do
        say mesh $x 0.5
    done ;;
cut)
    say cut he-fcc 300 4 20,25,30,37 40
    say cut c 100 4 9,12,15,18,21,24 24
    say cut ar 60 4 9,12,15,18,21 21
    say cut h2-hcp-half 150 4 20,25,30 40
    say cut lih 100 4 15,20,25,30 40 ;;
projector)
    say projector c 60 4
    say projector ar 40 4 ;;
esac
