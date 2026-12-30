#!/bin/sh
# Tin's two crystals by grids of waves and widths, a cheap basis and grid: what the waves settle to is carried to the dear ones.
# sh runs/e8f/heavy/tin/waves.sh PROGRAM ; what is in waves.txt is skipped, so it goes on where it stopped.
cd "$(dirname "$0")"; export RELATIVISTIC=1
run() { "$1" cells.txt waves.txt 1e-3 0.2 "$2" 100,12,8 "$3@0.25" $4 2>>/dev/null; }
for g in 2,2,3 3,3,5 4,4,7; do run "$1" 0.01 $g "w26-0.54 w28-0.54 w30-0.54"; done
for g in 2,2,2 3,3,2 4,4,3; do run "$1" 0.01 $g "g34 g36 g38"; done
run "$1" 0.005 3,3,5 "w26-0.54 w28-0.54 w30-0.54"
run "$1" 0.005 3,3,2 "g36"
