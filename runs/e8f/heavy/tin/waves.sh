#!/bin/sh
# Tin's two crystals by grids of waves and widths, in a cheap basis and grid: how fine is fine enough, both in the solve and asked after it.
# sh runs/e8f/heavy/tin/waves.sh PROGRAM ; what is in waves.txt is skipped, so it goes on where it stopped.
cd "$(dirname "$0")"; export RELATIVISTIC=1
run() { DENSER=$5 "$1" cells.txt waves.txt 1e-3 0.2 "$2" 100,12,8 "$3@0.25" $4; }
P=$1
run $P 0.01 2,2,2 w28-0.54 8,8,14@0.5
run $P 0.01 2,2,3 w28-0.54 8,8,14@0.5
run $P 0.01 2,2,2 w28-0.54 12,12,20@0.5
run $P 0.005 2,2,2 w28-0.54 12,12,20@0.5
run $P 0.01 2,2,2 g36 6,6,4@0.5
run $P 0.01 2,2,2 g36 8,8,6@0.5
run $P 0.01 3,3,2 g36 8,8,6@0.5
