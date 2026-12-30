#!/bin/sh
# What copper's cells want before they are solved in earnest: waves near enough for the forces, forces against differences, and what a cell costs.
# sh runs/e8f/heavy/law/settings.sh PROGRAM ; what is in settings.txt is skipped, so it goes on where it stopped.
cd "$(dirname "$0")"; export RELATIVISTIC=1 FORCES=1
P=$1; run() { "$P" settings-cells.txt settings.txt "$@"; }
# In a cheap basis and grid: the difference along x, then the waves nearer and nearer.
run 1e-3 0.2 0.01 100,16,12 apart:0.45@half m13 m13-up m13-down
run 1e-3 0.2 0.01 100,16,12 apart:0.3@half m13
run 1e-3 0.2 0.01 100,16,12 apart:0.23@half m13
# As it is to be solved, to see its cost.
run 1e-4 0.1 0.01 200,24,16 apart:0.45@half m13
# A crystal's energy by a finer grid asked once, from two settled ones: is it the same?
unset FORCES; export DENSER=apart:0.15@0.5
"$P" cu-1.txt settings.txt 1e-3 0.2 0.01 100,16,12 apart:0.45@half c01 c02
"$P" cu-1.txt settings.txt 1e-3 0.2 0.01 100,16,12 apart:0.3@half c01 c02
unset DENSER; export FORCES=1
# Eight atoms as they are to be solved: memory and time. This one is kept, being one of the thirty-five.
"$P" cu-1.txt cu-1-solved.txt 1e-4 0.1 0.01 200,24,16 apart:0.3@half l21
