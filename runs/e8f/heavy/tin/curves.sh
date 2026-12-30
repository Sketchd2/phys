#!/bin/sh
# White tin over volume and shape, as it is to be reported: settled with 8 waves, 8,8,14 asked once (tin/waves.sh: both within 2 meV an atom).
# sh runs/e8f/heavy/tin/curves.sh PROGRAM ; what is in curves.txt is skipped. The first ones first: a volume curve, then the shape.
cd "$(dirname "$0")"; export RELATIVISTIC=1 DENSER=8,8,14@0.5
for c in w28-0.54 w30-0.54 w26-0.54 w29-0.54 w27-0.54 w31-0.54 w28-0.52 w28-0.56 w30-0.56 w30-0.52 w28-0.58 w30-0.58; do
  "$1" cells.txt curves.txt 1e-4 0.1 0.01 200,16,12 2,2,2@0.25 $c
done
