#!/bin/sh
# White against grey tin by what is left out of the basis: the cheap settings put grey 0.25 eV above white, and it should be below. One thing changed at a time.
# sh runs/e8f/heavy/tin/cut.sh PROGRAM ; what is in cut.txt is skipped.
cd "$(dirname "$0")"; export RELATIVISTIC=1
two() { DENSER=8,8,6@0.5 $P cells.txt $O "$@" 2,2,2@0.25 g36; DENSER=8,8,14@0.5 $P cells.txt $O "$@" 2,2,2@0.25 w28-0.54; }
P=$1
# As the curves are to be: white is there already.
O=curves.txt; two 1e-4 0.1 0.01 200,16,12
O=cut.txt
two 1e-3 0.1 0.01 100,12,8
# At the full settings the order is right (39 meV an atom, white above). What those settings themselves leave, from them and not from the cheap ones:
two 1e-4 0.1 0.01 200,24,16
two 1e-4 0.05 0.01 200,16,12
# And which of the two, functions or grid, was wrong with the cheap ones.
two 1e-3 0.1 0.01 200,16,12
