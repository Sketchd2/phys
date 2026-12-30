#!/bin/sh
# One cell of tin, so that each fits the two hours a background command has: sh tin/one.sh PROGRAM OUT NAME TOLERANCE CUT WIDTH GRID
cd "$(dirname "$0")"; export RELATIVISTIC=1
case $3 in g*) export DENSER=8,8,6@0.5;; *) export DENSER=8,8,14@0.5;; esac
"$1" cells.txt "$2" "$4" "$5" "$6" "$7" 2,2,2@0.25 "$3"
