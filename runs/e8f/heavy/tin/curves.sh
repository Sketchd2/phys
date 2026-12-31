#!/bin/sh
# White and grey tin over volume, then white over its shape, as they are to be reported: settled with 8 waves, a finer grid asked once.
# sh tin/curves.sh PROGRAM ; what is in curves.txt is skipped. A cell is begun only if it can end within the two hours a background command has: run it again for the rest.
# w30-0.58, w28-0.58, w31-0.54 and w30-0.52 are solved on another machine: curves-2.txt.
cd "$(dirname "$0")"; began=$(date +%s)
for c in w30-0.54 g34 w26-0.54 g38 w29-0.54 w27-0.54 g40 g32 w28-0.52 w28-0.56 w30-0.56; do
  grep -q "^cell $c |" curves.txt && continue
  [ $(($(date +%s) - began)) -gt 4000 ] && { echo "more to do"; exit 0; }
  sh one.sh "$1" curves.txt $c 1e-4 0.1 0.01 200,16,12 || exit 1
done
echo "all done"
