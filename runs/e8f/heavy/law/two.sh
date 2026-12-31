#!/bin/sh
# Copper's two packings set against each other: sh law/two.sh PROGRAM. What is in two-said.txt is skipped; begins none after 60 minutes.
# The waves lie the same way in both: 4 by 4 and 6 a layer to settle in, then 15 by 15 and 12 a layer asked of once (100 and 108 of them by the crystal's own likeness). With apart:0.25 and
# apart:0.1@0.5 the first cell had 54 and 360 and was not done in two hours.
cd "$(dirname "$0")"; export RELATIVISTIC=1; T=$(date +%s)
for c in h1 p1 p0 h0 p2 h2; do
  grep -q "^cell $c " two-said.txt 2>/dev/null && continue
  [ $(($(date +%s) - T)) -gt 3600 ] && { echo "more to do"; exit 0; }
  case $c in p*) export DENSER=15,15,4@0; W=4,4,2@half;; *) export DENSER=15,15,6@0; W=4,4,3@half;; esac
  "$1" two.txt two-said.txt 1e-4 0.1 0.01 200,24,16 $W $c < /dev/null | cut -c1-300
done; echo "all done"
