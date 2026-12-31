#!/bin/sh
# Copper's two packings set against each other: sh law/two.sh PROGRAM. What is in two-said.txt is skipped; begins none after 80 minutes.
cd "$(dirname "$0")"; export RELATIVISTIC=1 DENSER=apart:0.1@0.5; T=$(date +%s)
for c in p1 h1 p0 h0 p2 h2; do
  grep -q "^cell $c " two-said.txt 2>/dev/null && continue
  [ $(($(date +%s) - T)) -gt 4800 ] && { echo "more to do"; exit 0; }
  "$1" two.txt two-said.txt 1e-4 0.1 0.01 200,24,16 apart:0.25@half $c < /dev/null | cut -c1-300
done; echo "all done"
