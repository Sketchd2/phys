#!/bin/bash
# After run2.sh: the threes with one molecule farther out (`farther.py`).
cd "$(git rev-parse --show-toplevel)" || exit 1
B=runs/e8f/hogg/blind; R=target/release/examples
until [ -f $B/results/done2 ]; do sleep 30; done
# Water's closed threes, which run.sh asked for by numbers it does not have.
for i in t102 t106; do ATOMS=3 TOL=1e-6 $R/blind_partners $B/water-threes.txt $B/results/water-partners $i >/dev/null
  ATOMS=3 BASIS=top2 $R/blind_reference $B/water-threes.txt $B/results/water-top2 $i >/dev/null; done
for i in t200 t204 t202 t206 t201 t203 t205 t207; do for m in "water 3" "ammonia 4"; do set -- $m
  ATOMS=$2 TOL=1e-6 $R/blind_partners $B/$1-farther.txt $B/results/$1-partners $i >/dev/null
  ATOMS=$2 BASIS=top2 $R/blind_reference $B/$1-farther.txt $B/results/$1-top2 $i >/dev/null
  git add $B/results && git commit -qm "Blind trial: results as they come

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_016vymdwP8YP4s65FGxa6V3b" && git push -q origin claude/blind-match; done; done
echo finished >> $B/results/done3
