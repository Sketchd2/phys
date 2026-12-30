#!/bin/bash
# After run.sh: the wider set (g on the heavy atoms, f on hydrogen) for a few pairs, to say how short the extrapolation from top2 and top3 falls.
cd "$(git rev-parse --show-toplevel)" || exit 1
B=runs/e8f/hogg/blind
until [ -f $B/results/done ]; do sleep 30; done
for i in p003 p110 p009 p103 p202 p014; do for m in "water 3" "ammonia 4"; do set -- $m
  ATOMS=$2 BASIS=top4 target/release/examples/blind_reference $B/$1-pairs.txt $B/results/$1-top4 ${i/p110/p109} >/dev/null
  git add $B/results && git commit -qm "Blind trial: results as they come

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_016vymdwP8YP4s65FGxa6V3b" && git push -q origin claude/blind-match; done; done
echo finished >> $B/results/done2
