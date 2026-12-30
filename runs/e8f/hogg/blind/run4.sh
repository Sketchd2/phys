#!/bin/bash
# The molecule by itself, as it is shaped in the liquid and in the gas (`lone.py`): the functionals, MP2 with top2 to top4 and CCSD(T) with top3.
cd "$(git rev-parse --show-toplevel)" || exit 1
B=runs/e8f/hogg/blind; R=target/release/examples
saved(){ git add $B/results && git commit -qm "Blind trial: a molecule by itself, results as they come

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_016vymdwP8YP4s65FGxa6V3b" && git push -q origin claude/blind-match; }
for m in "water 3" "ammonia 4"; do set -- $m; ATOMS=$2 TOL=1e-7 $R/blind_partners $B/$1-lone.txt $B/results/$1-lone-partners l g >/dev/null
  for b in top2 top3 top4; do ATOMS=$2 BASIS=$b $R/blind_reference $B/$1-lone.txt $B/results/$1-lone-$b l g >/dev/null; done; saved; done
for q in 0 1 2; do for m in "water 3" "ammonia 4"; do set -- $m
  ATOMS=$2 BASIS=top3 UP=cc $R/blind_reference $B/$1-lone.txt $B/results/$1-lone-cc l$q g$q >/dev/null; saved; done; done
for m in water ammonia; do ATOMS=$([ $m = water ] && echo 3 || echo 4) BASIS=top3 UP=cc $R/blind_reference $B/$m-lone.txt $B/results/$m-lone-cc l3 g3 >/dev/null; done; saved
echo finished >> $B/results/done4; saved
