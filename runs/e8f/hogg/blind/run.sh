#!/bin/bash
# The blind trial's queue: what is done is skipped, so after a restart the same command goes on. Results are committed as they come.
cd "$(git rev-parse --show-toplevel)" || exit 1
B=runs/e8f/hogg/blind; R=target/release/examples
saved(){ git add $B/results && git commit -qm "Blind trial: results as they come

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_016vymdwP8YP4s65FGxa6V3b" && git push -q origin claude/blind-match; }
pairs(){ # substance atoms ids
  for i in $3; do for b in top2 top3; do ATOMS=$2 BASIS=$b $R/blind_reference $B/$1-pairs.txt $B/results/$1-$b $i; done
    ATOMS=$2 TOL=1e-6 $R/blind_partners $B/$1-pairs.txt $B/results/$1-partners $i; done >/dev/null; saved; }
threes(){ for i in $3; do ATOMS=$2 BASIS=top2 $R/blind_reference $B/$1-threes.txt $B/results/$1-top2 $i
    ATOMS=$2 TOL=1e-6 $R/blind_partners $B/$1-threes.txt $B/results/$1-partners $i; done >/dev/null; saved; }
cluster(){ for i in $3; do ATOMS=$2 BASIS=top2 UP=cc $R/blind_reference $B/$1-pairs.txt $B/results/$1-cc $i; saved; done >/dev/null; }
for s in 0 1 2 3; do for q in 0 1; do
  for m in "water 3" "ammonia 4"; do pairs $m "$(grep -o "p$s.." $B/${m% *}-pairs.txt | awk -v q=$q 'NR%2==q' | paste -sd' ')"; done; done; done
for q in 1 3 5 7; do for m in "water 3" "ammonia 4"; do
  threes $m "$(grep -o 't0..' $B/${m% *}-threes.txt | awk -v q=$q 'NR%8==q' | paste -sd' ')"; done; done
for m in "water 3" "ammonia 4"; do threes $m "t100 t104"; done
for q in 03 11 07 14 01 09; do cluster "water" 3 p0$q; cluster ammonia 4 p0$q; done
for q in 02 07; do cluster "water" 3 p1$q; cluster ammonia 4 p1$q; done
echo finished >> $B/results/done
