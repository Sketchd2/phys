#!/bin/bash
# Brings in what the helpers have pushed on their own branches (result files only), and says how far every share is.
cd "$(git rev-parse --show-toplevel)" || exit 1; H=runs/e8f/hogg/blind/stage1
for b in claude/e8f-orchestrator claude/spread-1 claude/spread-2 claude/spread-3 claude/spread-4 claude/spread-5 claude/spread-6; do
  git fetch -q origin $b 2>/dev/null || continue
  git ls-tree -r --name-only FETCH_HEAD -- $H/results | while read -r f; do [ -f "$f" ] || { mkdir -p "$(dirname "$f")"; git show FETCH_HEAD:"$f" > "$f"; }; done; done
git add $H/results; git diff --cached --quiet -- $H/results || git commit -q -m "Stage 1: the helpers' results" -- $H/results
for s in $H/shares/*.jobs; do n=0; d=0; while read -r name each what id; do n=$((n+1)); r=$H/results/$name; case $what in hold) f="$r-partners/$id.txt $r-top2/$id.txt"; [ "${id:0:1}" = p ] && f="$f $r-top3/$id.txt";; *) f="$r-$what/$id.txt";; esac; ls $f >/dev/null 2>&1 && d=$((d+1)); done < $s; echo "$(basename $s .jobs): $d of $n"; done
