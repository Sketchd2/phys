#!/bin/bash
# One machine's share of the boxes the PC was to solve: `run.sh N` works down `N.jobs` on the processor, and commits and
# pushes what is done to the branch it is on every five minutes. What is done is skipped, so after a restart the same command goes on.
N=$1; cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/hogg/spread; B=$(git branch --show-current)
exec 9> /tmp/spread-$N.lock; flock -n 9 || { echo "already running"; exit 0; }
send() {
  git add $H/results-$N >/dev/null 2>&1
  git diff --cached --quiet || git commit -q -m "Share $N: $(ls -R $H/results-$N | grep -c 'txt$') solved"
  git push -q origin HEAD:$B 2>/dev/null
}
cargo build --release --example surface_box 2>&1 | tail -1
( while sleep 300; do send; done ) 9>&- & P=$!
trap 'kill $P 2>/dev/null' EXIT
while IFS='|' read -r out set list partner which; do
  case "$out" in \#*|'') continue;; esac
  mkdir -p $H/results-$N/$(echo $out)
  env TOL=1e-6 $set target/release/examples/surface_box $(echo $list) $H/results-$N/$(echo $out) partner/$(echo $partner) $which 9>&- < /dev/null
done < $H/$N.jobs
send
bad=$(grep -L "converged true" -r $H/results-$N --include=*.txt)
echo "ALL DONE: $(ls -R $H/results-$N | grep -c 'txt$') solved; not converged: ${bad:-none}"
