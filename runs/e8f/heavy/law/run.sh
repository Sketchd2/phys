#!/bin/bash
# One machine's share of copper's cells: `bash runs/e8f/heavy/law/run.sh N` works down `shares/N.jobs` and commits and pushes what is done, to the
# branch it is on, every five minutes. What is done is skipped, so after a restart the same command goes on; one restart loses the cell in hand.
# A line of a share is `forces NAME..` or `energy NAME..` (a perfect crystal: no forces, its energy by a finer grid of waves asked once).
N=$1; cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/heavy/law; B=$(git branch --show-current); mkdir -p $H/solved; OUT=$H/solved/$N.txt
exec 9> /tmp/copper-$N.lock; flock -n 9 || { echo "already running"; exit 0; }
send() {
  git add $H/solved/$N.txt >/dev/null 2>&1
  git diff --cached --quiet -- $H/solved || git commit -q -m "Copper's cells, share $N: $(grep -c '^cell' $OUT) solved" -- $H/solved/$N.txt
  git push -q origin HEAD:$B 2>/dev/null
}
cargo build --profile fast --example metal_cell 2>&1 | tail -1
( while sleep 300; do send; done ) 9>&- & P=$!
trap 'kill $P 2>/dev/null' EXIT
export RELATIVISTIC=1
while read -r kind names; do
  case "$kind" in
    forces) FORCES=1 target/fast/examples/metal_cell $H/cu-1.txt $OUT 1e-4 0.1 0.01 200,24,16 apart:0.3@half $names 9>&- < /dev/null;;
    energy) DENSER=apart:0.15@0.5 target/fast/examples/metal_cell $H/cu-1.txt $OUT 1e-4 0.1 0.01 200,24,16 apart:0.45@half $names 9>&- < /dev/null;;
  esac
done < $H/shares/$N.jobs
send
echo "ALL DONE: $(grep -c '^cell' $OUT) solved; not settled: $(grep '^cell' $OUT | grep -v 'settled true' | cut -d' ' -f2 | tr '\n' ' ')"
