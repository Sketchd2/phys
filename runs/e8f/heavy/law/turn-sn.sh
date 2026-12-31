#!/bin/bash
# Tin's cells in turns that fit a command of two hours, as turn.sh does copper's: `bash runs/e8f/heavy/law/turn-sn.sh N` does what it can of `shares-sn/N.jobs`
# and ends by itself before the two hours, so that no cell is cut off. It begins a cell only if that can end in time: by its longest so far, or by
# what Bell measured. Says MORE LEFT (run the same again at once) or ALL DONE. Pushes after every cell. With run.sh's own lock and results.
# Crystals are settled at 0.25 and not 0.35: a tin box is wider, and 0.35 would give it 4 waves, which left copper 5 meV an atom out.
N=$1; cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/heavy/law; B=$(git branch --show-current); mkdir -p $H/solved-sn; OUT=$H/solved-sn/$N.txt; touch $OUT
exec 9> /tmp/tin-$N.lock; flock -n 9 || { echo "already running"; exit 0; }
BEGAN=$SECONDS; ROOM=$((114 * 60)); KEPT=/tmp/tin-$N.longest; touch $KEPT
cargo build --profile fast --example metal_cell 2>&1 | tail -1
export RELATIVISTIC=1
# Seconds a cell of this kind may take: all have four atoms or fewer; c is a perfect crystal.
long() { local k=${1:0:1} w; w=$(awk -v k=$k '$1==k && $2>m {m=$2} END {if (m) print int(1.2*m)}' $KEPT); [ -n "$w" ] && echo $w && return; case $k in c) echo 3600;; *) echo 3900;; esac; }
left=0; begun=0
while read -r kind names; do
  for c in $names; do
    grep -q "^cell $c " $OUT && continue
    # The first of a turn is begun whatever it may take: there is no turn with more room for it.
    if [ $begun = 1 ] && [ $((SECONDS - BEGAN + $(long $c))) -gt $ROOM ]; then left=$((left + 1)); continue; fi
    t=$SECONDS; begun=1
    case "$kind" in
      forces) FORCES=1 target/fast/examples/metal_cell $H/sn-1.txt $OUT 1e-4 0.1 0.01 200,24,16 apart:0.3@half $c 9>&- < /dev/null;;
      energy) DENSER=apart:0.15@0.5 target/fast/examples/metal_cell $H/sn-1.txt $OUT 1e-4 0.1 0.01 200,24,16 apart:0.25@half $c 9>&- < /dev/null;;
    esac
    grep -q "^cell $c " $OUT || { echo "$c gave nothing"; left=$((left + 1)); continue; }
    echo "${c:0:1} $((SECONDS - t))" >> $KEPT; echo "$c: $((SECONDS - t)) s"
    git add $OUT; git commit -q -m "Tin's cells, share $N: $(grep -c '^cell' $OUT) solved" -- $OUT; git push -q origin HEAD:$B 2>/dev/null
  done
done < $H/shares-sn/$N.jobs
[ $left -gt 0 ] && echo "MORE LEFT: $left" || echo "ALL DONE: $(grep -c '^cell' $OUT) solved; not settled: $(grep '^cell' $OUT | grep -v 'settled true' | cut -d' ' -f2 | tr '\n' ' ')"
