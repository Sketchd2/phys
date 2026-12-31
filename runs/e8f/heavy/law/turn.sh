#!/bin/bash
# Copper's cells in turns that fit a command of two hours: `bash runs/e8f/heavy/law/turn.sh N` does what it can of `shares/N.jobs`
# and ends by itself before the two hours, so that no cell is cut off. It begins a cell only if that can end in time: by its longest so far, or by
# what Bell measured. Says MORE LEFT (run the same again at once) or ALL DONE. Pushes after every cell. With run.sh's own lock and results.
# CELLS=cu-2.txt before it takes the cells from that file (shares 7 on).
CELLS=${CELLS:-cu-1.txt}
N=$1; cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/heavy/law; B=$(git branch --show-current); mkdir -p $H/solved; OUT=$H/solved/$N.txt; touch $OUT
exec 9> /tmp/copper-$N.lock; flock -n 9 || { echo "already running"; exit 0; }
BEGAN=$SECONDS; ROOM=$((114 * 60)); KEPT=/tmp/copper-$N.longest; touch $KEPT
cargo build --profile fast --example metal_cell 2>&1 | tail -1
export RELATIVISTIC=1
# Seconds a cell of this kind may take: l has eight atoms, m and s four or so, c is a perfect crystal.
long() { local k=${1:0:1} w; w=$(awk -v k=$k '$1==k && $2>m {m=$2} END {if (m) print int(1.2*m)}' $KEPT); [ -n "$w" ] && echo $w && return; case $k in l) echo 6100;; c) echo 1800;; *) echo 3900;; esac; }
left=0; begun=0
while read -r kind names; do
  for c in $names; do
    grep -q "^cell $c " $OUT && continue
    # The first of a turn is begun whatever it may take: there is no turn with more room for it.
    if [ $begun = 1 ] && [ $((SECONDS - BEGAN + $(long $c))) -gt $ROOM ]; then left=$((left + 1)); continue; fi
    t=$SECONDS; begun=1
    # Seven of cu-3's fall just past what gives 2, 3 and 3 waves along the sides and got 16 or 18 ways for the others' 9: over two hours, and l45 gave nothing. All have 2, 3 and 3
    # now, their waves no further apart than 0.322 where 0.3 was asked.
    W=apart:0.3@half; case $CELLS/$c in cu-3.txt/l45|cu-3.txt/l47|cu-3.txt/l51|cu-3.txt/l57|cu-3.txt/l59|cu-3.txt/l61|cu-3.txt/l69) W=2,3,3@half;; esac
    case "$kind" in
      forces) FORCES=1 target/fast/examples/metal_cell $H/$CELLS $OUT 1e-4 0.1 0.01 200,24,16 $W $c 9>&- < /dev/null;;
      energy) DENSER=apart:0.15@0.5 target/fast/examples/metal_cell $H/$CELLS $OUT 1e-4 0.1 0.01 200,24,16 apart:0.35@half $c 9>&- < /dev/null;;
    esac
    grep -q "^cell $c " $OUT || { echo "$c gave nothing"; left=$((left + 1)); continue; }
    echo "${c:0:1} $((SECONDS - t))" >> $KEPT; echo "$c: $((SECONDS - t)) s"
    git add $OUT; git commit -q -m "Copper's cells, share $N: $(grep -c '^cell' $OUT) solved" -- $OUT; git push -q origin HEAD:$B 2>/dev/null
  done
done < $H/shares/$N.jobs
[ $left -gt 0 ] && echo "MORE LEFT: $left" || echo "ALL DONE: $(grep -c '^cell' $OUT) solved; not settled: $(grep '^cell' $OUT | grep -v 'settled true' | cut -d' ' -f2 | tr '\n' ' ')"
