#!/bin/bash
# A large network taught all of `rev-boxes.txt` that is solved, liquid and ice, whoever solved it: `teach.sh SURFACE NAME SEED..`.
# Every branch claude/spread-N is looked at and a box solved twice is kept once. What is made is `liquid/NAME-SEED.large`, with
# what it said of the boxes kept back (`rev-kept.txt`) beside it in `NAME-SEED.said`; what is there already is skipped.
cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/hogg/spread; SURFACE=$H/liquid/$1; NAME=$2; shift 2
exec 9> /tmp/teach.lock; flock -n 9 || { echo "already running"; exit 0; }
P=/tmp/pool-$NAME; mkdir -p $P
for n in 1 2 3 4 5 6 7; do git fetch -q origin claude/spread-$n; git archive FETCH_HEAD $H | tar x -C $P --wildcards "$H/results-rev-*/boxes/*.txt"; done
git archive HEAD $H | tar x -C $P --wildcards "$H/results-rev-*/boxes/*.txt"
mkdir -p $P/boxes; find $P/runs -name '*.txt' -exec cp {} $P/boxes/ \;
echo "$(ls $P/boxes | wc -l) boxes solved; not converged: $(grep -L 'converged true' $P/boxes/*.txt | wc -l)"
cargo build --profile fast --bin phys-teach 2>&1 | tail -1
for s in "$@"; do
  out=$H/liquid/$NAME-$s; [ -f $out.large ] && continue
  SEED=$s target/fast/phys-teach large $SURFACE $out.large $P/boxes=$H/rev-boxes.txt $H/rev-kept.txt > $out.said 2>&1 9>&- < /dev/null || { echo "$s failed:"; tail -5 $out.said; rm -f $out.large; continue; }
  tail -1 $out.said
  [ -n "$DRY" ] || { git add $out.large $out.said; git commit -q -m "A large network on $NAME's boxes, start $s"; git push -q origin HEAD:$(git branch --show-current); }
done
