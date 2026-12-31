#!/bin/bash
# Stage 1 in turns that fit a command of two hours: `bash runs/e8f/hogg/blind/stage1/turn.sh N` does what it can of `shares/N.jobs`, ends by
# itself before the two hours and says MORE LEFT (run the same again at once) or ALL DONE. A group is written whole when it is through and pushed;
# what is there is skipped, so a machine that starts anew loses one group at the most. All four cores; `few` takes some 3 GB, `full` 8.5.
N=$1; cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/hogg/blind/stage1; B=$(git branch --show-current); R=target/release/examples; mkdir -p $H/results
exec 9> /tmp/stage1-$N.lock; flock -n 9 || { echo "already running"; exit 0; }
export PARTS=/tmp/stage1-parts; mkdir -p $PARTS   # a long group keeps each part as it is through
BEGAN=$SECONDS; ROOM=$((${MINUTES:-112} * 60)); KEPT=/tmp/stage1-$N.longest; touch $KEPT
cargo build --release --example blind_reference --example blind_partners 9>&- 2>&1 | tail -1
long() { local w; case $1 in *full*) echo 1800; return;; esac; w=$(awk -v k="$1" '$1==k && $2>m {m=$2} END {if (m) print int(1.3*m)}' $KEPT); echo "${w:-2400}"; }
push() { for _ in 1 2 3 4 5; do git push -q origin HEAD:$B 2>/dev/null && return; git fetch -q origin $B 2>/dev/null && git merge -q --no-edit FETCH_HEAD >/dev/null 2>&1; sleep 3; done; echo "not pushed yet"; }
left=0
while read -r name each what id; do
  g=pairs; [ "${id:0:1}" = t ] && g=threes; g=$H/$name-$g.txt; r=$H/results/$name
  if [ $what != hold ]; then want="$r-$what/$id.txt"; else want="$r-partners/$id.txt $r-top2/$id.txt"; [ "${id:0:1}" = p ] && want="$want $r-top3/$id.txt"; fi
  ls $want >/dev/null 2>&1 && continue
  k=$name-$what-${id:0:1}
  if [ $((SECONDS - BEGAN + $(long $k))) -gt $ROOM ]; then left=$((left + 1)); continue; fi
  t=$SECONDS
  if [ $what = few ]; then ATOMS=$each BASIS=top2 UP=cc LEAST=3e-5 $R/blind_reference $g $r-few $id 9>&- </dev/null >/dev/null
  elif [ $what = few3 ]; then ATOMS=$each BASIS=top3 UP=cc LEAST=3e-5 $R/blind_reference $g $r-few3 $id 9>&- </dev/null >/dev/null
  elif [ $what = fine3 ]; then ATOMS=$each BASIS=top3 UP=cc LEAST=1e-5 $R/blind_reference $g $r-fine3 $id 9>&- </dev/null >/dev/null
  elif [ $what = full ]; then ATOMS=$each BASIS=top2 UP=cc $R/blind_reference $g $r-full $id 9>&- </dev/null >/dev/null
  else ATOMS=$each TOL=1e-6 $R/blind_partners $g $r-partners $id 9>&- </dev/null >/dev/null
    ATOMS=$each BASIS=top2 $R/blind_reference $g $r-top2 $id 9>&- </dev/null >/dev/null
    [ "${id:0:1}" = p ] && ATOMS=$each BASIS=top3 $R/blind_reference $g $r-top3 $id 9>&- </dev/null >/dev/null; fi
  ls $want >/dev/null 2>&1 || { echo "$k $id gave nothing"; left=$((left + 1)); continue; }
  echo "$k $((SECONDS - t))" >> $KEPT; echo "$k $id: $((SECONDS - t)) s"
  git add $want; git commit -q -m "Stage 1, share $N: $name $what $id" -- $want; push
done < $H/shares/$N.jobs
[ $left -gt 0 ] && echo "MORE LEFT: $left" || echo "ALL DONE"
