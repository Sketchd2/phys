#!/bin/bash
# Runs of the liquid on a stored surface, shared among machines: `liquid.sh SURFACE OUT all:SEED.. cold:SEED..`. `all` is the 32 states
# of water, `cold` five of the cold liquid; each is one directory, its states' readings kept and pushed when it is done, and
# what is done is skipped, so after a restart the same command goes on.
cd "$(git rev-parse --show-toplevel)" || exit 1
H=runs/e8f/hogg/spread/liquid; SURFACE=$H/$1; OUT=$H/$2; shift 2
exec 9> /tmp/liquid.lock; flock -n 9 || { echo "already running"; exit 0; }
cargo build --profile fast --bin phys-learned 2>&1 | tail -1
for w in "$@"; do
  what=${w%:*}; seed=${w#*:}; to=$OUT/$what-$seed
  [ -f $to/states.txt ] && continue
  case $what in
    all) args=$(cat $H/states.args); lone=54;;
    cold) args="240:1.00:27:2:10 260:1.00:27:2:10 280:1.00:27:2:10 300:1.00:27:2:10 330:0.99:27:2:10"; lone=108;;
  esac
  rm -rf /tmp/liquid-$what-$seed
  SEED=$seed LONE=$lone target/fast/phys-learned $SURFACE /tmp/liquid-$what-$seed $args > /tmp/liquid-$what-$seed.log 2>&1 9>&- < /dev/null
  [ -f /tmp/liquid-$what-$seed/states.txt ] || { echo "$w failed:"; tail -5 /tmp/liquid-$what-$seed.log; continue; }
  mkdir -p $to; cp /tmp/liquid-$what-$seed/states.txt $to/
  git add $OUT; git commit -q -m "The liquid on $(basename $SURFACE .surface): $w"; git push -q origin HEAD:$(git branch --show-current)
done
echo "ALL DONE: $(ls -d $OUT/*/ | wc -l) runs; states lost: $(grep -h lost $OUT/*/states.txt | wc -l)"
