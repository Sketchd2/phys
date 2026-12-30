#!/bin/bash
# Goes on with the blind trial after a restart: builds the two programs if they are gone and starts whichever queue is neither done nor
# running. Safe to run at any time; groups that have an answer are skipped. From anywhere in the repository: `runs/e8f/hogg/blind/resume.sh`
cd "$(git rev-parse --show-toplevel)" || exit 1
B=runs/e8f/hogg/blind; L=${TMPDIR:-/tmp}
[ "$(git branch --show-current)" = claude/blind-match ] || { echo "not on claude/blind-match"; exit 1; }
if [ -f $B/results/done ] && [ -f $B/results/done2 ] && [ -f $B/results/done3 ] && [ -f $B/results/done4 ]; then echo "all done"; exit 0; fi
if ! [ -x target/release/examples/blind_reference ] || ! [ -x target/release/examples/blind_partners ]; then
  cargo build --release --example blind_reference --example blind_partners || exit 1; fi
start(){ # script, its mark when finished
  if [ -f $B/results/$2 ]; then echo "$1 done"; elif pgrep -f "$B/$1" >/dev/null; then echo "$1 running"
  else setsid nohup $B/$1 >>$L/blind-$1.log 2>&1 & echo "$1 started"; fi; }
start run.sh done; start run2.sh done2; start run3.sh done3; start run4.sh done4
