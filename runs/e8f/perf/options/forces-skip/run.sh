#!/bin/bash
cd /home/user/phys
D=runs/e8f/perf/options/forces-skip
run() { # name idem skip
  local f=$D/$1.log
  if [ -f $f ] && grep -q "^forces:" $f; then return; fi
  env -u PHYS_X_FORCESKIP -u PHYS_X_IDEM ${2:+PHYS_X_IDEM=1} ${3:+PHYS_X_FORCESKIP=$3} CUT=0.1 \
    bash -c "date -u; echo PHYS_X_IDEM=\${PHYS_X_IDEM-unset} PHYS_X_FORCESKIP=\${PHYS_X_FORCESKIP-unset}; target/release/examples/box_cost 2 engine 100 forces; date -u" > $f.tmp 2>&1
  mv $f.tmp $f
  git add $f && git commit -q -m "forces-skip: $1 log

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_016vyme1E5SFNnHcaGjCSzU9" -- $f
  for i in 1 2 3 4; do git push -q -u origin claude/option-forces-skip && break; sleep $((2**i)); done
}
run guess-unset "" ""
run guess-1e-10 "" 1e-10
run guess-1e-8 "" 1e-8
run guess-1e-6 "" 1e-6
run guess-1e-4 "" 1e-4
run guess-unset2 "" ""
run idem-unset 1 ""
run idem-1e-8 1 1e-8
run idem-1e-6 1 1e-6
echo ALLDONE
