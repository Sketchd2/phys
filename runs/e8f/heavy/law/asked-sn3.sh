#!/bin/bash
# The electrons' word on the cells of sn-3.txt: bash law/asked-sn3.sh PROGRAM OUT NAME.. (from anywhere). What OUT has is skipped. Begins none after
# 60 minutes, so that none is cut off at two hours ("more to do": run it again). Commits and pushes each.
# Few waves to settle on, many once for the energy, forces as well: a find is at rest on the law, which is not to say it is by the electrons.
cd "$(dirname "$0")"; export RELATIVISTIC=1; T=$SECONDS; P=$1; O=$2; shift 2
for c in "$@"; do
  grep -q "^cell $c " $O 2>/dev/null && continue
  [ $((SECONDS - T)) -gt 3600 ] && { echo "more to do"; exit 0; }
  D=apart:0.15@0.5
  case $c in
    f46) W=3,3,3@half;; f47|f51|f53|f54|f55) W=4,4,2@half;; f48|f49) W=4,4,3@half;; f50) W=4,2,2@half;; f52) W=4,4,1@half;;
    r*) W=apart:0.3@half; D=;;
  esac
  FORCES=1 DENSER=$D; export FORCES; [ -n "$D" ] && export DENSER || unset DENSER
  "$P" sn-3.txt $O 1e-4 0.1 0.01 200,24,16 $W $c < /dev/null | cut -c1-300
  git add $O; git commit -qm "Tin's third asking: $c solved" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_016vymdxpbFPwYQ5WqzWRrN4" -- $O; git push -q origin HEAD 2>/dev/null
done; echo "all done"
