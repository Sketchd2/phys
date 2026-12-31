#!/bin/sh
# The electrons' word on what tin's search found: sh law/found-sn.sh PROGRAM. What is in solved-sn/6.txt is skipped; begins none after 60 minutes ("more to do": run it again).
# The perfect crystals want their energy by many waves, the thin ones their forces as well; the settings are turn-sn.sh's, but
# the small leaning cells settle on fewer waves: at apart:0.25 a cell of one atom had 75 and took 55 minutes. The many asked of once say its energy.
cd "$(dirname "$0")"; export RELATIVISTIC=1; T=$(date +%s); O=solved-sn/6.txt
for c in f36 f35 f38 f37 f39 f41 f40 f42 f43 f44; do
  grep -q "^cell $c " $O 2>/dev/null && continue
  [ $(($(date +%s) - T)) -gt 3600 ] && { echo "more to do"; exit 0; }
  case $c in
    f40|f42|f43|f44) FORCES=1 "$1" sn-2.txt $O 1e-4 0.1 0.01 200,24,16 apart:0.3@half $c;;
    f41) "$1" sn-2.txt $O 1e-4 0.1 0.01 200,24,16 1,1,1@half $c;;
    f38) DENSER=apart:0.15@0.5 "$1" sn-2.txt $O 1e-4 0.1 0.01 200,24,16 4,4,3@half $c;;
    f37|f39) DENSER=apart:0.15@0.5 "$1" sn-2.txt $O 1e-4 0.1 0.01 200,24,16 4,4,2@half $c;;
    *) DENSER=apart:0.15@0.5 "$1" sn-2.txt $O 1e-4 0.1 0.01 200,24,16 apart:0.25@half $c;;
  esac < /dev/null | cut -c1-300
done; echo "all done"
