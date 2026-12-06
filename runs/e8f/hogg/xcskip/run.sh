#!/bin/bash
# Settings::xc_skip on 1, 2 and 4 waters at grid 100, Coulomb unscreened, one run at a time.
cd "$(git rev-parse --show-toplevel)"
S=runs/e8d/ewald/core_B7/bulk-water-298.snap
for job in "1 0" "1 1e-10" "1 1e-8" "1 1e-6" "2 0" "2 1e-10" "2 1e-8" "2 1e-6" "4 1e-8" "4 1e-6" "4 1e-10"; do
  set -- $job
  out=runs/e8f/hogg/xcskip/x$1-$2.log
  [ -s "$out" ] && grep -q "^$1 grid" "$out" && continue
  PHYS_PROFILE=1 target/fast/examples/local_coulomb $S $1 grid 100 0 $2 > $out 2>&1
done
echo done > runs/e8f/hogg/xcskip/done
