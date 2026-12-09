#!/bin/bash
# The linear solver timed in the cut bases: grid 100, Coulomb and exchange-correlation unscreened,
# one run at a time, so the times compare with timing8.txt (uncut). Usage: run.sh CUT SIZE...
cd "$(git rev-parse --show-toplevel)"
S=runs/e8d/ewald/core_B7/bulk-water-298.snap; cut=$1; shift
for n in "$@"; do
  out=runs/e8f/hogg/cut-timing-guess/c$cut-$n.log
  grep -q "^$n grid" "$out" 2>/dev/null && continue
  PHYS_BASIS_CUT=$cut PHYS_PROFILE=1 PHYS_BREAKPOINT=runs/e8f/hogg/cut-timing-guess/c$cut-$n.bp target/release/examples/local_coulomb $S $n grid 100 > $out 2>&1
done
