# Water anew: done. And what is next

**31 December 2026, 07:52 AEST: water with rev-vdW-DF2, relativity and the finer basis boils at 393.2 +- 1.6 K and freezes at 346 +- 7** (measured 372.8 and 273.15). Written up in `../cheaper.md`,
"What came of it". It is no better than vdW-DF2 at boiling and as far off at freezing on the other side, so **the engine's defaults stay as they are**.

Waiting on the owner (asked 31 December, 07:55 AEST):

- What the other molecules are to be run with: asked to wait for Plumb's report (`runs/e8f/hogg/blind-match.md` on `claude/blind-match`).
- A crystal and its count of ways are given by hand for each substance; how they are to be found for the other 50.
- Bell's seven questions (`runs/e8f/heavy/plan.md` on `claude/copper-tin`).
- Whether the two October scan tools, `zz_scan` and `zz_wallcheck`, may pass over when they are given no settings.

Under way:

- **Bell's `claude/copper-tin` and Pebble's `claude/orbits` are merged on this machine only** (branch `merge-trial`, in the scratchpad's `merged`), the whole suite running on it since 07:23 AEST (`suite.log`). Pushed when it passes *and* no share of copper has still to begin, for they
  have to be solved by one version of `metal_cell` (`1e4c1c2c`). `solvers::orbits` is not chosen by `advance_node`: it has neither the post-Newtonian terms nor the retardation of the step there, so whether it is to is the owner's.

## After water's last boxes: Bell's copper cells

Given out at 05:12 AEST on 31 December, each to begin when the helper's last box of water ends; 6 to 8 hours each. Share 1 on helper 1 (`claude/spread-1`), 2 on 2, 3 on 4 (after water's c34, `last-10`), 4 on 5
(after c41, `last-11`), 5 on 6; with `1e4c1c2c` of `claude/copper-tin` merged in. **In turns that fit a command of two hours: `bash runs/e8f/heavy/law/turn.sh N`** as an ordinary background command, run again as long as it says MORE LEFT (started detached at first, which went round the limit those commands have, and is not to be done), results in `runs/e8f/heavy/law/solved/N.txt`, 16 GB of swap first (again after a machine is replaced).
Bell (session_016vymdxpbFPwYQ5WqzWRrN4) gathers them and has been told. Helper 7 is free after c46.
