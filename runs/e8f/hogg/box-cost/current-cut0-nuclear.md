# The periodic box's current method at 8 waters, engine basis, uncut: nuclear and build

**Settings:** `target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build`, with
`CUT`, `NUCLEAR_WIDTH` and `GRID_BELOW` all unset, at commit 71e91bc (71e91bc51d07b8aca093f12a510e87104ac89345).
That commit has the three nuclear-stage speedups in it: the charges' tables are summed before the
component loop (7d41c0719), the Boys function is tabulated (37552e2e8), and the Hermite tables keep two
levels (71e91bc51). The setup is 8 waters with an edge of 11.754 bohr and the uncut engine basis: 1712
functions (214 per water) in 432 shells. The log prints the split as compensating width 1.5, nuclear
width 1.5 and grid below 0.

**Machine:** `nproc` 4 (Intel Xeon @ 2.10 GHz), 15.7 GB, no swap, run alone. Started 2026-12-20
01:27:34 UTC and ended about 04:06 UTC, so the whole run took about 2 h 39 min. Log:
`current-cut0-nuclear.log`.

| stage | time (s) | peak (GB) | |
|---|---|---|---|
| `periodic::grid` | 324.10 | 0.093 | 521,077 points |
| images and matrix batches | 0.02 + 17.88 | 4.235 | 299,676 box functions (61,047 shells); 4096 batches of 127 points, 1647 functions each (at most 1710); one value per function per point would be 6.87 GB |
| `BoxCoulomb::new` | 418.65 | 9.212 | points (914,299, 521,077, 3021) |
| `BoxCoulomb::nuclear` | **7697.98** (2 h 08 min) | 10.554 | tr V D -28.147719 |
| one `build` | 1045.22 | 10.583 | E_J 2.197325 |

The peaks are the figures the example prints. A separate once-a-minute sampler of `/proc/<pid>/status`
read VmHWM 11,086,712 kB at the end, which is the same peak counted in GiB (10.57 GiB). It sat well
inside the machine's 15.7 GB.

## Against the old code

Before the three speedups, the same uncut run printed grid 318.0 s, new 390.9 s and a peak of 10.09 GB.
Its nuclear stage **did not finish in 11 h 48 min**, so that run has no nuclear figure and no build
figure. On this code, nuclear takes 7698 s, which is at most a fifth of the old time and probably
much less. Grid and new are within 2 % and 7 % of the old figures. This machine's CPU reports 2.10 GHz, where the
cut-0.1 runs reported 2.30 GHz.

At cut 0.1 the same three changes took nuclear from 303 s to 104 s, a factor of 2.9.
