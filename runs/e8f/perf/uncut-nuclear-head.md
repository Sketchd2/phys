# The periodic box at 8 waters, engine basis, uncut: head of the orchestrator branch

**Settings:** `CUT=0 target/release/examples/box_cost 2 engine 100 grid,new,nuclear,build`, with
`NUCLEAR_WIDTH` and `GRID_BELOW` unset, at commit b2f487e38a9be1f6f9b6b0d34e1367ae55843594 (the head
of `claude/e8f-orchestrator`). The setup is 8 waters with an edge of 11.754 bohr and the uncut engine
basis: 1712 functions (214 per water) in 432 shells. The split is compensating width 1.5, nuclear
width 1.5 and grid below 0, the same as in the earlier run.

**Machine:** `nproc` 4 (Intel Xeon @ 2.30 GHz), 15 GB, no swap. Nothing else ran on it. The run
started 2026-12-20 16:41:50 UTC and ended 17:53:33 UTC, about 1 h 12 min in all, with no restart.
Log: `uncut-nuclear-head.log`.

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid` | 19.87 | 0.092 | 521,077 points |
| `BoxCoulomb::new` | 94.05 | 8.780 | points (914,299, 521,077, 3021) |
| `BoxCoulomb::nuclear` | **3479.62** (58 min) | 10.133 | tr V D -28.147719 |
| one `build` | 660.38 | 10.133 | E_J 2.197325 |

The peaks are the figures the example prints. A separate once-a-minute sampler of
`/proc/<pid>/status` read VmHWM 10,625,364 kB at the end, which is the same peak in GiB (10.13).

## Against 71e91bc (`runs/e8f/hogg/box-cost/current-cut0-nuclear.md`)

| stage | 71e91bc (s) | b2f487e (s) | ratio |
|---|---|---|---|
| grid | 324.10 | 19.87 | 16.3x |
| new | 418.65 | 94.05 | 4.45x |
| nuclear | 7697.98 | 3479.62 | 2.21x |
| build | 1045.22 | 660.38 | 1.58x |

**The printed values match.** At 71e91bc, tr V D was -28.147719 and E_J 2.197325. Both are the same
here to every printed digit. The peak went from 10.583 GB to 10.133 GB.

**Treat the comparison as indicative.** Each side is a single run, and the two ran on different
machines: the earlier one reported 2.10 GHz and this one 2.30 GHz, both with 4 cores. A clock
difference of that size accounts for about 10 % of each ratio, which is much less than any of the
ratios above. The earlier run also included the `images` stage (0.02 + 17.88 s), which this run did
not request, so the stages compared here are the same four on both sides.
