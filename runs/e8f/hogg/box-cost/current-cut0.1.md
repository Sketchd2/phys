# The periodic box's current method at 8 waters, engine basis, cut 0.1

**Settings:** `CUT=0.1 target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`
at commit 2bfeead (folding and per-primitive screening in). 8 waters, edge 11.754 bohr, engine basis
cut at exponent 0.1: 1096 functions (137 per water), 304 shells. Matrix grid radial 100, theta 16;
`BoxSpec` radial 100, theta 16, lmax 12, width 1.5. Density as in `../box-cost.md`.

**Machine:** `nproc` 4 (Intel Xeon @ 2.30 GHz), 15.7 GB, no swap. Started 2026-12-19 07:05:49 UTC.
Log: `current-cut0.1.log`.

| stage | time (s) | peak (GB) | |
|---|---|---|---|
| `periodic::grid` | 264.86 | 0.093 | 521,077 points |
| images and matrix batches | 0.01 + 3.27 | 0.413 | 51,029 box functions (13,652 shells); 4096 batches of 127 points, 1031 functions each folded (at most 1094) |
| `BoxCoulomb::new` | 280.46 | 0.962 | points (914,299, 521,077, 3021) |
| `BoxCoulomb::nuclear` | 381.39 | 1.494 | tr V D -94.418273 |
| one `build` | 177.14 | 1.494 | E_J 13.781249 |
| forces | **stopped unfinished** | RSS 1.12 | still in the stage after 8 h 57 min (last seen alive 16:21 UTC, 9 h 15 min after start); never printed |
| xc | not reached | | |

## What happened to forces and xc

`forces` started at about 07:24 UTC and never printed: the stage prints only after both halves finish.
Read-only `gdb` backtraces taken during the run put all of its time in `BoxCoulomb::gradient` →
`periodic::share_gradient` → `periodic::share`. `one_electron_gradient` had already returned.
`share_gradient` (read from `src`, not timed) takes a central finite difference of `share` for each
atom near the point, which is 6 calls per neighbour. The first pass (closure #3, over the matrix
grid's 521,077 points) ran until roughly 14:51-15:01 UTC, and for the last hour or so only one or
two of its four workers were still busy. A second pass (closure #6, over the Poisson layout's
914,299 points) was running on all four cores when it was last checked. Memory stayed at 1.12 GB
throughout.

**By the owner's decision** (14:00 UTC, relayed by the orchestrator session), the forces gradient
was fixed and forces and xc were rerun on their own at commit 10d546e: an analytic partition
gradient, and the gradient's primitive-pair screen. The old run was meant to be killed. When the
session got back to it, it was already gone: the container had been restarted. Its log is kept as
it stands, and its grid-to-build numbers stand. The rerun is `current-cut0.1-forces.log`.
