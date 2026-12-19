# The periodic box's current method, 8 waters, engine basis, uncut

Measurement only: nothing under `src/` or `examples/` was changed.

**Settings.** `CUT=0 target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`
at commit `2bfeead`. That is 8 waters (2 per edge, edge 11.754 bohr), the engine basis
(`Molecule::problem(Functional::Pbe)`, 214 functions per water, 1712 in the cell, 432 shells),
cut 0 (uncut), matrix grid `periodic::grid(100, 16, prune)`, `BoxSpec` radial 100, theta 16,
lmax 12, width 1.5. `NUCLEAR_WIDTH` and `GRID_BELOW` were not set. Log: `current-cut0.log`.

**Machine.** 4 cores (Intel Xeon @ 2.10 GHz), 15.7 GB (16,473,128 kB), no swap. Started
2026-12-19 07:06 UTC; nothing else ran on the machine apart from a 71 s `cargo build` at about
14:05 UTC, during `nuclear`.

## Stages

| stage | time | peak (VmHWM) | notes |
|---|---|---|---|
| basis | 5.6 s | | |
| `grid` (`periodic::grid`) | 318.00 s | 0.093 GB | 521,077 points |
| `images` (`box_basis`, matrix batches) | 0.02 s + 18.20 s | 4.236 GB | 299,676 image functions (61,047 shells); 4096 batches of 127 points, 1,647 folded functions each, at most 1,710; one value per function per point 6.87 GB |
| `new` (`BoxCoulomb::new`) | 390.91 s | 9.212 GB | points (914,299, 521,077, 3,021) |
| `nuclear` (`BoxCoulomb::nuclear`) | **did not finish**: stopped after about 11 h 48 min | 10.09 GB (10,577,844 kB) | 3.96 of 4 cores throughout; resident memory crept from 9.92 GB to 10.09 GB |
| `build` | not reached | | |
| `forces` | not reached; stopped and rerun at `10d546e` (below) | | |
| `xc` | not reached; rerun at `10d546e` | | |

## What went wrong

`nuclear` ran from about 07:18 UTC until the process was stopped at 19:06:09 UTC, the run's
12-hour limit (12 h 00 min wall, 47 h 36 min of CPU for the whole process). It printed nothing,
so it is not known how far through it got. It did not run out of memory: its peak was 10.09 GB.
The per-primitive screen made the 0.05 cut's screened attraction take 2008 s (`../box-cost.md`).
Uncut, the same stage has not finished in 11.8 hours.

While it ran, the owner decided to fix the box forces and rerun forces and xc separately. The fix
is the one-electron gradient's primitive-pair screen and an analytic partition gradient, at
`10d546eb` on `claude/e8f-orchestrator`. So this run's `forces` and `xc` stages are no longer
wanted. The instruction was to let it reach `build` first, but `nuclear` hit the 12-hour limit
before that. So this run has no `build` number, and the forces rerun started straight after it
was stopped, at 19:06:17 UTC.

## Forces and xc, rerun at 10d546e

`CUT=0 /tmp/fix/target/release/examples/box_cost 2 engine 100 grid,new,forces,xc`, the same
environment, built from `10d546e` in a separate worktree. Log: `current-cut0-forces.log`.

(In progress.)
