# One-electron gradient timing: b24d8ff (old) against fbdfe37 (new)

Commit fbdfe370e evaluates each shell pair of the box's one-electron gradient
once, using translational invariance, and keeps the nucleus tables in one buffer.
This times the forces stage before and after, on one machine (4 cores).

- new: `cargo build --release --example box_cost` at fbdfe370e6e8d20e62cd9d598b7c945f1f5f2e8e
- old: the same at b24d8ff95d93eee5ebab34c4234c58d349e6935d, in a separate worktree
- command: `CUT=0.1 <binary> 2 engine 100 grid,new,forces`, with NUCLEAR_WIDTH
  and GRID_BELOW unset, run from the repository directory
- order: old, new, old, new, one at a time

Logs are in `verify-gradient-timing/`. The first attempt at new-2 was killed
by the background job's time limit before its forces stage, so it was rerun
from the start. Nothing else ran alongside any of the runs.

| run   | one-electron | grid electrostatics | net      | first atom's force             |
|-------|-------------:|--------------------:|----------|--------------------------------|
| old-1 |     656.00 s |            879.75 s | 3.37e-13 | -1.515618 -0.126713 -0.909289 |
| new-1 |     301.69 s |            907.78 s | 3.61e-13 | -1.515618 -0.126713 -0.909289 |
| old-2 |     703.33 s |            893.56 s | 3.37e-13 | -1.515618 -0.126713 -0.909289 |
| new-2 |     332.94 s |           1039.67 s | 3.61e-13 | -1.515618 -0.126713 -0.909289 |

**One-electron speed-up, new against old: 2.14x** on the means (679.67 s
against 317.32 s). It is 2.17x for the first pair and 2.11x for the second.

**First atom's force:** identical in every printed digit across all four runs,
so old and new differ by less than 1e-6.

**Net:** 3.37e-13 for both old runs and 3.61e-13 for both new runs. Each
binary reproduces its own net exactly, and both are at rounding level.

The grid-electrostatics half, which the commit does not touch, varied from
880 to 1040 s. new-2's 1039.67 s is the slowest of the four, so this machine
varies by about 15% between runs on a stage nobody changed. That is well
inside the one-electron difference, which is a factor of two.
