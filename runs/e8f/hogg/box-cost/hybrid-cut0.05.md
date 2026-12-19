# Box cost: hybrid short-range attraction, 8 waters, engine basis, cut 0.05

Measurement only; nothing in `src/` was changed. Program `examples/box_cost.rs`, built at the
branch's base (`cargo build --release --example box_cost`).

**Machine:** `nproc` 4, 15.7 GB, no swap; one process, nothing else running.

**Settings:** `CUT=0.05 GRID_BELOW=1.0 box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`.
8 waters, edge 11.754 bohr, engine basis (PBE) cut below 0.05: 1320 functions (165 per water),
360 shells. `split:` line: compensating width 1.5, nuclear width 1.5, grid below 1 — the attraction
between parts of exponent below 1.0 on the matrix grid, the rest analytic (`BoxSpec::grid_below`).
Log: `hybrid-cut0.05.log`, started 07:21:49 UTC.

## First run (grid to build)

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 288.58 | 0.093 | 521,077 points |
| images | box_basis 0.01, matrix batches 6.19 | 0.788 | 86,109 box functions (23,279 shells); 4096 batches of 127 points, 1255 functions each, at most 1318; one value per function per point 5.23 GB |
| `BoxCoulomb::new` (radial 100, theta 16, lmax 12, width 1.5) | 320.15 | 2.272 | points (914,299, 521,077, 3021) |
| `nuclear` | 832.61 | 3.052 | tr V D −64.948397 |
| `build` | 270.43 | 3.053 | E_J 8.344319 |

**forces and xc were stopped, by the owner's decision.** The `forces` stage ran from about 07:51
to 14:01 UTC (about 6 h 10 min, ~390% CPU, peak 3.20 GB) without printing; the orchestrator then
reported that the owner had decided to fix the box forces (the one-electron gradient lacked the
energy's primitive-pair screen, and the partition gradient was taken by numerical differences) and
rerun them separately. The run was killed at 14:01 UTC; `xc` never started. Forces and xc were
rerun with the fix at `10d546eb` — see below.

## Rerun of forces and xc at `10d546eb`

Built from commit `10d546eb18ec760fd1d8ccfce70c9c6eb6b263a5` (`claude/e8f-orchestrator`) in a
separate worktree (nothing there committed), run from this repository:
`CUT=0.05 GRID_BELOW=1.0 /tmp/fix/target/release/examples/box_cost 2 engine 100 grid,new,forces,xc`.
Same machine, same `split:` line (compensating width 1.5, nuclear width 1.5, grid below 1).
Log: `hybrid-cut0.05-forces.log`, 14:03 to about 14:50 UTC, exited normally.

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid` | 296.70 | 0.097 | 521,077 points |
| `BoxCoulomb::new` | 332.64 | 2.169 | points (914,299, 521,077, 3021) |
| forces, one-electron | 934.29 | | |
| forces, grid electrostatics | 1083.81 | 2.320 (after both) | net 3.89e-12; first atom −1.244925 −0.205148 −0.570530 |
| xc, images and batches | 5.63 | | 86,109 box functions, 4096 batches, 1255 functions each |
| `exchange_correlation_screened` | 142.57 | 2.507 | E_xc −27.438740 |

The forces stage took 2018.10 s in all (one-electron plus grid electrostatics), where the first
run's had gone 6 h 10 min without finishing. Grid and `new` came out within 3-4% of the first
run's times (288.58 and 320.15 s), inside the ~10% run-to-run spread recorded in `box-cost.md`.
This run does not repeat `nuclear` or `build`, so its peak (2.507 GB) is lower than the first
run's 3.053 GB.
