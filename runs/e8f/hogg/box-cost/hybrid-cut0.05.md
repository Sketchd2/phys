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
