# Box cost: narrower nuclear Gaussians (2b), 8 waters, engine basis, cut 0.1

Measurement only; nothing under `src/` was changed. Program `examples/box_cost.rs`, read with
`runs/e8f/hogg/box-cost.md`.

**Settings:** `CUT=0.1 NUCLEAR_WIDTH=0.75` (GRID_BELOW unset, so 0),
`box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`. 8 waters, edge 11.754 bohr,
engine basis cut at exponent 0.1: 1096 functions (137 per water), 304 shells. The log's split line:
`compensating width 1.5, nuclear width 0.75, grid below 0`, as asked.

**Machine:** 4 cores (`nproc`), 15.7 GB, no swap. The run started 2026-12-19 07:21 UTC.

**Log:** `narrow-cut0.1.log`.

## Grid to build (this run)

| stage | time (s) | peak (GB) | notes |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 251.87 | 0.093 | 521,077 points |
| images: `box_basis` | 0.00 | | 51,029 functions (13,652 shells) for 1096 in the cell |
| images: matrix batches | 3.18 | 0.413 | 4096 batches of 127 points, 1031 functions each, at most 1094; one value per function per point 4.30 GB |
| `BoxCoulomb::new` (radial 100, theta 16, lmax 12, width 1.5) | 271.24 | 0.962 | points (914,299, 521,077, 3021) |
| `nuclear` | 150.49 | 1.496 | tr V D = -94.419616 |
| `build` | 151.53 | 1.500 | E_J = 13.781249 |

## Forces and xc: stopped and rerun (the owner's decision)

The forces stage of this run started at about 07:50 UTC and had printed nothing after about
6 h 10 min (it used 4 cores and 1.1 GB the whole time). xc, which comes after it, never started.
On the owner's decision the run was stopped then (14:02 UTC), and forces and xc were rerun with
the fixed box forces at commit `10d546eb` (`claude/e8f-orchestrator`). The fix adds the energy's
primitive-pair screen to the one-electron gradient and replaces the partition gradient's
numerical differences with an analytic one. The grid-to-build numbers above stand. The rerun's
log is `narrow-cut0.1-forces.log`, and its results are in the section below.

## Forces and xc, rerun at `10d546eb`

The binary was built in a separate worktree at `10d546eb` and run from this repository with the
same environment (`CUT=0.1 NUCLEAR_WIDTH=0.75`, GRID_BELOW unset) and the same arguments
`2 engine 100`, with stages `grid,new,forces,xc`. It ran from 14:03 to about 14:33 UTC. The split
line is again `compensating width 1.5, nuclear width 0.75, grid below 0`. Log:
`narrow-cut0.1-forces.log`.

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 275.20 | 0.097 | 521,077 points |
| `BoxCoulomb::new` | 275.60 | 0.949 | points (914,299, 521,077, 3021) |
| forces: one-electron | 257.15 | | |
| forces: grid electrostatics | 771.93 | 1.033 (after both halves) | net 3.54e-12; first atom (-1.516374, -0.125831, -0.909068) |
| xc: images and batches | 2.96 | | 51,029 box functions, 4096 batches, 1031 functions each |
| xc: `exchange_correlation_screened` | 80.89 | 1.077 | E_xc = -28.659112 |

Forces in total took 1029.08 s (17.2 min). At the old commit the same stage had printed nothing
after 6 h 10 min. Grid and `new` came out 9% and 2% slower than in the first run, which is inside
the roughly 10% run-to-run spread `box-cost.md` records.
