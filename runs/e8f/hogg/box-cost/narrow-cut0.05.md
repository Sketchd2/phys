# Box cost: narrow nuclear Gaussians, cut 0.05, 8 waters, engine basis

Variant 2b: the nuclei's Gaussians at width 0.75 (`BoxSpec::nuclear_width`) against the
compensating width 1.5. Measurement only; nothing under `src/` changed.

**Machine:** `nproc` 4, 15.7 GB (`free -g` total 15), no swap. One configuration per process.

**Settings:** `CUT=0.05 NUCLEAR_WIDTH=0.75` (GRID_BELOW unset, so 0),
`examples/box_cost 2 engine 100 STAGES`. Log's split line: `compensating width 1.5, nuclear width
0.75, grid below 0`. 8 waters, edge 11.754 bohr, 1320 functions (165 per water), 360 shells.

## First run (branch head, stages grid,images,new,nuclear,build,forces,xc)

Log: `narrow-cut0.05.log`. Started 2026-12-19 07:21:48 UTC.

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 255.34 | 0.093 | 521,077 points |
| images (`box_basis`, matrix batches) | 0.01 + 5.48 | 0.788 | 86,109 image functions (23,279 shells); 4096 batches of 127 points, 1255 functions each, at most 1318; 5.23 GB if one value per function per point |
| `BoxCoulomb::new` (radial 100, theta 16, lmax 12, width 1.5) | 282.79 | 1.927 | points (914,299, 521,077, 3021) |
| `nuclear` | 823.77 | 2.699 | tr V D = -64.952226 |
| one `build` | 261.50 | 2.699 | E_J = 8.344319 |
| forces | stopped after about 6 h 12 min, unfinished | RSS 2.19 GB when stopped | none |
| xc | not reached | | |

**Forces and xc were stopped, by the owner's decision.** The forces stage printed nothing in about
6 h 12 min (from about 07:49 to 14:01:41 UTC, 4 cores busy throughout, RSS 2.19 GB). The
orchestrator relayed that the owner decided to fix the box forces (the one-electron gradient lacked
the energy's primitive-pair screen; the partition gradient was taken by numerical differences) and
rerun them separately at commit `10d546eb`. The grid-to-build numbers above are kept.

## Forces and xc rerun at 10d546eb (stages grid,new,forces,xc)

Log: `narrow-cut0.05-forces.log`. Built in a separate worktree at `10d546eb`, same environment and
arguments. Started 2026-12-19 14:02:56 UTC.

Finished 14:58 UTC, about 55 min in all, exit clean.

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 293.13 | 0.097 | 521,077 points (first run 255.34) |
| `BoxCoulomb::new` | 326.16 | 1.817 | points (914,299, 521,077, 3021) (first run 282.79) |
| forces, one-electron | 1419.88 | | |
| forces, grid electrostatics | 1102.67 | 1.958 (after both halves) | net 1.71e-12; first atom -1.246934 -0.203300 -0.571052 |
| xc: images and batches | 5.40 | | 86,109 box functions, 4096 batches, 1255 functions each |
| xc: `exchange_correlation_screened` | 164.57 | 2.148 | E_xc = -27.438740 |

The forces total 2522.6 s (42 min) against more than 6 h 12 min unfinished before the fix. The
rerun's grid and `new` were 15% slower than the first run's; nothing else was running on the machine,
so this is the run-to-run spread, which the main page puts at about 10%.

## Summary of values compared across methods

tr V D = -64.952226, E_J = 8.344319 (first run); E_xc = -27.438740; forces net 1.71e-12, first atom
(-1.246934, -0.203300, -0.571052) (rerun at 10d546eb). Peak over everything: 2.70 GB (first run,
at `nuclear`).
