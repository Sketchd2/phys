# Box cost: hybrid short-range attraction, 8 waters, engine basis, cut 0

Measurement only; nothing in `src/` changed. Program `examples/box_cost.rs` (read with
`box-cost.md` for the configuration: 8 waters on a cubic lattice of spacing 5.877 bohr, edge
11.754 bohr, random rotations from the fixed seed).

**Machine:** 4 cores (`nproc`), 15.7 GB, no swap. One process at a time.

**Settings:** 8 waters (`SIDE` 2), `engine` basis (1712 functions, 214 per water, 432 shells),
Poisson radial 100, `CUT=0` (uncut), `GRID_BELOW=1.0` (the hybrid: the attraction between parts of
exponent below 1.0 on the matrix grid, the rest analytic), `NUCLEAR_WIDTH` unset (1.5). The log's
split line: `compensating width 1.5, nuclear width 1.5, grid below 1`.

## Run 1: grid to build (commit e39eb79)

```sh
CUT=0 GRID_BELOW=1.0 target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc
```

Log: `hybrid-cut0.log`. Started 2026-12-19 07:21:38 UTC.

| stage | time (s) | peak (GB, VmHWM) | notes |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 274.62 | 0.093 | 521,077 points |
| images (`box_basis` + matrix batches) | 0.02 + 15.51 | 4.235 | 299,676 functions (61,047 shells); 4096 batches of 127 points, 1647 functions each, at most 1710; one value per function per point 6.87 GB |
| `BoxCoulomb::new` | 356.32 | 9.442 | points (914,299, 521,077, 3021) |
| `BoxCoulomb::nuclear` | **17,315.02** (4 h 49 min) | 10.814 | tr V D **-28.147383** |
| one `BoxCoulomb::build` | 855.96 | 10.818 | E_J **2.197325** |

The process's VmHWM when it was stopped was 11.34 GB.

**Stopped after `build`, by the owner's decision** (relayed by the orchestrator session): the
forces stage of this binary was slow for two reasons, the one-electron gradient lacking the
energy's primitive-pair screen and the partition gradient being taken by numerical differences.
Both were fixed at `10d546eb` on `claude/e8f-orchestrator`, and the forces and exchange-correlation
were rerun with that build (run 2, below). The run was killed at 14:01:38 UTC, 6 h 40 min in,
while it was in `forces`; this run's forces and xc were never printed and are not wanted. Its
grid-to-build numbers stand.

## Run 2: forces and xc (commit 10d546eb)

Built in a separate worktree at `10d546eb18ec760fd1d8ccfce70c9c6eb6b263a5`
(`claude/e8f-orchestrator`), run from this repository with the same environment and arguments:

```sh
CUT=0 GRID_BELOW=1.0 /tmp/fix/target/release/examples/box_cost 2 engine 100 grid,new,forces,xc
```

Log: `hybrid-cut0-forces.log`. Started 14:02:46 UTC, finished 17:36 UTC (3 h 33 min). Split line
again `compensating width 1.5, nuclear width 1.5, grid below 1`.

| stage | time (s) | peak (GB, VmHWM) | values |
|---|---|---|---|
| `periodic::grid` | 273.43 | 0.093 | 521,077 points (run 1: 274.62) |
| `BoxCoulomb::new` | 381.43 | 9.070 | points (914,299, 521,077, 3021) (run 1: 356.32) |
| forces, one-electron | **8954.71** (2 h 29 min) | | |
| forces, grid electrostatics | **2583.04** (43 min) | 9.375 (after both) | net **2.59e-12**; first atom **(-0.732135, -0.204140, -0.247652)** |
| xc, images and batches | 13.69 | | 299,676 box functions, 4096 batches, 1647 functions each |
| `exchange_correlation_screened` | **552.74** | 9.799 | E_xc **-26.040327** |

Nothing went wrong in run 2. The one-electron half of the forces (8955 s) is about half of run 1's
`nuclear` (17,315 s), which is the same hybrid attraction's energy; with the small basis `nuclear`
was 3.71 s, so the analytic part above exponent 1.0 for the engine basis at cut 0 dominates both.

## Summary

| | time (s) | peak (GB) |
|---|---|---|
| grid | 274.62 | 0.093 |
| images | 15.53 | 4.235 |
| new | 356.32 | 9.442 |
| nuclear | 17,315.02 | 10.814 |
| build | 855.96 | 10.818 |
| forces (one-electron + grid electrostatics, at 10d546eb) | 8954.71 + 2583.04 | 9.375 |
| xc (at 10d546eb) | 13.69 + 552.74 | 9.799 |

tr V D -28.147383; E_J 2.197325; E_xc -26.040327; forces net 2.59e-12, first atom
(-0.732135, -0.204140, -0.247652).
