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

Pending.
