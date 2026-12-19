# Box cost: the hybrid short-range attraction, basis cut 0.1, 8 waters

Measurement only; nothing in `src/` was changed. Program `examples/box_cost.rs` (header and
`../box-cost.md` for the waters, density pattern and grid settings).

**Settings:** 8 waters (SIDE 2, edge 11.754 bohr), engine basis (`Molecule::problem`, PBE),
radial 100, `CUT=0.1` (1096 functions, 137 per water, 304 shells), `GRID_BELOW=1.0` (2a: the
attraction between parts of exponent below 1.0 on the matrix grid, the rest analytic),
`NUCLEAR_WIDTH` unset. The log's split line reads `compensating width 1.5, nuclear width 1.5,
grid below 1`, as asked.

**Machine:** 4 cores (Intel Xeon @ 2.10 GHz), 15.7 GB, no swap. One process, nothing else
running except a one-minute `cargo build` of the fix (below) after the first run was stopped.

## First run, branch `claude/box-hybrid-cut01` (`hybrid-cut0.1.log`)

`CUT=0.1 GRID_BELOW=1.0 box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`

| stage | time (s) | peak (GB) | printed |
|---|---|---|---|
| `periodic::grid(100, 16, prune)` | 348.00 | 0.093 | 521,077 points |
| images: `box_basis` / matrix batches | 0.01 / 4.22 | 0.413 | 51,029 functions (13,652 shells); 4096 batches of 127 points, 1031 functions each, at most 1094; one value per function per point would be 4.30 GB |
| `BoxCoulomb::new` | 381.11 | 1.141 | points (914,299, 521,077, 3021) |
| `nuclear` | 222.82 | 1.680 | tr V D -94.418189 |
| `build` | 186.86 | 1.683 | E_J 13.781249 |
| `forces` | stopped after ~6 h 0 min | RSS 1.25 GB when stopped | none printed |
| `xc` | not reached | | |

**Forces and xc were stopped, by the owner's decision.** The `forces` stage ran from about 0 h 40
min to 6 h 40 min of the process (the whole process was stopped at 6 h 39 min 53 s, on all 4
cores, resident 1.25 GB) without printing anything. The stage prints only once both halves are
done, so which half it was in is not known. The orchestrator then reported that the owner had
decided to fix the box forces and rerun them on their own. The slowness had two causes: the
one-electron gradient had no primitive-pair screen of the kind the energy uses, and the
partition gradient was taken by numerical differences. Both are fixed at `10d546eb` on
`claude/e8f-orchestrator`. The process was killed with SIGTERM, which is the log's last line,
`Terminated`. The numbers from grid to build are kept.

## Rerun of forces and xc at `10d546eb` (`hybrid-cut0.1-forces.log`)

Built in a separate worktree (`/tmp/fix`, not committed), run from this repository with the same
environment and arguments: `CUT=0.1 GRID_BELOW=1.0 box_cost 2 engine 100 grid,new,forces,xc`.
Started 2026-12-19 14:02:57 UTC.

_In progress._
