# The periodic box's current method, 8 waters, engine basis, cut 0.05

Measurement only; nothing in `src/` was changed.

**Settings:** `CUT=0.05 target/release/examples/box_cost 2 engine 100
grid,images,new,nuclear,build,forces,xc` at commit 2bfeead (folded batches, per-primitive
screening). 8 waters, edge 11.754 bohr; engine basis (PBE) without primitives below exponent
0.05: 1320 functions (165 per water), 360 shells. No other environment variables were set
(`NUCLEAR_WIDTH` and `GRID_BELOW` were not set). Log: `current-cut0.05.log`.

**Machine:** 4 cores (`nproc`), 15.7 GB, no swap. Only this process ran. Peak is `VmHWM` after
each stage, and it accumulates over the stages.

| stage | time (s) | peak (GB) | notes |
|---|---|---|---|
| `periodic::grid` | 346.22 | 0.093 | 521,077 points |
| images (`box_basis` + matrix batches) | 0.01 + 7.92 | 0.788 | 86,109 image functions for 1320 in the cell; 4096 batches of 127 points, 1255 functions each folded (at most 1318); 5.23 GB as one value per function per point |
| `BoxCoulomb::new` (radial 100, theta 16, lmax 12, width 1.5) | 405.62 | 1.927 | points (914,299; 521,077; 3021) |
| `BoxCoulomb::nuclear` | 1982.78 | 2.698 | tr V D = -64.948600 |
| one `BoxCoulomb::build` | 346.88 | 2.700 | E_J = 8.344319 |
| forces | stopped | 2.831 at the stop | see below |
| exchange-correlation | not reached | | |

## What went wrong

**Forces and exchange-correlation were stopped, by the owner's decision, and rerun at
10d546eb.** The forces stage (`one_electron_gradient`, then `gradient`) started at about
07:59 UTC and had printed nothing by 14:01 UTC, about 6 h 2 min into the stage and 6 h 55 min into
the run. It ran at about 390% CPU, with 2.2 GB resident and a peak of 2.83 GB. The probe prints only
when both halves have finished, so the log does not say which half was running. The orchestrator
reported that the owner had decided to fix the forces and rerun them separately. It gave two causes:
the one-electron gradient lacked the energy's primitive-pair screen, and the partition gradient
was taken by numerical differences. Both are fixed at 10d546eb18ec760fd1d8ccfce70c9c6eb6b263a5
(`claude/e8f-orchestrator`). The old process was killed at 14:01 UTC. Its grid-to-build numbers
above are kept.

## Forces and exchange-correlation, rerun at 10d546eb

`CUT=0.05 /tmp/fix/target/release/examples/box_cost 2 engine 100 grid,new,forces,xc`, run from
this repository with the probe built at 10d546eb18ec760fd1d8ccfce70c9c6eb6b263a5 in a separate
worktree. The configuration and environment are the same as the first run, and the same machine
was used. The probe now prints its split: compensating width 1.5, nuclear width 1.5, grid below 0.
These are the defaults, since `NUCLEAR_WIDTH` and `GRID_BELOW` were unset. It ran from 14:03 to
about 16:09 UTC, and nothing went wrong. Log: `current-cut0.05-forces.log`.

| stage | time (s) | peak (GB) | notes |
|---|---|---|---|
| `periodic::grid` | 405.78 | 0.097 | 521,077 points (346.22 s in the first run) |
| `BoxCoulomb::new` | 414.23 | 1.817 | points (914,299; 521,077; 3021) |
| forces: one-electron gradient | 4632.90 | | |
| forces: grid electrostatic gradient | 1313.42 | | |
| forces, total | 5946.32 | 1.950 | net 1.05e-12; first atom (-1.244793, -0.204941, -0.570327) |
| xc: images and batches | 6.68 | | 86,109 box functions, 4096 batches, 1255 functions each |
| xc: `exchange_correlation_screened` | 162.00 | 2.152 | E_xc = -27.438740 |

At the old commit the forces stage had run about 6 h 2 min without finishing. At 10d546eb it
takes 1 h 39 min, and 78% of that is the one-electron half.
