# Box cost: combined hybrid with narrower nuclear Gaussians, 8 waters, engine basis, uncut

Measurement only: nothing under `src/` or `examples/` was changed.

**Commit:** `10d546e` ("Box forces: an analytic partition gradient, and the gradient's
primitive-pair screen"), checked out detached from `origin/claude/e8f-orchestrator`. The
orchestrator asked for this commit instead of the `e39eb790` named in the original task.

**Machine:** `nproc` 4 (Intel Xeon @ 2.30 GHz), 15.7 GB (16087 MB), no swap. Nothing else
heavy ran during the run; the release build finished before it started.

**Command:**

```sh
CUT=0 NUCLEAR_WIDTH=0.75 GRID_BELOW=1.0 target/release/examples/box_cost 2 engine 100 \
  grid,images,new,nuclear,build,forces,xc > runs/e8f/hogg/box-cost/combined-cut0.log 2>&1
```

8 waters (edge 11.754 bohr), engine basis (`Molecule::problem(Pbe)`, 1712 functions, 432
shells), uncut (`CUT=0`), Poisson radial 100. The log's `split:` line reads
`compensating width 1.5, nuclear width 0.75, grid below 1`, which matches what was asked.

Started 14:38:17 UTC and ended 21:16:31 UTC, so 6 h 38 min wall time.

## Stages

Peak is `VmHWM` after the stage, in GB.

| stage | time (s) | peak (GB) | notes |
|---|---|---|---|
| basis | 6.3 | | 1712 functions, 432 shells |
| grid: `periodic::grid(100, 16, prune)` | 307.73 | 0.093 | 521,077 points |
| images: `box_basis` | 0.02 | | 299,676 functions (61,047 shells) |
| images: matrix batches | 19.07 | 4.236 | 4096 batches of 127 points, 1647 functions each, at most 1710; one value per function per point would be 6.87 GB |
| `BoxCoulomb::new` | 402.74 | 9.445 | points (914,299, 521,077, 3021) |
| `nuclear` | **14,440.47** | 10.808 | 4.01 h |
| `build` | 911.89 | 10.808 | |
| forces: one-electron | 4963.95 | 10.808 | |
| forces: grid electrostatics | 2295.49 | 10.808 | |
| xc: images and batches | 13.61 | 10.808 | 4096 batches, 1647 functions each |
| xc: `exchange_correlation_screened` | 497.82 | 10.808 | |

## Printed values (to compare across methods)

| quantity | value |
|---|---|
| tr V D | -28.154293 |
| E_J | 2.197325 |
| E_xc | -26.040327 |
| forces, net | 2.03e-12 |
| forces, first atom | -0.736341 -0.202088 -0.249302 |

## What went wrong

Nothing failed. Every stage finished, the peak memory of 10.8 GB fit in 15.7 GB, and no stage
came near 12 hours. `nuclear` took most of the time: 4.0 h of the 6.6 h total, at about 370-400%
CPU with resident memory flat at 9.6 GB for the whole stage. This report does not explain why
`nuclear` is so slow. The sibling runs at the same settings are the place to compare it.
