# Periodic box, combined hybrid (2c), 8 waters, engine basis, cut 0.05

Measurement only; nothing under `src/` or `examples/` was changed.

**Commit run:** `10d546e` (Box forces: an analytic partition gradient, and the gradient's
primitive-pair screen), checked out at the orchestrator's instruction in place of `e39eb79`.

**Machine:** `nproc` 4, 15 GB total memory, no swap. The run was alone on the machine apart from
the polling shell.

**Command:**

```sh
CUT=0.05 NUCLEAR_WIDTH=0.75 GRID_BELOW=1.0 target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc
```

Log: `combined-cut0.05.log`. Its `split:` line reads `compensating width 1.5, nuclear width 0.75,
grid below 1`, which is what was asked for. Basis: engine, 1320 functions (165 per water), 360
shells, after the 0.05 cut; edge 11.754 bohr.

## Stages

Seconds. "Peak" is VmHWM in GiB as printed after each stage, so it is the largest so far.

| stage | time (s) | peak (GiB) | notes |
|---|---|---|---|
| basis | 5.4 | | |
| `periodic::grid` | 362.66 | 0.093 | 521,077 points |
| images | 0.01 + 8.91 | 0.788 | 86,109 box functions (23,279 shells); 4096 batches of 127 points, 1255 functions each, at most 1318; 5.23 GB for one value per function per point |
| `BoxCoulomb::new` | 445.97 | 2.275 | points (914,299, 521,077, 3021) |
| `nuclear` | 637.79 | 3.075 | |
| `build` | 374.61 | 3.075 | |
| forces, one-electron | 750.60 | 3.075 | |
| forces, grid electrostatics | 1473.80 | 3.075 | |
| xc, images and batches | 7.19 | 3.075 | 86,109 box functions, 4096 batches, 1255 functions each |
| xc, `exchange_correlation_screened` | 167.05 | 3.075 | |

Wall clock from start to exit: 14:52:12 to about 16:03:00 UTC, about 71 minutes (4,250 s of stage
time plus the basis). Every stage finished. The highest peak, 3.075 GiB (3,224,120 kB), was
reached in `nuclear` and never rose after it.

## Printed values

| quantity | value |
|---|---|
| tr V D | -64.952227 |
| E_J | 8.344319 |
| E_xc | -27.438740 |
| forces, net | 3.75e-12 |
| forces, first atom (one-electron + grid electrostatics) | -1.246935, -0.203298, -0.571050 |

## Anything that went wrong

Nothing. One thing to note for comparison: the images stage reports 1255 functions per batch here,
where `8-engine-cut0.05-images.log` (an earlier commit, without the split) reported 16,470 functions
per batch and 68.66 GB at the same cut. I have not looked into which change caused the difference.
