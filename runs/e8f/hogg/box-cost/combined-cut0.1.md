# Box cost: combined hybrid with narrower nuclear Gaussians (2c), 8 waters, cut 0.1

Measurement only; nothing in `src/` or `examples/` was changed.

**Commit built and run:** `10d546e` (Box forces: an analytic partition gradient, and the gradient's
primitive-pair screen), checked out by the orchestrator's instruction in place of `e39eb79`.

**Machine:** `nproc` 4, 15 GB total memory, no swap. One process, nothing else running beside it
apart from monitoring shell loops.

**Command:**

```sh
CUT=0.1 NUCLEAR_WIDTH=0.75 GRID_BELOW=1.0 target/release/examples/box_cost 2 engine 100 \
  grid,images,new,nuclear,build,forces,xc > runs/e8f/hogg/box-cost/combined-cut0.1.log 2>&1
```

8 waters (edge 11.754 bohr), engine basis cut at exponent 0.1: 1096 functions (137 per water),
304 shells. The log's split line reads `compensating width 1.5, nuclear width 0.75, grid below 1`,
as asked. Log: `combined-cut0.1.log`. Started 15:00:45 UTC, about 39 min wall.

| stage | time (s) | peak VmHWM (GB) | notes |
|---|---|---|---|
| `periodic::grid` (matrix grid) | 320.81 | 0.093 | 521,077 points |
| images | 0.01 + 4.14 | 0.413 | 51,029 box functions (13,652 shells); 4096 batches of 127 points, 1031 functions each, at most 1094; one value per function per point 4.30 GB |
| `BoxCoulomb::new` | 381.60 | 1.143 | points (914,299, 521,077, 3021) |
| `nuclear` | 186.87 | 1.682 | |
| one `build` | 178.10 | 1.684 | |
| forces, one-electron | 300.29 | 1.684 | |
| forces, grid electrostatics | 899.46 | 1.684 | |
| xc images and batches | 3.50 | 1.684 | |
| `exchange_correlation_screened` | 82.94 | 1.684 | |

**Printed values:**

- tr V D = -94.419618
- E_J = 13.781249
- E_xc = -28.659112
- forces: net 6.22e-12; first atom (-1.516374, -0.125829, -0.909065)

**What went wrong:** nothing; every stage finished.
