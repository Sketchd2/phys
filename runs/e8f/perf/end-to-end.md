# End to end: what the night's performance commits bought

One measurement of the eleven `src/` commits between
`42c658995cbcaafbd3127b50991e6e2f41405e69` (old, before the night's
optimisations) and `2ab80b92922d6c89f196de861b566fbc643a0744` (new)
(`git log --oneline 42c658995..2ab80b9 --no-merges -- src`).

```sh
CUT=0.1 <bin> 2 engine 100 grid,new,nuclear,build,forces,xc
```

That is 8 waters, engine basis with exponents below 0.1 cut (1096 functions,
304 shells), 100 radial Poisson points. `examples/box_cost.rs` is the same file at
both commits. Each build used `cargo build --release --example box_cost` in its
own worktree and target dir. Both ran on one 4-core container with nothing else
running, alternating old, new, old, new (start times 14:13, 14:53, 15:10 and 15:56 UTC,
2026-12-20). No run was killed. The logs are in `end-to-end/`.

## Seconds per stage

| stage | old1 | new1 | old2 | new2 | old mean | new mean | new/old |
|---|---:|---:|---:|---:|---:|---:|---:|
| grid | 355.31 | 25.04 | 358.58 | 29.49 | 356.94 | 27.27 | 0.076 |
| new | 370.24 | 41.48 | 380.50 | 47.18 | 375.37 | 44.33 | 0.118 |
| nuclear | 143.83 | 115.55 | 153.75 | 138.69 | 148.79 | 127.12 | 0.854 |
| build | 176.73 | 143.09 | 178.78 | 179.90 | 177.75 | 161.50 | 0.909 |
| forces one-electron | 324.61 | 179.19 | 381.70 | 219.55 | 353.15 | 199.37 | 0.565 |
| forces grid electrostatics | 988.99 | 401.86 | 1211.50 | 421.98 | 1100.24 | 411.92 | 0.374 |
| xc images and batches | 4.21 | 4.02 | 4.98 | 4.40 | 4.60 | 4.21 | 0.916 |
| exchange_correlation_screened | 81.22 | 64.06 | 103.79 | 68.72 | 92.50 | 66.39 | 0.718 |
| **total** | **2445.14** | **974.29** | **2773.58** | **1109.91** | **2609.36** | **1042.10** | **0.399** |


"new/old" is the new mean over the old mean. "total" is the sum of the eight stages and
leaves out basis construction (`basis_s`: old1 5.1, new1 5.5, old2 5.5, new2 6.7 s).

**Per pair:** pair 1 total 974.29 / 2445.14 = **0.398**, and pair 2 1109.91 / 2773.58 =
**0.400**. Both builds ran about 13% slower in the second pair, which is the machine
drifting over the hour. The old build lost most of that in forces and xc, and the new
build in nuclear, build and forces one-electron. The ratio between the two builds held
to 0.2%, so the overall speed-up is about **2.5x**. On the per-stage ratios, the ones
from build, xc images and nuclear are the noisiest (build: 0.810 in pair 1, 1.006 in
pair 2). The commits did not target those stages, so their apparent gains there are
within the drift.

## Printed values, old against new

|---|---|---|---|---|
| points | 521077 | 521077 | 521077 | 521077 |
| points (new) | 914299, 521077, 3021 | 914299, 521077, 3021 | 914299, 521077, 3021 | 914299, 521077, 3021 |
| tr V D | -94.418273 | -94.418273 | -94.418273 | -94.418273 |
| E_J | 13.781249 | 13.781249 | 13.781249 | 13.781249 |
| forces net | 3.61e-13 | 3.46e-13 | 3.61e-13 | 3.46e-13 |
| forces first atom | -1.515618 -0.126713 -0.909289 | -1.515618 -0.126713 -0.909289 | -1.515618 -0.126713 -0.909289 | -1.515618 -0.126713 -0.909289 |
| E_xc | -28.659112 | -28.659112 | -28.659112 | -28.659112 |
| box functions/batches | 51029 box functions, 4096 batches, 1031 functions each | 51029 box functions, 4096 batches, 1031 functions each | 51029 box functions, 4096 batches, 1031 functions each | 51029 box functions, 4096 batches, 1031 functions each |
| peak GB (last) | 1.487 | 1.482 | 1.479 | 1.483 |

All four runs agree to every printed digit: grid points, the new() point counts,
tr V D (including its last digit), E_J, the first atom's force, E_xc and the
image/batch counts. **The only difference is the forces' net**, a sum near zero:
3.61e-13 for old and 3.46e-13 for new, and the same in both runs of each build, so it
is deterministic. Peak memory is unchanged (1.48 GB).
