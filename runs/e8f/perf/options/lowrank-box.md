# Option 1: the density through a low-rank factor, 8 waters at cut 0.1

**Patch:** `experiments.patch` with `PHYS_X_LOWRANK=1e-12`. D is written as `sum_e lambda_e v_e v_e^T`, keeping the
eigenvalues above 1e-12 of the largest. Each batch's `x = phi D` becomes `(phi V) Lambda V^T`. This applies in the
Coulomb density (`poisson::density_on`, build), in xc's `batch_density` and in the forces' `batch_fields`.

**Density:** `PHYS_X_IDEM=1` in box_cost gives an exactly idempotent closed-shell density: the guess's 40 most
occupied natural orbitals in the overlap metric, doubly occupied, with tr(DS) = 80. Box_cost's default guess is full
rank, which no SCF produces. The factor kept 40 of 1096. A real SCF density is tested separately, in
`lowrank-scf.md`.

**Run:** `PHYS_X_IDEM=1 CUT=0.1 box_cost 2 engine 100 build,forces,xc`, on this session's 4-core machine, run full,
low, full, low. Logs are in `lowrank-box/`. The first full run was slowed by builds running at the same time (its
build took 196 s), so its build time is not used.

## Speed

| stage | full | low-rank | ratio |
|---|--:|--:|--:|
| build | 117.7 (pair 2; pair 1 196, disturbed) | 76.2 / 88.4 | about 1.33x (pair 2) |
| forces, one-electron | 132.1 / 133.9 | 128.4 / 136.5 | 1.00 (does not use this product) |
| forces, grid electrostatics | 297.7 / 307.6 | 205.5 / 211.7 | **1.45x** |
| xc (`exchange_correlation_screened`) | 55.2 / 61.4 | 37.7 / 43.0 | **1.45x** |

The product does about 1/25 of the arithmetic (r = 40 against k = 1031). It was 38% of build, 20% of the forces and
52% of xc, so a stage gains at most what that share allows; the rest of each stage is now the larger part.

## Accuracy (identical in both pairs)

| quantity | full | low-rank | change |
|---|---|---|---|
| E_J | 7.885842546390044 | 7.885842546389936 | -1.1e-13 (1.4e-14 relative) |
| E_xc | -27.31540071995735 | -27.31540071995730 | +5.0e-14 (1.8e-15 relative) |
| forces, every component of 24 atoms | | | max 1.4e-14, rms 5.1e-15 (largest component 2.06) |

On an exactly low-rank density the factor changes nothing beyond rounding.
