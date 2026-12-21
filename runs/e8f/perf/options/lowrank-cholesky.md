# Option 1's factor: pivoted Cholesky against the eigensolve

The owner asked for the comparison (2026-12-21) after being told the difference.
- Both turn D into a thin factor for the low-rank density product.
- The eigensolve (`eigh`) diagonalises all of D.
- Pivoted Cholesky builds the factor column by column, each time from the largest remaining diagonal, and stops
  when that is below the cutoff times the largest diagonal.

**Patch:** `experiments.patch` now carries `lowrank::cholesky_factor`, a full n x r factor; `linalg::pivoted_cholesky`
returns only the kept rows' block. It is selected with `PHYS_X_LOWRANK_CHOL=1` alongside `PHYS_X_LOWRANK=<tol>`. The
patch also has an ignored scaling test, `zz_lowrank_factor_scaling`. Logs are in `lowrank-cholesky/`.

## Accuracy: no difference that matters

**A real self-consistent solve.** One water in a 9 bohr box, solved by the linear solver with SP2 purification
(`box_solve 9`, energy printed to 15 digits for these runs):

| factor | energy | change from no factor | kept, every step |
|---|---|--:|---|
| none | -74.519248783144675 | 0 | - |
| eigensolve, 1e-10 | -74.519248783145088 | -4.1e-13 | 5 |
| Cholesky, 1e-12 | -74.519248783144604 | +7.1e-14 | 5 |
| Cholesky, 1e-10 | -74.519248783144604 | +7.1e-14 | 5 |
| Cholesky, 1e-8 | -74.519248783144604 | +7.1e-14 | 5 |

All runs converge in 10 steps, with the dipole 0.6829213387. Purification leaves tiny negative eigenvalues in D, and
they cause Cholesky no trouble: it stops before reaching them.

**The force test.** `the_force_in_a_box_is_the_slope_of_its_energy`, printed to 15 digits:

| | analytic | differences | off |
|---|---|---|---|
| no factor | -0.015180014652366 | -0.015184177332372 | 4.162680e-6 |
| Cholesky 1e-10 | -0.015180014652324 | -0.015184177254213 | 4.162602e-6 |

The analytic force moves by 4e-14. The 8e-11 in the differences is the finite-difference energies' own noise. The
test passes either way.

**8 waters at cut 0.1, idempotent density, against the full product:**

| factor | E_J change | E_xc change | largest force change |
|---|--:|--:|--:|
| eigensolve 1e-10 | 1.4e-14 rel | 1.8e-15 rel | 1.4e-14 |
| Cholesky 1e-10 (two runs, identical) | 2.9e-14 rel | 0 | 6.2e-15 |

## Speed: what separates them is how the cost grows

| matrix size n (rank n/27) | Cholesky | eigensolve | about |
|--:|--:|--:|---|
| 1096 (8 waters) | 0.004 s | 5.5 s | |
| 2192 (16 waters) | 0.028 s | 86 s | |
| 4384 (32 waters) | 0.16 s | 1084 s (18 min) | |
| 8768 (64 waters) | 1.5 s | not run; about 16x per doubling, so about 5 h | |

The eigensolve is the engine's own serial, unblocked `eigh`, and in practice it grows faster than n^3. Cholesky
grows as n r^2, about 8x per doubling here.

In the box at 8 waters the factor took 3.8-4.6 s (eigensolve) against 0.001-0.002 s (Cholesky). Each factorisation
is done once per distinct density: once for the Coulomb and forces, once for xc's half-density. Stage times with
either factor are the same within noise:
- build 87-94 s;
- forces' grid electrostatics 244-252 s;
- xc 47-49 s.

## Reading

**Accuracy is the same,** at the rounding level, for both factors and for every check. **The difference is cost at
scale.** At 8 waters it is a few seconds a build. At 32 waters the eigensolve would add 18 min to every build. At 64
waters it would add hours, against a solver whose purification exists to avoid diagonalising. Pivoted Cholesky takes
1.5 s at 64 waters.

**If option 1 is adopted, use pivoted Cholesky,** with the cutoff between 1e-10 and 1e-8. Every cutoff tested from
1e-12 to 1e-8 kept exactly the occupied count, and no cutoff changed anything measured.
