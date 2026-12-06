# The grid Coulomb (Becke multicentre Poisson), measured

`electrons::linear::poisson`, in the linear solver, against the exact and fitted Coulomb.
Snapshot `runs/e8d/ewald/core_B7/bulk-water-298.snap`; run with
`target/fast/examples/local_coulomb SNAP N grid 200` (grid 200 radial, 24 theta, lmax 20).

| waters | full fit (Eh) | grid (Eh) | grid - fit | Coulomb s | total s | peak GB |
|---|---|---|---|---|---|---|
| 1 | | -76.3877861961 | at the exact answer | 78 | 83 | |
| 2 | -152.7773964168 | -152.7773911560 | +5.3e-6 | 473.8 | 502.6 | 2.675 |
| 4 | -305.5650000197 | killed (out of memory) | | | killed at 366 s | >14.0 (anon RSS at kill; 15 GB limit) |
| 4, after ae84ebb9 and the changes below | -305.5650000197 | not converged in 200: -303.9710660826 last, -305.5638950299 best | +1.105e-3 (best step) | 18089.2 | 22868.8 | 1.914 |
| 8 | | not run | | | | projected >70 |

On one water the fit sits 1.7e-6 below exact Coulomb, so the 2-water grid is within about
2e-6 of exact. Grid convergence on one water's E_J: +8.8e-5 (70,12,8), +5.8e-5 (100,16,12),
+5.1e-6 (150,20,16), +1.5e-8 (200,24,20).

Cost: 2 waters is 6x one water's Coulomb time. The potential is evaluated at every grid point
from every atom's expansion, O(points x atoms), so it grows as N^2 until the far field goes
through a local expansion (FMM). The 4-water grid run was killed by the kernel's out-of-memory killer 366 s in, at 13.97 GB anonymous
RSS against a 15 GB machine, before its first SCF line; so memory, not time, is what stops it.
2 to 4 waters took peak memory up by more than 5.2x (2.675 GB to over 14.0 GB), an exponent of at
least 2.4, and 8 waters at that rate needs more than 70 GB, so it was not run. The full fit on
4 waters converged in 12 iterations: 859 s total, Coulomb 457.7 s, 8.403 GB peak.

Measured scaling of the grid Coulomb time: only 1 and 2 waters completed, giving 473.8 / 78 =
6.1x per doubling, an exponent of 2.6 from those two points. 4 and 8 waters give no time points,
so this exponent is not confirmed over the wider range. Raw last lines are in `grid-coulomb.txt`.

## Four waters, after speeding up the Coulomb build (2026-12-05)

The out-of-memory fix (ae84ebb9) lets 4 waters run at grid 200. Peak memory is now **1.914 GB**.
**The SCF does not converge.** It reaches the 200-iteration cap at 22,868.8 s total (Coulomb
18,089.2 s, exchange-correlation 4,142.6 s, purification 583.3 s) and ends at
**-303.9710660826**, 1.594 Eh above the 4-water full fit (-305.5650000197).

### Energies step by step

Grid 200 (`grid4-200.log`, 200 steps):

```text
1 -305.452862  2 -305.207366  3 -299.798799  4 -305.435316  5 -305.557217
6 -303.985983  7 -305.561026  8-14 -303.984 .. -303.993  15 -305.562928
16 -305.563752  17 -305.563806  18-25 -303.96 .. -303.99  ...
```

From step 6 on, the SCF switches back and forth between two states and settles in neither:
- One state is near **-305.5639**, with a commutator of 0.008 to 0.03. It is where 51 of the 200 steps land.
  Its best step is 159, at -305.5638950299 with a commutator of 7.6e-3. That is **+1.105e-3** above the fit.
- The other state is near **-303.96 to -303.99**, with a commutator of 0.24 to 0.25. 149 steps land there,
  including the last one.

The full fit does not do this: it converged in 12 iterations.

Grid 100 (`grid4-100.log`) follows the same path, a few 1e-4 Eh higher: 3 -299.793009,
5 -305.557024, 6 -303.981778, 7 -305.560830, 15-17 -305.5627 .. -305.5636, then back to
-303.97. The owner stopped it at step 33, with 10 steps near -305.56 and 23 near -303.97. So the
cycle does not depend on how fine the grid is.

My changes do not cause it. The old code gives the same three steps on 4 waters at grid 200:
- step 1: -305.4528617925 (same digits)
- step 2: -305.2073662415 (same digits)
- step 3: -299.7987988065, against the new code's -299.7987986780.

Step 3 is a step with a commutator of 0.47, and it turns the matrix's rounding-level change into a
1.3e-7 difference. The cycle is in the linear solver's DIIS and purification acting on the grid
Coulomb's Fock matrix. Changing that solver was outside this task. Why the grid Coulomb drives it into
this cycle on 4 waters when the fit does not is not yet known.

### Per-build Coulomb time by stage (mean over the run's builds)

| waters | grid | Poisson solve s | potential s | matrix s | Poisson / matrix points |
|---|---|---|---|---|---|
| 1 | 100, before | 1.30 | 0.29 | 0.50 | 152,668 / 72,922 |
| 2 | 100, before | 7.92 | 1.25 | 3.80 | 296,629 / 143,478 |
| 4 | 200, before | 275.2 | 15.2 | 31.9 | 2,548,345 / 272,310 (one build on an otherwise idle machine) |
| 1 | 100, after | 0.34 | 0.10 | 0.29 | |
| 2 | 100, after | 2.10 | 0.27 | 1.79 | |
| 4 | 100, after | 16.7 | 1.01 | 11.6 | 566,916 / 272,310 (34 builds) |
| 4 | 200, after | 76.0 | 2.7 | 11.8 | (200 builds) |

At 4 waters and grid 200, each build went from 322 s to 90 s, 3.6x faster. At 2 waters and grid 100 it went
from 13.0 s to 4.2 s, 3.1x faster. Totals at grid 100 went from 23.5 to 10.2 s on 1 water and 157.0 to 81.0 s on 2.

**Inside the Poisson solve, only the density matters now.** Measured with temporary timers
on 2 waters: the density takes 2.0 s, the projection 0.01 s, and the radial solves less than that. The density
is `points x k^2` flops: 92.7 GFLOP over 4,096 batches at a mean of 380 functions per point. It runs in 2.0 s,
about 45 GFLOP/s on 4 cores, which is the peak of `product_nt`. On 1 water it is 12.2 GFLOP at a mean of 192 functions.
`k` roughly doubles with each doubling of the cluster, because at this size every function still
reaches every point. That is why this stage grows as about N^3. Only screening the density matrix, or
batches that are spatially tighter, would change that.

### Scaling exponent of each stage, after (grid 100; 1, 2, 4 waters)

| stage | 1 -> 2 | 2 -> 4 | fit over 1, 2, 4 | before, 1 -> 2 |
|---|---|---|---|---|
| Poisson solve | 2.61 | 2.99 | 2.80 | 2.61 |
| potential | 1.43 | 1.91 | 1.67 | 2.11 |
| matrix | 2.63 | 2.69 | 2.66 | 2.93 |

I did not run 1 and 2 waters at grid 200 with the new code, because the owner stopped the runs first.
So the exponents above are measured at grid 100 only.

### What changed in `poisson.rs`, each measured at grid 100 (mean per build)

The energies are unchanged to every digit printed after each change: -76.3877287030 and -152.7772766415.

| change | stage | 1 water | 2 waters |
|---|---|---|---|
| 1. The density without its gradient, one `product_nt` per batch | Poisson solve | 1.30 -> 0.57 | 7.92 -> 2.70 |
| 2. Harmonics in a table by sphere direction; each atom scans only its own range | Poisson solve | 0.57 -> 0.39 | 2.70 -> 2.33 |
| 3. The potential matrix as one `product_nt` per batch, made exactly symmetric | matrix | 0.56 -> 0.27 | 4.11 -> 1.96 |
| 4. Harmonics without allocation, normalisations computed once | potential | 0.27 -> 0.10 | 1.15 -> 0.27 |

Change 1 combines two candidates, dropping the gradient and batching the product, and I measured them
together, not separately. Changes 2 and 4 give the same values bit for bit. Change 3 groups the terms
differently. Because of that, `tests/linear.rs` no longer compares the matrix with
`vdw::nonlocal_matrix` bit for bit. It now requires agreement to 1e-13 of the largest entry, plus exact symmetry.
Measured, the two agree to 2.2e-16. With one batch dropped from the middle of the sum they are 7.9e-9 apart,
and the test fails, as it should. `cargo test --test linear` passes, 13 tests. I could not run the wasm
check, because the wasm32 target is not installed in this container.
## Queued: a fast multipole method for the distant part (owner, 2026-12-05)

Behind the rest working: start it once the grid Coulomb runs four waters to the right answer and its
stages have been timed and tightened (child session "Hogg 1: grid Coulomb on 4 waters, timed and
sped up"). It replaces the every-atom-at-every-point potential sum, beyond where an atom's density
reaches, with multipole-to-local translations over a tree of boxes, so the potential stage becomes
O(N). It is only worth its complexity once the potential is the stage that grows fastest; at grid 100
it was not (1 -> 2 waters: Poisson solve 6.8x, matrix 8x, potential 4x).

## Is the grid Coulomb symmetric? (examples/grid_symmetry.rs, grid 100)

D1 = the first water's functions, D2 = the last water's, as unit diagonal densities.

| waters | J(D1).D2 | J(D2).D1 | relative asymmetry | self-repulsions |
|---|---|---|---|---|
| 2 | 6623.5982348610 | 6623.5972660359 | 1.46e-7 | 10115.77, 10115.08 |
| 4 | 6655.0972319651 | 6655.0952839212 | 2.93e-7 | 10115.78, 10115.47 |

Not exactly symmetric (the density is sampled on the Poisson grid and the potential integrated on
the exchange-correlation grid), and the asymmetry doubles from 2 to 4 waters, but at a few parts in
1e7 it is far too small by itself to explain a cycle between -305.56 and -303.95 hartree. Self-repulsions
are positive. Not yet tested: whether the grid repulsion is too small for some density the fit
repels properly (a diffuse one), which is what the earlier local fit's runaway looked like.

## Where the four-water cycle comes from (examples/grid_vs_fit.rs, grid 100)

Both Coulombs on two densities of the same four waters:

| density | E_J grid | E_J fit | grid - fit |
|---|---|---|---|
| the full fit's converged density | 272.50265204 | 272.50245693 | +1.95e-4 |
| the grid solve's density after 10 steps (the high state, -303.98) | 255.42825526 | 255.90873774 | -4.805e-1 |

On the high state the grid under-repels by half a hartree, all of it (-0.478) in shells whose smallest
exponent is 0.01-0.1, almost all on the first water: single shells carry -0.63, +0.52, -0.28, +0.15,
which cancel to -0.48, the mark of a density with large populations of both signs in nearly
dependent diffuse functions. The fit, which is analytic, repels it; the grid does not, so the
solve falls into it. A finer Poisson grid (200 against 100) takes the same path, so the next test
is the grid the matrix is integrated on, the exchange-correlation grid (70, 16, pruned).

### Which grid, and the fix

grid_vs_fit on the same two densities, the matrix integrated on other grids (Poisson grid 100):

| matrix grid (radial, theta, pruned) | points | converged density, grid - fit | high state, grid - fit |
|---|---|---|---|
| 70, 16, pruned (the exchange-correlation grid) | 272,310 | +1.95e-4 | -4.805e-1 |
| 70, 16, unpruned | 410,166 | +1.95e-4 | -4.805e-1 |
| 100, 16, pruned | 386,355 | +2.04e-4 | +1.671e-2 |
| 100, 24, unpruned | 1,316,257 | +2.13e-4 | +1.775e-2 |
| 150, 32, unpruned | 3,504,303 | +2.07e-4 | +1.243e-2 |

The radial resolution is what matters, not the pruning. `PoissonSpec::matrix_radial` (default 100) now
gives the grid Coulomb its own matrix grid, the exchange-correlation grid's angular grid and pruning
with 100 radial points. Results at grid 100:

| waters | energy | full fit | grid - fit | steps | total s | Coulomb s | peak GB |
|---|---|---|---|---|---|---|---|
| 1 | -76.3877258280 | -76.3877878730 | +6.2e-5 | 9 | 22.6 | 14.0 | 0.11 |
| 4 | -305.5647961938 | -305.5650000197 | +2.04e-4 | 12 | 795.3 | 412.1 | 1.04 |

Four waters now converge in 12 steps, as the full fit does (12 steps, 859 s, 8.4 GB), in 795 s and
1.0 GB. One build: Poisson solve 15.3 s (566,916 points), potential 1.7 s, matrix 16.7 s. The +6e-5
per water is grid 100's own error (grid 200 gives 1.5e-8 on one water).

### The four-water test (tests/linear_slow.rs, run only with --ignored)

As committed (matrix grid 100 radial): converged in 12 steps, -305.5647961938, +2.04e-4 from the full fit, 725 s.
Against the defect (matrix_radial set to 70, the exchange-correlation grid): not converged in 30 steps, last
energy -303.9634257204, +1.60 hartree from the full fit, 1750 s, so the test fails as it should.

## Timing on the current code (1, 2, 4, 8 waters)

Commit dd12e8b, grid 100 (Poisson grid 100, 16, 12; matrix grid 100 radial), 4 cores, 15 GB,
one run at a time. Raw last lines and every profile line are in `timing8.txt`.

| waters | energy (Eh) | full fit (Eh) | grid - fit | steps | converged | total s | peak GB |
|---|---|---|---|---|---|---|---|
| 1 | -76.3877258280 | -76.3877878730 | +6.20e-5 | 9 | true | 9.8 | 0.110 |
| 2 | -152.7772714761 | -152.7773964168 | +1.249e-4 | 11 | true | 92.9 | 0.325 |
| 4 | -305.5647961938 | -305.5650000197 | +2.038e-4 | 12 | true | 625.5 | 1.017 |
| 8 | **did not run** | | | | | aborted in setup | |

The full-fit references took 4.8 s (1 water, 0.225 GB) and 49.3 s (2 waters, 1.506 GB). The 4-water
grid run is 625.5 s against the 795.3 s measured before, with the same energy to every digit.

**8 waters aborts before its first SCF step**, on a different gate:

```text
panicked at src/electrons/linear/mod.rs:369:5:
the overlap's inverse factor (NewtonSchulz) leaves Z^T S Z off the identity by 2.5e-6:
the basis is too nearly dependent for this solver
```

This is the overlap, not the Coulomb: the `full` mode would fail the same way, since the check runs
before either Coulomb is built. `local_coulomb` uses `Settings::default()`, whose inverse factor is
Newton-Schulz. `options-8-waters.txt` shows the recursive factor reaching 2.3e-11 to 4.6e-11 where
Newton-Schulz reached 1.3e-10, on a smaller basis (336 functions), but switching the example to it
was not part of this task, so 8 waters has no measurement here.

### Per step, by stage (mean over the run's steps, seconds)

| waters | Poisson solve | potential | matrix | exchange-correlation | purification | Poisson points | potential points x atoms |
|---|---|---|---|---|---|---|---|
| 1 | 0.322 | 0.100 | 0.256 | 0.311 | 0.100 | 152,668 | 103,614 x 3 |
| 2 | 2.264 | 0.364 | 1.982 | 3.318 | 0.445 | 296,629 | 203,794 x 6 |
| 4 | 16.383 | 1.083 | 11.150 | 21.075 | 2.225 | 566,916 | 386,355 x 12 |
| 8 | | | | | | | |

The Coulomb stages are the means of the "grid Coulomb:" lines, one per build. Exchange-correlation and
purification are each run's total divided by its steps; the means of the differences between
consecutive "linear step" lines agree to 1% (exchange-correlation 0.312 / 3.320 / 21.273,
purification 0.100 / 0.490 / 2.409). The log prints to 0.1 s, so 1 water's potential (0.1 s in
every build) and purification are only good to about half their value, and the exponents that use
them are less certain.

### Exponents and a projection to 64 waters

Fitted by least squares on log time against log N, over **1, 2, 4 waters only** (8 did not run):

| stage | 1 -> 2 | 2 -> 4 | fit | 64 waters, per step |
|---|---|---|---|---|
| Poisson solve | 2.81 | 2.86 | 2.83 | 42,000 s |
| potential | 1.86 | 1.57 | 1.72 | 130 s |
| matrix | 2.96 | 2.49 | 2.72 | 21,000 s |
| exchange-correlation | 3.41 | 2.67 | 3.04 | 97,000 s |
| purification | 2.16 | 2.32 | 2.24 | 1,100 s |

The projection is the 4-water time times 16 to the fitted exponent. At those exponents one step on
64 waters takes about 161,000 s (45 hours), so a 12-step solve is about 22 days. Exchange-correlation
is the largest stage at 4 waters and grows fastest; the Poisson solve and the matrix follow. The
potential, the stage the queued fast multipole method would replace, is the smallest and grows slowest,
at 0.1% of the projected step. Nothing here is at linear scaling yet: at 1 to 4 waters every
function still reaches every point, so the exponents describe the small-cluster regime and may fall
once the cluster is larger than the functions' reach. Only an 8-water point can begin to show that.
## Screening the density and matrix sums (skip)

`PoissonSpec::skip` on 1, 2 and 4 waters at grid 100 (`examples/local_coulomb ... N grid 100 SKIP`, `PHYS_PROFILE=1`,
one run at a time on a 4-core container). Kept shares are from the last build; the per-build times are the mean over
every build of the run (the first build of a screened run sees the initial density matrix and keeps 0.000-0.001 of the
density work, so its solve is 2 s, which pulls the mean down slightly). Raw last lines and profile excerpts are in
`skip.txt`, the full logs in `skip/`.

| waters | skip | energy | - skip 0 | per water | steps | converged | density kept | matrix kept | solve s/build | matrix s/build | Coulomb s | total s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0 | -76.3877258280 | 0 | 0 | 9 | true | 1.000 | 1.000 | 0.41 | 0.39 | 8.1 | 12.8 |
| 1 | 1e-10 | -76.3877258282 | -2e-10 | -2e-10 | 9 | true | 0.973 | 0.959 | 0.40 | 0.39 | 8.1 | 12.6 |
| 1 | 1e-8 | -76.3877258472 | -1.92e-8 | -1.9e-8 | 9 | true | 0.951 | 0.930 | 0.38 | 0.36 | 7.5 | 11.8 |
| 1 | 1e-6 | -76.3877348348 | -9.01e-6 | -9.0e-6 | 9 | true | 0.922 | 0.873 | 0.39 | 0.34 | 7.6 | 11.9 |
| 2 | 0 | -152.7772714761 | 0 | 0 | 11 | true | 1.000 | 1.000 | 2.15 | 2.55 | 56.0 | 100.8 |
| 2 | 1e-10 | -152.7772714758 | +3e-10 | +2e-10 | 11 | true | 0.945 | 0.927 | 2.16 | 2.42 | 54.5 | 98.9 |
| 2 | 1e-8 | -152.7772714712 | +4.9e-9 | +2.5e-9 | 11 | true | 0.902 | 0.873 | 2.05 | 2.25 | 50.9 | 93.9 |
| 2 | 1e-6 | -152.7773200820 | -4.86e-5 | -2.4e-5 | 11 | true | 0.871 | 0.783 | 1.93 | 2.09 | 48.4 | 92.3 |
| 4 | 0 | -305.5647961938 | 0 | 0 | 12 | true | 1.000 | 1.000 | 16.50 | 16.07 | 407.5 | 751.2 |
| 4 | 1e-10 | -305.5647961941 | -3e-10 | -1e-10 | 12 | true | 0.916 | 0.886 | 15.33 | 15.17 | 380.3 | 751.1 |
| 4 | 1e-8 | -305.5647963369 | -1.43e-7 | -3.6e-8 | 12 | true | 0.864 | 0.810 | 14.88 | 12.69 | 389.0 | 809.2 |
| 4 | 1e-6 | -305.5770193590 | -1.222e-2 | -3.1e-3 | 14 | true | 0.882 | 0.696 | 15.48 | 11.17 | 345.3 | 692.5 |

Peak memory is unchanged by skip (0.11, 0.32-0.33 and 1.06 GB). Totals are noisy at the 10% level because the
exchange-correlation time moves with the machine (four waters at 1e-8: xc 361 s against 311 s at skip 0), so
the Coulomb column is the one to read for the saving.

**How the kept share moves with size.** The dropped share grows with every doubling but slowly, by about
0.04-0.05 (density) and 0.06 (matrix) per doubling at 1e-8:

| skip | density kept 1 / 2 / 4 | matrix kept 1 / 2 / 4 |
|---|---|---|
| 1e-10 | 0.973 / 0.945 / 0.916 | 0.959 / 0.927 / 0.886 |
| 1e-8 | 0.951 / 0.902 / 0.864 | 0.930 / 0.873 / 0.810 |
| 1e-6 | 0.922 / 0.871 / 0.882 | 0.873 / 0.783 / 0.696 |

(At 1e-6 the four-water density share went *up*, because that run converged to a different density; see below.)
This is what the diffuse tail predicts: the 0.011 exponent is above 1e-8 out to about 41 bohr, and four waters span
well under that, so nearly every batch still sees nearly every diffuse function, and what is dropped is the tight
functions of the far atoms.

**The energy error.** At 1e-10 and 1e-8 it stays far inside 1e-6 per water at every size (at most 3.6e-8 per water,
on four waters, where it is also the largest total, -1.43e-7). At 1e-6 it does not: -9.0e-6 on one water, -2.4e-5 per
water on two, and on four the solve converged (in 14 steps, against 12) to an energy 1.22e-2 hartree below skip 0,
3.1e-3 per water. The screened Coulomb under-repels, and the error grows much faster than the size, which is the same
failure the grid solve had before `matrix_radial` (a density the Coulomb does not repel properly, that the solve falls
into). 1e-6 is unsafe.

**For 64 waters.** Extrapolating the kept share linearly in log2 of the size, four more doublings from four waters:
at 1e-8, density 0.864 - 4 x 0.04-0.05 = about 0.68-0.70, matrix 0.810 - 4 x 0.06-0.065 = about 0.55-0.57; at 1e-10,
density about 0.80, matrix about 0.72. A 64-water cluster cut from the liquid (about 200 bohr^3 per water) has a
radius of about 15 bohr, a diameter of about 30, still inside the 41 bohr the most diffuse function reaches at 1e-8,
so the share should not fall faster than this; the screen does not become local at 64 waters. Since the work counts
scale as k^2 per batch and the density sum is most of the solve (the first-build solve with 0.001 kept takes 2.4 s
against 16 s), that is roughly a 1.4x cut in the density sum and 1.8x in the matrix at 1e-8, against about 1.25x and
1.4x at 1e-10.

Recommendation: **skip 1e-8** for 64 waters. It is the largest tolerance measured whose energy error stays well
below 1e-6 per water (worst 3.6e-8) and leaves the step count unchanged; 1e-6 changes the converged state at four
waters. The error at 1e-8 did grow from 2 to 4 waters (4.9e-9 to 1.43e-7 total), and 1e-6 showed that the growth can
be superlinear, so the 1e-8 error at 64 waters is an extrapolation, not a measurement.

### The skip's matrix screen removed (2026-12-06, owner's decision)

`PoissonSpec::skip` now screens the density sum only; its Cauchy-Schwarz matrix screen was removed
for the reason `linear::xc`'s was (a matrix that is no potential's is amplified along the nearly
dependent basis's near-null combinations; `xc-reach.md`). Four waters at 1e-6 (`skip/s4-1e-6-density-only.log`):
converged in 11 steps to -305.5647869626, +9.2e-6 from skip 0 (2.3e-6 per water), Coulomb 314.5 s against
407.5 s. With the matrix screen it had settled at -305.5770193590 (-1.22e-2) in 14 steps.
