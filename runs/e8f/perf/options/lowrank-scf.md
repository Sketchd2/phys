# Low-rank density factor on a real SCF: accuracy

Option under test: `PHYS_X_LOWRANK=<tol>` from `runs/e8f/perf/options/experiments.patch`
(applied on a380f1ab336e90afdf7f1fdc97927aa04a9fab7c). `D` is written
`sum_e lambda_e v_e v_e^T` over the eigenvalues above `tol` times the largest. It is used in
`poisson::density_on`, xc's `batch_density` and the box forces' `batch_fields`.

Probe: `cargo run --release --example box_solve -- 9`, one water in a 9 bohr box, the linear
solver (SP2 purification) with the grid Coulomb. n = 33 basis functions, 5 occupied.
Machine: 4 cores, each run alone on the machine.

The example prints the energy to 10 decimals and the dipole to 4. Every row agreed to all of those
digits, so I widened the format once to `{:.15}` / `{:.10}`. That was a local edit to
`examples/box_solve.rs` and is not committed. The `digits15-*` logs hold that output, and the
plain `box_solve-9-*` logs hold the stock output.

## Energies (radial 200, the default)

| tol | E printed (10 dp) | E (15 dp) | E − E(unset) | steps | dipole | kept r (count of factors) | worst dropped / largest | smallest kept / largest |
|---|---|---|---|---|---|---|---|---|
| unset | −74.5192487831 | −74.519248783144675 | 0 | 10 | 0.6829213387 | — | — | — |
| 1e-14 | −74.5192487831 | −74.519248783145059 | −3.84e-13 | 10 | 0.6829213387 | 5 (4), 6 (4), 7 (12) | 9.9e-15 | **1.1e-14** (noise kept) |
| 1e-12 | −74.5192487831 | −74.519248783145088 | −4.13e-13 | 10 | 0.6829213387 | 5 (20) | 5.5e-13 | 0.024 |
| 1e-10 | −74.5192487831 | −74.519248783145088 | −4.13e-13 | 10 | 0.6829213387 | 5 (20) | 5.5e-13 | 0.024 |
| 1e-8  | −74.5192487831 | −74.519248783145088 | −4.13e-13 | 10 | 0.6829213387 | 5 (20) | 5.5e-13 | 0.024 |
| 1e-6  | −74.5192487831 | −74.519248783145088 | −4.13e-13 | 10 | 0.6829213387 | 5 (20) | 5.5e-13 | 0.024 |

All runs converged. The energy less the tin-foil lattice moved by the same amounts
(−74.517908882946685 unset, …947097 at r = 5).

The eigenvalue gap at the last factor (step 10, both factors) is the same for 1e-12 to 1e-6:
kept 5, largest 1.00533, smallest kept 0.30006, largest dropped 2.55e-14. That is 13 orders
between the last kept eigenvalue and the first dropped one. At 1e-14 the last factor kept 7,
with smallest kept 1.19e-14 and largest dropped 6.98e-15. In every step the ratio "smallest kept /
largest" is 0.30 or more, except step 2: there the largest eigenvalue is 36.1, so the ratio is
0.024.

**Determinism.** Unset and 1e-10 were each run three times at 15 digits, and every repeat was
bit-identical. The −4.13e-13 is therefore a real effect of the factor, not run-to-run noise.

## Radial 100 (`PHYS_POISSON_RADIAL=100`, 15 dp)

| tol | E | E − E(unset) | steps | dipole |
|---|---|---|---|---|
| unset | −74.519230333769158 | 0 | 10 | 0.6829212021 |
| 1e-10 | −74.519230333768576 | +5.82e-13 | 10 | 0.6829212021 |

## Force: `the_force_in_a_box_is_the_slope_of_its_energy`

The test took 83 to 86 s here, not 28 min. Both runs passed. The stock print gives:

| tol | energy | analytic | differences | off |
|---|---|---|---|---|
| unset | −74.5192303338 | −0.01518001 | −0.01518418 | 4.16e-6 |
| 1e-10 | −74.5192303338 | −0.01518001 | −0.01518418 | 4.16e-6 |

They are identical to every printed digit, so I widened line 494's print to 15 digits for one more
run each (a local edit, not committed):

| tol | energy | analytic | differences | off |
|---|---|---|---|---|
| unset | −74.519230333758031 | −0.015180014652366 | −0.015184177332372 | 4.162680e-6 |
| 1e-10 | −74.519230333758060 | −0.015180014652360 | −0.015184177335925 | 4.162684e-6 |
| change | −2.9e-14 | +6e-15 | −3.55e-12 | +3.6e-12 |

In the 1e-10 test run all 67 factors kept 5. The worst dropped/largest ratio was 5.5e-13.

## Reading

- **On this system the accuracy loss is below 1e-12 Ha.** Every tolerance from 1e-12 to 1e-6
  drops exactly the same eigenvalues: the purification noise, at most 5.5e-13 of the largest. It
  keeps exactly the 5 occupied eigenvalues, so those four runs are bit-identical to each other.
  Against the unmodified product they differ by −4.1e-13 Ha at radial 200 and +5.8e-13 Ha at
  radial 100. That is the noise the factor removes, plus a different order of summation. It is
  not a truncation of the density. Step count and the dipole to 10 digits do not change.
- **The force is unchanged at the level the test resolves.** The analytic force moved by 6e-15.
  The finite difference moved by 3.6e-12, which is the energy's 3e-14 change divided by the step.
  The analytic-versus-differences gap moved from 4.162680e-6 to 4.162684e-6.
- **The tolerance is safe across a wide band, but the band has a floor near 1e-12.** The noise
  reaches 5.5e-13 of the largest eigenvalue (at step 5). The cut at 1e-12 clears that by less than
  a factor of 2. At 1e-14 the cut falls inside the noise: 5 to 7 eigenvalues are kept, step by
  step, and 1–2 noise eigenvalues around 1e-14 come along. Even then the energy is only 3.8e-13
  from unset, so a noise eigenvalue that is kept costs nothing measurable. It only costs rank.
  The physical eigenvalues sit 0.024 or more of the largest at every step, and 0.30 or more after
  step 2. Anything from about 1e-11 to 1e-3 would make the same cut here. 1e-10 to 1e-8 gives
  margin on both sides.
- **What this does not show.** This is one small molecule (n = 33) in one box. The noise floor is
  set by the SP2 filter (1e-12). A larger system, or a looser filter, could raise the noise
  relative to the largest eigenvalue. A metal, or a fractionally occupied density, would have
  physical eigenvalues approaching zero, and then the cut would no longer sit in a 10-order gap.
  Wall time per run was about 20 s, with no measurable difference either way at this size, and
  speed was not the question here.

Logs: `runs/e8f/perf/options/lowrank-scf/`. The `box_solve-9-*` logs are the stock output (their
wall times include contention from a concurrent build for the first runs). The `digits15-*` and
`repeat*-*` logs are the widened print. The `radial100-*` logs are radial 100. The
`force-slope-*` logs are the stock test print, and the `digits15-force-slope-*` logs are the
widened test print.
