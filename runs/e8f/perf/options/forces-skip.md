# Screening the box forces' density product: PHYS_X_FORCESKIP

What was tested: the screen that the owner asked for, applied to the density product
`x = phi D` in `BoxCoulomb::gradient`'s `batch_fields`. It uses the same rule as
`linear::xc`'s `skip`. In each batch, function i is bounded by
`big_i * sum_j |D_ij| big_j`, where `big` is the largest |phi| or |grad phi| over the
batch. The functions with the smallest bounds are dropped while those bounds add to
at most `skip/2`. The switch is `runs/e8f/perf/options/experiments.patch` at
c215008a6a443f069fdacb1ab7b9d91fc61de5a7.

Run: `CUT=0.1 target/release/examples/box_cost 2 engine 100 forces`, which is 8 waters,
1096 functions and 521077 grid points. Everything ran on one 4-core machine, one run at
a time with nothing else running, in the order guess unset, 1e-10, 1e-8, 1e-6, 1e-4,
unset again, then idem unset, 1e-8, 1e-6. The logs are in `forces-skip/`. They are
compared by `forces-skip/compare.py` and were produced by `forces-skip/run.sh`.
"guess" is the default density. "idem" is `PHYS_X_IDEM=1`, an idempotent closed-shell
density with tr(DS) = 80. Each force change is measured against the unset run with the
same density, over all 24 atoms × 3 components, in hartree/bohr.

| density | skip | grid electrostatics (s) | one-electron (s) | kept | max |dF| | rms dF | |d net F| | max |F| |
|---|---|---|---|---|---|---|---|---|
| guess | unset | 345.19 | 135.85 | - | 0.00e+00 | 0.00e+00 | 0.00e+00 | 2.459 |
| guess | unset (again) | 328.32 | 123.36 | - | 0.00e+00 | 0.00e+00 | 0.00e+00 | 2.459 |
| guess | 1e-10 | 331.05 | 128.71 | 0.8469 | 9.19e-12 | 4.89e-12 | 4.61e-13 | 2.459 |
| guess | 1e-8 | 317.50 | 126.92 | 0.7449 | 8.46e-10 | 4.20e-10 | 3.67e-13 | 2.459 |
| guess | 1e-6 | 306.57 | 126.30 | 0.5668 | 1.15e-07 | 4.65e-08 | 4.81e-13 | 2.459 |
| guess | 1e-4 | 274.24 | 123.50 | 0.3153 | 3.07e-05 | 1.24e-05 | 2.91e-13 | 2.459 |
| idem | unset | 344.80 | 128.83 | - | 0.00e+00 | 0.00e+00 | 0.00e+00 | 2.061 |
| idem | 1e-8 | 321.44 | 125.42 | 0.8090 | 2.64e-10 | 1.12e-10 | 2.98e-14 | 2.061 |
| idem | 1e-6 | 300.76 | 127.96 | 0.6773 | 4.75e-08 | 1.84e-08 | 2.92e-14 | 2.061 |

For scale: the repo's electrostatic-gradient tests accept 1e-7. The analytic force
agrees with energy differences to 4.2e-6
(`the_force_in_a_box_is_the_slope_of_its_energy`).

## Reading

- **Timing noise is 5%.** The two unset guess runs took 345.2 s and 328.3 s for the
  grid electrostatics. Against that, 1e-10 and 1e-8 save nothing that can be told
  apart from noise. 1e-6 saves 22 to 39 s on the guess density (7 to 11%) and 44 s (13%) on the idempotent one. 1e-4 saves 54 to 71 s (16 to
  21%), even though it drops more than two thirds of the product. So the density
  product is only a minority of `gradient`'s cost. Most of the 300+ s is elsewhere.
- **The one-electron time does not depend on the skip.** It ran 123 to 136 s in
  every run, as expected, because the screen does not touch it.
- **The error tracks the skip.** The largest component change is about skip/10 at
  1e-8 and 1e-6 (8.5e-10 and 1.15e-7 on the guess density), and about skip/3 at 1e-4
  (3.1e-5). The net force does not change at any skip (every change is below 5e-13).
- **On the idempotent density the screen keeps more and errs less.** At 1e-6 it
  keeps 0.68 of the product, against 0.57 on the guess, and the largest change is
  4.8e-8, against 1.15e-7. The timings are about the same.
- **Against the tolerances:** 1e-8 is invisible (below 1e-9). At 1e-6 the error is
  at the edge of the 1e-7 gradient-test tolerance (1.15e-7 on the guess, 4.8e-8 on
  the idempotent density) and 40x inside the 4.2e-6 force-against-energy agreement.
  1e-4 is 7x outside that agreement.
- **Net:** at an accuracy cost the tests would accept (1e-6 or tighter), the saving
  is at most about 10% of the grid electrostatics, roughly the size of the run-to-run
  noise. Most of the time is in parts of `gradient` this screen does not reach.
