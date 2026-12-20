# Option: the Boys function multiplying by reciprocals

The option: in `boys_tabulated` (`src/electrons/boys.rs`), multiply by correctly
rounded constants `1/k` and `1/(2n-1)` instead of dividing by them. This is done
in the Taylor coefficients and in the downward recursion. It is implemented
behind `PHYS_X_BOYSRECIP` in `experiments.patch`, applied to `c215008a6a44`. In
every comparison the binary is the same and only the variable differs. Note that
the switch tests `is_ok()`, so it is "unset" against "set": `=0` would turn it on.

Logs, and the temporary sweep test (as `.txt`; not under `src` or `tests`), are
in `boys-recip/`. Machine: 4 cores.

## Verdict

- **Accuracy:** the option is very slightly less accurate. The mean relative
  error against the series grows by 9% (5.58e-16 to 6.08e-16, so 0.05 ulp
  more). The worst relative error and the worst absolute error do not change.
- **Downstream:** the change is at round-off. `tr V D` moves by 1.5e-15
  relative, and the largest change in any force component is 2.9e-15.
- **Speed:** there is no gain at the scale of a box. The nuclear stage was 3.8%
  slower with the option and the one-electron forces 6.9% slower. Both are
  within or near run-to-run noise, and neither is a saving.

## 1. The function itself

### `cargo test --test boys -- --nocapture` (`boys-test-{divide,recip}.log`)

| test | divide | recip |
|---|---|---|
| tabulated vs series, 24804 points, orders 0-31 | 5.38e-15 (nmax 11, order 11, T 116.19) | 5.42e-15 (nmax 23, order 11, T 105.27) |
| upward asymptotic vs series, T 120-1e6 | 5.28e-15 | 5.28e-15 (not affected: this path has no switch) |
| hard points, worst: series / table | 9.2e-16 / 1.9e-15 | 9.2e-16 / 1.9e-15 (each point identical) |

The per-call timings that test prints are too noisy to use. Across four
repeats each (`boys-test-repeats.log`), the table took 29-68 ns divide against
18-38 ns recip, while the *series*, which the switch does not touch, varied
from 172 to 403 ns over the same runs. If anything the table looks faster with
the option, but that microbenchmark cannot separate it from noise, and section
2 shows no gain where it matters.

### Sweep: T = 0 to 120 step 0.001, every nmax 0-31 and every n <= nmax, against `boys` (`sweep-*.log`)

That is 63,360,528 values each way.

| | divide | recip |
|---|---|---|
| worst relative | 6.005e-15 (T 109.556, n 4) | 5.862e-15 (T 116.191, n 5) |
| mean relative | **5.583e-16** | **6.078e-16** (+8.9%) |
| worst absolute | 6.661e-16 | 6.661e-16 |

The worst relative error per order is within ±4% between the two for every n,
and identical for n >= 20 (`sweep-*.log` lists all 32).

The bits were compared directly (`sweep-bits.log`):

- **The Taylor step is bit-identical.** `F_nmax(T)` came out the same in all
  3.84M values. Only coefficients k = 3, 5 and 6 can round differently, and a
  term with `|d| <= 0.025` is far too small for that one-ulp change to survive
  the sum.
- **All of the change is in the downward recursion.** For nmax = 31, 65% of
  the values differ. They differ by 1.6 ulp on average and 21 ulp at most
  (2.6e-15 relative), since the rounding error compounds down 31 steps.

## 2. Downstream: `CUT=0.1 box_cost 2 engine 100 nuclear,forces`

The runs alternated divide, recip, divide, recip (`box_cost-{divide,recip}-{1,2}.log`).
The instrumentation, which was not committed, is in `box_cost-instrumentation.diff`.
It adds `PREC trVD` at {:.15e}, a dump of V's bits (`VDUMP`), and `PREC force1`
for the one-electron part alone.

| run | nuclear (s) | one-electron forces (s) | grid electrostatics (s) |
|---|---|---|---|
| divide 1 | 97.19 | 153.22 | 378.92 |
| recip 1 | 102.18 | 169.44 | 359.52 |
| divide 2 | 100.84 | 153.63 | 383.16 |
| recip 2 | 103.29 | 158.63 | 396.89 |
| **ratio recip/divide (means)** | **1.038** | **1.069** | 1.004 |

The two divide runs differed from each other by 3.7% on nuclear and the two
recip runs by 6.6% on forces, so the differences are near the noise. They do
not show a saving in any case.

Results (`compare.log`):

- **Reproducibility:** each variant reproduced itself bit for bit. V, `tr V D`
  and every force were identical between runs 1 and 2.
- **`tr V D`:** -9.441827319167938e1 against -9.441827319167952e1, a change of
  -1.42e-13 absolute and **1.5e-15 relative**.
- **Nuclear matrix V** (1096², 1,201,216 elements): 1,075,673 elements differ.
  The largest change is **2.27e-14**, against a largest |V| of 57.4, which is
  3.9e-16 of the largest element. The ulp count reaches 1.9e7, but only on
  elements near zero, where an ulp means nothing.
- **Forces, 24 atoms:**
  - The largest change in any component of the total force is **2.44e-15**
    (largest |F| 2.46).
  - The largest change in the one-electron part alone is **2.89e-15**
    (largest |F| 1.81).
  - The net force is 3.46e-13 in both.

## 3. The whole suite with the switch on (`suite-recip.log`)

`PHYS_X_BOYSRECIP=1 cargo test --no-fail-fast` gave **641 passed, 5 failed, 13 ignored**.

The failures were `boiling_points_are_right_to_about_a_quarter`,
`a_branch_lands_on_the_next_tree`, `rain_on_a_basin_stands_as_a_lake`, `zz_scan`
and `zz_wallcheck`. All five are on the known list, and there was **no other
failure**. `frames_stay_within_budget`, the sixth known failure, passed in this
run.

`--ignored the_box_electrostatic_gradient_is_its_derivative
the_hybrid_one_electron_gradient_is_its_derivative` both passed with the switch
on (`box_coulomb-ignored-recip.log`). I also ran them without the switch
(`box_coulomb-ignored-divide.log`):

| test | divide | recip |
|---|---|---|
| electrostatic gradient, worst | 9.60e-8 (net 3.38e-14) | 9.60e-8 (net 3.20e-14) |
| hybrid one-electron gradient, worst | 2.22e-9 (net 6.57e-14) | 2.22e-9 (net 6.55e-14) |
| wall time | 72.34 s | 72.62 s |
