# The three owner options, tested (2026-12-21)

**The owner's request (morning of 2026-12-21):** "Test all three of those options, and verify the accuracy losses."

Each option is behind an environment switch in `experiments.patch`, applied on top of the branch. **No default has
changed.** The patch also gives box_cost:
- `PHYS_X_IDEM=1`: an idempotent closed-shell density;
- full-precision `PREC` prints.

Detailed reports:
- `lowrank-box.md` (here) and `lowrank-scf.md` (a child);
- `boys-recip.md` (a child);
- `forces-skip.md` (a child).

## Summary

| option | speed (8 waters, cut 0.1) | accuracy loss | verdict |
|---|---|---|---|
| **1. Density through a low-rank factor** (`PHYS_X_LOWRANK=1e-12`) | build ~1.33x, forces' grid electrostatics 1.45x, xc 1.45x; one-electron unchanged | Idempotent density: E_J 1.4e-14 rel, E_xc 1.8e-15 rel, forces <= 1.4e-14. Real SCF (purified D): energy -4.1e-13 Ha, force test 6e-15 | **Worth adopting.** Real gain, no accuracy cost; needs a choice of how the factor is made |
| **2. Boys with reciprocal constants** (`PHYS_X_BOYSRECIP`) | none: nuclear 97/101 -> 102/103 s, one-electron 153/154 -> 169/159 s | Function worst 5.86e-15 vs 6.01e-15 (63M values); V <= 2.3e-14 (4e-16 of max); tr V D 1.5e-15 rel; forces <= 2.9e-15 | **Not worth it.** No accuracy cost, but no gain either: 1.3x in isolation is hidden inside the integrals |
| **3. Screening the forces' density product** (`PHYS_X_FORCESKIP`) | grid electrostatics: 1e-8 within noise; 1e-6 6-13%; 1e-4 16-21% | max force change about skip/10: 8.5e-10 at 1e-8, 1.15e-7 at 1e-6 (4.8e-8 idempotent), 3.1e-5 at 1e-4; net force unchanged | **Not worth it.** At accuracies the tests accept (1e-6 or tighter) it saves about the run-to-run noise |

## Option 1 in more detail

- **On the box.** On an exactly idempotent density (40 occupied of 1096), every printed and full-precision quantity
  agrees to rounding.
- **On a real SCF.** One water was solved in a 9 bohr box by the linear solver, whose D comes from SP2
  purification. The spectrum has a 13-order gap: smallest kept 0.30, largest dropped 2.6e-14.
  - At any tolerance from 1e-12 to 1e-6 the energy moves by 4.1e-13 Ha, with the same step count and the same
    dipole.
  - The analytic force in `the_force_in_a_box_is_the_slope_of_its_energy` moves by 6e-15.
  - 1e-14 is too tight: it keeps noise eigenvalues of about 1e-14. Across the solve the noise reaches 5.5e-13 of the
    largest eigenvalue, so 1e-12 clears it by less than 2x. **Use 1e-10 to 1e-8.**
- **What adopting it needs from the owner.**
  - The linear solver never forms orbitals, so a factor has to be made from D. The patch uses a full `eigh`, which
    costs n^3. That is about 1 s at n = 1096, but it grows cubically, against a solver built to avoid that.
  - Alternatives:
    - `linalg::pivoted_cholesky`: cost n r^2, positive semidefinite D only. Purification noise can make an
      eigenvalue about -1e-14, which pivoting would drop.
    - The solver's own purification producing the factor.
  - The tolerance is a new setting, and that is the owner's call. The measurements say 1e-10 to 1e-8
    is safe here.
- **The gain is smaller than the 25x cut in arithmetic,** because the product was 20-50% of each stage. After it,
  what remains of build is Short/Harmonics and the basis values; of xc, the basis values and `batch_matrix`; of the
  forces, the short-potential gradient and the partition gradient.

## Option 2 in more detail

- **Function.** Over T from 0 to 120 in steps of 0.001 and orders 0 to 31 (63 million values), against the series:
  - reciprocals: worst 5.862e-15, mean 6.08e-16;
  - divisions (current): worst 6.005e-15, mean 5.58e-16.

  `tests/boys.rs` passes either way with the same printed bounds. The table path takes 37.9 ns against 49.4 ns per
  call in isolation.
- **Nuclear matrix.** 1,075,673 of 1,201,216 elements change, each by at most 2.3e-14 (4e-16 of the largest).
  tr V D moves 1.4e-13 (1.5e-15 relative). Forces move at most 2.9e-15. Each binary reproduces itself bit for bit.
- **Time.** Two alternated pairs show no gain, and if anything a loss.
- **Full suite with the switch on:** 641 passed. The only failures are five of the six known ones;
  frames_stay_within_budget passed.
- **Slow gradient tests:** unchanged.
  - Electrostatic gradient: worst 9.60e-8, net 3.20e-14 against 3.38e-14.
  - Hybrid one-electron gradient: 2.22e-9.

## Option 3 in more detail

The child's report and the table are in `forces-skip.md`.
- Timing noise is about 5%, from two unscreened runs at 345 s and 328 s.
- The density product is a minority of the forces' grid electrostatics, so even dropping two thirds of it (skip
  1e-4) saves only 16-21%. That costs force errors up to 3.1e-5, 7x worse than the analytic force agrees with energy
  differences.
- At 1e-6 the error, 1.15e-7, sits at the edge of the gradient tests' 1e-7 tolerance, for a saving about the size of
  the noise.
- The one-electron half is untouched, as expected.

## Follow-up: how option 1's factor is made (`lowrank-cholesky.md`)

Pivoted Cholesky and the eigensolve give the same accuracy:
- real solve: energy +7.1e-14 against -4.1e-13 Ha;
- force test: the analytic force moves by 4e-14;
- 8 waters: forces within 6e-15 against 1.4e-14.

Their cost grows differently. Cholesky takes 0.004 s at 8 waters and 1.5 s at 64 waters. The engine's eigensolve
takes 5.5 s, 86 s and 18 min at 8, 16 and 32 waters, and about 5 h at 64. **If option 1 is adopted: pivoted
Cholesky, with the cutoff 1e-10 to 1e-8.**

## Adopting option 1: built, but left off, and why (2026-12-21)

The owner said to adopt option 1 with pivoted Cholesky and an appropriate default cutoff.

**What was built.**
- `linalg::DensityFactor`: a pivoted-Cholesky factor over every row.
- It is used by `poisson::density_on`, xc (`exchange_correlation_factored`) and the box forces.
- The setting is `linear::Settings::density_cutoff`, also `PoissonSpec::density_cutoff`.
- A batch uses the factor only where it is thinner than half the batch. The factorisation gives up at n/4 columns.
- The checkpoint key is unchanged unless the setting differs from its default.

**What the full suite found, with the default at 1e-10.** Two `tests/linear.rs` tests failed:
- the xc build no longer matched the reference to the bit (expected: the factor changes rounding);
- **a linear solve of water in the engine's own basis no longer converged.**

**Measured on that water** (214 functions; overlap's smallest eigenvalue 3e-9):

| | energy | off the dense solver |
|---|---|---|
| dense solver (orbitals) | -76.387486007 | |
| linear, no factor | -76.387487649 | 1.6e-6 |
| linear, factor 1e-8 | -76.387488440 | 2.4e-6 |
| linear, factor 1e-10 | does not converge in 60 steps | 5.4e-6 |

- The purified D's noise eigenvalues reach 5e-8 of the largest, in both signs (most negative -1.5e-6), against
  5.5e-13 on the well-conditioned 33-function test basis.
- D is then not semidefinite, so the cutoff's guarantee fails: the factor's true error was up to 5e-5 whatever the
  cutoff.
- The earlier option tests missed this. One used that small basis; the other used a density made exactly
  idempotent.

**Decision taken:** the default is **off** (`DENSITY_CUTOFF = 0`), so every result is exactly as before. The full
suite then fails only the six known tests. The setting is there to turn on.

**Open for the owner:** whether to turn it on, and on what condition. One possibility is a gate on the basis's
conditioning, such as the linear solver's own `Z^T S Z` check. The 8-water cut-0.1 basis (smallest eigenvalue 5.2e-8)
was not measured with a purified density.

## The factor runs for well-conditioned bases, by its own check (2026-12-21, later)

The owner decided the factor should switch on for well-conditioned bases. The overlap's smallest eigenvalue cannot
decide that: the one-water basis that broke has 3e-9, and the 8-water cut-0.05 basis, with 3.8e-9, passes the
solver's own gate. So `DensityFactor::of` measures `max |D - L L^T|` and stands aside unless it is within the
cutoff's promise. The default cutoff is 1e-10. The dense solver's build (`exchange_correlation_screened`) never uses
the factor.

| water, one molecule | gate | energy, factor on less off |
|---|---|---|
| 33-function test basis, 9 bohr box | used 20 of 20 | 7e-14 |
| engine basis, uncut (214) | rejected 8 of 9 | 2e-15 |
| engine basis, cut 0.05 (165) | **rejected 18 of 18** | same to 12 decimals |
| engine basis, cut 0.1 (137) | **rejected 17 of 17** | same to 12 decimals |

**So the factor is safe, and does nothing yet for the bases in use.** At cut 0.1 the remainder was 2e-10 to 1e-7 of
D's largest diagonal, at 0.05 1e-8 to 5e-6, against 1e-10 allowed. The noise comes from purification, amplified
where the basis is nearly dependent. The speeds measured for option 1 (1.33-1.45x) were on a density made exactly
idempotent, so they do not apply to a real solve at these cuts.
