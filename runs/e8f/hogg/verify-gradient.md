# Verifying fbdfe370e: the box's one-electron gradient

Commit checked: `fbdfe370e6e8d20e62cd9d598b7c945f1f5f2e8e` (`git rev-parse HEAD` confirmed).
This commit changed `one_electron_gradient_in` (`src/electrons/linear/box_coulomb.rs`) to
evaluate each shell pair once and get b's centre by translational invariance. It also put
the nucleus tables of `one_electron_pair_gradient` (`src/electrons/integrals.rs`) in one flat buffer.

Container: 4 cores, run on 2026-12-20. I ran each slow test alone with
`cargo test --test box_coulomb -- --ignored --nocapture --exact <name>`.

## Slow tests (`tests/box_coulomb.rs`, ignored)

| test | worst | net | before | result | time |
|---|---|---|---|---|---|
| the_box_electrostatic_gradient_is_its_derivative | 9.64e-8 | 2.89e-14 | 9.65e-8 | pass | 247 s |
| the_box_electrostatic_gradient_with_narrower_nuclei_is_its_derivative | 9.54e-8 | 2.49e-14 | 9.5e-8 to 9.7e-8 | pass | 234 s |
| the_hybrid_one_electron_gradient_is_its_derivative | 2.22e-9 | 6.57e-14 | 2.16e-9 | pass | 782 s |
| the_force_in_a_box_is_the_slope_of_its_energy | off 4.15e-6 | 8.99e-14 | — | pass | 464 s |

The force test's full output line was: energy -74.5192303338; hydrogen 1 along y: analytic
-0.01518002, differences -0.01518418, off 4.15e-6; net 8.99e-14.

The hybrid test's worst moved from 2.16e-9 to 2.22e-9, up 3%. This is still well inside
the test's tolerance, and every component listed agrees with its finite difference to four
significant figures. A change in the order of summation can move a value by this much;
I did not probe the cause.

## Full suite (`cargo test --no-fail-fast`, 1971 s)

636 passed, 6 failed, 13 ignored, across 119 test binaries. The six failures are exactly the
six already known:

- frames_stay_within_budget (`tests/budget.rs`)
- boiling_points_are_right_to_about_a_quarter (`tests/chem.rs`)
- a_branch_lands_on_the_next_tree (`tests/fragments.rs`)
- rain_on_a_basin_stands_as_a_lake (`tests/lake.rs`)
- zz_scan
- zz_wallcheck

There were no other failures.
