# Verify 31857ea (correctness)

Commit under test `31857ea379c0b92a0ec4c4bc01aa50ee2f14bae1`. Since the last
fully tested commit e196b940: 948f513bc (image ranges as arrays), c49a7fc2f (the
one-electron gradient's per-nucleus pull in one pass), 2ab80b929 (basis values,
coordinate powers once per shell), 31857ea37 (potential matrix from one triangle
of each symmetric block). One container, 4 cores. Logs in `verify-31857ea/`.

## 1. `cargo test`

**641 passed, 5 failed, 13 ignored.** All five failures are on the known list:

- `chem::boiling_points_are_right_to_about_a_quarter` — worst boiling-point error 25%
- `fragments::a_branch_lands_on_the_next_tree` — 24 limbs fell through, 6123.59 kg kept
- `lake::rain_on_a_basin_stands_as_a_lake` — 8.5786 -> 25.8142 kg
- `zz_scan::scan` — env var not present
- `zz_wallcheck::wallcheck` — env var not present

`frames_stay_within_budget` (the sixth known failure) **passed** on this run.
No other failure.

## 3. `cargo check --target wasm32-unknown-unknown --lib`

Clean (5 warnings, no errors). The target was not installed in this container;
`rustup target add wasm32-unknown-unknown` first.

## 2. Ignored box_coulomb tests

`cargo test --test box_coulomb -- --ignored --nocapture --test-threads=1`:
**10 passed, 0 failed**, 471.1 s.

| test | result | printed | at e196b940 |
|---|---|---|---|
| a_lattice_vector_changes_nothing_in_the_electrostatics | pass | moved by a lattice vector 2.842e-14; total -99.2697728649 | |
| a_water_in_a_large_box_is_the_cluster_less_its_dipole_lattice_energy | pass | box - cluster -6.131e-4, dipole lattice -6.201e-4, left 7.037e-6 | |
| a_water_solved_in_two_large_boxes_agrees_less_its_dipole_lattice_energy | pass | edge 30 less lattice -74.5193094416, edge 40 -74.5193105427 (differ 1.10e-9) | |
| the_box_electrostatic_gradient_is_its_derivative | pass | worst 9.60e-8, net 3.38e-14 | 9.60e-8, 3.38e-14 |
| the_box_electrostatic_gradient_with_narrower_nuclei_is_its_derivative | pass | worst 9.51e-8, net 1.78e-14 | 9.51e-8, 1.78e-14 |
| the_box_electrostatics_do_not_depend_on_the_nuclei_width | pass | total -99.2697719386 (lattice-vector run -99.2697728649) | |
| the_box_electrostatics_do_not_depend_on_the_split | pass | total -99.2697717669 | |
| the_box_exchange_correlation_gradient_is_its_derivative | pass | worst 1.45e-9, net 2.83e-15 | |
| the_force_in_a_box_is_the_slope_of_its_energy | pass | energy -74.5192303338; H1 along y analytic -0.01518001, differences -0.01518418, off 4.16e-6; net 8.59e-14 | same energy and off; net 9.06e-14 |
| the_hybrid_one_electron_gradient_is_its_derivative | pass | worst 2.22e-9, net 6.57e-14; hybrid's change -2.057e-5 | 2.22e-9, 6.57e-14, -2.057e-5 |

Every number the earlier verifications recorded is unchanged to the printed
digits except the force test's net, 9.06e-14 -> 8.59e-14, which is a sum of
forces at rounding level and is what 31857ea's rounding-level change would move.
(The "at e196b940" column is from `runs/e8f/hogg/verify-hermite-seeds.md` and
`verify-shortgrad.md`; blank where neither recorded the number.)

## Outcome

No new failure. Suite as known (5 of the 6 known failures; `frames_stay_within_budget`
passed), all ten ignored box_coulomb tests pass, wasm check clean.
