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

(in progress)
