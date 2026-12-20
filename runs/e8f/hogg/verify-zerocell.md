# Verify: a zeroed cell function found before its product

Commit under test `b3ae0c47be4b2e3035943a954e31cec8048e3cba` ("Box partition: a cell
function zeroed by a nearer atom found before its product",
`src/electrons/linear/periodic.rs`). Old is its parent, `bbfa6d83c97863da7554220887d6487d22245bcc`.
Everything ran on one 4-core container with nothing else running. The logs are in
`verify-zerocell/`.

## Tests on the new commit

Both runs used the repo's test profile (optimised, overflow checks and debug assertions on).
The full output is in `verify-zerocell/tests.log`.

- `cargo test --test periodic`: **9 passed**, 0 failed (7.93 s).
- `cargo test --test box_coulomb -- --ignored ...`: **3 passed**, 0 failed (95.67 s).

| test | worst | net |
|---|---|---|
| `the_box_electrostatic_gradient_is_its_derivative` | 9.60e-8 | 3.38e-14 |
| `the_box_electrostatic_gradient_with_narrower_nuclei_is_its_derivative` | 9.51e-8 | 1.78e-14 |
| `the_hybrid_one_electron_gradient_is_its_derivative` | 2.22e-9 | 6.57e-14 |

`the_hybrid_one_electron_gradient_is_its_derivative` printed "the hybrid's change in the
energy -2.057e-5".

## Timing

Command: `CUT=0.1 box_cost 2 engine 100 grid,new,forces`. That is 8 waters, 1096 functions,
the engine basis with exponents below 0.1 cut, and 4 cores. Each commit was built with
`cargo build --release --example box_cost` in its own worktree and target directory. The
runs alternated old, new, old, new. Two full pairs finished, and no run was killed.

| run | grid s | new s | forces one-electron s | forces grid electrostatics s | log |
|---|---|---|---|---|---|
| old 1 | 71.10 | 86.02 | 275.88 | 573.61 | `1-old.log` |
| new 1 | 19.46 | 36.05 | 283.89 | 449.50 | `1-new.log` |
| old 2 | 73.76 | 85.78 | 264.61 | 549.21 | `2-old.log` |
| new 2 | 19.22 | 31.46 | 262.69 | 402.20 | `2-new.log` |
| **mean old** | 72.43 | 85.90 | 270.25 | 561.41 | |
| **mean new** | 19.34 | 33.76 | 273.29 | 425.85 | |
| **new/old** | **0.267** | **0.393** | **1.011** | **0.759** | |

One-electron forces do not go through the partition, and they come out level (1.011, inside
the ±4% scatter between runs). The grid electrostatic forces drop by a quarter, but they vary
by ±6% between runs of the same commit, so 0.76 is accurate to a few hundredths.

## Results are identical

All four runs print the same values:

- Grid points: `521077`. `new`'s point triple is `(914299, 521077, 3021)`.
- Forces' net: `3.46e-13`.
- First atom's force: `-1.515618 -0.126713 -0.909289`.

Peak memory is unchanged: grid 0.096–0.097 GB, new 0.947–0.949 GB, forces 1.028–1.031 GB.
These are printed values, and they agree to the precision `box_cost` prints. That is
consistent with the commit's own hash check on the smaller case, which found the weights and
gradient bit-identical.
