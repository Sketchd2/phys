# Verifying Stratmann's screening in the box partition (ebb2776)

Commit ebb2776 makes `periodic::share` and `share_gradient` return exactly one
(gradient zero) for a point inside its own atom's Stratmann cell. This checks
that it is bit-identical in the outputs `box_cost` prints, and times it.

- old: 42c6589 (built in a worktree at /tmp/old). Between 42c6589 and ebb2776
  the only changes under `src/`, `tests/` and `examples/` are
  `src/electrons/grid.rs` (`STRATMANN_A` made public) and
  `src/electrons/linear/periodic.rs`.
- new: ebb2776 (`git rev-parse HEAD` = ebb277679ee91e9ae7b254bf4db66402c57fc8fd).
- Command: `CUT=0.1 <binary> 2 engine 100 grid,new,forces`, which is 8 waters,
  the engine basis (1096 functions) and 4 cores. The runs went old, new, old, new,
  one at a time with nothing else running. Logs are in `verify-screening/`.

## Timing (s)

| run   | grid   | new    | forces: one-electron | forces: grid electrostatics |
|-------|--------|--------|----------------------|-----------------------------|
| old-1 | 255.80 | 268.05 | 251.43 | 739.43 |
| new-1 |  69.96 |  82.72 | 252.74 | 738.00 |
| old-2 | 256.95 | 270.64 | 252.61 | 758.78 |
| new-2 |  71.04 |  80.80 | 256.41 | 741.36 |
| **old mean** | 256.38 | 269.35 | 252.02 | 749.11 |
| **new mean** |  70.50 |  81.76 | 254.58 | 739.68 |
| **speed-up** | **3.64x** | **3.29x** | 0.99x | 1.01x |

The grid partition goes from 256 s to 70 s. `new` contains the same grid build,
so it drops by the same 186 s. Neither half of `forces` changed beyond noise:
the gradient of the partition is not where the forces spend their time.

## Results: identical

In all four logs, the `new` and `forces` lines are character-for-character the
same once the times and peak memory are removed (md5 9b3b03aa… for each):

```text
grid:   521077 points
new:    points (914299, 521077, 3021)
forces: net 3.61e-13, first atom -1.515618 -0.126713 -0.909289
```

This agrees to the printed precision, not to every bit. The commit's own
checksum of the weights and raw shares (fe14c1dc7a434ef3) is the bit-level
check, and this verification did not re-run it.

## Tests (new code)

`cargo test --test periodic --test box_coulomb --test box_vdw --test linear`:
all pass. periodic 9, box_coulomb 3 (10 ignored), box_vdw 5, linear 17.

The two ignored derivative tests (`--ignored`), both pass:

| test | worst, before | worst, now |
|------|---------------|------------|
| the_box_exchange_correlation_gradient_is_its_derivative | 1.45e-9 | 1.45e-9 (net 2.83e-15) |
| the_box_electrostatic_gradient_is_its_derivative | 9.64e-8 | 9.64e-8 (net 2.89e-14) |

Logs are in `verify-screening/tests.log` and `verify-screening/tests-ignored.log`.
No container restart interrupted any run.
