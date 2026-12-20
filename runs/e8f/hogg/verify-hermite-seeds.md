# Verify: Hermite seeds (b3ae0c47 → e196b940)

Old `b3ae0c47be4b2e3035943a954e31cec8048e3cba`, new `e196b94046e2403b2490df2e8585ae47c795f71b`.
Between them: 8a081230c (forces' adjoint node-major), a738f3e (NIGHT.md only),
6c4c8c584 (Harmonics, l outermost), e196b9404 (screened attraction from one
Hermite recursion on the seeds' difference). Machine: one container, 4 cores,
nothing else running during the timing. Logs in `verify-hermite-seeds-logs/`.

## 1a. `cargo test` on new

**640 passed, 5 failed, 13 ignored.** All five failures are on the known list:

- `chem::boiling_points_are_right_to_about_a_quarter`
- `fragments::a_branch_lands_on_the_next_tree`
- `lake::rain_on_a_basin_stands_as_a_lake`
- `zz_scan::scan`
- `zz_wallcheck::wallcheck`

`frames_stay_within_budget` (the sixth known failure) **passed** on this run.
No other failure.

## 1b. Ignored box_coulomb gradient tests on new

All four **pass** (192.6 s together).

| test | printed |
|---|---|
| the_box_electrostatic_gradient_is_its_derivative | worst 9.60e-8, net 3.38e-14 |
| the_box_electrostatic_gradient_with_narrower_nuclei_is_its_derivative | worst 9.51e-8, net 1.78e-14 |
| the_hybrid_one_electron_gradient_is_its_derivative | worst 2.22e-9, net 6.57e-14 (hybrid's change in the energy -2.057e-5) |
| the_force_in_a_box_is_the_slope_of_its_energy | energy -74.5192303338; H1 along y analytic -0.01518001, differences -0.01518418, off 4.16e-6; net 9.06e-14 |

## 2. Timing: `CUT=0.1 box_cost 2 engine 100 nuclear,forces`

Release builds, separate target dirs, run old, new, old, new. No run was killed.
8 waters, 1096 functions, 521077 grid points.

| run | nuclear s | forces one-electron s | grid electrostatics s | wall s |
|---|---|---|---|---|
| old-1 | 129.60 | 276.19 | 392.59 | 861 |
| new-1 | 97.62 | 207.88 | 369.30 | 731 |
| old-2 | 147.24 | 315.71 | 470.72 | 998 |
| new-2 | 114.73 | 223.77 | 392.63 | 795 |
| **mean old** | 138.42 | 295.95 | 431.65 | |
| **mean new** | 106.18 | 215.82 | 380.97 | |
| **new/old (means)** | **0.767** | **0.729** | **0.883** | |
| new/old, pair 1 | 0.753 | 0.753 | 0.941 | |
| new/old, pair 2 | 0.779 | 0.709 | 0.834 | |

Noise reference, a stage none of the three commits touches:
`periodic::grid` 21.12 / 19.40 / 21.74 / 21.01 s (old, new, old, new), and
the "new (radial 100 …)" setup 34.74 / 31.40 / 36.70 / 34.87 s (new/old 0.928).
old-2 was slow across every stage (998 s wall), so pair 2 overstates the gain
somewhat. Nuclear and one-electron move by ~25% in both pairs, well outside
that noise. Grid electrostatics moves by 6% in pair 1 and 17% in pair 2: the
direction is consistent but the size is within the run-to-run spread seen
here; 8a081230c (box_coulomb.rs) and 6c4c8c584 (poisson.rs) are the commits
that could touch that stage.

## 3. Values, old against new

Identical to every printed digit in all four runs:

| | old-1 | old-2 | new-1 | new-2 |
|---|---|---|---|---|
| tr V D | -94.418273 | -94.418273 | -94.418273 | -94.418273 |
| forces' net | 3.46e-13 | 3.46e-13 | 3.46e-13 | 3.46e-13 |
| first atom | -1.515618 -0.126713 -0.909289 | same | same | same |

No difference to report. Peak memory: old 1.498 / 1.486 GB, new 1.490 / 1.490 GB.
