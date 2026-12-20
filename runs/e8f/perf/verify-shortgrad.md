# Verify 957afcb: the short potentials' gradient analytically

Commit 957afcb replaced the central-difference gradient of the box's short-range
potentials (`BoxCoulomb::gradient`, the forces' grid electrostatics) with an
analytic one: `Harmonics::at_with_gradient` (poisson.rs) and `Short::gradient`
(box_coulomb.rs). Measured on its own, against its parent f8bb6f9 (the
harmonics recurrence; ebb2776's screening is in both).

- new: 957afcb1c69a2ac812b8eba08ffd88e2b69ea139, `/tmp/new_box_cost`
- old: f8bb6f9f2d28e89e79c210be2ccb11bb71733e58, worktree `/tmp/old`
- 4 cores, one run at a time, alternating old, new, old, new; none killed.
- Command: `CUT=0.1 <binary> 2 engine 100 grid,new,forces` (8 waters, 1096 functions).

**One change outside the commits, to both binaries alike:** the `forces:` line of
`examples/box_cost.rs` printed the first atom to 6 decimals and the net to
3 significant figures, which cannot show a 1e-9 agreement. For these runs both
checkouts printed `{:.15e}` and `{:.6e}` instead. Print format only; the edit was
reverted afterwards and is not committed in either tree.

## Timing (`forces:` line)

| run   | one-electron | grid electrostatics |
|-------|-------------:|--------------------:|
| old-1 | 306.81 s | 837.25 s |
| new-1 | 309.53 s | 697.95 s |
| old-2 | 313.18 s | 858.22 s |
| new-2 | 321.71 s | 696.15 s |
| mean old | 310.00 s | 847.74 s |
| mean new | 315.62 s | 697.05 s |

Grid electrostatics: **1.216x** faster on the means (847.7 -> 697.1 s, -150.7 s).
The one-electron half is untouched by the commit; its 1.8% drift is noise
(new-2 alone is 321.7).

## Values

Both binaries are deterministic: each repeat printed identical digits.

| | x | y | z |
|---|---|---|---|
| old first atom | -1.515618124576305 | -1.267129757614006e-1 | -9.092888734448198e-1 |
| new first atom | -1.515618124610428 | -1.267129757802281e-1 | -9.092888738207842e-1 |
| new - old | -3.41e-11 | -1.88e-11 | -3.76e-10 |

Net: old 3.599343e-13, new 3.456124e-13.

Largest difference 3.8e-10, inside the ~1e-9 expected of central differences
at step 1e-6.

## Tests (at 957afcb)

- `cargo test --lib box_coulomb::tests`: 2 passed (the two new unit tests).
- `cargo test --test box_coulomb --test linear --test periodic --test box_vdw`:
  box_coulomb 3 passed / 10 ignored, box_vdw 5, linear 17, periodic 9 passed; 0 failed.
- Ignored, run one by one:

| test | before | now |
|---|---:|---:|
| the_box_electrostatic_gradient_is_its_derivative | 9.64e-8 | worst 9.60e-8, net 3.38e-14 |
| the_box_electrostatic_gradient_with_narrower_nuclei_is_its_derivative | 9.54e-8 | worst 9.51e-8, net 1.78e-14 |
| the_force_in_a_box_is_the_slope_of_its_energy | 4.15e-6 | off 4.16e-6, net 8.24e-14 |

All passed. Logs are in `verify-shortgrad/`.
