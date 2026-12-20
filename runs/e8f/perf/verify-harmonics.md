# Verifying f8bb6f9: harmonics' azimuth by recurrence, no allocation in Short::at

New is f8bb6f9f2d28e89e79c210be2ccb11bb71733e58 (HEAD confirmed); old is its
parent ebb277679ee91e9ae7b254bf4db66402c57fc8fd, built in a worktree at /tmp/old
with the same release profile (thin LTO, codegen-units 1). `git diff ebb2776 f8bb6f9`
touches only `src/electrons/linear/poisson.rs` and `box_coulomb.rs`.

Command: `CUT=0.1 <binary> 2 engine 100 grid,new,build,forces` (8 waters, 1096
functions, 4 cores), run one at a time in the order old, new, old, new. Logs are in
`verify-harmonics/`. No run was killed by a container restart.

## Timing (s)

| run   | grid (control) | new    | build  | forces: one-electron (control) | forces: grid electrostatics |
|-------|---------------:|-------:|-------:|-------------------------------:|----------------------------:|
| old-1 | 77.83          | 96.59  | 162.66 | 284.62                         | 894.49                      |
| new-1 | 85.13          | 108.06 | 194.91 | 331.43                         | 863.69                      |
| old-2 | 76.99          | 92.35  | 170.61 | 298.42                         | 934.81                      |
| new-2 | 86.97          | 97.19  | 175.03 | 314.04                         | 763.66                      |
| old mean | 77.41       | 94.47  | 166.64 | 291.52                         | 914.65                      |
| new mean | 86.05       | 102.63 | 184.97 | 322.74                         | 813.68                      |
| speed-up old/new | 0.90 | 0.92 | 0.90  | 0.90                           | **1.12**                    |

**Read these with a confound.** Two stages that f8bb6f9 does not touch, `periodic::grid`
and the one-electron forces, ran **10–11% slower in both new runs** (grid 85.1 and 87.0
against 77.8 and 77.0). Nothing else was running in the container: `ps` showed only
box_cost at about 380% CPU. The machine is noisy run to run, but this gap held in both
pairs. I did not find its cause. It could be code layout in the new binary, or the host,
and four runs cannot separate the two.

- **Raw on the means:** grid electrostatics in the forces is **1.12x** faster (914.7 →
  813.7 s). build is **0.90x**, so not faster; `new` is 0.92x.
- **Against the untouched stages (÷ 0.90):** grid electrostatics about 1.25x, build about
  1.00x, `new` about 1.02x.
- So the change speeds up the forces' grid electrostatics. **For build, these runs show
  no measurable speed-up**, against the commit message's estimate that these two calls
  were about a quarter of `BoxCoulomb::build`. The one forces gain that stands out of the
  noise is new-2's 763.7 s; new-1's 863.7 s is within the old runs' spread.

## Values, old against new

| quantity | old (both runs) | new (both runs) |
|---|---|---|
| build E_J | 13.781249 | 13.781249 |
| forces first atom | -1.515618 -0.126713 -0.909289 | -1.515618 -0.126713 -0.909289 |
| forces net | 3.61e-13 | 3.60e-13 |

Every printed digit matches, apart from the third significant figure of the net force,
which is a sum that ought to be zero and sits at the 1e-13 rounding floor. The example
prints six decimals, so these numbers show only that the change in E_J and in each force
component is under 5e-7 (relative to E_J, under 4e-8). Measuring the change more finely
would mean changing the example's printing; this run was told not to. Each binary also
gave the same values in both of its runs.

## Tests (new)

`cargo test --test linear --test box_coulomb --test box_vdw --test periodic --test electrons`:
all pass. linear 17, box_coulomb 3 (10 ignored), box_vdw 5, periodic 9, electrons 25
(`tests.log`).

The two ignored tests, run explicitly, both pass (`tests-ignored.log`):

- `the_box_electrostatic_gradient_is_its_derivative`: **worst 9.64e-8** (9.64e-8 before),
  net 3.60e-14; atom 0 axis 2 analytic -4.3048516094 against differences -4.3048516520;
  atom 1 axis 1 1.9844892559 / 1.9844893523; atom 2 axis 0 0.3601535703 / 0.3601535649.
  Energies: attraction -114.2600841981, Coulomb 21.3597463650, repulsion -6.3694350318,
  total -99.2697728649.
- `a_lattice_vector_changes_nothing_in_the_electrostatics`: moved by a lattice vector
  2.842e-14.
