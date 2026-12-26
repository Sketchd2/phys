# Dispersion in the box: what a visit costs, and what of it was needed (2026-12-26)

**A visit's sums on the card go from about 5.7e11 pairs of points to 3.3e10, 17 times fewer.** On the PC that should be
1 to 2 s where they are most of 22: an estimate from the count, not a timing. Two parts of this are on; the larger one is
**off until the owner says so** (`FAR=1`), because it moves the energy of eight waters by 7e-6 Ha.

**First, though: every box the PC has solved with dispersion is wrong by the card's summing**, w37 by 4.6e-4 Ha and up to 3e-5
Ha/bohr. The error grows with density, so it acts as a pressure, about 80 bar in liquid water by an estimate. It is mended here, on by default;
the stored boxes are not, and any job still running from commit e02da56 (`012` and `013` name it) makes more. See the next section.

## The boxes already solved

w37 solved from the start here, on the processor in double precision, against the PC's stored result:

| w37 | PC | here, `FAR=1` |
|---|---|---|
| energy, Ha | -614.921471 | -614.921932 (4.6e-4 lower) |
| sum of the forces, Ha/bohr (should be 0) | 2.2e-4, 1.4e-4, 1.0e-4 | 1e-10 |
| largest force difference, Ha/bohr | | 3.1e-5 (1.6 meV/A) |

`FAR=1` accounts for +7e-6 of that. The rest is the old shader's running sum in single precision, whose compensation the shader's
compiler removes. The old sum's terms were added up here three ways on the PC's own grid (every 16th row, double sum only):

| (20, 10) | energy, plain single precision less double | sum of the forces, the same | sum of the forces on the PC |
|---|---|---|---|
| w11, 0.17 g/cm3 | +0.8e-4 Ha | 3.4e-5, 3.9e-5, 2.9e-5 | 2.5e-5, 2.8e-5, 2.7e-5 |
| w37, 0.95 | +4.9e-4 | 2.5e-4, 1.6e-4, 1.3e-4 | 2.2e-4, 1.4e-4, 1.0e-4 |
| w27, 1.13 | +5.8e-4 | 2.9e-4, 1.9e-4, 1.4e-4 | 2.7e-4, 1.8e-4, 1.3e-4 |

With the compensation kept it is under 1e-9 in each. On (16, 8) this predicts +3.1e-4 for the old shader, and running it gave +3.0e-4. All 50
boxes in `hundred/results/boxes` have the net force (median 2.2e-4, always the same way: the images are summed in one
order); the sets without the box's sum on the card have none above 2e-9.

What it comes to: 0.03 kJ/mol a water at 0.17 g/cm3, 0.15 at 0.95, 0.19 at 1.13, always too high. An error that goes as the density
`n` times a constant is a pressure of `n` times itself: 6e-5 Ha a water in 212 bohr^3 is about **80 bar too much**. Estimated, not
simulated. A network learns this, since it is the same in every box of a density.

**For the owner:** solve the dispersion boxes again with the new shader, or correct them. Only w37's energy was solved again here;
the others' correction would need a visit each with their density, which was not stored. Boxes from both shaders must not be mixed.

## Before and after

Eight waters, w37 (0.954 g/cm3), the solver's grid (20, 10): 68,040 points kept. Four threads here, no other program running,
unless it says otherwise. The software renderer cannot hold the old sum's columns at this size (176 MB; now 15), so the
card's work is counted in pairs.

| a visit | before | now, as it comes | with `FAR=1` |
|---|---|---|---|
| double sum, pairs on the card | 4.6e11 (scaled) | the same | **1.7e10** |
| kink's sums, pairs on the card | 1.1e11 (scaled) | **1.6e10** | 1.6e10 |
| far parts, on the processor | | 0.5 s | 1.5 s |
| density on the grid | 1.1 s | 1.1 | 1.1 |
| matrix from the potential | 2.9 s | 2.9 | 2.9 |
| listing, sending, reading back, the tail | under 0.5 s | | |
| *card on the PC, estimated* | *15 to 18 s* | *12 to 15* | *about 1* |

"Scaled" is from (12, 6) and (16, 8), where both were counted, by the square of the points.
With `CpuRows` and no card, on the (12, 6) grid: a visit 44.6 s before, 5.9 with `FAR=1`. On the software renderer, (16, 8): 381 s before, 134 as
it comes. w37 from the start with `FAR=1` and no card: 1,088 s with its forces, on four threads that were not always alone.

So the answer to "how do the 22 s divide": **not transfers, not the processor's preparation; pairs.** One queue in flight
or a single readback would have saved nothing worth having. `PHYS_PROFILE=1` prints each part, on the card too, so the
next box on the PC says it in seconds.

## What was done

1. **Near and far apart** (`linear/vdw_far.rs`). The kernel is cut by a smooth step from 1 to 8 bohr. The near part is
   summed as before. The far part is smooth: interpolated in ln q (60 nodes, of which some 25 combinations matter) and
   summed over the reciprocal lattice to 6 per bohr, from a mesh the points are spread on. It is Roman-Perez and
   Soler's factoring, but the part they have to soften stays exact.
2. **The same for the sums that take the kink off**, a fifth of the card's pairs, unnoticed: one thin point makes its
   whole block of 256 rows reach 30 bohr. Always on: the same to 3e-10 Ha.
3. **The card's sums keep their small terms.** A row added millions of terms to one running number, and most were under
   half its last digit. Kahan's compensation was there for that, and the shader's compiler removes it. Now a block is summed
   alone, then 64 blocks.

| the card against `CpuRows` | before | now | now, `FAR=1` |
|---|---|---|---|
| one water, energy, relative (`gpu/tests/rows.rs`) | 4.4e-5 | 3.3e-9 | |
| eight waters, (12, 6), energy, Ha | 1.6e-4 | 5.5e-8 | 7.8e-9 |
| the same, largest matrix element, Ha | 3.6e-5 | 2.1e-8 | 3.8e-9 |
| the same, largest force off, Ha/bohr | 2.0e-5 | 1.3e-7 | 1.4e-7 |

The 4.4e-5 is what was measured on the RTX 2060 too. The fault grows with the grid: +1.6e-4 Ha on (12, 6), +3.0e-4 on (16, 8), +4.9e-4 on the
solver's (20, 10). The new shader's does not: on (16, 8), as it comes, 1.7e-7 Ha; on (20, 10) with `FAR=1`, 2.4e-8 Ha, matrix 1.7e-9 Ha, forces
4.3e-8 Ha/bohr. The columns "now" are against the same sum in double precision, all on the software renderer. As it comes on (20, 10) it was
not run: the columns do not fit there.

So on the card the default does change an answer by more than the brief's 1e-8 Ha: by the old error, towards the processor's.

## How `FAR=1` compares

Against every pair summed in double precision by the code before:

| w37, grid (20, 10) | |
|---|---|
| energy | +7.2e-6 Ha (0.638779 against 0.638772) |
| largest force off | 1.4e-6 Ha/bohr (0.07 meV/A), of 1.1e-2 |

The three boxes on the (12, 6) grid, the same comparison:

| | energy, Ha | largest force off, Ha/bohr |
|---|---|---|
| w11, 0.17 g/cm3 | +5.8e-7 | 5.9e-8 |
| w37, 0.95 | +6.4e-6 | 1.8e-6 |
| w27, 1.13 | +7.3e-6 | 1.0e-6 |

It is not error of the new sum, which is converged to 1.4e-9 Ha and 5e-9 in the matrix (nodes, waves and mesh, w37).
It is where the old one departs from its own kernel:

- **6.5e-6 Ha: the table's edge.** Past `q r = 64` the old sum holds the kernel at its edge value where it should go on falling
  as the fourth power, and then jumps. The new one carries it on (`KernelTable::beyond`).
- **4e-7: the stored table's roughness**, which pairs follow and waves smooth. With a table twice as fine the slopes'
  difference falls fivefold (`tests/box_vdw.rs`).
- **1 to 2e-7: the cutoff**, below.

The new potential is the better derivative of its energy: 3e-11 off in the matrix test against 1.3e-9.

## The cutoff of 30 bohr

With `FAR=1` the cutoff costs nothing, so there is no need to shorten it: it is 60. Against 100, grid (12, 6):

| energy, Ha / largest force, Ha/bohr | 20 | 30 | 60 |
|---|---|---|---|
| w11, 0.17 g/cm3 | 1.3e-6 / 1.0e-7 | 7e-8 / 2.0e-8 | 9e-9 / 8e-10 |
| w37, 0.95 | 5.7e-7 / 3.7e-7 | 2.0e-7 / 8.4e-8 | 6e-9 / 1.4e-9 |
| w27, 1.13 | 5.4e-7 / 2.4e-7 | 8e-8 / 2.1e-8 | 2e-9 / 7e-10 |

If the owner would rather keep the old sum, 20 bohr costs it at most 1.3e-6 Ha and 4e-7 Ha/bohr for some 3 times less.

## For the owner: `FAR=1`

**Turn `FAR=1` on?** I would. It is worth about 15 s of each visit and of the forces, a minute of a box's 825 s, and more at
27 waters (the pairs grow with the square of the points as before, but from 27 times fewer). It moves energies by up to 7e-6 Ha a box, more
in a dense one than a thin one, and towards the kernel as derived. Boxes solved both ways should not be mixed in one set without a
thought: 7e-6 Ha is 0.008 meV an atom, far under what the networks see.

## What did not help, or was not done

- Computing a table's cell more carefully in single precision: no change. The fault was the summing.
- Holding the table's edge exactly, with the far part as it is: thin points (`q` of 0.27) see the edge to 30 bohr, so nothing
  is saved.
- A different interpolation for the kink: `psi` itself errs by the density squared, 1e5 in a core. `q^6 psi` does not.
- Summing only what changed since the last visit: not tried. With the pairs gone there is little left to save.
- **What is left of a visit is the density and the matrix**, 4 s of 5.5 here. They are `xc.rs`'s, another session's.
- Not measured: anything on the PC, and 27 waters. The old sum in double precision was run on the full (20, 10) grid for w37 only
  (24 minutes here); w27 and w11 were compared on (12, 6).

## Also touched

`src/bin/jobs.rs` (`FAR` among a job's settings), `examples/surface_box.rs` (reads it), `examples/pair_partners.rs`,
`examples/box_vdw.rs` and `tests/vdw.rs` (a new argument). New: `examples/dispersion_time.rs` and `gpu/examples/dispersion_on_card.rs`, which time a visit or
the forces from a stored density.

## To time it on the PC

The program that runs jobs there must be built again first, or it refuses the setting `FAR`. Then a job as `011-boxes-second.job`, with this branch's
commit, `env PHYS_PROFILE 1`, `env FAR 1` and `arg w37`. It should also give -614.921932 Ha.
