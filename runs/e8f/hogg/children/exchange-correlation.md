# Exchange-correlation without dispersion's double sum (26 December)

**On the processor it is a tenth to a fifth faster; with a card nearly all of it leaves the processor.** The answers are the
same. On the owner's PC the first round made the forces nearly five times faster and the solve slower; the second round brought the solve from 322 s, all of the box's changes in, to 192. The third
takes `w37` from 167 s to 131, 98 of them the solve and 33 the forces.

Box: `surface/pilot/boxes.txt`, `train00`: eight waters, 11.75 bohr, 1,096 functions, basis cut 0.1. Machine: a container
with four threads, nothing else running. The card's code was checked for its numbers on a software card (llvmpipe).

## Before and after

`examples/xc_time.rs`, old and new run in turn, medians of five rounds (coarse grid, forces) and three (full grid):

| seconds, on the processor | before | now |
|---|---|---|
| coarse grid: density at the points and functional | 1.59 | 1.26 |
| coarse grid: the matrix | 4.36 | 3.94 |
| full grid: density and functional | 5.08 | 4.17 |
| full grid: the matrix | 14.7 | 13.3 |
| full grid: both at once (a step without a card) | 17.2 | 17.4, no change |
| the forces | 18.5 | 15.9 |

A shared machine: one binary's forces ran from 10.6 to 16.6 s, and the old one's from 15.3 to 19.1. Three times the new
code took about 11 s; the old never did, and I do not know why the new one sometimes does.

With a card, what is left on the processor (measured with an engine that answers at once with nothing):

| seconds, on the processor | before | now |
|---|---|---|
| a coarse step after the first | 1.6 (the PC's 3.2) | **0.1** |
| the first coarse step | 5.5 | functional and bookkeeping only |
| the first visit to the full grid | 23.4 | the same |
| a later visit | about 5 | the same |
| the forces | 18.5 | the points' shares of space, about 4, beside the card |

**My estimate for the PC was wrong**, and what it measured is in the second round, next.

## Second round: what the PC said, and what followed

`w37` (eight waters) on the owner's PC, an RTX 2060, vdW-DF2, before this branch and after its first round:

| seconds | before | after |
|---|---|---|
| the forces | 60 | **12.9** |
| the solve (dispersion's visits, 11 to 13 s, included) | 144 | **183, slower** |
| of it, the first coarse step | 5.8 | 11.7 |
| of it, each coarse step after | 2.9 | 3.4 |
| of it, each full visit | | some 9 more |

I had taken half of the card's double rate as reached. The products lost to the processor; only the forces, mostly
exponentials, won. So:

1. **The solve's whole densities and matrices are off a card that is slow in double.** The card's double is timed against its
   single when the forces are installed, and it is given them from a fifth up. That fifth is a rule of mine: cards are a
   half or a third, or a 16th and less, and nothing lies between. The forces stay on the card. (The third round did away with
   this rule: by chunks the card wins though its double is a 25th.)
2. **The matrix of changes is made a chunk of the grid at a time**, some 15,000 points for 128, in one dense product, with
   wgpu's bounds checks out of its inner loop, and the densities' changes the same way. On the PC:

   | seconds | solve | exchange-correlation in it | a late coarse step's | the box |
   |---|---|---|---|---|
   | before | 322 | 183 | 3.4 | 419 |
   | matrices by the chunk | 224 | 106 | 1.7 | 296 |
   | **and the densities, now the default** | **192** | **78** | **0.4** | **263** |
   | matrices, with the bounds checks | 230 | 108 | 1.7 | 302 |

   A coarse matrix is 0.25 s, near 6e11 multiply-adds a second counting both halves, where it had been 8e10.
3. **The full grid's Coulomb matrix already went through the engine of changes** from the second visit on; only the first
   is whole, 7.4 s. The rest of a visit is the density on the Poisson grid with the radial solves, 6.8 s.
4. **The coarse level's density on the Poisson grid by its changes**, and dispersion's matrix. Not timed yet.
5. **Dispersion beside the rest**: while the card makes its double sum, 7 s, the processor makes the full grids' densities,
   which it used to do before and after. The answers are the same to the last digit. Not timed yet.
6. **The card is given positions in two numbers.** A density's rounding was up to 2.5e-6 of its change, all within 0.01 bohr
   of a nucleus; now it is under 4e-7, the card's arithmetic.

**Measured and left off: the full grids' densities by their changes.** Two waters came out 4.1e-8 Ha off, even with 6, for
2e-10 without. The energy is taken of these densities, so their rounding is in it at first order.

**Not mine, and over the limit of 1e-8 here**: on the software card dispersion's double sum moves two waters by 2.0e-8 Ha and
2.9e-8 Ha/bohr, and the images' sums move PBE's by 2.1e-8 Ha. The software card's `rows` test fails, so the PC's may be better.

Two waters at 1e-9 on a software card, with and without `DENSITIES`: within 2e-10 Ha and 3.6e-9 Ha/bohr of single precision
on the processor.

Eight waters (`train00`, 1e-9), the branch merged with the other sessions' work and `DENSITIES=1`, against this branch's
first round: 1.1e-9 Ha and 4.6e-9 Ha/bohr. Inside the limits of 1e-8 and 1e-7, but ten times the first round's 1.2e-10 Ha; how
much of it is the others' changes and how much the card's densities was not separated.

**The density test's 2.5e-6 for 1.5e-6** was the grid's points: the processor in double made the same of the
single-precision positions the card was given then. The test holds the two apart, the arithmetic to 1e-6 and what is given
to 5e-7.

**What is left on the processor at the first visit** are three matrices made whole: Coulomb's 7.4 s, exchange-correlation's some
11, dispersion's 2.4. They are changes of nothing known, and single precision of a whole matrix does not settle. The nuclei's
matrix is on Coulomb's own grid, so Coulomb's could be begun as the change from its negative, a neutral charge's potential;
whether that is small enough I have not tried.

## Third round: what the full grids still made on the processor

Timed on the PC (job 0150): 54a819a00 takes `w37` in **196 s, 139 of them the solve and 57 the forces**, 3.3e-8 Ha and
8.1e-6 Ha/bohr from job 0125, which began from another guess and so ended elsewhere within its tolerance. The full
grids' three visits took 34.0, 15.9 and 16.3 s, a late coarse step 0.5 beside its purification.

What followed, each run on the PC once, `w37` with `partner/df2` at 1e-6:

| seconds | solve | forces | the box | first visit to the full grids | exchange-correlation's forces | dispersion's |
|---|---|---|---|---|---|---|
| job 0151, before | 109 | 58 | 167 | | 13.9 | 9.6 |
| job 0171, `WHOLE=processor` | 108 | 33 | 141 | 28.7 | 7.4 | 8.0 |
| job 0172, `WHOLE=card`, now the default | 98 | 33 | 131 | 18.8 | 7.5 | 7.4 |

0151 is without the other sessions' work merged since, so not all of the forces' gain need be this round's.

1. **The card's double works by chunks throughout** (`gpu/src/double.rs`, grown from the electrostatics' `first.rs`, which
   it replaces along with the batch-by-batch code of `forces.rs`): the density with its gradient or alone, the
   functions moving by first derivatives or second, and whole matrices.
2. **The full grids' densities are asked of it at every visit**, Coulomb's (7.6 s on the processor), exchange-correlation's
   and dispersion's, whole and in double, so no accuracy is traded. Whatever a card's rate in double: they are mostly
   exponentials.
3. **The first matrices, and the nuclei's in the set-up, are made there too**, unless `with/WHOLE/processor`. The rule by the
   card's rate in double is gone, having been wrong for the one card measured. A much slower card beside a much faster
   processor may still lose, and is not looked for.
4. **Dispersion's force is made beside the electrostatics'**, as its energy is beside the other matrices: its double
   sum waits some 8 s for the card while the processor has the electrostatics.

Two waters at 1e-9 with dispersion, on the software card, against the processor alone: 1.7e-10 Ha and 1.3e-8 Ha/bohr with
the matrices on the card, 1.2e-9 Ha and 1.3e-8 with them on the processor. By itself each sum is the processor's to 4e-14
of the largest.

Eight waters (`train00`, 1e-9): 6.2e-11 Ha from the first round. The forces are 1.6e-6 Ha/bohr from it, and that is the
start, which is from the lone molecules now, not the sums: from one stored density all the forces are the first code's to
1.0e-12. A solve to 1e-9 in the energy leaves its commutator at 1e-6 and its forces about as far out, wherever it began, so
forces from two starts cannot be held to 1e-7 at that tolerance.

On the merge (722c57bae), card against processor alone from the same start, at 1e-9:

| | energy, Ha | forces, Ha/bohr |
|---|---|---|
| eight waters, `WHOLE=processor` | 1.5e-11 | 1.8e-10 |
| two waters with dispersion, `WHOLE=card` | 8.5e-10 | 1.5e-8 |

Both with the images' sums left to the processor (`IMAGES=0`), and on the software card.

**`WHOLE` moves the energy by more than 1e-8 when the images' sums are on the card, and by their rounding.** Jobs 0171 and
0172 end 6.8e-8 Ha apart (forces 5.6e-8 Ha/bohr) from one start. The tolerance is not why, as I first thought: `train00` at
1e-6 without those sums has the two within 3.5e-11. `WHOLE=card` against `WHOLE=processor` at 1e-6, on the software card:

| | images' sums on the card | on the processor |
|---|---|---|
| two waters with dispersion, Ha | 5.4e-9 | 2.4e-10 |
| `w37` with dispersion, Ha | 6.2e-8 | 6.5e-10 |
| `w37`, Ha/bohr | 3.7e-8 | 2.0e-8 |

A setting repeated on the smaller boxes gives the same digits. So the images' sums in single precision answer an input
changed in its last digits with some 6e-8 Ha at eight waters. Any change to a solve will move its energy so while they are
on, and a comparison to 1e-8 needs `IMAGES=0`.

**Found and not explained: the PC and this machine are 7.2e-7 to 7.9e-7 Ha apart on `w37`**, their forces 1.2e-7 Ha/bohr. Job
0151 has it too, so it is older than this round. The functions kept are the same 1,074 and dispersion's energy agrees to
4e-8. By the above it is over ten times what the images' sums do here, though the PC's card may round them otherwise. `w37`
on the PC with `with/IMAGES/0` would say whether it is them (here -614.9219329836), and with `CARD=0` whether it is the card.

`tests/whole.rs` is new: what a solve in a box asks of the engine is counted, and each kind of answer made a thousandth wrong
must move the energy. As first written it only counted, and passed with an answer asked for and thrown away. The card's test
of the forces fails with two of the second derivatives exchanged.

The card's single precision in others' sums moved the energy of two waters by 2.0e-8 Ha (dispersion's double sum) and
2.1e-8 (the images'), as said above; that has been accepted.

## Where the time went before

A coarse grid (50, 10) has 106,803 points in 1,024 batches; a point sees 1,056 functions of 2,120 shells, images counted, and
a matrix is 1.19e11 multiply-adds. The full one (70, 16) has 373,370 points and 4.08e11.

- **With a card the coarse step was all "density at the points".** The matrix of changes went to the card earlier; the
  density, with the functions made for it, stayed. The same on the visits to the full grid.
- **The first matrix on each grid is no change of any other**, so it was made on the processor.
- **The forces**: second derivatives a quarter, the functions a sixth, the points' shares of space moving a quarter,
  transposes, clearing and products the rest.
- **The PC's 61 s of the forces hold no dispersion.** `box_gradient` makes dispersion's force after its
  exchange-correlation line is printed, so it is counted under "grid electrostatics". I left that line as it is.

## What was changed

1. **The density at the coarse points followed by its changes, on the card in single precision** (`linear/follow.rs`,
   `gpu/src/matrix_project.wgsl`). With the density matrix's factor `L` (rank 40 of 1,096) and the last one's turned onto it
   by the nearest rotation, the change is `(phi (L - L'Q)) . (phi (L + L'Q))` exactly: a small number times a large one, so
   the rounding is of the change, 3e-7 to 1.5e-6 of it.
2. **The forces' sums on the card in double** (`gradient::ForceEngine`, `gpu/src/forces.rs`), exchange-correlation's and
   dispersion's: a force has no last value to be a change of.
3. **The full grid's densities, and each grid's first density and matrix, on the card in double**, by the same engine, where
   its double is fast (second round). A card without double precision leaves 2 and 3 to the processor.
4. **On the processor**: a centre's shells are summed before they are differentiated and each exponential made once
   (`values::moving_over_points`, a third off the second derivatives); `linalg::transpose` eight by eight; strips of the
   matrix by the threads there are (`xc::strip`); and batches taken by whichever thread is free
   (`scf::parallel_in_turn`), where fixed shares had kept 3.3 to 3.5 of four busy.

## How the answers compare

Against the code before, matrices of changes in single precision, tolerance 1e-9:

| | energy, Ha | forces, Ha/bohr |
|---|---|---|
| two waters | 9e-12 | 2.2e-9 |
| eight waters | 1.2e-10 | 2.4e-9 |

In as many visits and coarse steps. From one stored density: energies and matrices the same to the bit, forces to 2.8e-14
on the processor and 5.1e-14 on the (software) card.

## Two mistakes of mine

- **8eda8e3cb must not be used by itself.** It followed the density on the full grid too, and two waters came out 9.0e-9
  Ha off, close under the limit and likely more in a larger box. A matrix's rounding moves the density a solve ends at, which the
  energy feels squared; a density's is in the energy itself. Mended in the next commit (3 above).
- **That next commit's message says the forces went from 18.4 s to 11.7.** Those were single runs. The table above is right.

## Tried, and no help

- **Keeping the functions' values from step to step**: 3.6 GB for this box's coarse grid with gradients, 12.5 for the full
  one, in double, and several times that at 27 waters. It does not fit the PC's 5 GB.
- **Larger batches** (512 and 2,048 points for 128) and larger groups of them: as fast or slower.
- **Large memory pages**: no difference.

## Tests

All pass on the final code: `lib` (electrons), `linear`, `periodic`, `vdw`, `box_vdw`, `box_coulomb`, its two slow tests of
exchange-correlation's force and of the whole force, `linear_slow` with its slow case, the five force and gradient tests of
`electrons`, and the wasm check. **Not run**: `box_coulomb`'s eight other slow tests, all of the electrostatics, and the rest
of `electrons`.

In `gpu/`, `forces`, `matrix`, `ewald`, `product` and `queue_mp2` pass. **`fock`, `ions`, `unlike`, `rows` and `induction` fail
here, and fail the same on the code before mine**: the first three ask for buffers over the software card's 128 MB; the
last two give numbers this card's arithmetic does not. They want the PC.

New tests: the nearest rotation, the followed density, the functions moving with their centres, the transpose, and on the card
the density, the forces of both kinds, and the first density and matrices. Each was seen to fail on a planted defect, but for
the transpose's and the part for dispersion's force, for which none was planted. One had to be mended for it: the
followed density's test did not notice the rotation left out.

Second round: the same core suites and the wasm check pass on 54a819a00, and in `gpu/` `matrix`; `forces`, `ewald` and
`product` passed on the version before. One new test, a box's potential and dispersion's matrix followed; it fails with the
gradient left out of the one and a ten-thousandth of the change left out of the other. Nothing tests dispersion beside the
rest but two waters end to end, the same to the last digit.

## Files outside mine

- `src/electrons/values.rs`: only `second_over_points`, replaced. `over_points` is as it was.
- `src/electrons/linalg.rs`: `transpose`. `src/electrons/scf.rs`: `parallel_in_turn`, new.
- `src/electrons/linear/mod.rs`: `Spins` goes through `follow`'s densities. `linear/box_coulomb.rs`: one argument.
- `src/electrons/linear/follow.rs`; in `gpu/`, `matrix.rs`, `lib.rs`, `examples/box_on_card.rs`, and new files. A program that
  wants the forces on the card calls `phys_gpu::install_forces`.

## What is left, with its worth

- **The points' shares of space moving**: about 4 of the forces' 16 s, and most of what a card leaves. The grids' session's.
- **`values::over_points` makes an exponential for each shell** though a centre's shells share many: oxygen has 57
  primitives and 39 different exponents. A sixth of the forces is spent there; perhaps a quarter of that to be had.
- **Dispersion's density on its own grid, and the Coulomb's on the coarse one**, could be made by the card's two engines
  as they stand. Not measured.
- **Coulomb's batches** are still dealt in fixed shares. `parallel_in_turn` would serve where parts are added in order.
- **The step without a card** gains nothing yet: it makes density and matrix in one pass, by another road.

**Answered since (job `0201-images-here`):** with the images' sums on the processor the PC gives -614.9219329605 for `w37`, 2.3e-8 hartree from this machine. So the 7e-7 between the two was those sums on the card, in single precision: 6e-5 kcal/mol a molecule, of no account.
