# Exchange-correlation without dispersion's double sum (26 December)

**On the processor it is a tenth to a fifth faster; with a card nearly all of it leaves the processor.** The answers are the
same. What the card itself takes has not been measured: there was none here, and it is the first thing to run on the PC.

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

**An estimate for the PC**, from its times and these shares, taking a card's double precision at 100 thousand million
multiply-adds a second and half of it reached: coarse steps 17 x 3.2 s to some 17 x 0.5; the visits' 45 s to about 15 to
20; the forces' 61 s to about 15 to 20. That is 113 or so seconds to 40 to 50, of the box's 825. It wants
`gpu/examples/box_on_card` run on `w37` with `PHYS_PROFILE=1`; that program already installs everything.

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
   `gpu/src/matrix_density.wgsl`). With the density matrix's factor `L` (rank 40 of 1,096) and the last one's turned onto it
   by the nearest rotation, the change is `(phi (L - L'Q)) . (phi (L + L'Q))` exactly: a small number times a large one, so
   the rounding is of the change, 3e-7 to 1.5e-6 of it.
2. **The forces' sums on the card in double** (`gradient::ForceEngine`, `gpu/src/forces.rs`), exchange-correlation's and
   dispersion's: a force has no last value to be a change of.
3. **The full grid's densities, and each grid's first density and matrix, on the card in double**, by the same engine. A
   card without double precision leaves 2 and 3 to the processor.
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
