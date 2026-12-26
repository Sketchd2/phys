# grid-shares: the electrostatic forces' processor work

Forces of eight waters (train00, 1096 functions) in 109 s, from 164: a third
less, and the same forces to 1.0e-12 Ha/bohr. The electrostatics' part is 55 s
from 91, and 27 of those 55 are the image sums, which are card-images'. What
the grids share made a solve's Coulomb and exchange-correlation builds faster
too. Nothing trades accuracy, and nothing is off by default.

## Before and after

One machine (a container with 4 cores, not the PC), one box, one after the
other with nothing else running. Before is commit 89519ef. Wall seconds.

| forces, from one stored density (`examples/force_time`) | before | after |
|---|---|---|
| set-up | 25.5 | 11.6 |
| grid electrostatics | 90.7 | 55.2 |
| one-electron | 24.0 | 24.5 |
| exchange-correlation | 23.6 | 17.7 |
| **all** | **163.9** | **109.1** |

| a solve from nothing, 2 visits | before | after |
|---|---|---|
| set-up | 61.5 | 45.3 |
| Coulomb | 166.2 | 129.2 |
| exchange-correlation | 124.9 | 109.7 |
| its forces after it | 159.6 | 108.4 |

This machine varies by some 5% between such runs when alone, and by 15% when
not.

Inside the electrostatics, thread-seconds with a temporary clock. "After" was
taken just before the last work on the shares, so its loops are a little high;
the clock itself is not in the code.

| part | matrix grid | Poisson grid |
|---|---|---|
| functions, density | 33.4 -> 13.9 | 57.0 -> 30.0 |
| `pull` (now makes the gradients, which the row above did) | 3.0 -> 10.8 | 5.4 -> 23.4 |
| loop over points: shares' gradients, and here the reciprocal sums | 48.6 -> 16.5 | 36.7 -> 15.2 |
| of which reciprocal sums | 12.9 -> 5.0 | |
| images (not mine) | 106.7 -> 106.1 | |

## How the answers compare

- Forces from one density: 1.04e-12 Ha/bohr at most from the old code's; net
  force 6e-13 (was 1.1e-12).
- Solved separately by each: both -611.1388900374 Ha, forces within 1.9e-10.
- A share: within 2e-14 of `periodic::share`; its gradient within 1e-11.

## What was wrong

1. **Exponentials and powers made once a shell** where a centre's shells share
   them. `values.rs` makes them once a centre (`Centre`), and fuses multiply
   and add. The Poisson grid's values on one thread: 26.5 s to 11.4.
2. **Gradients stored to be contracted at once.** `values::slopes_against`
   contracts them as it makes them, by centre and angular momentum.
3. **Loops written as closures inside functions compiled for AVX2 were compiled
   without it.** They are plain loops now. This is worth knowing elsewhere.
4. **Every share searched the images afresh, and its gradient was a list
   allocated per point.** `linear::shares::Partition` looks them up in lists
   made once a cell and adds the gradient straight to the atoms. Share
   gradients, one thread: 40.6 and 44.2 s on the two grids to 13.3 and 16.6.
5. **The electrons' and the nuclei's reciprocal sums were two**, over nested
   sets of waves. They are one.
6. **The overlap term of the electrostatics was a pass of its own** over the
   pairs of shells, 4.6 s. It goes into the energy-weighted density's.

## Tried, and no help

- **Passing over Poisson points that do not matter**: 1 to 4% of them
  contribute below 1e-12 and about 9% below 1e-10. Nothing to win.
- 64 points a run instead of 128: slightly slower.
- Fewer divisions in a share, a single-precision filter ahead of the products,
  dropping a competitor at 1e-15 of the nearest rather than 1e-20: each about
  nothing. They are in the code, being no loss.

## Tests

- `linear` 21, `linear_slow` 1, `box_coulomb` 4 and its 10 ignored ones, `vdw`
  11, `box_vdw` 5, `electrons` 25, `periodic` 11, the library's `electrons`
  tests: all pass, as does the wasm32 check. The rest of `cargo test` was not run.
- **I loosened two existing tests in `tests/periodic.rs`.** They held the box's
  grid, and its exchange-correlation, to the cluster's bits in a 1e5-bohr cell;
  a share's factors are now multiplied in another order. Shares are held to
  2e-13 inside the cell (4.8e-14 measured) and 3e-12 at the points outside it
  (7.5e-13), exchange-correlation to 1e-12. The larger one is the rounding of
  adding 1e5 bohr to a place: with the molecule in the cell's middle it is
  4e-16. The first commit had 1e-11 there, on a cause I had not yet measured;
  the second corrects it.
- **Three new tests**, each seen to fail on planted defects: a competitor
  dropped at 1e-10, a product's search cut short, a sign in the share's
  gradient, a place wrapped 1e-14 wrong, a wrong power and a 1e-9 error in a
  slope, and the exponential's cut-off at 20 instead of 40. That last passed
  every test there was, so the third test was written for it.

The cut-off itself I moved from 60 to 40. It leaves out at most 4.5e-14 of a
function's norm and 3.7e-13 of its slope's, at l = 5.

## Files outside my part

- `linear/mod.rs` (fewer-steps): `box_gradient` takes the electrostatics first
  and folds in the overlap term; one more profile line; `pub mod shares`.
- `linear/box_vdw.rs` (dispersion): one line, its share gradients.
- `box_coulomb.rs`, `new` and the reciprocal potential (one-electron): shares
  from the lists, and the fused series, which both use.
- `electrons/exponential.rs`: `exp_neg_fused` beside `exp_neg`.
- `gradient` in `box_coulomb.rs` was reordered round the image block, whose
  arithmetic is untouched: a merge with card-images will meet there.

## Left, with its worth

- **The image sums**: 27 s of the 55. card-images'.
- **Laying values out by point and the density factor's products**: about 12
  thread-seconds, so 3 s at the very most, by packing straight into the
  product in `linalg.rs`, which is matrices'.
- **Keeping the exponentials from the values for the slopes**: about 0.5 s,
  estimated and not tried.
- **AVX-512**: this container has it; the PC in `docs/PERFORMANCE.md` has not.
- **Without a fused instruction** (wasm, a processor before 2013) the grid
  work is slower than it was, since each is then a library call. The answers
  are the same. Not measured; as far as I know nothing runs these solves there.
- **Not measured on the PC.** The 196 s of the brief are its; the part that is
  not images should fall as here, but its processor has neither this one's
  cache nor its count of cores.

No question came up that the plan does not answer.

## To repeat

```sh
PHYS_PROFILE=1 cargo run --release --example force_time -- runs/e8f/hogg/surface/pilot/boxes.txt train00 STATE REFERENCE
cargo run --release --example electrostatic_force_time -- runs/e8f/hogg/surface/pilot/boxes.txt train00 STATE REFERENCE
cargo run --release --example share_time -- runs/e8f/hogg/surface/pilot/boxes.txt train00 80
```

# Second round: the grids' functions on the card

**The two grids' passes over the functions can now be made on the card, and are where one
is installed for forces.** On the PC, w37 (1096 functions), jobs 0141 to 0144:

| | electrostatics, s | all forces, s | furthest from the processor's, Ha/bohr |
|---|---|---|---|
| processor | 61.8 | 92.8 | |
| double | 37.6 | 63.1 | 9.3e-14 |
| mixed | 34.0 | 58.6 | 1.8e-7 |
| single | 31.7 | 57.0 | 6.3e-7 |

The other numbers of this round are from a container with 4 cores and no card.

## Where the time goes

`PHYS_PROFILE=1` prints it from inside `gradient_but_overlap`. Eight waters (train00),
processor only, thread-seconds:

| | matrix grid | Poisson grid |
|---|---|---|
| functions and density | 8.1 | 13.2 |
| functions moving | 7.0 | 11.9 |
| shares of space | 7.0 | 7.3 |
| reciprocal sums | 2.9 | |
| images (on the card on the PC) | 84.7 | |

and 2.7 s of wall for the potential, nearly all of it the Poisson grid's density once
more. The sums over reciprocal vectors, the chain back and the merging are 0.2 s together.

So of what is not images, 40 of 57 thread-seconds, and the 2.7 s of wall, are functions on the
grids, which the card can take. The shares and the reciprocal sums, 17, stay.

## What was changed

- `linear/beside.rs`: one thread asks the engine for both densities and both grids'
  functions moving, while the processor does the potential, the shares and the chain. The
  density is made once: the potential and the images' sums use it too, which made it
  again. What an engine declines, the processor does.
- `PointForces` has `density_alone` and `moving_by_density`, answered by its older
  methods unless an engine does better; `gpu/src/first_*.wgsl` are the card's, a
  quarter of the numbers kept and no second derivatives.

## Precision

Largest difference of the forces from the processor's, Ha/bohr, on a software card:

| | two waters (largest force 1.4) | eight waters |
|---|---|---|
| double (what is installed) | 1.7e-14 | 1.09e-12 |
| density in double, functions moving in single | 3.4e-8 | 1.10e-7 |
| single | 1.7e-7 | 6.4e-7 |

**Single misses the aim of 1e-7 by six times, and the mixed one by a tenth.** Neither is used
unless `FIRST=single` or `mixed` asks for it.

## The same density in a solve

`BoxCoulomb::solve` makes it at every Coulomb build. Timed here in one solve of train00:

| | points | builds | each | together |
|---|---|---|---|---|
| full grid | 920,537 | 3 | 2.84 s | 8.5 s |
| coarse grid | 180,235 | 14 | 0.69 s | 9.7 s |

18 of the 88 s this solve's Coulomb builds took, and the most a card could save here. On the full grid
it must be in double, being in the energy (exchange-correlation's report has what single
did there): `density_alone` does it as it stands. On the coarse one `follow.rs` can
follow it by its changes in single. Both belong in `potential_of`, which is
exchange-correlation's to change now, so nothing was done.

## Tests

`gpu/tests/first.rs`, new: the forces in each precision, and an engine that gives up after
none, one, two or three of its four answers. It found a mistake of mine, the
processor's part counted twice after a refusal; and fails with a power left out of a
slope and with the exponential's second constant left out. `linear`, `linear_slow`,
`box_coulomb` with its ignored ones, `vdw`, `box_vdw`, `electrons`, `periodic`, the library's
`electrons` tests, `gpu`'s `forces` and the wasm32 check pass on 32e6664.

Its shares of space were left, and why single was so little faster than double. The third
round took up both, and removed the mixed and single precisions.

# Third round: a chunk at a time, and the shares

## What held the card

**It stood empty.** Each batch, 128 points, was a dispatch that waited for the last, so
single precision was hardly faster than double. `gpu/src/first.rs` now gives the card
a chunk of the grid at a time, some 15,000 points, always in double. On the PC, w37,
job 0149 against 0142, seconds:

| | a batch at a time | a chunk at a time |
|---|---|---|
| density, Poisson grid | 9.08 | 1.68 |
| density, matrix grid | 5.21 | 0.83 |
| functions moving, matrix grid | 3.60 | 1.13 |
| functions moving, Poisson grid | 5.87 | 1.89 |
| all the electrostatics | 37.6 | 21.0 |
| all forces | 63.1 | 46.2 |

The forces are 1.0e-13 Ha/bohr from the processor's.

**The steps one after the other** matter less now that the card's take 1 to 2 s each. Both
grids' lists are made at once, and the second is ready before it is wanted.

## The shares of space

**Slower on the card, so off: `SHARES=1` asks for it.** They were what was left, 64 + 57
thread-seconds. The card can make their gradients in double (`gpu/src/shares.rs`, for
`ShareEngine` in `linear/shares.rs`), exchange-correlation's and dispersion's too. On the
PC, w37, jobs 0162 and 0163, seconds:

| | card | eight threads |
|---|---|---|
| shares, matrix grid | 6.3 | 5.9 |
| shares, Poisson grid | 9.7 | 5.7 |
| all the electrostatics | 24.2 | 19.8 |
| exchange-correlation | 17.8 | 12.6 |
| all forces | 54.2 | 45.2 |

Both are 1.1e-13 Ha/bohr from the reference, and Windows made no trouble.

**I had expected a few seconds, wrongly.** A point of the matrix grid is some 1,000 factors
in double and 4,700 images asked in single (counted on train00). 6.0 s is then about 9e7
factors a second, some ten times fewer than I would expect of that card, so the amount of
arithmetic does not explain it.

**A likely reason, not measured:** a card runs its lanes in step, 32 at a time. One image in
four or five passes the single-precision question, at different places in each lane's list,
so all wait through the double arithmetic whenever any one needs it. The cure would be to
gather the images that pass first and do the double arithmetic on full lanes; keeping the
factors for the slopes would halve it again.

**What a second try is worth, a guess:** if that is the reason, the card's 16 s might become
4 to 6 against the processor's 11.6, so some 6 s of the 45, and a few more in
exchange-correlation. I would not spend a session on it alone.

A point with more neighbours than the lists or a lane have room for goes back to the
processor: 598 of 525,194 and 492 of 922,041 on w37.

## The first use

"The matrix grid sent", 5.9 s the first time and 0.7 after: I did not find the cause. The
step is gone in that form; the lists are made in the background, and in job 0149 nothing
waited for them.

## Tests

- `gpu/tests/first.rs`: at three chunk sizes, 1.1e-14 at most of a largest force of 1.4.
  Fails if either of a chunk's rooms is not cleared.
- `gpu/tests/shares.rs`, new: four cells, 4e-13 of 82 at most. Fails with the
  single-precision screen too tight, a sum 1e-7 wrong, a constant 1e-4 wrong, and the
  wrong points sent back. **One guard in it no test reaches**: a cell function that is
  something, of an atom so far off that its list may be short. In the four sparse cells I
  tried, the nearer atoms' images left nothing there.
- On the merged code: train00's forces 1.04e-12 Ha/bohr from the old code's; `linear` 23,
  `box_coulomb` 4 and its 10 ignored ones, `vdw` 11, `box_vdw` 7, `electrons` 25, the
  library's `electrons` tests 36, `gpu`'s `first`, `forces`, `matrix` and `shares`, and the
  wasm32 check pass. `periodic` 11 passed just before the last merge. `linear_slow` and the
  rest of `cargo test` were not run this round.

## Files outside my part

`electrons/gradient.rs` (`SharesMoving`, `Moved`, `prepare_alone`), a line each in
`periodic.rs` and `box_vdw.rs`, and `gpu/src/double_head.wgsl`, whose exponential is now
in `double_exp.wgsl`, unchanged.

## Left

- The shares, 11.6 s on the processor, with the second try above.
- Getting the Poisson grid's lists ready, 1.95 s before the card can start.
- The images' sums, 2.6 s, are card-images'.
