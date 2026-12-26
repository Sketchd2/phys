# The sums over atoms' images, on the card (2026-12-26)

**Built, and exact enough to be used.** Eight waters' energy moves by 1e-8 to 6e-8 Ha and their forces by 8e-8 Ha/bohr; the task asked for
1e-6 of each. **Not timed on a card:** there is none here. What it leaves the processor is measured, what the card takes is an estimate.

## Seconds

Eight waters, four processor threads, this machine alone. "Left" is with an engine that answers nothing at once (`images_against`, first
line): the floor whatever the card.

| | before | left when the sums cost nothing | the sums |
|---|---|---|---|
| Coulomb potential, full grid (527,286 points) | 16.9 | 6.5 | 10.4 |
| Coulomb potential, coarse grid (106,803 points) | 3.0 | 0.8 | 2.2 |
| electrostatic forces | 59.6 | 48.8, of which 3.4 is new: the density once more | 14.2 |

**To add for the card: an estimated 0.3 to 0.6 s for a full potential, 0.1 to 0.2 coarse, 1 to 2 for the forces.** From some 2,200
operations and 3 kB of table a pair (twice that with gradients, and the transpose besides), 1.3e8 pairs, a quarter of the card's peak. The
processor's own part (lists of images, sorting pairs) is measured: 0.1 s a potential, 1.2 s the forces.

**On the PC, for the box of 825 s, about 120 to 145 s less (an estimate):** the same shares of its own times are 15 of each 25 s visit (three of
them), 2.5 of each coarse step's 3.4 (17 to 19), and 47 s of the forces' 196, or 69 if they are the 35% the brief gives them; less some 8 s
for the second density and 6 for the card.

**First thing to do on the PC**, about 3 minutes, with a density `examples/force_time.rs` stored:

```sh
cd gpu && PHYS_PROFILE=1 cargo run --release --example images_against -- ../runs/e8f/hogg/surface/pilot/boxes.txt train00 STATE
```

It prints the seconds with nothing, on the processor and on the card, how far apart the answers are, and the longest single wait for the
card, which is the number to hold against Windows' two seconds.

## Accuracy, against double precision

| train00 | potential a point, largest / rms (Ha) | energy (Ha) | largest matrix element | forces, largest / rms (Ha/bohr) |
|---|---|---|---|---|
| full grid (100, 16, 12) | 3.0e-6 / 1.4e-7 | -4.3e-8 | 1.5e-8 | 7.9e-8 / 2.9e-8 |
| coarse grid (50, 10, 8) | 2.5e-6 / 1.2e-7 | -5.7e-8 | 2.4e-8 | |

A whole solve and its forces, w37, PBE, `TOL=1e-7`, only these sums on the card: the same steps, the energy 1.3e-8 Ha from the code before
and every force within 8.2e-8 Ha/bohr. **Not run with dispersion:** without a card its sum takes 500 s a visit here.

The energy is above the brief's 1e-8 for code that changes nothing and inside this task's 1e-6. Without a card, or without
`install_images`, nothing changes at all.

## How

- **A seam**, `src/electrons/linear/images.rs` (`ImageEngine`), like the matrix engine's. The processor's code is untouched and the default.
- **One pair in two hundred stays in double on the processor**: each point and the nearest image of its own atom. That one holds
  the only large values.
- **Reading** (`images_values.wgsl`): an invocation a point; the sums over images in two numbers.
- **The transpose** (`images_spread.wgsl`): the processor sorts the pairs by atom and first node, a workgroup takes a run that adds into the
  same four nodes, and each number of the table is one invocation's. No atomics, nothing left on the processor but the sorting.
- wgpu's default limits; at most 8 and 4 million pairs between two waits, an estimated 0.02 to 0.05 s.
- `box_on_card` installs it. `IMAGES=0` leaves it out; `CARD=images` leaves everything else out.

## What was wrong on the way

- **A rounded constant is the same error in every pair.** With the harmonics' norms in the recurrence the energy was 9.7e-7 Ha
  out on a (30, 8, 8) grid; with them in the table, 1.3e-7.
- The first pieces were 16 to 20 million pairs, and the software renderer took 7.2 s over one. Now 1.9 s there.

## Tests

- `an_engine_is_asked_for_what_the_processor_does` (core): the seam with a second, plain, double-precision sum in the engine's place.
  Potentials to 2e-15, the whole gradient to 1e-11.
- `gpu/tests/images.rs`: two waters, and that the card did the work. Seven defects planted, each caught: the own pair counted
  twice (in either pass), a sign in the gradient, the place among the nodes dropped from the transpose, the positions' second single
  dropped, the recurrence's number wrong, the pull on the atoms lost.
- Without an engine the forces of train00 at a stored density are the reference's to the bit (0.0).
- `linear`, `box_coulomb`, `vdw`, `box_vdw`, `periodic` and the library's own: 72 pass, 10 slow ones of `box_coulomb` not run (they take the
  processor's path, which is unchanged). wasm32 checks.
- `gpu/`: `images`, `matrix`, `product` pass. **Seven others fail here, and not from this work.** Four were run at the commit before it and fail there
  alike: two of `rows` (to the digit), `induction`'s repeatability, and `fock`, which asks for a 256 MB binding where the software renderer allows 128.
  `fock`'s second test, `ions` and `unlike` go through the same binding and were not run at the commit before. **Dispersion's rows inside a
  reach are off by up to 1,014 on this renderer** (`the_gpu_computes_a_boxs_rows`); whether they are on the PC's card is worth one run
  there. Not looked into: it is another session's file.

## Not done, and what it is worth

- **The density made twice in the forces**: 3.4 s here, perhaps 8 on the PC. The engine wants every point's weight before it starts. Asked for
  potentials first and for the transpose after, with the pull on each atom moved into the transpose, it would not need it.
- **What is left of a potential** (6.5 s full, 0.8 coarse) is the density, the radial solves and the reciprocal sums. The reciprocal
  sums are the same shape of work as this and would go to the card the same way.
- **Coarse groups are loose**: 860 pairs looked at a point for 280 on the full grid. Cheap to reject; not measured on a card.

Files touched outside the task's: one line in `src/electrons/linear/mod.rs`; `keeps_what_it_rounds_away` in `gpu/src/matrix.rs` made visible
to the crate; `BoxCoulomb::potential_of` made public for the comparison.
