# One-electron: the set-up and the one-electron forces of a box

Before is commit 89519ef, after is this branch. Same machine (a cloud machine
of 4 threads, not the PC), nothing else running, boxes of 8 waters at cut 0.1
(1,096 functions). w53 is 1.14 g/cm3 (edge 11.20), w86 thin gas (edge 26.67),
train00 near the liquid (edge 11.75). Seconds.

| a complete solve's set-up | w53 before | after | w86 before | after |
|---|---:|---:|---:|---:|
| overlap and kinetic energy | 1.7 | 0.3 | 0.3 | 0.1 |
| exchange-correlation grid | 4.3 | 2.2 | 2.7 | 1.5 |
| electrostatics' tables | 15.1 | 6.5 | 13.4 | 4.7 |
| nuclear attraction | 26.2 | 13.3 | 4.9 | 5.1 |
| the overlap's inverse factor | 1.3 | 1.2 | 0.9 | 1.0 |
| first density and coarse grids | 8.2 | 1.6 | 5.4 | 1.3 |
| **all** | **56.8** | **25.1** | **27.6** | **13.7** |

| forces from a stored density | w53 before | after | w86 before | after | train00 before | after |
|---|---:|---:|---:|---:|---:|---:|
| set-up | 17.7 | 7.2 to 8.3 | 18.1 | 6.3 to 7.0 | 20.3 | 6.8 to 8.0 |
| one-electron | 15.9 | 3.4 to 3.9 | 0.5 | 0.1 | 15.0 | 2.6 to 3.3 |
| exchange-correlation (not touched) | 14.1 | 15.0 to 17.1 | 6.0 | 6.1 to 6.4 | 13.4 | 13.9 to 14.0 |
| grid electrostatics (smooth sums only) | 53.8 | 53.7 to 58.2 | 74.0 | 51.1 to 62.7 | 58.8 | 50.6 to 61.5 |
| **all** | **101.6** | **79.3 to 87.6** | **98.7** | **63.7 to 76.3** | **107.5** | **74.0 to 86.7** |

Two runs after, one before; the parts nobody touched moved by up to a fifth
between runs, so a difference of that size in the grid electrostatics may
be no more than that. train00's set-up went from 86.7 to 22.4 s, but its run before
was slower than w53's in every part, touched or not, so the machine was probably
busy, and it is left out of the first table.

The PC was not at hand; its own figures (tables 47, nuclear 31, grid 10, forces
42 to 97) should fall by about the same factors where the work is the same, but
that has not been measured.

## What was wrong

**What grows with density is a product of two counts.** A pair of functions has
images, and each pair image has the images of the nuclei in reach, so the work
goes as the density squared: nothing in the thin box, most of the time in the
liquid. The screening bound was not loose. The same work was done many times.

1. **The same primitives, again and again.** The basis's shells are contractions
   of one set of exponents an atom, beside the bare primitives, so oxygen's 70 or
   so primitives are 39 distinct ones and hydrogen's 24 are 16. Each product was
   made again for every contraction that holds it. `linear/primitives.rs` makes
   each once, and contracts the density onto primitives before (the forces) or the
   matrix after.
2. **Diffuse products met the nuclei one by one.** A diffuse product reaches
   hundreds of them, and its sum over reciprocal vectors is then short. Both are
   exact sums of one quantity. Which is shorter is counted in multiplications
   from the box, the exponents and the order, a pair of exponents at a time.
3. **A share of space asked every atom's image about every other.** Stratmann's
   function is one beyond a distance that can be computed, so
   `linear/shares.rs` keeps each atom's neighbours by distance and stops there.
4. **The nuclei's smooth Gaussians were summed point by point over all vectors.**
   The eight sign combinations of a vector share their cosines and sines, and
   points go eight at a time (`Octant`). Every Coulomb build uses it too.
5. **Two densities of the bare nuclei were always made** and then thrown away when
   there was a starting guess (`linear/mod.rs`).

## A bug found on the way, and corrected

A solve resumed from its breakpoint that converged at its first visit gave back
the *bare nuclei's* energy-weighted density, so its forces were wrong (6.0 in an
element of that matrix; now 3.1e-9, `a_resumed_solve_is_the_uninterrupted_solve`,
which fails on the code before). Of the results stored in `runs/e8f/hogg`, only
the pilot's train26 was resumed, and it ran three visits further, so none is
affected.

## Agreement with the code before

| | w53 | w86 | train00 |
|---|---:|---:|---:|
| energy, solved from the start, Ha | same to 1e-10 | same to 1e-10 | 1e-10 |
| forces, solved from the start, Ha/bohr | 2.5e-10 | 1.5e-11 | 1.7e-10 |
| forces, same density | 5.9e-13 | 7.5e-14 | 4.3e-13 |
| nuclear attraction, worst element | 1.0e-12 | 6.4e-14 | |
| its trace with the density, Ha | 3.2e-12 | 9e-13 at most | |

Visits to the full grid are the same, two each. No answer is moved by choice, so
nothing here is switched off.

What is left out, and where it is tested (`primitives::tests`, `shares::tests`):

- The vectors stop where each product's rest is below 1e-15 Ha, bounded with every
  nucleus's wave in step: some hundred thousand products, so below 1e-10 Ha
  together. With each way forced in turn, matrix and forces agree with the old
  shell-by-shell sums to 1.3e-14 and 1.7e-12, in a cell of unlike edges with
  functions up to f. The old sums are kept for that.
- The overlap screen is the old one, `exp(-36)`. It loses more than that figure
  suggests with high orders: 1.3e-11 of a kinetic element and 2.4e-11 Ha/bohr
  of a gradient with f functions, before as now.
- A share leaves out only factors that are exactly one: 2.1e-15 near atoms, 4.8e-14
  thousands of bohr out, where the formula itself is no better.

Planted defects that these tests catch: a tail of 1e-8 for the vectors, an overlap
screen at 28, a wrong sign of a derivative, a pair counted by half, a
nucleus's pull off by 1e-9, and neighbours cut at 0.85 of their distance.

## Tried, and no help

- Neighbour lists in double precision, 8,192 long: a third off on the liquid, slower
  on the thin box (the scan and the fallbacks were the cost). Single precision
  for the scan alone and 32,768 neighbours mended both.
- Counting a nucleus twice as dear, to send more products to the vectors: slower
  (2.32 to 2.47 s, forces 3.20 to 3.45 s). The count stands.
- A split width for each pair: no gain by the counts.
- The split between the short and the smooth halves. At 1.2, 1.5 (as it is) and
  2.0 the one-electron forces take 2.2, 3.2 and 4.1 s and the analytic half
  1.7, 2.1 and 2.8 s on the liquid box. So a narrower one saves some 1.5 s here,
  and the grid electrostatics, 54 s of the forces and most of each Coulomb
  build, decides it: that is card-images' and grid-shares' to weigh. One
  run each, and it was left at 1.5.

## Tests

In release, all passing: `electrons` in the library (22), `linear` (21), `periodic`
(11), `box_coulomb` (4, and its 10 slow ones), `vdw` (11), `box_vdw` (5),
`electrons` (25), `linear_slow` (1), and the wasm check. The rest of the
suite, which this does not touch, was not run.

Two tests of a box without images (`tests/periodic.rs`) asked for the cluster's
weights and exchange-correlation to the last bit. The same factors are now
multiplied in another order, so they ask for rounding: 4.8e-14 of the raw
weight, energy the same, matrix 2.2e-16. A third, for the overlap, likewise.

## Files outside this session's own

- `linear/periodic.rs` (grid-shares): `overlap_kinetic` calls `primitives`, `grid`
  uses `Shares`, and `LOST` is visible to the module. `share`, `contest` and
  `share_gradient` are as they were; the gradient could use the same
  neighbour lists.
- `linear/mod.rs` (fewer-steps): the two densities of the bare nuclei only when
  wanted, and the correction above.
- `integrals.rs`: visibility, and `overlap_kinetic_block` for tests only.
- `tests/linear.rs`, `tests/periodic.rs`, and `examples/one_electron_time.rs` (new),
  which times these parts alone and compares them with a stored reference.

## For the owner to decide

**The nuclei's smooth Gaussians by vectors instead of on the matrix grid.** Worth
about 9 s of the 10 left in the nuclear attraction here, 0.92 s against 9.9.
It moves the energy: the trace with the density by 4.5e-5 Ha and the worst
element by 5.4e-4, which is the grid's own error in that integral. The
electrons' repulsion has the same error on the same grid, so some of it may
cancel today, and taking it out of one half alone may be worse and not
better: that has not been measured. It is not in the code.

## What is left

| part | seconds (w53) | what it would take |
|---|---:|---|
| nuclear attraction on the grid | 9.9 | the proposal above; or put the nuclei's smooth potential into the first full Coulomb matrix, made on the same grid by the same routine, which needs their energy taken off apart at each visit in `linear/mod.rs` (saves perhaps 4 s, exact to rounding) |
| one-electron forces | 3.2 to 3.9 | three quarters of the cycles are the nuclei one by one, already eight at a time |
| nuclear attraction, analytic | 2.1 to 2.3 | nine tenths likewise |
| the Poisson grid and the matrix grid | 1.8 each | made apart because their radii differ |
| batches of functions on both | 1.8 | `periodic::box_batches`, grid-shares' file |

None of these was started.
