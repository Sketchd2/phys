# The matrix work of a solve (2026-12-26)

Branch `claude/e8f-orchestrator-matrices`. The box is w37 (8 waters, 0.954 g/cm3, 1,096 functions, 40 orbitals, overlap down to
2e-10, 22 directions left out), `TOL=1e-7`, four cores, nothing else running unless said.

**In short: the matrix work of a solve takes 3.6 s where it took 20.0, five and a half times less, and the answers are the same to 1e-11 Ha and 2.4e-10 Ha/bohr.**

## Before and after

| | before, s | after, s |
|---|---|---|
| a coarse step's matrices | 1.2 to 1.8 | 0.2; 0.4 to 0.5 for the first two |
| all of a solve's (`purification`, 14 steps, 2 visits) | 20.0 | 3.6 |
| levels and vectors, 1,096 functions | 0.75 | 0.23 |
| the same, 3,699 (27 waters' order, a made-up matrix) | 18.3 | 6.7 |
| the whole solve | 259 | 238 |

The solve is PBE, not vdW-DF2: without a card the dispersion visits take many minutes here and nothing in them is mine. The steps' matrix work is
the same for both. **Of whole solves, trust the matrix lines and not the totals:** the machine's own speed wanders by a third. Another pair, with forces, gave
matrices 19.3 to 4.0 s but the whole solve 234 to 286, the Coulomb and exchange-correlation parts and even the set-up being slower that time; the pair in the table ran one
after the other with those parts equal to 1%. **No solve of vdW-DF2 was finished on either code.**

## What was wrong

A step cost, in products of the whole order (n^3 multiplications; one is 0.023 s at 1,096):

| | before | after |
|---|---|---|
| to the orthonormal basis | 2 | 0 |
| the density | all the levels and vectors (about 0.75 s, 30 products' time) | 9 to 14 steps of 4 products n x n x 40: 1.3 to 2 |
| cleaning it, and the weighted one | 8 of n x n x 40 | in the above; 2 of n x n x 40, half each |
| proof that it is the lowest | none needed | a sixth |
| the commutator | 6 | 3 of n x n x 40, 0.1 |
| at each settling, the commutators of up to 6 remembered steps | 6 each | 0.1 each |

- **It was not purification.** Since the matrices are full the code already diagonalised instead (`by_eigenvectors`), and that was most of
  a step.
- **The old eigensolver started its threads three times for each of n steps**, some 3,300 times 8 threads on the PC. I think that is why the PC
  takes 4.0 s where this machine takes 1.2, but I could not measure it there.

## What was done

1. **`src/electrons/linear/occupied.rs`: the occupied orbitals are followed.** The last step's are corrected by Newton's equation
   for the occupied-virtual turn, solved by conjugate gradients, orbital by orbital, with the last whole diagonalisation as the
   preconditioner. What is left is third order in the turn, so two or three rounds do. It stops when no turn is above 1e-12.
2. **Every answer is proved.** `F - mu S`, the occupied space lifted out, has a Cholesky factorisation exactly when no other level
   lies below `mu`. If not, or if the gradients meet a way down or take too long, the whole matrix is diagonalised and becomes the new
   preconditioner. In w37 that is the first two steps only.
3. **No gap:** levels within 1e-6 Ha at the edge are never certified; the whole matrix's levels are used, and it says so on standard error.
4. **The commutator through the density's factor**, for any density of rank under n/4, else as before.
5. **`src/electrons/eigen.rs`: a new eigensolver for 256 functions and more** (reduction by blocks, divide and conquer, reflections by
   blocks, one waiting team of threads). Smaller matrices take the old way and keep their bits. **The dense solver uses it too.**
6. The check of a density's factor (`DensityFactor::of`), which the Coulomb and exchange-correlation builds also call, is done by products.
7. The first density is not made twice for equal spins, nor at all where a guess is given (it was thrown away).

Sparse matrices are as they were: SP2, TRS4, the bounds and Newton-Schulz are untouched.

## A defect found, and mended

**A solve resumed at its last visit gave wrong forces.** It converged without making a step, and kept the energy-weighted density of the electrons
alone with the nuclei: 6.0 off in its largest element on one water, 2e-6 now (`a_solve_resumed_at_its_end_keeps_its_weighted_density`, which
fails on the code before). The energy was right. **Any stored box whose file says `resumed Some(..)` and that took no further
step should have its forces made again**: the same path is taken in a box, though I did not run one so.

## How the answers compare

- Energy, w37: -611.111521170634 before, -611.111521170623 after: 1.1e-11 Ha, the same steps and visits.
- Forces, w37: 2.4e-10 Ha/bohr at most, 7e-11 in the root mean square, over all 24 atoms.
- On the 16 matrices of a w37 solve, each step's density against the same matrix solved from nothing: within 2e-12 in `S dD S`, the
  levels' sum within 2e-12 Ha. Idempotency `DSD - D` 1e-12 or better from step 4 on (1e-10 at the step with a gap of 0.024),
  electrons within 6e-13.
- Two densities can differ by 1e-8 in single elements and still be the same to 1e-12: the functions are nearly dependent.

**Tests, in release, all passing:** `electrons` 25, `linear` 22, `box_coulomb` 4 (10 slow ones not run), `vdw` 11, `box_vdw` 5, the library's electrons 23; the
wasm check. `linear_slow` (four waters): (still running). **Planted defects:** with the proof always saying yes, the test of following misses a
level that came down; the resumed solve's test fails on the old code. **The card's tests did not run**: this container has no Vulkan driver, not
even the software one. The `gpu` crate builds, and none of its files are changed. The whole repository's suite was not run.

## Tried, and what did not help

- **Going on below 1e-12.** Once an orbital is done its slope is rounding, and carried along with the others it came back from 1e-12
  to 1e-8. Each now stops by itself.
- **Following through the first two or three steps.** They change too much (gap 3.0, 0.24, 0.024 Ha); the attempt gives up after 3 or 4 steps.
- **Products on the card.** Not tried. `gemm.wgsl` is single precision and rounding in these is magnified up to 1e8. What is left is
  products by 40 columns, a millisecond each. `product.rs` and `gemm.wgsl` are unchanged.
- **Fewer products by better bounds for purification.** Not tried: a box does not purify.

## What is left

- **The PC.** Not measured. The counts say 102 s should fall to 10 to 20; that is an estimate.
- **27 waters.** Not run. From the parts timed at 3,699, about 2 to 3 s a step here and 9 for each whole diagonalisation, where the old
  code's parts add to about 26 a step.
- **The first two steps are now a quarter of the matrix work**, and are whole diagonalisations. A better start (the fewer-steps
  session) removes them.
- **Threads are still started for each product**, some 170 times a step. On Windows that may be a few hundredths of a second a step.
  The waiting team in `eigen.rs` could do these too.
- **Memory:** the preconditioner is two more matrices of n x n (17 MB here, 219 MB at 27 waters).
- **Without a coarse grid** each step is solved from nothing, so that a resumed solve still gives the same bits.

## Files touched outside my own

`src/electrons/linear/mod.rs` (`density_of`, `commutator`, the first density, the weighted density of a resumed solve, `without_redundant`),
`src/electrons/mod.rs` (one line), `tests/linear.rs` (one test). `examples/occupied_time.rs` times the parts, alone or on matrices a solve wrote out.
