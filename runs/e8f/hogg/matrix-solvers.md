# Matrix solvers for Hogg 1's linear-scaling inner loop: what exists

Owner's direction, 2026-12-04: **stay dependency-free for now, and research the matrix solvers.**
This records what the field uses, what `electrons::linear` already has, and what would be worth
building next, each as a candidate for the owner, not a decision. Sources are listed at the end;
benchmark figures are the papers', on their hardware, and are indicative only.

## Where the cost is, and what replaces the eigensolver

| Job | `electrons::linear` now | Established alternatives |
|---|---|---|
| Density matrix | SP2 purification (Niklasson 2002) | TRS4 (trace-resetting, Niklasson); accelerated / non-monotonic recursive expansions (Rubensson); density-matrix minimisation (LNV, OMM); for gapless or hot systems, Chebyshev Fermi-operator expansion (CheSS) and pole expansion (PEXSI) |
| Overlap's inverse factor | Newton-Schulz for S^-1/2 | Recursive inverse factorisation (Rubensson et al. 2008) and its localised form (2020), which needs only local operations and is embarrassingly parallel at its lower levels; AINV-type inverse Cholesky |
| Sparse product | Block-sparse rows, Frobenius-norm screening, vectorised block kernel (DBCSR's techniques) | SpAMM (recursive, error-controlled approximate multiply); 3D / Cannon distributed SpGEMM (NTPoly, DB-SpGEMM, DBCSR) |
| Hardware | 4 CPU cores, AVX | GPU, including mixed-precision tensor cores |

## What the measurements in the literature say

- **For water specifically, purification beats diagonalisation by a lot.** In the ELSI paper
  (2020), NTPoly's purification outperformed ELPA, a leading parallel eigensolver, by an
  order of magnitude in every water calculation; for silicon (a smaller gap) the crossover was
  above 16,000 atoms. Water's large gap is what makes the density matrix sparse.
- **Purification needs fewer products than a Fermi-operator expansion** (low-order polynomials
  applied recursively; SP2 takes O(log condition-number) products), but its cost can grow
  unexpectedly where the gap closes, while a Chebyshev expansion's cost is known in advance
  (CheSS). Liquid water at 300 K has a gap, so purification is the right family; an expansion
  would only matter for a system that loses its gap.
- **The overlap step has better methods than ours.** Localised inverse factorisation and
  iterative refinement outperformed earlier parallel implementations in weak-scaling tests
  (Artemov, Rudberg, Rubensson). Ours converges as log(1/smallest eigenvalue), which is why
  the engine's nearly dependent water basis took all 200 steps.
- **Distribution across machines** is where DBCSR and NTPoly do most of their work (3D
  sparse products, non-blocking communication). That would matter for the 256- and 512-water
  boxes split over the fleet.
- **GPUs:** SP2 on tensor cores in mixed precision has reached over 130 TFLOP/s on one A100,
  with the open problem being accuracy at reduced precision; the Ozaki scheme (error-free
  splitting of a double-precision product into low-precision ones) is one answer. The
  engine's `program/` crate already finds a wgpu adapter.
- **Rust libraries, for when dependencies are reconsidered:** faer has strong dense kernels and
  newer sparse ones (a 2026 study puts its sparse kernels near the top of Rust options, on a
  par with Eigen); an old sprs report found its products much slower than SciPy's. None is
  block-sparse in the DBCSR sense.

## Candidates to build next, without dependencies (owner's call which and when)

1. **Localised recursive inverse factorisation** in place of Newton-Schulz: local, parallel,
   and less sensitive to near-dependence.
2. **SpAMM-style error control** in the product: a guaranteed bound on the whole product's
   error rather than the per-block bound we have now.
3. **TRS4 alongside SP2**, measured on the same water problems for products used.
4. **A sharper SP2 stopping rule** (the full Kruchinina-Rudberg-Rubensson criterion; ours is its
   simplest form).
5. **Later:** a distributed product across fleet machines, and a GPU product through the
   `program/` crate's wgpu.

## Sources

- ELSI, an open infrastructure for electronic structure solvers (2020): https://arxiv.org/pdf/1912.13403
- ELSI, a unified interface (2017): https://arxiv.org/html/1705.11191v1
- NTPoly, massively parallel sparse matrix functions: https://www.researchgate.net/publication/321956251_Massively_parallel_sparse_matrix_function_calculations_with_NTPoly
- DB-SpGEMM, distributed block-sparse products for linear-scaling DFT: https://dl.acm.org/doi/fullHtml/10.1145/3673038.3673159
- DBCSR on GPUs (CP2K): https://www.cp2k.org/_media/gpu_book_chapter_submitted.pdf
- SpAMM for purification with error control: https://arxiv.org/pdf/2005.10680
- Approximate multiplication in a task-based framework: https://arxiv.org/pdf/1906.08148
- CheSS, sparse matrix functions: https://arxiv.org/pdf/1704.00512
- Non-monotonic recursive expansions: https://arxiv.org/pdf/1101.0265
- Localised inverse factorisation, parallel comparison: https://arxiv.org/pdf/1901.07993
- Localised inverse factorisation: https://ar5iv.labs.arxiv.org/html/1812.04919
- SP2 on tensor cores: https://arxiv.org/pdf/2101.06385 and https://arxiv.org/pdf/2107.02737
- Reduced precision with the Ozaki scheme: https://arxiv.org/html/2407.13299v2
- Rust sparse kernels evaluated (2026): https://arxiv.org/pdf/2606.19213
- sprs product performance issue: https://github.com/vbarrielle/sprs/issues/184

## Built and measured (owner: "do 1, 2 and 3", 2026-12-04)

All three are options in `electrons::linear` beside what was there (`Settings::inverse`,
`Settings::bound`, `Settings::purifier`); every combination reproduces `scf::solve`
(`tests/linear.rs`, 10 passed).

Eight waters on a 2x2x2 lattice (test basis, 336 functions; `examples/linear_options.rs`,
`options-8-waters.txt`), dense solve 21.9 s:

| purifier, inverse factor, products | from dense (hartree) | solve | purification + factor | inverse factor products | last purification products |
|---|---|---|---|---|---|
| SP2, Newton-Schulz, filter | 1.8e-11 | 21.0 s | 5.8 s | 67 | 57 |
| SP2, Newton-Schulz, bound 1e-9 | 7.7e-11 | 21.9 s | 6.3 s | 67 | 57 |
| TRS4, Newton-Schulz, filter | 5.6e-11 | 22.2 s | 8.2 s | 67 | 99 |
| SP2, recursive, filter | 2.5e-12 | 21.9 s | 6.0 s | 610 (mostly small, lower levels) | 54 |
| TRS4, recursive, bound 1e-9 | 6.9e-11 | 26.6 s | 10.0 s | 682 | 96 |

- **SP2 against TRS4, corrected.** The first TRS4 formed X^2, X^3 and X^4, three products a step,
  and came out at 99 products against SP2's 57. That was one product a step more than TRS4
  needs: the traces that choose gamma come from X and X^2 without a product, and the step is
  X^2 times a degree-two polynomial. Rewritten at two products a step, and only one on steps
  that take the plain branch, TRS4 measures:

  | case | SP2 products | TRS4 products (was) |
  |---|---|---|
  | test matrix (40 x 40) | 32 | 33 (51) |
  | test water | 53 | 51 (93) |
  | engine water, 214 functions | 57 | **48** (99) |
  | eight waters, Newton-Schulz | 57 | **55** (99) |
  | eight waters, recursive factor | 54 | **53** (96) |

  So the two are about even, TRS4 slightly ahead on real water, with solve times equal within
  noise (18.4 s against 18.1 s at eight waters). The default stays SP2 for now; which one wins
  where the matrices are sparse is to be measured there.
- **The recursive factor takes the same time as Newton-Schulz** (6.0 s against 5.8 s); its 610
  products are mostly on small sub-matrices. Its gain, locality and halves that need no
  communication, cannot show here: **every block is still stored (fill 1.00)**. At 5.6 bohr
  spacing with this basis's diffuse functions, eight waters are all within each other's reach.
- **The bound** keeps its guarantee (whitening 6.6e-9 against 1.3e-10 filtered, energy within
  8e-11) and costs nothing measurable yet.
- So the defaults stay SP2, Newton-Schulz and the block filter until a system large enough to be
  sparse is measured; per the literature (ELSI) that is hundreds to thousands of atoms.

On the engine's own water basis (214 functions, nearly dependent): the recursive factor reaches
the same round-off floor as Newton-Schulz (5.1e-8 against 2.7e-8 in Z^T S Z) after its stopping
rule was fixed to stop at the floor rather than wait for a tolerance it cannot reach.

## Stage 2a, local Coulomb: verified on small clusters (2026-12-04)

`electrons::linear::coulomb::LocalCoulomb`: each atom pair's products fitted with the auxiliary
functions within a domain radius of either atom; the potential exact between atoms whose most
diffuse auxiliaries overlap, atomic multipoles to quadrupoles beyond; robust energy form.
Programs: `examples/local_coulomb.rs` (solves), `local_coulomb_check.rs` (J against the full
fit at one density), `local_coulomb_sizes.rs` (where the memory goes).

- **Multipoles:** agree with exact to 2.8e-14 at 27 bohr; the test fails with one sign flipped.
- **The code is right:** with a domain covering every atom (9 bohr on two waters) J matches the
  full fit to 1.3e-10 and the solve converges to the full fit's energy exactly (-152.7773964168,
  11 iterations); one water at 3 bohr likewise (-76.3877878730).
- **The method is unstable with this auxiliary set unless every pair's domain is complete.** A
  pair whose fit misses part of its products leaves that part of the density with no Coulomb
  repulsion, and the field runs into it:

  | waters | domain (bohr) | J error at the full fit's density | solve |
  |---|---|---|---|
  | 1 | 0 (pair-atomic) | 0.106 (hydrogen d-d products) | ran away, 8.7e7 hartree |
  | 2 | 3 | 2.5e-2 | ran away, 4.3e6 |
  | 2 | 5 | 1.6e-2 | ran away, 2.4e5 |
  | 2 | 7 (two pairs incomplete: O1 and H2a each with itself, 7.06 bohr apart) | 2.2e-3 | ran away, 3.0e4 |
  | 2 | 9 (all complete) | 1.3e-10 | converged, equals full fit |

- **Memory** is (functions on A) x (on B) x (auxiliaries kept), per atom pair: on two waters 137,
  156 and 189 M doubles of integrals at 3, 5 and 7 bohr; the pairs (21) and functions per atom
  (O 106, H 54) are fixed, the auxiliaries per pair grow from 888 (own molecule) to 1773 (both).

Not yet run on more molecules: the small clusters have not passed. What would make a small
domain stable is the question for the owner (see the session report).
