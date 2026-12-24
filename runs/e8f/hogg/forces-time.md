# A step's time, taken apart (night of 2026-12-25)

One step of the simulation is a solve and the forces at its answer. Eight waters in their 11.75 bohr box, basis cut 0.1,
1,096 functions, energy to 1e-9 Ha (`surface/pilot/boxes.txt`, `train00`), four processor threads:

| seconds | on the pilot's machines, 23 December | now | |
|---|---|---|---|
| solve | 1,838 | 299 | 6.1x |
| forces | 676 | 102 | 6.6x |
| **the step** | **2,514** | **401** | **6.3x** |

The same answer: the energy within 3e-10 Ha of the pilot's and of the PC's, every force within 3.2e-6 Ha/bohr (they are
some 0.01; the difference is where each solve stopped). The forces at a *fixed* density are within 7e-13 of the code
they replace. The machine's speed wanders by 10 to 15% from run to run.

Measured with `examples/force_time.rs`, which stores one solved density and times each part of the forces from it.

## The forces

| seconds, eight waters | before | after | what was wrong |
|---|---|---|---|
| set-up | 31 | 0 | made again what the solve still held (`solve_with_gradient` hands it over) |
| one-electron | 158 | 14 to 18 | 400 nucleus images one by one for each pair of primitives |
| exchange-correlation | 251 | 13 to 17 | four products with the whole density matrix; second derivatives point by point |
| grid electrostatics | 257 | 72 | multipoles of degree 12 for each point and image one by one |
| all | 697 | 102 | |

Two waters: 57 s to 12.

1. **The partition of space was 63% of the two-water forces** and nobody had looked: for each grid point it listed every
   atom image within 21 times the nearest distance, tens of thousands in a small box. Only a few atoms can compete;
   only those need neighbours, out to their own reach; and a competitor that cannot reach 1e-20 of the nearest one is
   dropped before the wide search. The shares keep their bits (`tests/periodic.rs`, `a_share_is_the_whole_product`).
2. **Exchange-correlation through the density's factor** (rank 40 of 1,096), as the energy already did, and the second
   derivatives contracted along the points as they are made.
3. **Eight points, or eight nuclei, at a time** for the multipole potentials, their gradients, the reciprocal sums and the
   nuclear tables; and the multipoles' gradient summed order by order instead of written out as three tables.
4. **Nuclei only as far as the density carries**: a pair of functions the density hardly holds meets few or none.
5. **A short potential ends where it vanishes** (15 bohr on an oxygen) and not where the last charge is (17).

## The solve

6. **The coarse grid is on by default** (the owner's decision), derived from the full grid's size, and dropped by the
   solve itself if a visit does not halve the error.
7. **Matrix products**: fused multiply-adds in tiles that fill the processor, 27 to 63 GFLOP/s a thread. Still the same
   bits on every machine, a fused operation being exactly specified; a processor without it is slow, not different.
8. **The coarse steps' two potentials are added on their one grid** before one matrix is made of them, and each thread
   adds its own part of a matrix (one thread had been adding everybody's).
9. **Purification on dense matrices** where nothing is sparse: 3 s to 1.1 a step.
10. The points' batches are made in parallel, each shell's reach worked out once.

A coarse step went from 30 s to 7, a visit to the full grids from 165 to about 45.

## Where the time is now

| seconds | |
|---|---|
| set-up | 60 |
| 15 coarse steps | 105 |
| 3 visits to the full grids | 135 |
| forces | 102 |

What did *not* help, so that it is not tried again: loads split by the compiler for old processors (there are few); vectors
of 512 bits in the multipoles (no faster than 256); fewer multipoles far from an atom (they are needed to the edge).
