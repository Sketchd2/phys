# The periodic box (stage 3 of `electrons::linear`): plan and the one open choice

`linear/mod.rs` plans stage 3 as "a periodic box, with exact long-range sums, for the liquid". The
owner set the boxes on 4 December (`runs/e8f/hogg-method-1.html`): 64 waters for the equilibrium
properties (12.4 A, 23.5 bohr edge), 256 for the two-phase boiling check and transport, each at a
second size. This note lists what a box needs, which pieces are mechanical, and the one piece whose
method is a choice.

## What changes in a box

A Gaussian basis in a cubic box of edge `L`, sampled at the Gamma point (one k-point: each function
interacts with every periodic image of every function, and the density is periodic). Gamma-only is
the standard choice for a liquid box this size (an insulator, a 12 A cell), and it keeps every matrix
real and the same size as now, so the linear solver's sparse algebra is unchanged.

| piece | what it becomes | depends on the open choice |
|---|---|---|
| overlap, kinetic | sums over images: `S_mn = sum_T <m|n(T)>`, short-ranged | no |
| exchange-correlation | atom-centred grids for the atoms in the cell, each point seeing every image function within reach; Becke's partition over all atoms and their images | no |
| the cluster's outside points | gone: every point is inside some atom's cell | no |
| nuclear attraction, Coulomb, nuclear repulsion | conditionally convergent one at a time; only the cell's total charge (electrons and nuclei, neutral) has a finite periodic energy | **yes** |
| forces | the same terms in the box; the grid response as now | follows the above |

## The open choice: periodic electrostatics for an all-electron density

The difficulty is the core: the oxygen 1s density varies on a scale of 0.01 bohr, so any method that
puts the whole density on one uniform grid needs an impossibly fine one. Three ways:

1. **Atom-centred Poisson with multipole compensation** (Delley's DMol route; this engine's grid
   Coulomb extended). Each atom's Becke share minus a Gaussian with the same multipoles has no
   multipoles, so its potential is zero beyond its reach: solved atom by atom as now, summed over the
   few images in reach. The compensating Gaussians (and Gaussian nuclei) are smooth, and their
   periodic potential is an Ewald sum, done exactly. Builds on what exists and is tested; exact up to
   the harmonic cutoff `lmax`, which the cluster already has.
2. **Gaussian and plane waves with augmentation** (CP2K's GAPW). Smooth density on an FFT grid, hard
   atom-centred parts separately. Well established, but a second representation and a large build.
3. **Ewald over the density-fitted Coulomb** (periodic auxiliary basis). Reuses the fitted Coulomb,
   whose memory is what this solver was built to avoid.

Recommended: **1**, because it is the grid Coulomb already built, tested and given exact forces, with
one new piece (the compensating multipoles and their Ewald sum, which `src/ewald.rs`'s split also
uses). Its cost per point is local, which is what linear scaling needs.

## Order of work

1. Box geometry and image enumeration; overlap and kinetic over images. *(started)*
2. Exchange-correlation in the box: periodic Becke partition, image functions per batch.
3. Electrostatics by the chosen route, with the nuclei.
4. Forces in the box.
5. Validation: a box so large no image reaches reproduces the cluster to the last digit; moving an
   atom by a lattice vector changes nothing; energy per molecule converges as the box grows; a small
   box against the same box doubled (a 2x2x2 supercell at Gamma samples the small box at eight
   k-points, so the two must agree only as the box grows, which is itself a check of Gamma-only).
