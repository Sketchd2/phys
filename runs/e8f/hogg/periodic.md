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

## Decided: option 1 (owner, 2026-12-10)

The box's electrostatics extend the grid Coulomb with multipole compensation. In detail:

- **Each atom's share, compensated.** In each `(l, m)` component the radial solve already has, the
  share's multipole `Q_lm` is matched by a Gaussian of the same moment (one width `sigma` for every
  atom), and the radial solve is run on the share minus that Gaussian. Its tail is then zero to the
  quadrature's own accuracy, so its potential vanishes where the share and the Gaussian do: summed
  over the few images in reach, as now.
- **The smooth remainder.** The compensating Gaussians and the nuclei (as Gaussians of the same
  width, the point-minus-Gaussian difference being short-ranged and analytic) carry the cell's whole
  charge, neutral; their periodic potential is an Ewald sum, done exactly.
- **Nuclear repulsion** is the same Ewald sum for the nuclei's own charges.

Two choices of mine inside it, stated rather than buried:

- **Stratmann's partition in the box** (Stratmann, Scuseria and Frisch 1996) instead of Becke's.
  Becke's cell functions never reach exactly one or zero, so in a box every point's share depends on
  atoms tens of bohr away and every image of them; Stratmann's reaches them exactly beyond a fixed
  ratio of distances (`a = 0.64`), which makes each share a finite, exact sum. It changes the
  integration weights, not what is integrated: the difference is quadrature error, which the
  cluster's own Becke/Stratmann comparison measures. The cluster code keeps Becke's.
- **Gamma point only**, as above.

## Order of work

1. Box geometry and image enumeration; overlap and kinetic over images. *(done)*
2. The box's grids (Stratmann partition over atoms and images) and batches whose functions include
   their images; exchange-correlation in the box. *(done)* The box basis is every image of every
   function that reaches the grid's bounding box, mapped back to its cell function, so batches,
   density and XC are the cluster's code unchanged. Measured on water in a 9 bohr box (33 cell
   functions, 985 box functions): the density against explicit copies within 4.8e-14; its integral
   4.29317679 against tr(DS) 4.29317618 in the box, where the cluster's tr(DS) is 4.29308231; XC
   after a lattice shift equal to 12 digits (-5.868959129934); a box too large for any image
   reproduces the cluster's XC bit for bit. With the images left out, the density is off by 1.0
   and the test fails. **Scale:** each point sees every function within reach, so a 64-water box
   puts about 20k functions near each point. This is the cost the reach measurement found, and a
   cell list for building the grid is needed too.
3. Electrostatics by the chosen route, with the nuclei.
4. Forces in the box.
5. Validation: a box so large no image reaches reproduces the cluster to the last digit; moving an
   atom by a lattice vector changes nothing; energy per molecule converges as the box grows; a small
   box against the same box doubled (a 2x2x2 supercell at Gamma samples the small box at eight
   k-points, so the two must agree only as the box grows, which is itself a check of Gamma-only).
