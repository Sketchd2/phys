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
3. Electrostatics by the chosen route, with the nuclei. *(done)* `linear::box_coulomb`: each
   atom's Stratmann share compensated by Gaussian multipoles of width `sigma` (moment matched by the
   radial solve's own quadrature, so the solved potential has no tail) and summed over the images in
   reach; the compensating Gaussians and the nuclei as Gaussians by a reciprocal sum; each nucleus
   less its Gaussian (`Z erfc / r`) analytic over images (`integrals::nuclear_screened_block`); the
   repulsion by Ewald at the same split. Every term in the `G != 0` convention: a real-space sum of a
   charge with no multipoles is its Fourier series less `(2 pi / 3 Omega) int r^2 rho`, and both
   short sums carry that constant back. Wired into `linear::solve` as `Settings::periodic`
   (`Periodic { cell, width }`, needs `grid_coulomb`). Measured (`tests/box_coulomb.rs`,
   `examples/box_coulomb.rs`, `examples/box_solve.rs`):
   - the screened attraction: `1e-15` range to the full attraction within 1.8e-14; against a fine
     grid within 2.3e-6 on elements near 100 (the grid's own error at the nuclei).
   - a water at a fixed density in a 30, 40, 50 bohr box against the cluster on the same partition
     less the tin-foil dipole lattice energy `-2 pi mu^2 / (3 L^3)` (6.2e-4, 2.6e-4, 1.3e-4): left
     7.0e-6, 2.3e-6, 1.3e-6, which is `8e-7 + 150 / L^5` (the fit from 30 and 50 predicts 40 exactly).
   - the split width: in a 9 bohr box, `sigma` 1.0 against 1.5 within 1.7e-7 at 200 radial Poisson
     points. At 100 it was 1.6e-5: the compensated potential is interpolated between radial nodes
     where a Gaussian of width 1 varies on the nodes' own spacing. **200 radial Poisson points is
     what the box wants**, not the cluster's 100.
   - a lattice vector: 1.4e-14.
   - solved: a water in a 30 and a 40 bohr box, less the lattice term, -74.5193094 and -74.5193105,
     ten steps each; the cluster -74.5193443, 3.1e-5 of the difference being the partition
     (Stratmann's grids against Becke's at the cluster density: Coulomb 3.0e-5, XC 1.0e-6).
   - defects caught: either constant left out (0.54 and 1.08 hartree with `sigma`), the wrong phase
     `i^l` (0.23), the home cell only (1.5e-4), the cluster's attraction in the solve (2.35).
   - not yet: the nonlocal correlation (vdW-DF) has no periodic form; a box solve with it set stops
     and says so. **Owner's decision whether it joins this build.** Forces in a box stop likewise
     until piece 4. Cost: the Poisson grid's setup is 100 s for an isolated water in a 30-50 bohr
     box (Stratmann's share at far points sees many images); in a liquid the nearest atom is close.
4. Forces in the box. *(done)* `linear::gradient` with `Settings::periodic` (`box_gradient`): each
   term of the box's energy differentiated in the box, each checked against central differences of
   its own energy at a fixed density in a 9 bohr box (`tests/box_coulomb.rs`):
   - one-electron (overlap, kinetic, screened attraction, over images and nucleus images;
     `integrals::one_electron_pair_gradient`) and the Ewald repulsion: 8.2e-9, net 2.3e-14; the home
     cell alone is 8.8e-4 off.
   - exchange-correlation (`gradient::xc_gradient_on`, the cluster's code on the box's batches, with
     `periodic::share_gradient` for Stratmann's partition over images): 1.5e-9; the owner's response
     alone is 0.58 off.
   - the grid electrostatics (`BoxCoulomb::gradient`, the cluster's `gradient_exact` carried into the
     box with the compensation, reciprocal sum and second-moment constant in the adjoint chain):
     9.7e-8 at 100 radial points, net 1.0e-10, where the cluster's own is 1.0e-7; at 50 points both
     are about 5e-6 off (the method's discretisation, the same in a 30 bohr box and with `lmax` 0).
     Without the compensating coefficients' adjoint, 9.0e-2.
   - the whole force against differences of the solved energy, one hydrogen: 4.2e-6 at the default
     grids (3.5e-6 at half the step), where the cluster through the same solver is 9.8e-7 on this
     water and 2.4e-6 at worst on the engine's. Every term being exact at a fixed density, what is
     left is the density's response to the grids' asymmetry (the Fock matrix as the energy's
     derivative: 2.0e-5 along a perturbation in the box, 3.3e-5 in the cluster). At coarse grids
     (Poisson 100, matrix 70, `lmax` 6, `theta` 12) box and cluster are both 1.9e-4 off.
5. Validation: a box so large no image reaches reproduces the cluster to the last digit; moving an
   atom by a lattice vector changes nothing; energy per molecule converges as the box grows; a small
   box against the same box doubled (a 2x2x2 supercell at Gamma samples the small box at eight
   k-points, so the two must agree only as the box grows, which is itself a check of Gamma-only).
   *(done)* Measured:
   - a box no image reaches: overlap, kinetic, grid and exchange-correlation the cluster's to the
     last bit; the electrostatics the cluster's less the tin-foil dipole lattice energy, to
     `8e-7 + 150 / L^5` at a fixed density (piece 3). Not to the last digit: a polar molecule in a
     periodic box has that lattice energy, and Stratmann's partition is not Becke's (3.1e-5 of the
     solved water's 3.4e-5 from the cluster).
   - a lattice vector: overlap and kinetic 1e-14, the electrostatics 1.4e-14.
   - energy per molecule as the box grows: a water solved in a 30 and a 40 bohr box, each less its
     dipole's lattice energy, agree to 1.1e-6 (`tests/box_coulomb.rs`).
   - a box against the same box doubled (`examples/box_supercell.rs`, a water at the default grids):
     at 9 bohr the doubled cell is 8.1e-4 hartree per water lower (Gamma-only in the small cell);
     at 12 bohr 2.9e-8. The liquid's boxes (23.5 bohr for 64 waters) are well past where Gamma-only
     stops mattering for this basis.

6. **The non-local correlation in the box** *(done, owner's request of 2026-12-13; direct sum with
   a tail by the owner's choice)*: `linear::box_vdw`. The cluster's double sum, each kept point against
   every point and image within a cutoff (`CUTOFF`, 30 bohr), the pairs beyond by the kernel's
   asymptote spread over the cell. Measured (`tests/box_vdw.rs`): a box no image reaches is the
   cluster's sum on the same grid to the last bit; in a 9 bohr box 20, 30, 40 bohr give 0.0743826018,
   0.0743822458, 0.0743822613 (without the tail 30 against 40 is 1.4e-6); the matrix is the energy's
   derivative to 1.3e-9; the gradient its derivative to 1.0e-8 (images left out of the points'
   motion: 1.1e-4); a lattice vector changes nothing. A water solved in a 9 bohr box with vdW-DF1:
   the force on a hydrogen against differences of the solved energy 4.5e-6 off (4.2e-6 without),
   net 1.1e-10. Open: the cutoff measured on a density whose smallest kept `q` is 1.21 (a liquid's
   is lower between molecules), and the GPU row engine does not serve the box's rows (CPU only).

**The build is complete** (2026-12-12): every piece above done and tested against the cluster and a
defect. Open for the owner: whether the nonlocal correlation (vdW-DF) gets a periodic form (a box
solve with it set stops and says so), and the cost of the Poisson grid's setup, which is 100 s for an
isolated water in a large box and has not been measured for a liquid's box.
