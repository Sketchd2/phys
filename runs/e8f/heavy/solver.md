# Heavy atoms and metals through the three-dimensional solver

Started 29 December 2026, branch `claude/heavy-solver`. Non-relativistic PBE throughout. Programs: `examples/heavy_*.rs`;
an element's derived basis is kept in `basis/Z-TOLERANCE.txt` (the example's own cache; the engine reads none of it).

**Next step:** none; finished 29 December 2026. The questions for the owner are section 9.

## 1. One atom

### What was wrong: iron, nickel and tin were derived in the wrong state

`element::derive` chose the spin among s and p functions alone, then tried d functions at that spin only; the atom then swapped
fillings for ever, was counted as not settled, and d was given up. Copper was right by luck (one unpaired either way).

| | before, hartree | unpaired | d electrons | after | unpaired | d electrons |
|---|---|---|---|---|---|---|
| Fe | -1257.594383 | 0 | **0** | -1263.436256 | 4 | 6.345 |
| Ni | -1495.865263 | 0 | **0** | -1508.076826 | 2 | 9 |
| Sn | -6024.852331 | 0 | 20 | -6024.875576 | 2 | 20 |
| Cu | -1640.298745 | 1 | 10 | the same | | |

Two small changes: the spin is asked again with each further angular momentum while that lowers the energy (`element.rs`), and where
whole filling has no answer the levels that cross share electrons until they are level (`atom.rs`, `Shared`: iron's 3d and 4s).
Hydrogen to argon are the same to the bit at 1e-5 (`basis/light-before.txt`, `examples/heavy_fingerprint.rs`). Tests: `tests/heavy.rs`.

Silver, which the relativity child also found wrong (3 unpaired, -5199.274), is mended by the same: 1 unpaired, -5199.5815 against
its much larger basis's -5199.582. Its totals for iron, nickel and tin (`relativity.md`), found by itself, are ours: -1263.436, -1508.077, -6024.8757.

**The mend in the tree is the relativity child's** (`electrons/share.rs`, 00fa891d), taken over this branch's at the orchestrator's word: the same idea made
apart, and it counts the atoms that do not settle. With it copper's, nickel's and tin's bases at 1e-4 are the same to the bit as the ones measured with here; iron's has the same exponents and energy, its contractions within 2e-4.

### Functions an atom brings (tolerance 1e-4), by the cut of diffuse primitives

| cut | none | 0.05 | 0.1 | 0.2 |
|---|---|---|---|---|
| Cu | 140 | 95 | 70 | 50 |
| Ni | 140 | 95 | 70 | 50 |
| Fe | 147 | 102 | 77 | 57 |
| Sn | 172 | 147 | 137 | 103 |

(A water has 137.) What the cut costs copper's atom in three dimensions: 0.1 mH at 0.05, **2.5 mH at 0.1**, 29 mH at 0.2 (its 4s is diffuse).

### Three dimensions against the radial atom, copper, s p d functions only

| Coulomb | radial points | scale, bohr | 3D less radial, hartree |
|---|---|---|---|
| fitted (`scf`) | 70 / 100 / 200 | 2.49 | +6.5e-5 / +1.3e-5 / +5.5e-6 |
| Poisson (`linear`) | 70 / 100 / 150 / 200 / 300 | 2.49 | -2.5e-2 / -1.5e-3 / +3.5e-4 / +2.0e-4 / +5.5e-5 |
| Poisson | 100 / 150 | 1.0 | +4.9e-4 / +1.5e-4 |
| Poisson | 100 / 150 | 0.3 | +2.9e-4 / +6.3e-5 |

Angular order (16, 24, 32) and lmax (8, 12, 16) change nothing in a lone atom. What fails first is the **Poisson solve's radial points**: water's 100 on the
covalent radius's scale are 1.5 mH out, because copper's 1s is 0.03 bohr wide. The scale of 1 bohr cures it at the same cost; what is
left falls with the fourth power of the points and is the same in every surrounding. Nearly dependent functions are no trouble (overlap down to 1.5e-9, one or two left out).

### Open d shells

Nickel and iron settle in `scf`, which shares electrons over degenerate levels, and not in `linear`, which fills whole orbitals (60 steps, commutator 2e-2). Their
3D energies lie below the spherical atom's because a part-filled d shell gains by not being round. Tin's p2 is a closed set of whole orbitals only by broken symmetry and settles in both.

## 2. Two atoms: Cu2, closed shell

`pairs.txt` has every solve. Derived basis at 1e-4, cut 0.05 unless said.

| | r_e, A | w, cm-1 | D_e, eV |
|---|---|---|---|
| fitted Coulomb | 2.251 | 256 | 2.13 |
| Poisson 100, 24, 16, scale 1 | 2.250 | | 2.13 |
| Poisson 100, 16, 12, scale 1 (water's) | 2.245 | | 2.10 |
| Poisson 100, 24, 16, cut 0.1 | 2.247 | | 2.20 |
| PBE, published [1] | 2.21 | 269 | 2.26 |
| relativity's part, published, perturbative, Hartree-Fock and GVB [2] | about -0.05 | about +15 | about +0.065 |
| ours with that added | 2.20 | 271 | 2.19 |
| experiment and CCSD(T), as given in [3] | 2.218 | 266.5 | 2.02 |

[1] arXiv:1502.00107; [2] OSTI 6050467 (1983); [3] arXiv:2404.13231. **Read through search excerpts only: arxiv.org is refused by this container's
network, so whether [1] is all-electron and relativistic is not confirmed.** No published non-relativistic PBE value was found.

Force against slope at 2.25 A (Poisson, 100, 16, 12): 7.150e-4 against 7.125e-4 hartree/bohr from energies at +-0.01 A.
Copper needs **angular 24 and lmax 16** where water uses 16 and 12: the force at 2.20 A goes -0.0068, -0.0079, -0.0082 (200 points) towards the fitted route's -0.00845.
No cut at all (280 functions) changes the forces by under 7e-5.

## 3. Two tin atoms

Triplet (the p2 pairs of two atoms), cut 0.1, Poisson 100, 24, 16, scale 1. Energies at 2.70, 2.75, 2.80 A and the slopes there (0.0217, 0.0099, -0.0004 hartree/bohr):
**r_e 2.80 A, D_e 2.75 eV** without relativity. The published PBE value was not found in the search, so this stands uncompared.
It settles with no trouble, its 137 functions an atom and their f and g included.

## 4. A metal in a box

### What stood in the way, and what was built

| in the way | what was done |
|---|---|
| no gap: whole orbitals never settle | `Settings::smearing`, off by default: Fermi and Dirac's filling, one Fermi level over all ways, the free energy (its slope is the force) and the cold one, `A + T S / 2` |
| charge going to and fro between 3d and 4s | the matrix is mixed, 0.3 of what is left at a step, with differences weighed by what the density feels of them: 3 or 4 full and 9 to 15 coarse steps |
| functions that repeat or change sign are too few | `Settings::waves`, none by default: waves of any length. Real arithmetic throughout: each shell twice, its cosines and its sines, so the grid code serves unchanged |

A grid of waves at a quarter turn off, `(n + 1/4) / N`, is by the crystal's mirrors the grid of `2 N` a side at a half: eight waves for a 4 x 4 x 4 grid.
They are the same as a doubled cell to every digit shown (two lithium atoms out of true: free energy, heat, Fermi level; forces to 3.9e-10).

Planted defects, each caught by `tests/smeared.rs`: a Fermi level for each way; the energy without the heat; half the filling in the weighted density;
a sine's other order without its sign; the matrix not made a wave's; forces without the sines.
`tests/heavy.rs`, likewise: levels never shared (both tests fail); the spin asked of s and p alone (the second fails).

**Not on the card yet:** `gpu/` serves ways that differ by a sign alone (`signs_of_ways`), and answers waves with none, so they run on the processor.
What it would take: a factor for each way and image in place of the sign bit. Not done here: it cannot be tried without a card.

### The radial grid between close neighbours

Two atoms and one wave, cut 0.2, millihartree an atom above 300 points at a scale of 2 bohr:

| points, scale (bohr) | 3.5 A | 3.6 | 3.7 | 3.8 | spread |
|---|---|---|---|---|---|
| 100, 0.5 | 13.9 | 16.0 | 15.2 | 13.8 | 2.2 |
| 100, 1 | 5.96 | 5.62 | 6.05 | 6.13 | 0.5 |
| 100, 2 | 2.89 | 3.05 | 2.83 | 2.98 | 0.22 |
| 150, 1 | 1.12 | 1.20 | 1.16 | 1.19 | 0.08 |
| 200, 1 | 0.32 | 0.33 | 0.34 | 0.33 | 0.03 |
| **200, 2** | 0.26 | 0.26 | 0.26 | 0.25 | **0.004** |
| 300, 1 | 0.01 | 0.01 | 0.01 | 0.01 | 0.002 |

A lone atom is 0.5 out at 100 and scale 1 and says nothing of this: with twelve neighbours at 4.8 bohr each atom's share of space ends steeply, and that is where points are
wanted. More of them near the nucleus (scale 0.5) makes it worse. The angular grid (24 for 16) and the nearly dependent functions (1e-6 for 1e-8) move all four alike, by 0.19 to 0.22 and 0.02 to 0.04.
The first curves (100 points, scale 1) are in `metal.txt` and are not used below.

### Copper's lattice constant and bulk modulus

`heavy_metal`, PBE without relativity, basis at 1e-4, the two-atom cell, 200 radial points at a scale of 2 bohr, angular 16, lmax 12, four lattice constants
(3.5 to 3.8 A), `eos.py`'s cubic Birch-Murnaghan curve. The cold energy's fit, the free energy's in brackets.

| grid of waves (by mirrors) | cut | width, hartree | a, A | B, GPa |
|---|---|---|---|---|
| 2 x 2 x 2 | 0.2 | 0.01 | 3.577 (3.578) | 172 (171) |
| | 0.1 | 0.01 | 3.598 (3.600) | 151 (150) |
| | 0.05 | 0.01 | 3.599 (3.600) | 151 (150) |
| 4 x 4 x 2 | 0.2 | 0.01 | 3.646 (3.647) | 159 (158) |
| 4 x 4 x 4 | 0.2 | 0.02 | 3.628 (3.652) | 160 (151) |
| | 0.2 | 0.01 | 3.633 (3.636) | 159 (157) |
| | 0.2 | 0.005 | 3.634 (3.635) | 158 (158) |
| | 0.1 | 0.01 | 3.660 (3.664) | 130 (128) |
| 6 x 6 x 4 | 0.2 | 0.01 | 3.643 (3.645) | 156 (155) |
| | **0.1** | 0.01 | **3.670 (3.672)** | **126.5 (125)** |
| 8 x 8 x 6 | 0.2 | 0.01 | 3.639 (3.643) | 156 (155) |

So the cut is settled at 0.1 (0.05 is the same to 0.0001 A), the width moves the cold curve by 0.001 A from 0.01 to 0.005, and the waves are settled to about 0.004 A: the last grid's
step, taken from cut 0.2, would put the best run at 3.666 (3.671). **Ours: 3.67 A and 126 GPa, settled in the waves, the cut, the width and the radial grid to about 0.005 A and a few GPa.** Not tried: a basis derived tighter than 1e-4. Four points and a cubic curve leave no residual, so the fit has no error of its own to show.

| PBE, all electrons | a, A | B, GPa |
|---|---|---|
| **ours, no relativity** | **3.67** | **126** |
| no relativity, Gaussians, periodic [4] | 3.663 | 127 |
| scalar relativity, the same paper [4] | 3.623 | 142 |
| scalar relativity, FP-LAPW [5] | 3.635 | 139.8 |

**Relativity makes 0.040 A (1.1%) and 15 GPa of it**, [4]'s two rows; it is all of what is left between us and the relativistic values. The energy against the engine's own free atom
(-1640.298745) is 3.33 eV an atom, not compared: no published value without relativity was found.

### The force on a moved copper atom, and the angular grid it needs

One of two atoms moved 0.2 bohr along a side at 3.65 A, cut 0.2, one wave, 200 radial points unless said:

| radial, angular, lmax | force, hartree/bohr | against the finest |
|---|---|---|
| 200, 16, 12 | 0.003803 | **-29%** |
| 100, 24, 16 | 0.006048 | +13% |
| **200, 24, 16** | 0.005284 | -1.3% |
| 200, 24, 24 | 0.005295 | -1.1% |
| 200, 32, 16 | 0.005343 | -0.2% |
| 200, 32, 24 | 0.005354 | |

Against the slope of the free energy (0.18 and 0.22 bohr): 0.005284 for 0.005287 at 24, 16; 0.003803 for 0.003896 at 16, 12. So the forces belong to their energy on either grid, and at 16, 12 it is the
**energy that is wrong when an atom leaves its place**. In the crystal every direction's error is the same at the four lattice constants (0.19 to 0.22 mH), so the curves above stand; **a liquid needs 200, 24, 16**.

## 5. The cost

`examples/heavy_cost.rs`, this machine's four cores, no card, the Gamma point, one full step and six to ten coarse ones, cut 0.1 for both (`cost.txt`). Water at 100, 16, 12; copper at 200, 16, 12.

| box | functions | s | GB | Coulomb | exchange-correlation and matrix |
|---|---|---|---|---|---|
| 1 water | 137 | 16 | 0.16 | 9 | 5 |
| 2 | 274 | 36 | 0.34 | 19 | 12 |
| 4 | 548 | 64 | 0.69 | 30 | 26 |
| 8 | 1,096 | 167 | 1.42 | 63 | 85 |
| 4 copper | 280 | 35 | 0.59 | 10 | 19 |
| 8 | 560 | 84 | 1.23 | 24 | 46 |
| 8, 100 radial points | 560 | 45 | 0.75 | 12 | 22 |
| 8, cut 0.2 | 400 | 64 | 0.57 | 28 | 27 |
| **16** | 1,120 | **284** | 2.95 | 91 | 159 |
| 3 copper and 1 tin | 347 | 39 | 0.62 | 10 | 22 |

The same solves run until settled, 1e-7 (the machine a little quicker that hour, so compare within a table):

| box | functions | steps, full and coarse | s | GB |
|---|---|---|---|---|
| 8 water | 1,096 | 4 + 12 | 346 | 1.49 |
| 8 copper | 560 | 3 + 9 | 104 | 1.26 |
| **16 copper** | 1,120 | 4 + 16 | **684** | 2.66 |
| 8 copper, angular 24, lmax 16 | 560 | 3 + 10 | 330 | 2.24 |

**An atom of copper costs less than a water in a box of as many** (8 of each: 104 s against 346, 1.26 GB against 1.49), having half the functions (70 for 137) and twice the radial points.
**At the same number of functions copper costs twice as much**: 684 s against 346, 2.66 GB against 1.49, with 20 steps for 16.

### A liquid copper cell on the owner's PC (reckoned, not run)

The PC with its card settles 8 waters in about 170 s where this machine takes 346, so it is taken as **twice as fast**. Time grew 3.4-fold and 3.9-fold a step from 8 to 16 atoms; four-fold a
doubling is used. Memory grew 2.1- to 2.4-fold a doubling.

| cell, one point (Gamma) | functions | crystal's grid (200, 16, 12): the PC, one solve | GB | **a liquid's grid (200, 24, 16)**: the PC, one solve | GB | 1,000 solves |
|---|---|---|---|---|---|---|
| 16 Cu | 1,120 | 6 min (684 s measured here) | 2.7 (measured) | 17 min | 4.8 | 12 days |
| 32 Cu | 2,240 | 23 min | 5.5 to 6.5 | **1.1 h** | 10 to 12 | 48 days |
| 64 Cu | 4,480 | 1.5 h | 11 to 15 | **4.6 h** | 20 to 28 | 190 days |
| 24 Cu + 8 Sn | 2,776 | 25 min | 6 to 7 | 1.3 h | 10 to 13 | 52 days |
| 48 Cu + 16 Sn | 5,552 | 1.7 h | 12 to 16 | 5 h | 21 to 29 | 210 days |

The liquid's grid is taken as 3 times the time and 1.8 times the memory of the other: 8 copper atoms took 330 s and 2.24 GB on it for 104 s and 1.26 GB, with one step more.
Tin's part is from 3 Cu + 1 Sn against 4 Cu: 1.1 times the time and 1.05 the memory. These are starts from the free atoms and energies alone; a start from the step before and the forces are not
in them. What could make them wrong: the card's gain was measured on water and not on these boxes; a longer box may take more steps (16 atoms took 20 where 8 took 12). **64 atoms do not
fit in 16 GB on the liquid's grid**, and 32 only just; the solver for water keeps tables on disk (`aside`) and the one with levels filled in part does not.
The Coulomb solve (37%) and the exchange-correlation with the matrix (57%) are nearly all of it. The levels are 2%.

### The inner electrons held as in the free atom

`examples/heavy_core.rs`: how much of each inner orbital of the free atom lies outside what is filled in the pair, times its depth, summed over both spins and every component.

| | held | the atom itself | in the pair | what holding costs, an atom |
|---|---|---|---|---|
| Cu2 at 2.25 A | 1s to 3p, 18 of 29 electrons | 0.017 mH | 0.053 | **0.04 mH** |
| Sn2 at 2.80 A | 1s to 4p less 3d, 26 of 50 | 0.014 mH | 0.039 | **0.025 mH** |

To second order and at the field as it is; what lies above zero in the orbitals mixed in is not counted, so it is the size and not the number. It is some 0.02 kcal/mol, nearly all from 3s and 3p.

**What it would save**, reckoned from the measured parts: 70 functions become 61, so the matrix part falls to 0.76; the density's primitive pairs of one atom fall from 14.5 to 5.5 thousand.
Together about **0.65 of the time (1.5 times faster)** and 0.8 of the memory. It does not save radial points: the 200 are wanted between the atoms and not at the nucleus (section 4).
How it would be built, if wanted: the engine's own free atom's 1s to 3p, orthogonal to the rest by projecting them out of the valence functions; their density added once; forces with the held orbitals'
own slope. A setting, off by default, in new files, and a test against the full solve.
**Recommendation: not now.** 1.5 times does not bring 64 atoms within reach. It is worth its error (0.04 mH an atom) when relativity goes in, because the held orbitals are the ones relativity
changes most and would then come from the atom ready made.

## 6. For the PC

Nothing is asked. The grids of waves do not run on the card (section 4), and they were settled here. One run would replace the reckoning above by a measurement, if the owner wants it; but
`heavy_cost` runs on the processor alone, so it needs a version that hands the solver the card as the water boxes' programs do. That was not written, for want of a card to try it on.

## 7. What was wrong, in one place

1. Iron, nickel, tin and silver were derived in the wrong state (section 1); mended, light elements the same to the bit.
2. The solver had no answer for a metal (section 4); three settings added, all off by default, and no existing answer moves.
3. Water's grid (100 radial points on the covalent radius) is 1.5 mH out in a copper atom and scatters by 0.5 mH in the metal, which moved the first curves; and its 16 angles make a moved copper atom's force 29% small. 200 points at 2 bohr and 24, 16 cure both. Not a defect in water's results: it is copper's 1s and its twelve close neighbours.

## 8. Not done, and what it would take

- **Magnetic metals** (Ni, Fe): the solver with levels filled in part is closed-shell, both spins alike. It needs two densities with one Fermi level, through every part of `smeared.rs`. Copper and tin do not need it.
- **Waves on the card**: a factor a way and image in `gpu/src/matrix.rs` and its shaders, tried on a machine with a card.
- **Tables on disk and a breakpoint for the smeared solver**: as water's solver has. Needed for 64 atoms, and for 32 in comfort.
- **Relativity in three dimensions**: not in this task; `relativity.md` has the atoms. It is 0.040 A of copper's lattice constant.
- **Liquid cells themselves**, 32 atoms and up: no solve was run above 16, so whether the steps grow with the box is not known.
- **Tin as a metal** and the copper-tin crystal: only timed, no curve.
- The published papers were read through search excerpts: this container's network refuses arxiv.org and pure.mpg.de. The rows of [4] were given by separate searches in the same figures; its Table S3 should be opened once by somebody who can. Whether [5]'s value is copper's own in PBE is as the excerpt gives it.

## 9. Questions for the owner

1. **Copper's grid.** Recommended: 200 radial points at 2 bohr, angular 24, lmax 16 for anything out of a perfect crystal (the force within 1.3%); 16 and 12 only for a crystal's curves. Water's 100, 16, 12 would give copper's forces wrong by tens of per cent.
2. **The cut of diffuse functions for a metal.** Recommended: 0.1, as for water. It gives the lattice constant of 0.05 to 0.0001 A; 0.2 is 0.027 A and 29 GPa out.
3. **The width of the filling.** Recommended: 0.01 hartree with the cold energy for lattice constants. For a liquid at a temperature, the electrons' own temperature is the physical width (0.0043 hartree at 1,358 K), and then the free energy is the right one; nothing is chosen by hand.
4. **Hold the inner electrons?** Recommended: not now (1.5 times faster); again with relativity.
5. **What next for bronze?** At about 48 days for 1,000 solves of 32 atoms, dynamics straight from the solver is out of reach on the PC. Recommended: relativity in the three-dimensional solver first, then small cells (4 to 16 atoms, under 20 minutes each) as the data for a derived force law, as was done for water.

## Sources

- [1] [arXiv:1502.00107](https://arxiv.org/abs/1502.00107), Cu2 with PBE
- [2] [OSTI 6050467](https://www.osti.gov/biblio/6050467), relativity's part in Cu2
- [3] [arXiv:2404.13231](https://arxiv.org/abs/2404.13231), Cu2, experiment and CCSD(T)
- [4] [arXiv:2607.11711](https://arxiv.org/abs/2607.11711), copper with all electrons, with and without relativity
- [5] [arXiv:1404.3015](https://arxiv.org/abs/1404.3015), all-electron calculations across the periodic table
