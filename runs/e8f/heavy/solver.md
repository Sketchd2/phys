# Heavy atoms and metals through the three-dimensional solver

Started 29 December 2026, branch `claude/heavy-solver`. Non-relativistic PBE throughout. Programs: `examples/heavy_*.rs`;
an element's derived basis is kept in `basis/Z-TOLERANCE.txt` (the example's own cache; the engine reads none of it).

**Next step:** copper's lattice constant and bulk modulus over grids of waves (`metal.txt`, by `heavy_metal`; a result there is skipped), then the cost (section 5).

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
wanted. More of them near the nucleus (scale 0.5) makes it worse. The angular grid (24 for 16) and the nearly dependent functions (1e-6 for 1e-8) move all four alike, by 0.13 to 0.22 and 0.02 to 0.04.
The first curves (100 points, scale 1) are in `metal.txt` and are not used below.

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

### The inner electrons held as in the free atom

`examples/heavy_core.rs`: how much of each inner orbital of the free atom lies outside what is filled in the pair, times its depth, summed over both spins and every component.

| | held | the atom itself | in the pair | what holding costs, an atom |
|---|---|---|---|---|
| Cu2 at 2.25 A | 1s to 3p, 18 of 29 electrons | 0.017 mH | 0.053 | **0.04 mH** |
| Sn2 at 2.80 A | 1s to 4p less 3d, 26 of 50 | 0.014 mH | 0.039 | **0.025 mH** |

To second order and at the field as it is; what lies above zero in the orbitals mixed in is not counted, so it is the size and not the number. It is a hundredth of a kcal/mol, nearly all from 3s and 3p.
