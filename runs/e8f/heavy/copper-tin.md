# Copper, tin and bronze from their electrons

Started 30 December 2026, branch `claude/copper-tin`. PBE, relativity on (the exact two-component operator, asked for here; the engine's defaults are
untouched). Cells are solved by `examples/metal_cell.rs`, a cell a block of a text file.

**Put down on 1 January, 12:30 pm AEST,** at the owner's word, for what the young star needs first (`star/README.md`). Where it stands: tin's two crystals are fitted (section 1). **Copper's crystal is found** (end of section 4). Tin's law is taught twice and searched twice; its crystal is not found yet.
**To go on with tin:** four cells of its third asking are left (r57, r58, f50, f51: the PC's list, `star/README.md`); then its third law on `sn-1`, `sn-2` and `sn-3.txt` and a third search, or all of it from here by `examples/crystal_rounds.rs`, which does these rounds by itself.

**Settings used and not yet answered by the owner** (`solver.md`, section 9): 200 radial points at 2 bohr, 24 angles and lmax 16 off the crystal
(16 and 12 in a perfect one), diffuse primitives cut at 0.1, levels filled over 0.01 hartree with the cold energy.

## 1. Tin as a metal

White tin (a square post, `a, a, c`) and grey tin (diamond's arrangement) are one family: the same four places in the post, with `c/a` near 0.54 and
`2^(1/2)`. So one program and one kind of cell serve both (`tin/cells.py`).

What published PBE says, **read through search excerpts only** (arxiv.org cannot be reached from here):

| | a, A | c/a | bulk modulus, GPa | source |
|---|---|---|---|---|
| white | 5.97 | 0.539 | | OpenMX, companion data of Tatsumi and others 2026 |
| white | 5.939 (the excerpt's row has no headings) | 0.542 | | arXiv:2601.11177 |
| grey | | | 35.8 | arXiv:2601.11177 |
| white above grey | 40 and 42 meV an atom | | | arXiv:2010.07168, arXiv:2607.25978 |

**The order of the two, and a trap.** White at 28 A^3 an atom (`c/a` 0.54) less grey at 36, meV an atom, relativity on, waves settled as below
(`tin/curves.txt`, `tin/cut.txt`):

| basis, cut, grid | white less grey |
|---|---|
| 1e-3, 0.1, 100 radial 12 angular lmax 8 (cheap) | **-360** (wrong order) |
| 1e-4, 0.1, 200 radial 16 angular lmax 12 (to be used) | **+39.1** |
| 1e-4, 0.1, 200 radial 24 angular lmax 16 | **+37.2** |
| 1e-4, 0.05, 200 radial 16 angular lmax 12 | **+39.2** |
| 1e-3, 0.1, 200 radial 16 angular lmax 12 | **+38.5** |
| published PBE, each at its own best volume | +40, +42 |

So nothing about tin's energies may be read from the cheap settings, except how they move with the waves. **It is the grid that was at fault and not the basis:** the cheap basis
on the better grid gives 38.5, within 0.6 of the good one. A finer grid of angles moves grey by 2.0 meV an atom, white by 0.02, so the grid to be used is fine
enough; and with the cut at 0.05 both crystals move by 0.9 meV an atom and the gap by nothing, so 0.1 holds for tin. The 39.1 is at two chosen
volumes; at the bottoms of the curves it is 40.2, below.

**Waves** (cheap settings, cut 0.2, width 0.01, cold energy; `tin/waves.txt`), what each step moves, meV an atom:

| | settling waves 8 to more | finer grid asked once | width 0.01 to 0.005 |
|---|---|---|---|
| white | 1.4 (12) | 1.7 (8,8,14 to 12,12,20) | -2.2 |
| grey | 1.1 (18) | 2.2 (6,6,4 to 8,8,6) | not measured |

**The two crystals** (31 December; 17 cells, `tin/curves*.txt`; fitted by `tin/fit.py`, its answers in `tin/fit.txt`). PBE, relativity on without spin-orbit, nuclei at rest at 0 K without their waves:

| | here | moves by, leaving any one cell out | published PBE | measured |
|---|---|---|---|---|
| white: a, A | 5.944 | 5.938 to 5.948 | 5.929 to 5.970 | 5.831 |
| white: c/a | 0.542 | 0.540 to 0.543 | 0.539 to 0.542 | 0.546 |
| white: room an atom, A^3 | 28.43 | 28.36 to 28.46 | | 27.1 |
| white: bulk modulus, GPa | 47 | 44 to 47 | | about 55 |
| grey: a, A | 6.649 | 6.648 to 6.652 | 6.65 (from memory) | 6.489 (from memory) |
| grey: bulk modulus, GPa | 36.2 | 36.0 to 37.9 | 35.8 | 42.5 |
| white above grey, meV an atom | 40.2 | 39.8 to 40.9 | 40, 42 | |

So the solver gives PBE's tin as others do. **PBE's own faults are plain:** both crystals 2 to 2.5% too wide a side and too soft. White's points lie up to 0.8 meV off its curve and grey's 0.03: white is a metal and feels its grid of waves.
What is not here: how each resists being slid or pulled one way (only squeezed all round), the nuclei's waves, and spin-orbit. Which of the two is met at a temperature needs those; grey is the lower at 0 K, as it is in life.

White takes 36 minutes and 5.8 GB a cell at the full settings, grey 22 minutes and 5.3 GB.

## 2. What the solver was given for this

A metal needs many waves, and each wave of a cell of four tin atoms costs memory and time of its own (12 kinds of wave: 2.7 GB and 496 s in a cheap
basis, on a machine doing other work too), so a grid of a hundred cannot be settled here. Three additions, all off by default:

- **`Settings::denser`**: the potential is settled with few waves, then the levels of many are asked for in it once. The error is of second order in
  what the density would still have changed. Lithium, from 2,2,2 to 4,2,2: few -14.9723404, asked -14.9607582, solved in full -14.9607622 hartree.
  A crystal's own symmetries are found and each kind of wave is asked for once; the same as the whole grid to 1e-9.
- **`Settings::together`**: all waves' densities and matrices in one pass over large pieces of the grid. The same as one by one to 1e-11 hartree in the
  energy and 9e-15 in the forces (lithium). Five planted
  defects were all caught by its test. **It gains little at two waves**: white tin, cheap basis, 77 s against 88 s, the same answer to 1e-10. Half of what
  is left of a step on the grid is working out functions, half arithmetic; the set-up (6 s a wave) and the levels (6 s a wave) are now as large. More waves
  should gain more, the images being shared; not measured.
- **`learned::atoms`**: teaches the large network cells of loose atoms. A test's made-up law is learned; no copper has been solved for it yet.

Forces with waves of any length were there already: on lithium they agree with a doubled cell to 3.9e-10, and with the free energy's slope
(0.009454 against 0.009451). Copper is in section 3.

**Nothing that was there has moved.** `dressed_unmoved` (a water by two solvers, in a repeating box, turning, in waves with levels filled in part, and
eight waters with forces) built from the commit this branch began at and from now: every energy and force the same to the last bit. With
relativity on as well: one water by the linear solver alone, in a box, turning and in waves (four answers, the same to the last bit). The whole suite has not been run on this branch.

**Tin's first cell by waves** (white, 28 A^3, c/a 0.54, cheap basis): settled with 8 waves, then 70 asked for once, which moves the cold energy by 9.6 mH
a cell, 65 meV an atom. That is more than what lies between the two crystals, so eight waves alone cannot tell them apart. Asking
once is good enough all the same, by the runs after it (each difference in the cold energy, an atom, against 40 meV between the crystals):

| changed | meV an atom |
|---|---|
| settled with 12 waves for 8, both asked at 8,8,14 (alone they differ by 64) | 1.4 |
| asked at 12,12,20 (210 waves) for 8,8,14 (70) | 1.7 |
| levels filled over 0.005 hartree for 0.01, asked at 12,12,20 | -2.2 |

These are at one volume; how much of each is the same at every volume is not measured. White tin's curve follows (`tin/curves.sh`).

## 3. Copper: what its cells want before a law is taught

`law/settings.sh`, `law/settings.txt`: the cell m13, four atoms moved from body-centred places, relativity on.

- **The force is the free energy's slope**: one atom moved 0.02 bohr either way gives 0.002488 hartree a bohr, the solver 0.002491 (9 waves, cheap basis).
- **Waves** (cheap basis; the forces' own size is 0.0114, all differences rms):

| waves no further apart than, a bohr | waves | s | forces off the finest | cold energy an atom off the finest |
|---|---|---|---|---|
| 0.45 | 9 | 233 | 0.0008 (7%) | -1.2 mH |
| 0.30 | 24 | 547 | 0.0002 (2%) | -1.1 mH |
| 0.23 | 32 | 755 | | |

  The finest is not known to be converged. Forces are good at 0.3; **energies are not**, 1 mH an atom being 29 meV.
- **Basis and grid**: at 1e-4, cut 0.1 and 200,24,16 the forces are 0.0009 (8%) off the cheap ones, so the cheap settings will not do for a law.
- **Cost as it is to be solved**: four atoms, 9 waves, 1480 s and **7.8 GB**; eight atoms (l21), 9 waves, 5702 s and **13.3 GB**, both with forces.
  One atom in a slab (s31), 25 waves, 167 s. All 35 reckoned at about 35 hours of one machine of four cores.

So the plan for the 35: cells with atoms moved, liquid-like cells and slabs with forces at 0.3; perfect crystals, which have no forces, settled at 0.35 with
a finer grid (0.15) asked once for their energy, the crystal's symmetry taken out. `law/run.sh` splits them over machines.

**A crystal's energy by the finer grid asked once** (cheap basis, cold energy of the four atoms, hartree, less -6621.8):

| cell | settled at | waves | its own | asked at 0.15 |
|---|---|---|---|---|
| c01, packed cube near rest | 0.45 | 18 | -0.100062 | -0.094616 |
| | 0.30 | 32 | -0.089024 | -0.094633 |
| c02, the same stretched | 0.45 | 4 | -0.015908 | -0.091476 |
| | 0.30 | 18 | -0.094812 | -0.090696 |

  From 18 and from 32 waves, 11 mH apart, the same comes out to 0.018 mH a cell (0.1 meV an atom). From only 4 waves, 75 mH out, it is 0.8 mH a cell
  (5 meV an atom) off, so a cell wants more than that to start with: 0.35 gives every crystal here at least 8 (8 to 18). Whether 0.15 itself is fine enough is not measured.

**Teaching** (`examples/metal_teach.rs`): networks begun apart are taught all cells but those kept back, and scored on those by kind of cell. Two things had to be mended in
`learned::atoms` before the crystals counted, both held by a test that fails without them: a perfect crystal is solved without forces and was left out, and is now taken at its finer grid's
energy with no forces, if its neighbours pull every atom evenly; and that check was itself wrong where neighbours lie at just the distance looked to (c08, c09). A run of 600 lessons
on 18 cells showed that the program works and nothing more; no score is worth reading until the 35 are in.

**Copper's first law** (31 December, `law/teach-1.txt`). All 35 cells solved and settled, 26 hours of one machine over six. 28 taught, 7 kept back, five starts of 2 minutes each, their mean scored:

| kept back | what it is | energy off, meV an atom | forces off, of their size, meV/A |
|---|---|---|---|
| m14, m19 | crystals with atoms moved | +18, +14 | 87 of 1950, 70 of 1845 |
| l24, l29 | crowded as a liquid | +9, -6 | 133 of 1861, 126 of 1445 |
| s34 | four layers with nothing about them | -1 | 26 of 103 |
| c04 | packed cubic at half its density | **-41** | |
| c09 | simple cubic | **+152** | |

So the law holds what is among the kinds it was taught, to 4 to 8% of the forces, and does not hold a crystal unlike them: simple cubic was taught once, much wider. Seven cells are few to score on. One start alone is worse than the mean of five in four of five cases (54 to 121 meV an atom over all, the mean 60).
A melting point wants a meV an atom between crystal and liquid (`plan.md`), so a second round is needed whatever else.

**How the error falls with what is taught** (three starts each, but five at 28; the same seven kept back; the taught cells in one shuffled order):

| taught | forces off, meV/A | energy off, meV an atom |
|---|---|---|
| 7 | 306 | 204 |
| 14 | 143 | 184 |
| 21 | 118 | 164 |
| 28 | 94 | 60 |

The forces fall steadily. The energy is ruled by two perfect crystals unlike the rest (c04, c09) and says little. By the forces, to halve them again takes some 65 to 70 cells taught.

**The law has no wall.** Run at 300 to 5000 K (`learned::loose`), a single network of the five is lost within 60 to 400 fs in most tries: two atoms fall to 1 to 2.5 bohr. It is not the step (1 fs does as 3 fs), nor the push on the box (it agrees with the energy's own change with the size to six places). No taught cell has two atoms nearer than 4.1 bohr, so the law
knows nothing there. The five networks part before it happens: their forces differ by 150 to 300 meV/A on taught ground and by 350 to 560 when the nearest come to 3.3 to 3.7 bohr, and by millions beyond. The mean of the five lasts longer and falls too.

So the second round is in two parts. **First eight cells of four atoms with two pushed together**, 2.5 to 3.6 bohr apart (`law/cu-2.txt`, r35 to r42, shares 7 to 10; drawn by `examples/metal_draw.rs`); then the law is taught again; then the crystal and the liquid are run on it and cells drawn from those runs. A wall taken from a published formula was not used: those are fitted to measurement.

**The wall, taught** (31 December, 16:45 AEST; `law/teach-2.txt`). The eight cells rise from 0.6 eV an atom (nearest 3.6 bohr) to 6.2 (2.46). Seven were taught beside the 28, r39 was kept back:

| the mean of five starts | taught, first 28 | kept back: atoms moved | as a liquid | slab | crystals unlike | close pair |
|---|---|---|---|---|---|---|
| before (energy, meV an atom) | 2 | 16 | 7.5 | 1 | 111 | |
| with the close pairs, counted as they are | 23 to 43 by kind | 18 | 31 | 12 | 153 | 6 |
| with each cell counted by its own forces | 5 to 17 by kind | **6** | **8** | 5 | 99 | 65 |

Forces so large are nearly all that a mean of squares sees, so `Course::even` (off by default; `EVEN=1` for `metal_teach`) counts a cell `t^2 / (t^2 + f^2)`, `f` its own forces' size and `t` the middle cell's. The wall itself is then held less well, 65 meV an atom and 9% of its forces, which is enough for a place no
run stays in. **Run hot it holds:** eight runs of up to 3 ps at 1,364 to 4,349 K, no two atoms nearer than 3.8 bohr. Two of the eight were ended early, where the networks part, both thinly packed.

## 4. Finding the crystal

### The program tried (31 December)

`examples/metal_search.rs` on a throwaway network (16 of the 35 cells, 53 s of teaching, one start), to see that all of it runs. 72 starts of 1 to 3 atoms for each of two seeds, 4.5 minutes in all with the machine shared:

| meV an atom above the lowest | A^3 an atom | atoms | met, seed 1 and 2 | what it is | holds at rest |
|---|---|---|---|---|---|
| 0 | 11.95 | 1 | 53, 53 | packed cubic, edge 3.63 A | yes |
| 7.9 | 11.91 | 2 | 4, 1 | packed hexagonal | yes |
| 266 | 16.1 | 3 | 3, 1 | | no |
| 448 | 15.6 | 1 | 11, 12 | simple cubic | no |

The electrons themselves gave the packed cube an edge of 3.631 A. **This is not yet a result:** the network is 284 meV an atom off the four cells kept back, and packed cubic and hexagonal cells were among those it was taught, so copper is a weak trial of the search whatever comes out. It ended after three atoms by the rule then
agreed (two sizes running with nothing lower); nothing larger was looked at.

### Copper, on its first law (31 December, `law/search-1.txt`)

All 35 cells taught, the mean of five networks, 24 starts of each number of atoms from 1 to 4, for each of two seeds; 12 minutes a seed.

| meV an atom above the lowest | A^3 an atom | atoms | met, seed 1 + seed 2 | what it is | holds at rest | with its waves at 300 K |
|---|---|---|---|---|---|---|
| 0 | 11.97 | 1 | 63 + 59 | packed cubic | yes | 0 |
| 2.9 | 11.86 | 2 | 8 + 7 | packed hexagonal | yes | 2.2 |
| 396 | 14.8 | 3 | 3 + 0 | | no | |
| 588 | 18.7 | 4 | 1 + 1 | | no | |
| 622 | 14.9 | 1 | 11 + 10 | simple cubic | no | |
| 713 | 53.6 | 2 | 1 + 0 | flat sheets far apart | yes | 676 |

Both seeds find the same lowest, and it is copper's own crystal. **Read with care:** both packings were taught, and 2.9 meV an atom is less than this law's error, so it does not decide between them: the electrons must, both in cells that lie alike. By its rule it ended at four atoms.

### The electrons between the two packings (31 December, `law/two-said.txt`)

The same layers stacked two ways, in boxes whose sides and waves lie alike, so that what the grid gets wrong is nearly the same in both. Copper as cubic layers (three to a repeat) and hexagonal (two), both with relativity and the nuclei at rest:

| size, A³ an atom | hexagonal above cubic, meV an atom | the same with the electrons' heat at the width of filling |
|---|---|---|
| 11.97 | **+9.2** | +8.4 |
| 11.37 | **+8.7** | +7.8 |
| 12.57 | **+6.1** | +5.4 |

So cubic is the lower at all three sizes, which is copper's own crystal and the one the search found. The law had +2.9: the right order, a third of the size.

**How far to trust it.** With the coarser waves the cells settle in, the difference is 5.3 and not 9.2 (5.6 and not 8.7 at the smaller size, 3.0 and not 6.1 at the larger), so it still moves by 4 meV with the waves; whether it moves again with finer ones has not been measured. The sign is the same in all six. The drop from 9.2 to 6.1 at the largest size is of the size the waves move it by, so nothing is read into it: **6 to 9 meV an atom** is what can be said. Through the three sizes the cubic crystal is lowest at 11.94 A³ an atom, a side of 3.63 A. As a check of the solver on slanted boxes, the cubic crystal at 11.37 A³ was solved in this box and in a plain square one: they differ by 0.27 meV an atom, on different waves. The hexagonal box keeps the shape of ideally packed balls; letting it relax can only lower it, and that has not been done.

### Tin's first law (31 December, `law/sn-teach-1.txt`)

The rules of its search were written first (`law/sn-rules.md`). 28 cells taught, 7 kept back, the mean of five networks. Errors on those kept back, meV an atom:

| kind | tin | copper's first law |
|---|---|---|
| crystals moved about | 24 | 16 |
| jumbled | 29 | 7.5 |
| slab | 50 | 1 |
| unlike crystals | **387** | 111 |

It is a weaker law than copper's was, and worst where a search needs it: the two crystals kept back are off by -479 (packed cubic at twice its room, which it thinks far too low) and +263 (simple cubic). The cells it was taught it holds to 1.5. So its search is a first round, whose finds teach it, and its order of crystals is not to be believed.

### Tin's search, first round (31 December, `law/sn-search-1.txt`, `law/sn-asked-1.txt`)

Two minutes for the first seed, which ended at 4 atoms; 52 for the second, which went to 8. The five lowest of the first:

| meV an atom above the lowest | A³ an atom | atoms | what it is | cell |
|---|---|---|---|---|
| 0 | 27.95 | 2 | packed hexagonal | f35 |
| 2.5 | 28.18 | 1 | packed cubic (met 17 and 15 times) | f36 |
| 4.6 | 27.43 | 3 | 10 neighbours | f37 |
| 6.4 | 27.67 | 2 | 7 neighbours nearest, 12 near | f38 |
| 16.1 | 27.89 | 4 | body-centred | f39 |

**This is not tin's crystal, and the search says so of itself.** The two seeds' lowest were not the same one, two thirds and more of what each start came to had been met by no other, and five crystals within 16 meV on a law that is 387 off unlike crystals are in no order. The law draws nearly the same energy for anything packed to about 28 A³. It also has an atom with nothing
near it only 394 meV above the crystal, which is far too little for any metal: no cell taught it atoms far apart.

So the five lowest, the lone atom and four odd ones go to the electrons (`law/sn-2.txt`), and then the law is taught again.

**The electrons on the first round's finds** (`law/solved-sn/6.txt`, `7.txt`, `python3 law/ranks.py`), meV an atom above the lowest, each at the size the law gave it:

| find | what it is | electrons |
|---|---|---|
| f35 | close packed, two layers repeating | 0 |
| f39 | body centred | 9.3 |
| f36 | close packed, three layers repeating | 10.1 |
| f38 | 7 near neighbours, 12 little further | 18.4 |
| f37 | 10 neighbours | 29.2 |
| f40, f42, f44, f43 | the thin ones, unlike anything taught | 296, 718, 1021, 1592 |
| f41 | an atom with the next at 11 bohr | 2722 |
| f45 | the same at 18 bohr: alone | 3320 (paired electrons, so not the heat of boiling) |

The law had the five lowest within 16; the electrons spread them over 29 in another order.

### Tin's second law and search (1 January, `law/sn-teach-2.txt`, `law/sn-search-2.txt`)

**The law could not learn that atoms hold together.** Its lessons began from the mean of the cells' energies, and after being shown a lone atom it still put it 2.8 eV off. Begun from the
lone atom instead (`LONE=`), its error on kept back crystals unlike the taught fell from 305 to 122 meV an atom, and on the search's finds from 206 to 66; on moved and jumbled atoms
it rose from 27 and 25 to 34 and 41 (`law/sn-rules.md` has the table and why the change was made before the search was read).

**The search's lowest is false:** a pair of atoms fallen in to 2.34 A, 134 meV under all else, where nothing nearer than 2.9 A had been taught. Copper's first law failed
in the same way. Under it four crystals lie within 1.7 meV, at 29.1 to 31.3 A^3 an atom, and the two seeds do not agree on the lowest.
So the crystal is not found. The ten asked of the electrons this time and six close pairs are `law/sn-3.txt`.

**The electrons on the third asking so far** (`law/solved-sn/8.txt` to `10.txt`), meV an atom above f35: f48 8.8, f49 44.4, f47 52.7; the single sheets f52 to f55 483 to 565; the false one f46 1323; close pairs 350 to 572.
None is below f35. f50, f51, r57 and r58 are not solved.

### Copper on all 68 of its cells (1 January, `law/cu-round-3.txt`)

Its law taught from the lone atom on every cell solved, the 25 hot ones among them, and searched by `crystal_rounds` (one seed, 12 starts with symmetry and 12 without for each number of atoms to 4).
**68 of the 96 starts come to the cubic close packing**, at 11.98 A^3 an atom, and 6 to the hexagonal, 3.1 meV an atom above; the electrons themselves have that as 6 to 9. Next is another stacking 40 above. None was lost.
Nothing lower than what the electrons had put lowest already, so by the rule the search for copper's crystal is done. Two things are short of the rule as written for tin: one seed was run here and not two (the earlier searches had two), and no cell was kept back, so the
law's 22.3 meV an atom is against what it was taught, close pairs and lone layers among it.
