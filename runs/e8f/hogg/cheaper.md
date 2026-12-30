# Fewer solves without losing accuracy (2026-12-25, a proposal with a first test)

27 waters take 91 minutes a solve on the owner's PC. A simulation of one temperature and pressure that solves the
electrons at every step needs some 10,000: near two years with one bead, three times that cold, where three are needed.

## The idea

1. **Learn the energy surface from the engine's own solves** of a few hundred small boxes, and run the simulation on
   it: every bead, every temperature and pressure, large boxes.
2. **Take off what the surface has wrong.** Pick some hundred arrangements far apart in that simulation, solve the
   electrons there, and correct the averages by the difference (free-energy perturbation, or accepting and refusing the
   simulation's moves by the real energies). The surface then only chooses where to look; the answer is the
   electrons'. This is what Cheng, Engel, Behler, Dellago and Ceriotti did for water and ice (PNAS 2019, arXiv
   1811.08630; read in abstract only).
3. **The arrangements solved for 2 go back into 1**, where the surface is worst.

The correction works while the error over a whole box, less its mean, is no more than about twice kT: 1.2 kcal/mol for the box at 300 K,
2.4 at 600. That is 0.6 meV an atom at 27 waters and 300 K.

## The first test: the forty boxes already solved

`surface.md`'s pilot failed on these: 30 boxes of 8 waters learned, 10 tested. Here an equivariant network (MACE 0.3.17, 32
channels, reach 5 A twice, `surface/network/`), trained from nothing on the same boxes, after the lone molecules' own
energy (and the charges' long range) is taken off. No weights or data from outside. Root-mean-square errors on the ten test boxes:

| learned from | energy, meV an atom (kcal/mol a water) | force, meV/A |
|---|---|---|
| 7 boxes | 5.5 to 10 (0.38 to 0.69) | 90 to 95 |
| 28 boxes | 3.2 to 3.9 (0.22 to 0.27) | 59 to 62 |
| 28, without the charges | 2.5 to 3.5 (0.17 to 0.24) | 63 to 73 |
| the pilot's learner, 30 boxes | 4.2 (0.29) | 62 |

- **It is short of boxes, not up against noise:** it repeats the boxes it was shown to 2.7 meV/A.
- From 7 to 28 boxes the force error falls as the boxes to the power 0.3. If that carries on, 300 boxes give about 30 meV/A and
  1,000 about 20. **Two points do not make a law:** the next hundred boxes are what tells.
- With the same 28 boxes it is no better at forces than the old learner. The case for it is what others get from more:
  36 meV/A for liquid water from 133 boxes of water and ice (NequIP, arXiv 2101.03164), 36 meV/A and 1.9 meV an atom from
  about 1,430 of 64 waters (MACE). These are other functionals and larger boxes.

## What it would cost on the PC (estimates)

| | solves | each | in all |
|---|---|---|---|
| learning, 8 waters with dispersion and forces | 300 | 17 min (measured) | 3.5 days |
| correcting, 27 waters | about 100 | about 2 h (not measured with dispersion) | 8 days |

against two to six years for one temperature and pressure. The surface serves every temperature and pressure; how far
one set of corrections stretches is not known.

## What could go wrong

- 300 boxes may not be enough, or may not cover the vapour, stretched bonds at 5,000 K, or ice.
- Surfaces taught on liquid alone have failed for vapour (`surface.md`). The 902 pairs are vapour's data, 20 s each.
- Every mixture needs its own boxes.

# Under 8 hours for the whole of water (from 2026-12-26)

The owner's target (`GOAL.md`). **The plan above does not meet it:** its table is 11 days of electrons on the PC. 8 hours is
about 25 boxes of 8 waters at 17 to 20 minutes, or three solves of 27 waters, with nothing left for the simulation.

## The hundred boxes (`surface/hundred/`)

vdW-DF2, forces, 1e-7. 64 of liquid (240 to 700 K, 0.80 to 1.15 g/cm3), 28 thin (300 to 1000 K, 0.08 to 0.8), 8 of cubic
ice (60 to 270 K), in an order where any first few cover the whole. The nuclei are quantum and move on the network the pilot
taught (`sample.py`), so the stand-in, which let hydrogens within 1.14 A, picks none; the nearest here is 1.44.
**They are to show how few are needed**, not what the finished method pays. Nothing above 1000 K: molecules come apart
towards 5000 K, and a surface of whole molecules cannot hold that.

With them:
- **252 lone molecules** (20 min on the PC): a polynomial gives their energy to 0.0015 kcal/mol and forces to 0.03
  kcal/mol/A (1.4 meV/A) on those held out, up to 30 kcal/mol of strain (`lone.py`).
- **96 threes** cut from the first 24 boxes. One is about a minute on the cloud machine. Do they teach what a box does?

## What was tried on the way

**27 waters with dispersion and forces, on the PC: 8,100 s** (solve about 6,400, forces 1,700). -2075.5733032442 Ha, vdW-DF2.

**Boxes solved on a coarse grid only, to learn from:** no. Against the pilot's full answers, four boxes, PBE:

| grid | energy a water: off by, scatter (kcal/mol) | force off, meV/A | seconds here |
|---|---|---|---|
| 50, 10, 8 | 2.4, 0.079 | 57 | 215 to 240 |
| 60, 12, 8 | 1.15, 0.035 | 41 | 240 to 250 |
| 60, 12, 8, less each molecule's own error, two boxes | 1.08, 0.006 | 20 | and 1 to 2 min |
| the full grids | | | 280 (`forces-time.md`) |

The full solve already does most of its steps on the coarse grid, so little is saved.

**The electrostatic half of the forces on the card:** a fifth of a box at most. Of its processor time the sum over
atoms' images, the part a card would do, is 35%; the functions on the grid 32%, the shares of space 23%.

## Where 30 times has to come from

Not from a faster box: that is worth perhaps two. From **smaller solves** (threes and pairs, a tenth or less of a box each) and from
**fewer**, if a surface that starts from the lone molecule, the charges' long range and the clusters leaves only a small
remainder for a few boxes to teach. That is what the hundred and the threes will say.

## Do threes teach what a box does? A first look (2026-12-26, 03:00)

The same network, tested on four boxes it never saw (w01, w03, w05, w07; forces of 340 meV/A left to learn). One run each:

| learned from | electrons' time | force off, meV/A | energy off, mean and scatter, meV an atom |
|---|---|---|---|
| 4 boxes | 80 min, PC | 182 | -1.7, 0.5 |
| 88 threes (8 more kept to check on) | 90 min, cloud | 155 | +18, 7 |
| both | | 123 | -5.5, 12 |

- **Threes teach forces no worse than boxes for about the same time, and what they teach is partly different:** together they beat
  either.
- **Threes alone will not do.** They put every box 13 to 29 meV an atom too high (0.9 to 2 kcal/mol a water): what four or
  more molecules do together is not in them.
- Four test boxes, one run each, and the two machines' minutes are not the same: a direction, not a measurement. The curve
  comes when all 24 are in.

## The curve with 24 boxes (2026-12-26, 07:00)

Six boxes kept back (w03, w07, w11, w15, w19, w23: three of liquid, two thin, one ice), and **every cluster cut from them**. The
first look above did not do that: 16 of its threes came from the boxes it was tested on. With the clusters go 24 **fives** (a
molecule and its nearest four, 4 min each here, `fives.py`), of which 18 are used, as are 72 threes. One run each, the
same number of steps.

| learned from | solving time | force off, meV/A | energy a box, scatter, meV an atom |
|---|---|---|---|
| 72 threes | 1.1 h (cloud) | 165 | 12, and 25 too high |
| 18 fives | 1.2 h (cloud) | 156 | 10, and 18 too high |
| both | 2.3 h | 128 | 8.5, and 16 too high |
| 9 boxes | 2.2 h (PC) | 153 | 4.5 |
| 9 boxes and the clusters | 4.5 h | 102 | 6.4 |
| 18 boxes | 4.3 h | 104 | 3.2 |
| **18 boxes and the clusters** | 6.6 h | **84** | 4.0 |

- **Twice the boxes, two thirds of the error** (153 to 104: boxes to the power 0.56, where the pilot's forty said 0.3). Carried
  on, 100 boxes give some 40 meV/A, about where others are for liquid water (36). Two points, one run each.
- **The clusters are worth nine boxes to the forces and nothing to the energies.** Minute for minute they do what
  boxes do, so they are not the 30 times that is wanted.
- **Ice is worst** (147 to 158 of 478 to be learned, one box of ice among the 18) and thin gas best (17 to 57).
- Averaging two networks: 82. No gain.

## A cheap level first (2026-12-26, 10:00)

The engine with each atom's own orbitals and their responses only (`SMALL=1`: 328 functions for 1,096), PBE, on the (50, 10, 8)
grid: some 70 s a box on the cloud machine left to itself, about a sixth of the full solve. Everything in it is
the engine's. All hundred boxes and the lone molecules are solved so. Two ways to use it, on the same six boxes kept back:

| full boxes | from nothing | only the difference from the cheap level | taught 57 cheap boxes first, then the full ones |
|---|---|---|---|
| 9 | 153 meV/A | 121 | **91** |
| 18 | 104 | 90 | **88** |

- **Nine full boxes after 57 cheap ones do better than eighteen alone**, in about 3.3 hours of solving for 4.3.
- **But 18 are hardly better than 9 that way** (energy scatter 5 meV an atom either way). One run each. Either the cheap level's
  own errors are in the way (its grid is 57 meV/A off by itself, and the network gets it to 96 at best), or the ice is: that
  one box is 147 to 157 where the others are 21 to 92, and there is one of ice to learn from.
- Taken off as it stands the cheap level leaves 243 of 320 meV/A over 24 boxes. (An earlier version of this note said a
  third to a half was gone; that was two boxes.)

## 39 boxes, and two networks asked at once (2026-12-26, 11:00)

The same six boxes kept back. 39 full boxes: the first 18, and 21 of the next.

| | force off, meV/A | energy, scatter, meV an atom |
|---|---|---|
| 39 boxes from nothing | 78 | 2.8 |
| 39 boxes after 91 cheap ones | 73 | 5.6 |
| **the mean of the two** | **61** | 4.0 |

- **The curve bends:** 153, 104, 78 for 9, 18, 39 boxes. From the last two, boxes to the power 0.37: a hundred would give about
  55, not the 40 said above. By then the cheap level is worth little to the forces, and it costs the energies.
- **It is not the ice.** Three boxes of ice to learn from leave the one kept back at 129 to 132. The error there is one place: a
  molecule with bonds of 1.07 and 1.10 A whose hydrogen is 1.57 A from a neighbour's (atoms off by 414 and 286 of
  1,253 and 750). Over all six boxes, atoms in the closest contacts are off by 145, the others by 20 to 76 (`contacts.py`).
- **The two networks' mistakes are mostly their own**, so their mean is better than either, for no more solving.
- **Where they disagree is where they are wrong** (atom by atom, 0.70; the tenth they disagree on most is off by 123, the rest by
  50), and that needs no solve to see. So the next boxes need not be drawn blind (`committee.py`). To be tested when the hundred are in: learn
  from those the networks disagree on most, against as many at random.

## Boxes chosen by where the networks disagree (2026-12-26, 12:30)

From the first 50 boxes, 12 kept back: w03, 07, 11, 15, 19, 23, 25, 29, 33, 37, 41, 45. Two networks (two seeds) on the first 12 of the others;
then 12 more of the remaining 26, either those the two disagree on most about the forces or 12 at random (6 are in both). Every
figure is the mean of two networks (`pick.py`).

| learned from | force off, meV/A | energy, scatter, meV an atom |
|---|---|---|
| 12 boxes | 101 | 6.6 |
| 24, the second twelve at random | 74 | 3.9 |
| **24, the second twelve chosen** | **62** | 6.8 |
| the same, and molecules far apart | 62 | 4.8 |

- **Chosen boxes teach forces better: 62 for 74**, about what 39 unchosen ones gave (61, on the first six kept back, two networks).
- **They teach energies worse**, and mostly for one reason: the thin hot box (w11) is off by 14 and 21. The networks agree
  about thin water, so none was chosen.
- **That has a remedy which costs no solve.** Molecules far apart have no energy between them, exactly. Three such
  arrangements put among the boxes (`far.py`) take w11 to 7 and leave the forces alone. The next choice should also ask where
  the networks disagree about the *energy*.
- What the correction at the end needs is an energy scatter within twice kT for the box: 2.2 meV an atom for 8 waters at 300 K. **Not
  there yet**: 3.9 at best from 24 boxes.
- One choice of twelve and one random draw.

**Settling the energies (13:30).** The networks missed the energies even of the boxes they were shown by 2 to 4 meV an atom. A last
stage at a tenth of the step and less, with ten times and more the weight on energy (`settle.sh`, 10 min), brings that to 1.0 to 1.3, and on
the twelve kept back **the scatter from 4.8 to 3.2** (w11 to 0.3), the forces from 62 to 64. No solve.

## What a box costs on the PC, now that nothing else is running there (2026-12-26, 13:30)

It goes with the density: 250 to 500 s thin, 620 to 850 s for liquid under 1 g/cm3, 1,000 to 1,240 s squeezed. One of 825 s (w37, 0.954):

| set-up, first density | 17 to 19 coarse steps and 3 visits to the full grids | forces |
|---|---|---|
| about 130 s | Coulomb 139, exchange-correlation 178 (dispersion 65), matrices 102 | 300 (electrostatics 196) |

**A grid in between.** (80, 14, 10), and 60 radial points for exchange-correlation: off the pilot's full answers by 13 and 15 meV/A and 0.02 kcal/mol
a water in scatter (two boxes), where the network is off by 60. In quadrature that is 62 for 60. What it saves is being measured on the
PC (`0121-grid`, `0122-grid-loose`).

## Arrangements that cannot exist (the owner's question, 2026-12-26)

**Some of the hundred cannot.** The pilot's network drew them, and it knew little about close contacts. By the electrons' own energies
(`plausible.py`): w19, ice at 85 K, holds its molecules together by 5.1 kcal/mol where the other ice boxes have 8 to 14; w01, at 272 K, by 4.7 where its
neighbours have 8 to 10. And the squeezest ones are outside the goal: 1.145 g/cm3 at 300 K is 4,800 bar of real water. They are also
the dearest, 17 to 21 minutes each.

w19 has been in every test above. With 47 boxes and two settled networks: 59 meV/A and 3.0 meV an atom with it, **55 and 2.2 without**; 2.2 is
what the correction at the end asks for at 300 K.

**So the next are drawn from the surface as it stands** (`draw.py`), at 240 to 1,000 K and 1 to 1,000 bar, the box finding its own density, quantum
nuclei, the lone molecule's own fitted bonds. There is no list of least distances to choose by hand: an arrangement is there because the surface
goes there at that temperature. A snapshot whose energy its own chain does not give is passed over, and a chain in which a molecule is pulled apart is begun
again. In 80 chains of 2 ps none was, and one snapshot of 160 was passed over. Ice comes out at 11 to 14 kcal/mol, liquid at 6 to 12. At 499 K and 138 bar two snapshots of 8
waters are at 0.64 and 0.87 g/cm3 where water has 0.84: too small a box to say more.

**On these the two networks disagree by 9 to 33 meV/A**, a third to a half of what they are off by on the old test boxes. That is not yet an error.
Seven of the new boxes are drawn at random and kept back to give one; seventeen are where the networks disagree most (`choose.py`). They take the place of the last 25 of the
hundred on the PC (`014-boxes-drawn` for `013-boxes-last`).

## Eight sessions on the time of a box (2026-12-26, evening)

The owner asked for up to eight child sessions on time. Their reports are in `children/`. Merged so far: matrices, one-electron, card-images,
dispersion, grid-shares, exchange-correlation, simulation. **On the PC, one box (w37), the same answer to 7e-9 Ha and 8e-8 Ha/bohr between the last two:**

| | this morning | matrices, one-electron, images | and grid-shares, exchange-correlation |
|---|---|---|---|
| solve, s | 525 | 287 | 322 |
| forces, s | 300 | 221 | 97 |
| **all** | **825** | **508** | **419** |

The last column's solve is slower: the card's double precision is a thirty-second of its single, and the first matrices and densities were put on it. That is being undone, and
the card's matrix of changes, now at a few per cent of what the card can do, looked at again.

**A fault found: dispersion's sum on the card lost its small terms.** The boxes solved with dispersion before this evening are too high by an amount that goes with the
density, 0.05 meV an atom at 0.12 g/cm3, 0.12 at 0.25, 0.44 at 0.83, 0.53 at 0.95 and 0.57 at 1.07, and their forces add up to 2e-4 Ha/bohr where they should to nothing. Lone molecules
are right to 3e-7 Ha. It is under what the networks err by (2 to 4) but it is not noise: it leans on the density, some 80 bar by the dispersion
session's estimate. The new sum is held to double precision: w37 solved here without a card is -614.9219320 Ha, on the PC now -614.9219391, and the 7e-6 between
them is the part of the kernel that the split `FAR=1` carries on and the plain sum does not. **They are solved again** (`016`, `017`), without
w01 and w19. The exchange partners' choice (`partners.md`) rested on pairs solved on the card and in double; not looked at again.

**The card was lost twice in the middle of a job** (`0121`, `0122`), at different points of w37 on the grid (80, 14, 10); jobs before and after ran longer without. The cause is not found.
`box_on_card` now runs in a second process and begins again from the breakpoint.

**That grid in between**, one box: 350 s for 527, the forces 18 meV/A off. Not judged from one box.

## The night of 2026-12-26: a box in under three minutes, and the energies at one state

**On the PC, seconds, solve and forces** (w37, 0.954 g/cm3; w29, 1.074):

| | w37 | w29 |
|---|---|---|
| morning | 525 + 300 = 825 | 597 + 372 = 969 |
| matrices, one-electron, images on the card | 287 + 221 | 329 + 198 |
| grid-shares, exchange-correlation | 322 + 97 | 408 + 118 |
| the card's matrices and densities by large chunks | 192 + 71 | |
| the lone molecules' start, Poisson densities by changes, visits beside dispersion | 139 + 57 | |
| **and the owner's two decisions** (`FAR`, ended a visit earlier at 1e-6) | **109 + 58 = 167** | **147 + 71 = 218** |

The answers: 3.3e-8 Ha before the decisions; with them 7e-6 Ha, which is `FAR`'s, nearly the same in every box. **At this 24 boxes are an hour and a quarter.**

**The networks**, taught 88 boxes (without w01 and w19, the old energies corrected by 0.545 meV an atom times the density) and the lone truth of molecules far apart; tested on
the seven drawn boxes kept back:

| | force, meV/A | energy, scatter, meV an atom |
|---|---|---|
| 47 boxes, mean of two | 44 | 4.1 |
| 88 boxes, reach 5 A | 44 | 3.4 |
| 88 boxes, reach 6.5 A | 38 | 3.7 |
| **the mean of those two** | **37** | 3.5 |

A dipole of the whole box does not explain the energies' errors (correlation 0.07), nor does the old dispersion fault. y04, off by 8 to 10 with every network, was solved again here in double: the PC is right.

**At one state it is better.** Twelve boxes at 373 K and 0.92 g/cm3, none of them taught: force off 44 meV/A, energy **+0.6 on the mean and 2.1 meV an atom in scatter**, which is
1.2 kcal/mol a box or **1.6 kT**. The errors over many states are in part each state's own steady offset (ice: +2.7 to +4.4 for all six, 0.7 in scatter), which the
correction takes off exactly. By `children/simulation.md`'s table 1.6 kT and 24 solves leave the boiling point uncertain by some 1.5 to 2 K. Each of these is one bead of
a quantum path; what is to be corrected is the mean over its beads, which scatters less: an upper bound, not measured further.

**So the surface is good enough at 373 K to begin the simulation's trial.** Not yet asked at other states, of ice, or of 27 waters.

## Later the same night: 107 s a box, and 120 boxes taught

**On the PC, w37, solve and forces:** the forces' first matrices on the card, 139 s by the job's clock and **132 s** by its own; then plain steps after the lone molecules' start, in
place of steps that solve each molecule's field, **107 s**. From the free atoms it is 108: the two starts cost the same on eight waters. The three energies are within 7e-8 Ha.
At this 24 boxes are 43 minutes.

**The networks**, each the mean of a reach of 5 A and one of 6.5; force in meV/A, energy's scatter in meV an atom, on boxes none of them was taught:

| taught | seven drawn boxes (y) | twelve at 373 K (s) | eight of the second drawing (x) |
|---|---|---|---|
| 88 boxes | 37, 3.5 | 44, 2.1 | |
| **120 boxes** | **32, 2.6** | **41, 1.67** (mean +1.7) | 36, 3.3 |

At 373 K that is 40 meV a box or **1.25 kT** (1.6 before).

**The third choice** (`seventh.txt`, v00-v58) is what was left of the second drawing, asked again of the newer networks (`again.py`) and put in order by them; three were passed over.

## 27 December: more boxes no longer help, and the simulation is in the engine

**150 boxes teach no more than 120.** Mean of the two reaches: force 32, 39 and 34 meV/A on y, s and x (32, 41, 36 before), energy's scatter 2.5, 2.0 and 3.7 meV an atom (2.6, 1.7, 3.3).
The networks miss the energies of boxes they **were** taught as badly: 2.5 rms, median 1.35, and both reaches miss the same boxes by the same amount (correlation 0.83 to 0.94).
Looked for a cause and measured each:

| suspect | found |
|---|---|
| a wrong energy from the PC | z05 (off by 8) solved again here, on the processor, from the free atoms: the same to 1.8e-7 Ha, and the forces |
| the lone molecules' fit | 40 molecules of five boxes solved alone: 0.05 meV an atom at most |
| how many functions a solve kept | no correlation at given density |
| the charges' far part, or the box's whole dipole | none (0.03, 0.08); the far part itself varies by 0.3 to 1.3 meV an atom |
| odd shapes | none stands out |

What is left is the fitting: the forces of taught boxes are missed by 20 meV/A, which is enough to give energies off by this much. Under test on the same 150 boxes: teaching four times
as long, and twice the channels.

**A box is 91 s** on the mean of the last 59 (65 the solve, 26 the forces).

**The simulation is in the engine** (`src/learned/`, `phys-learned`; the owner's decision): the small network, the far part of the charges, the molecule's own energy and the ring of beads,
in Rust, from one file that `simulation/teach.py` writes. It agrees with the scripts that teach to 1e-8 and a ring gives springs their quantum energy to 0.2%.
The small network is now taught the near part of the charges' pull too, so the far part needs few waves: it was more than the network and is a sixth of it.
One core here, beside other work: 38 us an atom for the network. The 21 states of `children/simulation.md` would be about an hour of it.
On the card (`gpu/src/learned.rs`) it gives the processor's answers to single precision; not yet timed on the RTX 2060.
**The small network itself is not good yet**: 94 meV/A off the large ones on 452 arrangements of every kind. It needs arrangements from its own runs.

**Neither longer teaching nor a wider network** mends the energies (same 150 boxes; force meV/A, energy's scatter meV an atom; one network each, reach 5 A):

| | y | s | x | boxes it was taught (z) |
|---|---|---|---|---|
| as before | 40, 2.7 | 48, 2.3 | 41, 3.9 | 22, 3.2 |
| four times as long | 42, 2.2 | 52, 2.4 | 45, 3.7 | **12, 2.5** |
| 64 channels for 32 | 35, 2.5 | 46, 2.1 | 41, 3.0 | 17, 2.3 |
| six networks' mean | 30, 2.5 | 37, 1.9 | 34, 3.4 | |

**A box's miss belongs to the box.** z05 was taken in eight steps to where its molecules are at rest in shape (`path.py`): over 43 kcal/mol the solves' energies are their forces' work to 0.05 meV
an atom, and the network's miss stays where it was, -9.8 to -9.6. So the solves are sound among themselves and the miss is not about shapes. It is not owed to where
the box's origin is (six moved bodily: under 0.001) nor to which redundant functions are left out (72 more of them: 0.35).

**The first trial, start to finish** (`simulation/trial/`, `read_states.py`). The small network needed five rounds of its own arrangements, the last with the moments before each box it lost (hydrogens of two
molecules within 1.6 A, where it had been taught nothing): then 32 states of 27 waters, 260 to 1000 K and 0.1 to 1.1 g/cm3, 12 ps each, and none lost. Some 15 minutes of this container. Read off it, **with no correction by electrons**:

| | this surface | water |
|---|---|---|
| boils at 1 atm | **356 +- 1 K** | 373.1 |
| boils at 10 bar | 435 +- 2 K | 453 |
| heat of vaporisation at 373 K, kcal/mol | 8.8 | 9.7 |
| g/cm3 at 1 bar, 300 K | 0.82 | 1.00 |
| second virial coefficient at 400 K, cm3/mol | -454 | |

The errors are the runs' alone. The pressure is what is least to be trusted: 1 meV an atom that changes over a tenth of the volume is some 1,600 bar. **On the PC** a step of
20 such boxes takes about 47 ms on the processor, so all the runs are a quarter of an hour there; the card gains nothing at this size.

**What the miss is owed to: how the energy answers the box's size.** Four boxes with their molecules drawn apart whole (`expand.txt`, `apart.py`), networks' miss, meV an atom, the longer reach:

| | as it was | edge x1.04 | x1.10 | x1.20 | x1.35 | x1.60 |
|---|---|---|---|---|---|---|
| z05 (missed) | -7.6 | -5.0 | -2.4 | -0.5 | +0.7 | +0.9 |
| x37 (missed) | -6.6 | -4.5 | -2.3 | -0.1 | +1.2 | +1.5 |
| z23 (not) | -0.4 | +0.1 | +0.1 | -0.7 | +1.8 | +1.5 |
| z29 (not) | -0.5 | +1.1 | +2.0 | +1.8 | +1.1 | +1.3 |

In a small box that repeats, growing the box is no movement of its atoms, so their forces say nothing of it: the networks were never told, and in crowded boxes they push back too little. That is the pressure as well.
**108 boxes are being solved at a second size** (`eighth.txt`; u000 to u007 kept back), and the small network is now taught the large ones' slope against the edge beside their energies and forces.

**A reach of 5 A is too short for thin fluid**: at x1.35 and x1.60 those networks are off by +4 where the reach of 6.5 is off by +1. The molecules' dipoles are larger beside each other than alone, and
what is taken off beforehand is the lone ones'. Only the longer reach is taught from here on.

A basis cut of 0.05 on the card did not converge (z05, 10 Ha off after most of an hour); explained since, and mended: `children/t20.md`.

**Sixteen such energies did what 59 more boxes did not** (one network each, reach 6.5 A; energy's scatter, meV an atom, on boxes none was taught):

| taught | y | s (373 K) | x |
|---|---|---|---|
| 150 boxes | 2.46 | 2.17 | 3.53 |
| 209 boxes | 2.22 | 2.09 | 3.36 |
| **209 and 16 of the boxes drawn apart, energies alone** | 2.24 | **1.37** | **2.79** |

1.37 is 1.0 kT for eight waters at 373 K: by `children/simulation.md`'s table 24 solves then leave the boiling point uncertain by about 0.9 K.

**What went wrong with the small network at the longer reach, and what did not.** It was 110 meV/A off its teacher where it had been 44. Not the teacher (five large networks agree to 15 to 25 on the same
arrangements), not a few bad arrangements (the miss is even), and not the near part of the charges, which was moved back into the engine all the same (`src/learned/charges.rs`: exact, and
independent of how it is split). It was the weight on the slope against the edge: 30 fought the forces; none gives 53 from a cold start, and 2 keeps the slope as well.

**The PC lost half a day to a solve that would not die.** A job taken off the list was stopped, but `box_on_card` solves in a second process, which Windows leaves running; two such slowed the
next job to a third. The second process now ends with the first, and the runner stops what is left from its own clone when it starts and whenever it stops a job.

## The evening of 27 December: a box of eight waters is too small for its electrons

**Taken back: the second-size boxes are not the cure.** 1.37 at 373 K was in good part chance (twelve boxes). With 28 more of them two networks gave 2.03 and 1.57, and the change of energy between a
box's two sizes was missed by 1.2 meV an atom with them and without, and by 1.3 even for pairs that were taught. One thing found on the way is real: the energies counted for a tenth of what the
forces did. Made to count (weight 100,000), taught boxes go from 2.4 to 1.1 and those kept back from 2.7, 2.1, 2.0 to 2.5, 1.9, 2.05 (x, y, s). Not enough. Nor does the miss follow the energy of a polarisable
model's response (-0.09 over 35 boxes kept back), or anything else asked of it.

**The cause: waves that do not repeat with the box are left out.** A solve of one box counts only the electrons' states that repeat exactly from box to box. In a crystal of such boxes there
are the others too, and in a box as narrow as 6.4 A they matter. The same waters in a doubled box have them. Half the doubled box's energy less the single one's, meV an atom (`SMALL=1`, PBE, no dispersion):

| | doubled along a | b | c | sum |
|---|---|---|---|---|
| **z05, missed by 8** | **-14.1** | **-8.0** | **-9.0** | **-31** |
| z23, not missed | -2.5 | -2.3 | -2.7 | -7.5 |
| z05 drawn apart to edge x1.6 | -0.07 | | | |

- Four boxes in a row: -14.2, so it is over by 12.8 A: 0.1 of 14, some e-fold every 1.3 A.
- Two sides at once: -21.4 where the two apart add to -22.1. **The sides nearly add up**: it is the nearest boxes' doing, and little of the diagonal ones'.
- By that rate a cube of 27 waters (9.6 A) would still be off by about 1 a side for z05, and one of 64 by 0.1.

It fits every clue: it belongs to the box and not to a place in it, does not care for the molecules' shapes, goes as the box grows, and cannot be learned, because the same surroundings
in a larger box have not got it. **Every box solved so far has it**, 7 to 31 meV an atom, and so has the boiling point read off them.

**What mends it: functions that change sign from box to box** (the owner's word, the same evening; `electrons::linear::sampled`, `TURNS=faces`). The waves that were left out can be had with real
numbers: the functions' images are added with signs. A box solved with its own functions and with those that turn along one side *is* the box doubled along that side, and that is what it is held to
(`tests/sampled.rs`): one water in a box far too small for it (6 by 7 by 6.5 bohr, 1.6e-2 Ha out by itself), against the larger box solved as it is.

| | energy off, Ha a water | forces off, Ha/bohr |
|---|---|---|
| doubled along x | 6e-11 | 3e-8 |
| along y | 1e-10 | 3e-8 |
| along z, with dispersion | 1e-10 | 4e-8 |
| along x and z at once (four ways) | 5e-10 | 3e-8 |

The four ways to use (its own, and one for each two sides together) cancel the nearest boxes and the next nearest exactly, and leave the corners', at 11 A. z05 by them (`SMALL=1`): **-29.0** meV an atom,
where the three doublings add to -31.1. What is made four times is what is between functions: overlaps, matrices, densities, orbitals. The electrostatics, the exchange and the dispersion are of the one density.

**The quick setting is a guide and not a correction.** Doubled on the PC with every function and dispersion (energy alone, 160 to 320 s a box): z05 along a -15.4 (quick: -14.1), z23 -3.1 (-2.5), x37 -8.4, z29 -7.0,
and z05 drawn apart -0.07. The quick setting has 8 to 20% too little of it, 1 to 3 meV an atom on the worst boxes.

**How many ways are enough** (`SMALL=1`, meV an atom off all eight, which are the box doubled along every side):

| | its own only | two (its own and all three sides at once) | four | seconds, against one |
|---|---|---|---|---|
| z05 | +29.1 | +1.6 | +0.09 | 1, 1.8, 2.0 |
| z23 | | | +0.2 | |

Four it is. `turned.txt` has all 371 boxes in the order worth solving again: those kept back first, then the sets in turn, so that it can be stopped anywhere.

**The first box of 27 waters says the same by another road.** t00 (330 K, 0.87 g/cm3; 925 s and 299 s for the forces on the PC, in memory) has sides of 9.8 A, where nearly nothing is missing. Three networks taught on
the boxes of eight put its energy 10.4, 11.1 and 11.0 meV an atom too high: 0.75 kcal/mol a water, a twelfth of what holds the liquid together. The 83 C read off them was low by that.

**On the PC, every function and dispersion, four ways** (`02271-turned`; the box by itself took 85 to 107 s):

| | energy, meV an atom | the doublings' sum | forces, meV/A rms | seconds, solve and forces |
|---|---|---|---|---|
| z05 | -32.5 | -35.0 | 116 | 151 + 59 |
| x17 | -31.1 | | 111 | 153 + 62 |
| x37 | -25.1 | | 86 | 142 + 57 |
| z29 | -14.9 | | 61 | 142 + 60 |
| z23 | -5.4 | -9.0 | 19 | 165 + 64 |

(The doublings add to more because two sides at once are 0.7 to 1.2 a pair the other way, as they were in the quick setting: -31.1 and -29.0 for z05, -7.5 and -4.4 for z23.)
**The forces had it too**: 19 to 116 meV/A that no network could have learned, where the best were 40 to 50 out. Three things were needed to get there: the four ways share the card's lists of the
grids (0.9 GB each), a factor's products are let go of when nothing more is asked of them, and the nuclei's smooth attraction, exchange-correlation and the electrons' repulsion go into one matrix.

With the first matrices in single as well (`02272`): 123 to 128 s and 59 to 62 s for the forces, 1.3e-6 and 1.8e-6 Ha from the above and 3 to 4e-6 Ha/bohr rms (0.2 meV/A), which is what a
solve to 1e-6 leaves open anyway. All 371 boxes are being solved so (`0229`), about 19 hours.

**A box of 27 waters still wants a little of it**: t00, 9.8 A a side, by the four ways less by itself: **-0.6** meV an atom (`SMALL=1`, (50, 10, 8), 158 s and 1,073 s on four cores here). So the boxes of 27 as they are
solved are half a meV an atom high in the liquid, and that quick setting can take it off them, its own tenth being nothing there.

**The networks as they were, on the first 17 turned boxes** (none taught on any): +7 to +17 meV an atom and scattering by up to 8 to 13, where they scattered by 2 to 3 on the energies they were taught.

## 28 December: with the electrons right, 23 boxes teach what 268 could not

Network E1 (taught on 268 boxes as they were) taught on from there with the first **23** turned boxes, 100 epochs in 7 minutes on four cores (energies weighed 100,000, forces 100). On the 35 boxes kept back, solved with
their functions turning; meV an atom and meV/A:

| | s (373 K) | u (second sizes) | x | y | best before, on boxes as they were |
|---|---|---|---|---|---|
| scatter of the energy, E1 | 1.42 | 6.06 | 7.66 | 5.69 | |
| **after 23 boxes** | **0.66** | **1.18** | **1.76** | **0.93** | 1.6 to 2.6 |
| mean of the energy | -1.7 | 0.0 | -0.5 | -1.1 | |
| forces, E1 | 57 | 37 | 47 | 44 | |
| **after 23 boxes** | **32** | **21** | **26** | **34** | 40 to 50 |

What scattered was the boxes' own missing part and not the networks. On the two boxes of 27 waters: -1.4 on average, of which about +0.6 is what those still lack.

**More of them** (each taught on from the last; same boxes kept back):

| | s | u | x | y | forces, meV/A | the two of 27 waters, mean |
|---|---|---|---|---|---|---|
| 23 boxes (A1) | 0.66 | 1.18 | 1.76 | 0.93 | 21 to 34 | -1.4 |
| 42 (A2) | 0.68 | 1.06 | 1.51 | 0.62 | 18 to 29 | -0.7 |
| 68 (A3) | 0.76 | 1.13 | 1.57 | 0.53 | 17 to 27 | -1.0 |

From where E1 stood some 40 are enough. How many from nothing is still to be seen.

**The first boiling point with the electrons right.** The small network taught by A2 (U1: 11,808 arrangements; force 20 to 54 meV/A and energy 0.8 to 1.5 meV an atom off its teacher), 32 states of 27 waters, 12 ps, 15 minutes
here. 8 dense or crowded states lost a molecule and give nothing; 24 fitted:

| | boxes as they were | **four ways** | measured |
|---|---|---|---|
| boils at 1 atm, K | 356 | **391** +- 1 | 373 |
| at 10 bar | 435 | **478** +- 1 | 453 |
| heat of vaporisation at 373 K, kcal/mol | 8.8 | **10.1** | 9.7 |
| density at 300 K, 1 bar, g/cm3 | 0.82 | **0.98** | 0.997 |
| second virial coefficient at 400 K, cm3/mol | -454 | **-381** | about -330 |

The errors are the runs' own. Not in them: what the small network misses of the large one, and the large one of the electrons (`corrected.py`), and the holes. The measured column is for judging and is used nowhere.

**What the small network misses of the large one moves it by half a kelvin**: 25 states of 8 waters (`u1e`, 80 arrangements each) asked of A3 as well, scatter 0.6 to 1.3 kT a box in the liquid:
**391.3 +- 1.1 K** at 1 atm, 478.9 +- 1.4 at 10 bar, 10.1 kcal/mol, 0.979 g/cm3 at 300 K. What A3 misses of the electrons is still to come off: on the 12 boxes at 373 K kept back it is 0.7 +- 0.2 meV an
atom (0.05 kcal/mol a water) too low, which by the heat of vaporisation is some 2 K off the boiling point.

**Again from other teachers and other draws** (A4: 82 boxes; U2 taught by it, with the arrangements where U1 lost a molecule): 32 states of 27 waters, none lost. 392.3 +- 0.9 K, and
**393.1 +- 1.1 K** with what it misses of A4 taken off (25 states of 8 waters); 481 K at 10 bar, 10.1 kcal/mol, 0.978 g/cm3 at 300 K. U1 had said 391.3. A4 scatters as A3 did (0.75, 1.17, 1.56, 0.50):
more boxes than 40 to 80 no longer tell.

**What is left is the electrons themselves.** 60 boxes drawn from U2's own runs (`final.txt`: ten each at 330 K 0.96, 420 K 0.88 and 0.97, five each at six hotter and thinner states) go to the PC before the rest
of the 371, which are taken off: they were to teach more, and no more is learned.

**From nothing.** Networks taught on turned boxes alone (reach 6.5 A, 32 channels, 14,000 steps, half an hour on four cores; no box as it was, no start from another network). Kept back, scatter in meV an atom:

| | s | u | x | y | means | forces, meV/A |
|---|---|---|---|---|---|---|
| 40 boxes (C4) | 1.00 | 0.76 | 0.88 | 0.68 | -0.5 to +0.1 | 19 to 35 |
| **82 boxes (C2)** | 0.85 | 0.69 | 1.00 | 0.65 | -0.3 to +0.2 | 15 to 27 |
| taught on from E1, 82 (A4) | 0.75 | 1.17 | 1.56 | 0.50 | -0.5 to +0.2 | 16 to 27 |

As good as with all that went before, or better, and nearer in the mean; the extra pass after it adds nothing. **So the eight hours**, all of it for water on the PC, are about: 40 boxes 2.1 h, teaching 0.5, the small network
1, its runs 0.5, and a last correction of 60 boxes 3.1: **7 h**, if the lone molecules (`008`) and the draws the boxes come from are counted small. Not yet run as one.

**A job that lost its setting** (`02291`): the sixty for the last correction were solved without the ways of turning, and stood 11 meV an atom above every network, up to 23 in the dense liquid. That is the old boxes' error
seen once more, by a third road; they are being solved again (`02292`). A result now says in how many ways it was solved.

**The first six of the sixty** (`02292`), solved four ways as they should be: electrons less A4 -0.08 +- 0.05 meV an atom, scatter 0.13, forces 21 meV/A; less C2 +0.2 +- 0.3, scatter 0.8, 17. And with C2 in A4's
place for what the small network misses, 392.4 +- 1.0 K for A4's 393.1.

## Water on vdW-DF2 boils at 392 K

The sixty boxes from the small network's own runs, solved four ways (`02292`, 3 h on the PC, all converged). Electrons less network, meV an atom, and the free energy moved by it on top of the small network's miss
(`simulation/electrons.py`: means by state, the variance and what the two misses share from all sixty):

| by way of | mean | scatter, kT a box | boils at 1 atm | 10 bar | heat of vaporisation, 373 K | density, 300 K |
|---|---|---|---|---|---|---|
| A4 (82 boxes, taught on from the old ones) | +0.36 +- 0.12 | 0.54 | **391.7 +- 1.2 K** | 479.7 +- 2.1 | 10.04 +- 0.08 | 0.974 |
| C2 (82 boxes, from nothing) | +0.16 +- 0.10 | 0.40 | **392.4 +- 1.2 K** | 480.1 +- 1.9 | 10.09 +- 0.06 | 0.977 |
| measured, for judging | | | 373.1 | 453.0 | 9.72 | 0.997 |

The two roads agree within their errors, so the surface learned is the functional's own to about a kelvin, and **the 19 K left over are mostly vdW-DF2's**. Not in the errors: images at the boxes' corners (0.1 to 0.2 meV an atom, half
a kelvin up), the basis cut at 0.1, and 27 molecules for the many. From 373 to 392 is 5%; the heat of vaporisation is 4% too large, the same fault seen twice.

## Teaching in the engine

The owner's word (28 December): the networks are taught in the engine. **The small network cannot be taught by the electrons alone**: 119 turned boxes leave it 1.2 to 1.6 meV an atom and 53 to 80 meV/A off those kept
back, and then it learns them by heart. What the large one has that it has not, taken from it a piece at a time (half the usual course, forces meV/A on s, u, x, y): products of two densities where it has three
51, 27, 36, 40; numbers sent to the neighbours and no arrows 41, 25, 34, 36; both kept 33, 19, 27, 26. So both are in the engine's own (`src/learned/large.rs`), in fewer kinds of product than MACE has.

`phys-teach` on the 119, by the four cores here, energy's mean, its scatter (meV an atom) and the forces (meV/A) on the 35 kept back:

| | s | u | x | y | minutes |
|---|---|---|---|---|---|
| MACE, 82 boxes (C2) | -0.3 0.85 27 | 0.1 0.69 15 | -0.1 1.00 22 | 0.2 0.65 21 | 30 |
| **the engine's, start 2** | -0.2 0.79 28 | 0.3 0.61 17 | 0.1 0.92 23 | 0.0 0.36 22 | **3 to 4** |
| start 3 | -0.8 1.02 34 | 0.3 0.92 22 | 0.1 1.06 27 | -0.4 0.72 29 | |
| start 1 | -1.1 0.91 40 | 0.1 1.28 23 | -0.1 1.48 30 | -0.5 0.76 29 | |

A start is luck, so several are to be taught and the best on the boxes kept back used. How the forces' miss changes with a learned number is had from the energy's slopes at places 0.003 A either way: 5e-5 of the
true slope in single precision.

**27-water boxes, solved one way** (`0230`, t00 to t08 so far): the engine's network (start 2, never shown one) is off them by -0.75 meV an atom in the mean, 0.51 scattered, forces 27 meV/A. One way of solving 27 waters is itself about 0.6 high
(t00), so most of the mean is the boxes'.

**The small network, taught in the engine** (`phys-teach small`, teacher start 2; 17,081 arrangements, 1,793 of them kept back; four cores here):

| | energy off, scattered, meV an atom | forces, meV/A | minutes |
|---|---|---|---|
| Python, U1 | +0.11 1.10 | 42 | 26, less the asking |
| **the engine's** | +0.04 0.83 | 40 | 14.5, of it 3.8 the asking |

Half way it is worse than after five passes (114 meV/A at pass 10, while the steps are long) and comes back as they shorten.

**Reading the properties, in the engine** (`phys-properties`, `src/learned/free.rs`): the free energy's fit, the second virial coefficient, and what is read off. On U2's 32 states it says **393.0 +- 0.9 K** at 1 atm, 481.1 +- 1.6 at
10 bar, in 1.3 s; Python said 392.3 +- 0.9 and 481. Temperatures and densities are shares of what the runs span, so no length in it is water's. It is tested on van der Waals's fluid, whose boiling point is worked out beside it
from the whole equation: 284.7 K for 284.5 at 3 bar, 338.9 for 338.6 at 10.

**A fault found by it: the molecule by itself was never shown.** With no box's edge the list of neighbours came to infinity times nothing and was empty, so every such lesson in `phys-teach`, large and small, was of atoms that
see nobody. Put right (`nothing_repeats_in_the_open`). What it left: start 2 says 0.2 meV an atom of a lone molecule where it should say nothing, the engine's small network 0.2, U2 0.5, which is 0.04 kcal/mol a molecule and
goes straight into the heat of vaporisation. The networks above were taught with the fault.

**Every step from the solved boxes to the boiling point in the engine**: start 2 on the 119 turned boxes, V1 taught by it, 32 states of 27 waters (12 ps each, 20 minutes on four cores beside other work), read by `phys-properties`:

| | boils at 1 atm | 10 bar | heat of vaporisation, 393 K | density, 314 K | 373 K | states lost |
|---|---|---|---|---|---|---|
| U2 (Python's teaching, A4) | 393.0 +- 0.9 | 481.1 +- 1.6 | 9.90 +- 0.03 | 0.971 | 0.942 | 0 of 32 |
| **V1 (the engine's)** | **392.7 +- 0.8** | 480.5 +- 1.3 | 9.82 +- 0.04 | 1.004 | 0.958 | 1 of 32 |

Neither has the last correction. The boiling point agrees; the liquid is 3% denser, far past the runs' errors, so it is what a small network misses, or its teacher, and the correction has to show which. Lost: `1000.0 1.0500 27 lost: after 3.33 ps a molecule came apart, where the surface was never ta`.

**Ten 27-water boxes** (t00 to t09, solved one way), networks that never saw one, less the electrons, meV an atom and meV/A: C2 -0.33 +- 0.17, scatter 0.54, forces 25; A4 -0.74 +- 0.15, 0.49, 23. That is the one way's own 0.6 and
no more: a network of 8-water boxes holds for 27.

**The denser liquid is the networks', all of them.** V1 follows its teacher; what differs is the teachers. On the same arrangements at 260 K and 1.04 and 1.10 g/cm3 the pressure is, less A4's: start 2 -1600 and -2100 bar, C2
-1200 and -1900. The electrons decide it without a new solve, for eight of the boxes kept back are solved at two sizes (`x00` to `x07`, `u000` to `u007`; pairs found by `simulation/sizes.py`). How far each network's push is
off theirs between the two, bar:

| | mean of 8 | root mean square | the 5 over 0.8 g/cm3 |
|---|---|---|---|
| engine's, start 2 | -217 | 399 | -403 +- 144 |
| C2 | -274 | 483 | -440 +- 212 |
| A4 | -282 | 554 | -432 +- 274 |
| A3 | -243 | 559 | -379 +- 298 |

Every one pushes back too little in the dense liquid. A box that repeats grows with none of its atoms moving against another, so its forces do not say, and the energies say it faintly. So **two sizes of one arrangement are
now a lesson of their own** (29 pairs among the 119), and so is a lone molecule beside a box and not in its place: with a step of its own it left 39 meV/A where 28 was had without.

What came of it (start 2; the energy's scatter, meV an atom, and the forces, meV/A, on s, u, x, y; the push off the electrons' on the 8 pairs kept back, mean and root mean square, bar):

| | s | u | x | y | push |
|---|---|---|---|---|---|
| no such lesson, no lone molecule | 0.79 28 | 0.61 17 | 0.92 23 | 0.36 22 | -217, 399 |
| a lone molecule beside each box | 1.02 31 | 0.69 19 | 0.89 26 | 0.65 26 | -205, 422 |
| and two sizes, from the start, at every other | 1.02 45 | 0.49 26 | 0.66 36 | 0.95 34 | +93, 365 |
| from the start, at every one, four times the weight | 1.90 65 | 1.32 42 | 1.36 54 | 2.57 49 | -46, 561 |
| **from seven tenths on, at every one** | 1.01 31 | 0.75 19 | 0.93 26 | 0.69 26 | **-27, 183** |
| the same at four times the weight | 1.11 32 | 0.83 20 | 1.08 26 | 0.89 27 | +1, 282 |
| start 3, as the fifth row | 1.09 34 | 0.90 21 | 0.99 27 | 0.99 26 | +102, 260 |

As with the energies, what is counted before the forces are learned keeps them from being learned. The fifth row is the usual course now. It asks for the same arrangement at two sizes: of the 40 boxes a new substance starts
from, some have to be pairs.

**The whole way again with both faults put right** (V2, taught by start 2 of the usual course, `networks/Y1.large`: 0.75 meV an atom and 31 meV/A on what it was not shown, where V1 had 0.83 and 40; 15.4 minutes):

| | boils at 1 atm | 10 bar | heat of vaporisation, 392 K | density, 314 K | 373 K | states lost |
|---|---|---|---|---|---|---|
| V1 | 392.7 +- 0.8 | 480.5 +- 1.3 | 9.82 +- 0.04 | 1.004 | 0.958 | 1 of 32 |
| **V2** | **392.2 +- 1.1** | 479.4 +- 1.9 | 9.94 +- 0.03 | 1.003 | 0.968 | none |
| measured, for judging | 373.1 | 453.0 | | 0.992 | 0.958 | |

The density has not gone back to U2's 0.971. V2's teacher is the only one whose push has been held against the electrons' and found right, so it is U2, by way of A4, that was too thin, and **the 0.974 to 0.977 g/cm3 at 300 K given above for vdW-DF2 is
to be doubted**; the boiling point is not, being the same to a kelvin on all four roads. What is not shown: the pairs kept back reach 0.89 g/cm3, and the push at 1.0 and over rests on those that were taught.
The last correction, on the electrons, has not been made for V2.

**The last correction, in the engine** (`phys-properties SURFACE BARS RUNS -- LARGE RUNS_OF_EVERY_BEAD -- SOLVED=BOXES.txt CONDITIONS`), what Python's `corrected.py` and `electrons.py` did. On U2's runs and its sixty solved boxes, by
way of the engine's large network: **393.7 +- 1.3 K** (by A4 391.7, by C2 392.4), 9.91 +- 0.04 kcal/mol at 393 K. Electrons less that network: scatter 0.54 kT a box, every state's move within its error of nothing.

**It cannot mend a density.** Brought onto the engine's large network, U2 stays at 0.970 g/cm3 at 314 K, and V2, which that network taught and which is off it by 0.03 kcal/mol a molecule at the most (25 states of 8 waters), has 1.003 before and after. One
surface has one density, and V2's is nearly that surface. A density is in how the free energy's move changes with density: 700 bar is 0.03 kcal/mol over a tenth of a g/cm3, and U2's moves are uncertain by 0.01 to 0.02 each, so the fit
draws them flat; the error it states takes the fit's own shape for granted and is too small. The boiling point asks for the free energy itself and is not touched by this.

So the density has to be settled by the push. `push.txt`: 12 dense arrangements from V2's runs (260 K 0.98, 330 K 0.96 and 1.05, 420 K 0.97), each also with its molecules carried 1.03 apart, for the electrons (`runs/pc/jobs/02421-push.job`, an hour
and a quarter, after the history is cleaned).

**A molecule by itself, in the engine** (`phys-teach lone START OUT SOLVED=MOLECULES.txt`, `Own::fit`), in place of `lone.py`: under a second on the 252 solves, 0.0017 kcal/mol and 0.029 kcal/mol/A on those held out, and never more than 0.0036 kcal/mol from
Python's fit where the molecule holds less than 30. Where it is at rest, the width of the wells, the powers and how far it is to be believed (0.68 to 1.67 A) are found from the solves; they had been set by hand for water. The form is still
two like atoms on a third, and which shapes to solve is still a list made for water (`lone.txt`).

## From nothing, in one program

`phys-substance` (`src/learned/whole.rs`; with the card's solver in it, `gpu/examples/substance.rs`): the molecule by itself; four rounds of ten boxes, each round's drawn from the surface as it stands, the first
from the charges, the walls and the molecules' own energy alone; the small network; 32 states of 27 waters; sixty boxes for the last correction; the properties. Every stage is kept and none is done twice.

**Tried on a stand-in** (`examples/stand_in.rs`): start 2's network in the electrons' place, whose own answer is V2's. The network before each round is taught to it, on that round's boxes:

| round | taught till then | energy off, scattered, meV an atom | forces, meV/A | push off, root mean square, bar |
|---|---|---|---|---|
| 1 | 10 | +12.6 11.7 | 143 | 18,800 |
| 2 | 20 | -1.1 4.7 | 86 | 8,500 |
| 3 | 30 | -1.6 2.5 | 52 | 1,900 |
| at the end, 4 boxes kept back | 36 | -0.4 0.55 | 43 | |

| | the stand-in's own (V2) | from nothing, as it was run | and corrected by sixty |
|---|---|---|---|
| boils at 1 atm | 392.2 +- 1.1 | 396.0 +- 1.0 | **390.8 +- 1.7** |
| at 10 bar | 479.4 +- 1.9 | 481.5 +- 1.6 | 477.4 +- 2.4 |
| g/cm3, 314 to 317 K | 1.003 | 1.038 | 0.988 +- 0.013 |
| 373 to 376 K | 0.968 | 1.008 | 0.952 +- 0.010 |

So the way is right within its errors, and the last correction is needed: without it the answer is 4 K high. What is weakest is the dense liquid (at 420 K and 1.06 g/cm3 the sixty move the free energy by 0.4 kcal/mol). No state was lost. All but
the solves took 1.7 hours of the four cores here; with 252 lone molecules (20 min), 40 boxes (2.1 h) and 60 (3.1 h) that is **some 7 hours**, to be timed on the PC (`runs/pc/jobs/0245-water.job`).

**Still set by hand for water**, in `runs/substances/water`: the 32 states, the walls, the lone molecule's charges and the shapes it is solved in; and the form of its own energy, for three atoms. Another substance needs these found.

**Three faults found in rehearsal** (28 December), none of which the stand-in could show: a lone molecule was given the boxes' ways of turning, and the solver refuses that; the charges taken from every solved shape are a
tenth too small at rest, so the molecule is solved once more at rest and they are its dipole's (1.791 D, 0.3141 on a hydrogen); and one bad box could be at it for hours, so a solve ends at 20 full steps.

**The first arrangements from pairs.** The charges, the walls and nothing else took molecules to within 1.2 A of each other. Now 48 pairs of molecules are solved in the open (20 s each here), in shapes a run on the molecule's own energy gives them
at the hottest state; with rigid ones the first network threw every bond about. A network is taught those that hold less than 40 kcal/mol, scaled for the crowd it will meet and not for the few it is shown (1,085 meV/A off its own lessons without that,
16 with), and the first round is drawn by its answer for every two molecules in the box, added up: asked of a crowd it says nonsense. The walls are the nearest the taught pairs came. What each round's network says of the next round's boxes:

| round | the charges and walls | pairs |
|---|---|---|
| 1 | 11.7 meV an atom, 143 meV/A, push 18,800 bar | 3.6, 108, 3,900 |
| 2 | 4.7, 86, 8,500 | 2.7, 65, 2,900 |
| 3 | 2.5, 52, 1,900 | 1.8, 84, 2,500 |

**t20 of the 27-water boxes did not converge**: an ordinary box at 0.65 g/cm3 (no contact under 1.7 A, no bond over 1.06), whose gap closed to 0.005 hartree after the first coarse step. It was stopped after two hours, and t21 (0.55 g/cm3) did the same in
another run. **Explained and mended** (`children/t20.md`): before the first full visit the coarse steps took the nuclei's smooth potential from the full grid and the electrons' from the coarse one, whose errors then did not cancel, and a level that is nobody's
came among the occupied. t20 now converges on the processor to -2075.4918 hartree in 2 visits. The boxes whose functions turn were already so, and the 200 and more boxes of 8 waters all converged. On the PC's card too (`0248-mended`): t20 -2075.491804, t21 -2075.482856, and t17, which had never failed, -2075.485131, each within 3e-6 hartree of the processor, in 2 visits and 13 or 14 coarse steps.

**Why forty boxes from nothing taught half as well.** The trial's own scores hid it, each network being judged on boxes of its own kind. Taught on 36 boxes of the four rounds, a network is off the 60 boxes of the last correction (`final.txt`, solved,
shown to none) by 2.1 meV an atom and 61 meV/A; on the first 40 of `turned.txt`, 1.5 and **44**; on all 119, 0.9 and 24. The bonds tell the two apart: in `turned.txt` they swing by 0.071 A, in the rounds' boxes by 0.044, for the rounds wrote
down the few beads the runs ask about, which are drawn through the ring and swing less than it. A network taught on the ring's own beads does better even where the bonds swing less. The rounds now write those (`How::whole`), and are
6, 6, 10, 14, 14 and 14 boxes with 36 for the last correction, 100 in all as before.

**The push at 1 g/cm3, by the electrons** (`02421-push`, 24 boxes solved four ways, 257 s each with the forces, all converged; `results/push`). Networks less electrons over the 12 pairs, and the energies' miss on the 24:

| | push, mean, bar | root mean square | energy off, scattered, meV an atom |
|---|---|---|---|
| start 2 (S2) | -519 +- 139 | 695 | -0.60 0.61 |
| the usual course's (Y1) | -511 +- 132 | 674 | -0.38 0.86 |
| the small one it taught (V2) | -406 +- 95 | 515 | -0.44 0.98 |
| U2 | -388 +- 196 | 757 | +0.31 1.76 |
| A4 | -449 +- 152 | 675 | -0.45 0.76 |
| C2 | -648 +- 100 | 728 | -0.18 0.70 |

**All push back too little there**, Y1 too, right as it was to 27 bar in the mean up to 0.89 g/cm3: its pairs were thinner. By water's own compressibility 400 to 500 bar is 2% of the density, so V2's 1.003 g/cm3 at 314 K is more like **0.98 to 0.99** on
vdW-DF2 (0.992 measured). That is the mean's part alone; what the misses share with the pressure from one arrangement to the next is left out, and it is not small for U2, whose energies scatter by more than kT a box: that is
why U2, pushing as V2 does on these, is 3% thinner in its own runs. The twelve pairs are to be taught.

**From nothing, with all of that put right** (stand-in again; its own answer is V2's; `simulation/trial/whole`). The last network, taught 56 boxes, is off the 60 boxes solved by the electrons by 1.5 meV an atom and 42 meV/A, as well as forty of
the best earlier boxes teach. Then:

| | the stand-in's own | from nothing, as it was run | and corrected by 36 |
|---|---|---|---|
| boils at 1 atm | 392.2 +- 1.1 | 391.2 +- 0.9 | **391.7 +- 1.7** |
| at 10 bar | 479.4 +- 1.9 | 476.3 +- 1.5 | 476.9 +- 2.5 |
| heat of vaporisation, 391 K | 9.94 +- 0.03 | 10.03 +- 0.05 | 10.05 +- 0.06 |
| g/cm3, 313 K | 1.003 +- 0.004 | 1.036 +- 0.003 | **1.037 +- 0.002** |
| 372 K | 0.968 +- 0.002 | 0.990 +- 0.003 | 0.991 +- 0.004 |

The liquid is 3% too dense and the last correction does not mend it. This table first said 1.006, mended: that was luck, by a last correction since found faulty (below, "Water on the PC").

**Close encounters.** Six states of 32 lost a molecule at the first try, at 420 K and 1.06 g/cm3 or at 1000 K: those looked at each by two hydrogens of different molecules passing 1.2 A, the wall, which stands where the nearest pair in the open stood. The
liquid does come to 1.25 A there, so the wall is not to be moved in. The small network is now also taught one arrangement in ten with a molecule carried up to its neighbours: one state lost, and none when that one was taught too.

**The PC is slow since the evening of the 28th**: the same box in the same steps takes 167 s and 88 for its forces where it took 125 and 60 on the 27th (`g02` and `f02`: steps alike, edges within a third of a per cent); what the card does in 27-water boxes takes 1.45 times
as long, what the processor does alone as long as before. The solver's code is the same. Between jobs the card is cool and idle. The runner now writes down its heat, clock and power every 20 minutes.
**Why it is slow:** at 01:43 the card was 100% busy at 1,200 of its 2,145 MHz, 45 of 170 W, 55 C, and gave idleness as what held it back. It stays in a low-power state under this load, now and then and not always: of the third round's boxes some take
185 s and some 240.

## Another molecule: ammonia

The owner asked for another molecule on the PC (29 December). `runs/substances/ammonia` holds one file, made by `phys-teach start` from the molecule `phys-grow` grew: its elements, masses and shape at rest. Everything else is found.

- **The own energy of any few atoms** (`src/learned/any.rs`): a polynomial in Morse's variable of every pair of atoms, the same however like atoms are exchanged; the exchanges are those the bonds allow. On water's 252 solves 0.0013 kcal/mol held out where
  the form made for water has 0.0016, never more than 0.0022 from it under 30 kcal/mol, 1.7 us an answer. Ammonia: 320 solves, 348 numbers to the seventh power, 0.0054 kcal/mol and 0.055 kcal/mol/A held out. For half a dozen atoms; past that the words are too many.
- **Its shapes:** 200 about rest, then twice 60 from a run of the molecule on what was found so far.
- **Its charges** by its dipole at rest: 0.2635 on a hydrogen, some 1.45 D (1.47 measured).
- **Its states:** water's 32 in shares of Boyle's temperature and volume, by the pairs' network (water 1,713 K and 1.712 cm3/g; ammonia 858 K and 2.815). That puts ammonia's densest at 0.67 g/cm3, where its liquid has about 0.7, and its coldest far under its freezing point. So
  after the second and fourth rounds **the liquid is looked at** (`whole::scouted`): boxes that yield find how dense it is, and it boils near where a molecule holds as many `kT` as water's does (Trouton). Tried on water from a scale 20 and 35% off: 404 K and 1.00 g/cm3, for
  392 and 0.95.
- On the processor here: 320 molecules in an hour, 48 pairs in half of one, the first round drawn with none lost, and its first box solved four ways in 2 visits and 15 coarse steps, 1.3 times a water box's time (1,360 functions for 1,096).

## Water on the PC, from nothing (0245 and 0247, 28 and 29 December)

`phys-substance` from the lone molecule to the properties, vdW-DF2, nothing fed in from earlier work. The results are in `simulation/trial/pc-water`. "Both runs" adds a second run of all 32 states here on the network the PC made, from other
beginnings (`states-again.txt`).

| | the PC's run | both runs | earlier roads on vdW-DF2 | measured |
|---|---|---|---|---|
| boils at 1 atm, K | 392.9 +- 2.4 | **391.9 +- 1.5** | 391.7 to 393.7 | 373.1 |
| at 10 bar, K | 479.9 +- 3.9 | **477.8 +- 2.2** | 479 to 480 | 453.0 |
| heat of vaporisation there, kcal/mol | 9.92 +- 0.20 | **10.07 +- 0.07** | 9.94 | 9.72 at 373 K |
| g/cm3, 313 K | 0.995 +- 0.005 | **1.006 +- 0.004** | 1.003 | 0.992 |
| 372 K | 0.963 +- 0.006 | **0.972 +- 0.006** | 0.968 | 0.958 |

- **It repeats what was found before; it is 19 K over the measured boiling point, 25 at 10 bar**, and that is the functional's.
- **What the PC printed is wrong**: 406 K, 522 K, 25 kcal/mol. The solves and the runs were sound; the last correction was not. It took each state's scatter from the few boxes of that state, four numbers' worth, and half its square is what is taken off. It now
  finds one scatter, as an energy, from all the boxes and with the smooth function through them (`Free::smooth`, `Free::beyond`), and one box a state would do. The table above is with it.
- **Every solve converged**, 397 of them, and no state lost a molecule.
- **The runs' errors are too small.** The second run differs from the first by 1.4 of the two's errors in energy and 2.2 in pressure. A single run is good to some 2 K and 0.01 g/cm3, not the 0.8 K and 0.003 it said. `free::honest` now asks how many
  times too small they are by how the states lie on one smooth free energy: 1.4 and 2.0 with both runs, 2.0 and 1.4 from the first alone. It does not always see it: last night's stand-in trial gets 1.0 and 1.0 while its states foretell each other to
  no better than 3.6 and 6.8 of their errors, so one run alone still cannot be trusted to say how good it is.
- **The run's network is a little worse than the best earlier one**: off the 60 final boxes by 1.8 meV an atom and 44 meV/A, where Y1, taught 119 boxes, has 0.9 and 24. One of the last 36, `l14`, it misses by 6.7 meV an atom where Y1 misses by 0.1. On the dense
  pairs it pushes back too little by 590 bar, as they all do.
- **8.9 hours**, for the 8 that are wanted: the molecule 0.2, its pairs 0.2, 64 boxes 4.3, drawing and teaching 1.2, the small network 0.4, the states 0.2, the last 36 boxes 2.3. A box took 239 s with the card in its low-power state; at the 180 s it took
  on the 27th the whole is some 7.2 hours (reckoned, not run).

## Boiling at every pressure, and the heat capacity

The owner, 29 December: anything to work on meanwhile? The goal is a range of pressures and names heat capacity first, and the runs so far had been read at two pressures. `src/learned/boiling.rs` follows liquid and gas side by side out of the one free energy, the gas no more
taken for ideal than the liquid is, up to where they are one; no new run was needed. On van der Waals's fluid, whose every answer is known, it is within 0.4 K from 3 to 200 bar and 5 K over at the critical point. Water, both runs, on the electrons (vdW-DF2);
measured in brackets, by the standard equation of state (IAPWS-95, CoolProp):

| bar | boils at, K | takes, kcal/mol | liquid, g/cm3 | gas, g/cm3 | liquid's heat capacity, cal/mol/K |
|---|---|---|---|---|---|
| 1.013 | 391.9 +- 1.5 (373.1) | 10.03 +- 0.06 (9.72) | 0.958 (0.958) | 0.00057 (0.00060) | 17.9 +- 1.0 (18.2) |
| 10 | 477.7 +- 2.2 (453.0) | 9.05 +- 0.05 (8.67) | 0.888 (0.887) | 0.0049 (0.0051) | 17.3 +- 0.7 (19.0) |
| 50 | 568.0 +- 3.1 (537.1) | 7.61 +- 0.10 (7.06) | 0.800 (0.777) | 0.0232 (0.0254) | 19.4 +- 1.0 (21.7) |
| 100 | 619.1 +- 3.9 (584.1) | 6.49 +- 0.14 (5.67) | 0.740 (0.688) | 0.048 (0.055) | 21.5 +- 1.4 (26.4) |
| 150 | 653.3 +- 4.5 (615.3) | 5.57 +- 0.19 (4.31) | 0.693 (0.603) | 0.076 (0.097) | 23.7 +- 2.1 (36.7) |
| 200 | 679.7 +- 5.2 (638.9) | 4.72 +- 0.26 (2.52) | 0.651 (0.49) | 0.109 (0.17) | 26.8 +- 3.4 (99) |

- **It is 5.0 to 6.4% too hot all the way**: 19 K at 1 atm, 41 at 200 bar, so a functional that is right at one pressure would be nearly right at the rest.
- **Not good near the critical point**: 757 +- 25 K and 424 +- 79 bar for 647 and 221. Some of that is the functional (6% is 40 K). Boxes of 27 cannot swing in density as far as a fluid does there, which is known to put it too high; how much is not measured.
- **Heat capacity at the boiling point is right within its error at 1 atm** (the gas's is 8.3 for 9.0), a tenth low at 10 and 50 bar, and it does not rise as it should on the way to the critical point: a third low at 150 bar. **At 313 K it is 24.4 +- 2.9 for 18.0**, which is not good: it is a second slope, taken near the coldest states.
- **The liquid is stiffer than it should be**: a bar takes off 24 millionths at 313 K and 30 at 371 where 44 and 49 are measured. The states' own pressures say so (330 K, 0.96 to 1.02 g/cm3) and not the fit alone. Not explained: vdW-DF2, the size of the box and the networks' push are all possible.

## The other functionals

The owner, 29 December: queue the other functionals behind ammonia, to come within a degree. A run of the whole for each would be nine hours a functional. Instead **a solve asks every other one about the density it ends with** (`Settings::others`, `OTHERS=1`):
the energy is least at its own functional's density, so what is left out is of the second order, and a box says it for all in one solve. What that moves the boiling point by is the last correction's arithmetic once more (`src/learned/other.rs`,
and a fourth part to `phys-properties`): what a functional changes of a molecule by itself, in the liquid less in the gas, and what it changes between molecules.

- **Asked:** the unfitted PBE exchange, vdW-DF1, vdW-DF-cx and rev-vdW-DF2, which the engine had, and optB88-vdW and optB86b-vdW, new, whose exchange their authors fitted to pairs of molecules. Those last are here to be measured; nothing is adopted.
- **Tried on an answer that is known:** every energy 5% larger has to boil 5% hotter at 5% more pressure, some 410 K for 391.9: it gives 410.7, and 500.8 at 10 bar. Itself moves nothing, and neither does a constant.
- **A water by itself, 30 shapes solved anew:** asking is 0.86 to 1.02 kcal/mol over rev-vdW-DF2's own energy and 0.51 to 0.59 over optB88's, nearly one number, and what is one number for every molecule falls out.
- **Between molecules it is not quite enough by itself.** One box (`l12`, 330 K, 0.87 g/cm3, held together by 9.77 kcal/mol a molecule), solved with vdW-DF2 and with rev-vdW-DF2: the second holds it 0.275 less, and asking says 0.346. The 0.07 is some 3 K. Asked the
  other way round it is 0.204, and the mean of the two is 0.275: what is left out is the second order and nothing more. So six boxes are solved anew with each likely one, and what they show is taken off the rest.
- **What that one box says of the others, asked and not solved** (kcal/mol a molecule, more is weaker): PBE exchange -2.46, optB88 -0.51, optB86b -0.47, cx +0.07, rev-vdW-DF2 +0.35, vdW-DF1 +0.57. By simple proportion the 19 K want about +0.5. vdW-DF1 bound carbon dioxide twice too strongly
  (`partners.md`), so being right for water would not make it right.
- **What it does not move:** the gas's second virial coefficient stays vdW-DF2's. By `partners.md` that is worth about a degree at 10 bar and little at 1.
- **On the PC after ammonia:** `02491` (252 shapes), `02492` (the 36 boxes, some 1.7 hours), `02493` three times (six boxes each with vdW-DF1, rev-vdW-DF2 and optB88 themselves, some 0.9 hours). Then the same for ammonia (`02494` to `02496`).

### Water, every functional (30 December)

All 36 boxes and 252 lone shapes asked (`02491`, `02492`: 1.9 hours), and six boxes solved anew with a functional itself, with their 48 molecules alone (here). **What asking leaves out**, kcal/mol a molecule between molecules, solved less asked, over the six: vdW-DF1 -0.055 +- 0.004, optB88 -0.008 +- 0.002.
rev-vdW-DF2 -0.071 +- 0.001 (its six solved here, 12 to 15 minutes each on four threads, after the PC lost its power). It hardly differs from box to box, so it is taken off by the density, and what it leaves out of a molecule alone by the molecule's shape (`pc-water/others/mend.py`). The other four are as asked.

| | boils at 1 atm, K | 10 bar | 100 bar | takes, kcal/mol | g/cm3, 313 K | 371 K |
|---|---|---|---|---|---|---|
| **measured** | **373.1** | **453.0** | **584.1** | **9.72** | **0.992** | **0.959** |
| vdW-DF1 | 365.5 +- 2.0 | 447.6 +- 3.6 | 592 +- 10 | 9.34 +- 0.19 | 0.934 +- 0.022 | 0.874 +- 0.026 |
| rev-vdW-DF2 | 390.9 +- 2.6 | 472.1 +- 3.3 | 600 +- 6 | 10.40 +- 0.16 | 1.022 +- 0.011 | 0.993 +- 0.015 |
| vdW-DF-cx (asked) | 390.9 +- 2.0 | 474.9 +- 3.5 | 612 +- 7 | 10.14 +- 0.17 | 1.007 +- 0.016 | 0.972 +- 0.017 |
| **vdW-DF2** (ours) | 391.9 +- 1.5 | 477.7 +- 2.2 | 619 +- 4 | 10.03 +- 0.06 | 1.006 +- 0.004 | 0.972 +- 0.006 |
| optB86b (asked) | 421.7 +- 3.0 | 509.5 +- 4.1 | 651 +- 7 | 11.23 +- 0.17 | 1.073 +- 0.016 | 1.055 +- 0.017 |
| optB88 | 427.1 +- 3.0 | 515.8 +- 3.9 | 658 +- 6 | 11.39 +- 0.15 | 1.092 +- 0.023 | 1.078 +- 0.025 |
| PBE exchange with the first kernel (asked) | 499 +- 2 | 613 +- 4 | 808 +- 7 | 12.4 +- 0.2 | 1.083 +- 0.013 | 1.059 +- 0.017 |

- **None is within a degree**, or within five. vdW-DF1 comes nearest in boiling, 8 K too cold, and has its liquid 6 to 9% too thin; without what borrowed functions add it would be some 2 K colder still. The three nearest vdW-DF2 are all 18 K too hot.
- vdW-DF1's own boxes would not lie where vdW-DF2's do: with a liquid 9% thinner the step is long, and its errors are the least to be trusted here.
- vdW-DF1 and vdW-DF2 lie either side of the measured, at 1 atm and at 10 bar. A mixture of the two that hits water would be a number fitted to water, which is not what the owner wants (a general method); whether it is right for ammonia as well would say if it is more than that.
- Ammonia is asked next (`02494` to `02496`).

## Ammonia on the PC, from nothing (0249, 29 December)

The same road for the second molecule, vdW-DF2, nothing by hand but the grown molecule. Results in `simulation/trial/pc-ammonia`; measured in brackets, by the standard equation of state (CoolProp). Both runs of the states, the PC's and one here from other beginnings, which agree: 268.5 K from the first alone.

| bar | boils at, K | takes, kcal/mol | liquid, g/cm3 | gas, g/cm3 | liquid's heat capacity, cal/mol/K |
|---|---|---|---|---|---|
| 1.013 | **268.3 +- 1.7** (239.8) | 5.99 +- 0.04 (5.58) | 0.651 (0.682) | 0.00079 (0.00089) | 15.8 +- 0.3 (18.2) |
| 10 | **337.0 +- 2.5** (298.1) | 5.30 +- 0.03 (4.75) | 0.599 (0.603) | 0.0067 (0.0078) | 16.0 +- 0.4 (19.5) |
| 50 | 413.6 +- 3.9 (362.0) | 4.19 +- 0.04 (3.29) | 0.531 (0.486) | 0.032 (0.042) | 17.8 +- 0.5 (25.2) |
| 100 | 459.4 +- 4.9 (398.4) | 3.34 +- 0.06 (1.57) | 0.481 (0.356) | 0.065 (0.12) | 20.3 +- 1.0 (73) |

- **It is 12 to 15% too hot, 29 K at 1 atm, where water is 5 to 6%.** At one temperature (268 K) ammonia is held 6.0 kcal/mol for 5.20 measured. The liquid at 254 K is right (0.662 for 0.664), at 214 K 3% too thin (0.690 for 0.713).
- **The road itself is sound**: every solve converged, no state lost a molecule, and the corrections move the boiling point by 1 K. The heat capacity is a seventh low. In the first run three dense states did not lie well with the rest (676 K, 0.742: its pressure off by 17 of its errors); with both, every state is foretold by the others to 1.0 and 1.1 of its errors, so it was that run's luck and its errors said too small.
- **A pair is not where it goes wrong.** The S22 pair is held 3.00 kcal/mol with each among the other's functions where the accurate value is 3.17 (CCSD(T)): 5% too weak. (No published vdW-DF2 value was found to hold it to; with the first kernel, revPBE and PBE exchange, a published table, arXiv:0910.1250, has 2.44 and 3.71, and ours are 2.37 and 3.73.) A pair is 5% too weak, and the liquid 15% too strong. So it is what many molecules do together, or pairs that lie otherwise.
- **14.7 hours** for the 8 wanted: 64 boxes 7.0, the last 36 3.8, everything else 3.9. A box took 361 to 431 s, a third more than water's 239 to twice it, with the card at 1200 of its 2145 MHz throughout.

### Ammonia and water, every functional (30 December)

Ammonia asked as water was (36 boxes, 320 lone shapes; `spread/results-1` to `-9`, by child sessions in five hours without a card), six boxes solved anew with each of three. What asking leaves out between molecules, by the density in g/cm3: vdW-DF1 -0.090, optB88 +0.038, rev-vdW-DF2 +0.001 kcal/mol a molecule, each box within 0.005 of that. All of it on the basis
cut at 0.1; a finer one takes 2.3 K off water and 3.2 off ammonia (below).

| boils at, K | water, 1 atm | 10 bar | 100 bar | ammonia, 1 atm | 10 bar | 50 bar | water off | ammonia off |
|---|---|---|---|---|---|---|---|---|
| **measured** | **373.1** | **453.0** | **584.1** | **239.8** | **298.1** | **362.0** | | |
| vdW-DF1 | 365.5 | 447.6 | 592 | 272.9 | 346.2 | 430 | -2% | +14% |
| **rev-vdW-DF2** | 390.9 | 472.1 | 600 | **249.5** | **307.7** | **368** | +4.8% | **+4.0%** |
| vdW-DF-cx (asked) | 390.9 | 474.9 | 612 | 271.5 | 341.4 | 422 | +4.8% | +13% |
| vdW-DF2 (ours) | 391.9 | 477.7 | 619 | 268.3 | 337.0 | 414 | +5.0% | +12% |
| optB86b (asked) | 421.7 | 509.5 | 651 | 297.2 | 368.7 | 449 | +13% | +24% |
| optB88 | 427.1 | 515.8 | 658 | 298.0 | 368.0 | 446 | +14% | +24% |
| PBE exchange, first kernel (asked) | 499 | 613 | 808 | 395 | 501 | 622 | +34% | +65% |

(Each +- 1.5 to 3.5 K at 1 atm.) Densities, g/cm3, rev-vdW-DF2 and measured: water 1.022 +- 0.014 (0.992) at 313 K, 0.993 +- 0.017 (0.959) at 371; ammonia 0.713 +- 0.019 (0.713) at 214 K, 0.681 +- 0.019 (0.664) at 254. vdW-DF1 has both liquids 6 to 16% too thin.

- **rev-vdW-DF2 is the only one that is off by the same for both**, +4 to 5%, and with a finer basis +4.2 and +2.7%. vdW-DF1, nearest for water, is as wrong as the present one for ammonia, and a mixture of it and vdW-DF2 that hits water would be 30 K out for ammonia: tuning to one substance was worth nothing.
- **None is within a degree**, and none of this family will be: they differ among themselves by more than they miss by. A degree wants the electrons' correlation better than any of these has it, on top of one of them, on fewer and smaller arrangements.
- What this does not have: rev-vdW-DF2's own runs. Its liquids would lie elsewhere than vdW-DF2's, and the gas's second virial coefficient is still the old one's. To be settled by a run of the whole with it.
- **Put to the owner, 30 December:** to take rev-vdW-DF2 in vdW-DF2's place, with relativity and the finer basis switched on in the same change, so that what is stored is done over once.

**The owner, 30 December: "Try the rev-vdW-DF2 with relativity and the finer basis."** Water first, by child sessions (the PC is without power until 2 January); the engine's own defaults stay as they are until it is seen what comes of it.

- **Every box as it will be asked** (`RELATIVISTIC=1 CUT=0.05 partner/rev-df2`, four ways, with forces): the 154 boxes Y1 was taught and judged on, two sizes of one arrangement among them, and the sixteen of ice, 170 in all (`spread/rev-boxes.txt`, dealt out at random in `rev-00` to `rev-13`), and the 252 shapes of a water by itself (`rev-mol`).
- **All 170 boxes are in** (30 December, 22:41 AEST): 168 of eight waters, two of ice of sixteen, all settled, by seven child sessions and this one in some 15 hours; 14 to 32 minutes a box on four cores. 133 taught, 37 kept back (two of ice among them).
- **How many boxes a network wants** (`spread/liquid/*.said`; three starts of each, five of the last; on the 37 kept back):

  | boxes taught | forces, meV/A | push between two sizes, rms bar |
  |---|---|---|
  | 16 | 45 to 82 | 1605, 2326, 2598 |
  | 33 | 36 to 61 | 694, 978, 1088 |
  | 66 | 24 to 45 | 336, 611, 636 |
  | 133 | 19 to 45 | 259, 338, 604, 657, 794 |

  Forces gain a quarter to a third with every doubling, and have not levelled off. The push gains until 66 and then hangs on the start as much as on the boxes: **the start is to be chosen among several, at five minutes each**, which is cheaper than boxes. The boxes were taken as they stand in the list and not drawn, so the smaller sets have less of some kinds.
- **Starts 3 and 5 are the best, and their mean is as good as either everywhere** (forces 17 to 32, push -11, 258 rms); the mean of all five is no better (473): their misses are alike and do not cancel. The mean of 3 and 5 teaches the small network.
- **Ice where a hydrogen has swung far towards its neighbour** (O to H up to 1.28 A) was 100 to 300 meV/A off on half the boxes, and is 31 to 39 on all of them.
- Ice at rest on starts 5: 15.56 to 15.59 kcal/mol a molecule, 1.006 to 1.014 g/cm3 before its waves (vdW-DF2's was 14.1 and 0.89).
- **The first small network of it (R1) has holes, and the large ones see them.** Its runs take 13 minutes for the 32 states and 8 for five cold ones on four cores, but 9 to 12 of the 32 lose a molecule (W3 lost 3), at 260 and 330 K among them.
  On the 379 glimpses its runs kept from before the breaks (`holes.txt`, 10 fs apart), the worst atom's force: 50 to 100 fs before, R1 is 1,100 to 1,200 meV/A off the five large networks' mean, and they are 250 to 370 off one another; only in the last 10 fs do they part.
  Most are two hydrogens of different molecules at 1.0 to 1.6 A. R1 was taught on what runs of *another* surface had drawn. So a small network is taught, run, and **taught again on what its own runs drew and where they broke** (`spread/gather.sh`): the way for every molecule. Its second teaching goes on from the first.
- **What came of it: rev-vdW-DF2 with relativity and the finer basis boils water at 393 K and freezes it at 346** (31 December, 07:52 AEST; `spread/liquid/R2.surface`, `r2/`, `r2-heard.txt`, `r2-properties.txt`). On the electrons, the last correction in:

  | | rev-vdW-DF2, relativity, cut 0.05 | vdW-DF2 | measured |
  |---|---|---|---|
  | boils at 1 bar, K | **393.2 +- 1.6** | 391.9 +- 1.5 | 372.8 |
  | at 10, 50, 100, 150, 200 bar | 474, 559, 608, 641, 667 (+- 2 to 6) | 478 at 10 | 453, 537, 584, 615, 639 |
  | heat of vaporisation at 1 bar, kcal/mol | 10.77 +- 0.04 | 10.07 | 9.72 |
  | liquid at 315 K, g/cm3 | 1.030 +- 0.016 | 1.006 | 0.992 |
  | critical point | 718 +- 16 K, 322 +- 40 bar | | 647 K, 221 bar |
  | **freezes at 1 bar, K** | **346 +- 7** | 227 +- 10 | 273.15 |
  | at 1000 bar | 343 +- 8 | | 264 |
  | melting takes, kcal/mol | 2.36 +- 0.12 | 1.41 | 1.44 |
  | ice there, g/cm3 | 0.972 | 0.864 | 0.917 |

  - **The road is sound.** The electrons move the boiling point by 0.1 K from what the small network said (393.3) and the freezing point by 3 (349); two halves of the runs boil at 393.6 and 393.1. What is off is the functional's.
  - It holds ice 1.5 kcal/mol harder than vdW-DF2 and the liquid by 0.7. The two boil alike and freeze 120 K apart: **a functional is not to be judged by the boiling point alone.**
  - **The last boxes of ice are drawn from a run of ice** (rings at 350 K, as the network is asked), not from waves swung along straight lines: of twelve drawn so one had a hydrogen halfway between two oxygens and was 6 kcal/mol off every network,
    which no more than one bead in 2,400 of ice comes near. Taken as it was it would have moved ice by -0.34 +- 0.16 kcal/mol, some 50 K; the twelve drawn rightly move it by +0.029 +- 0.020. (Networks are poor for a shared hydrogen: that is what they have not been taught.)
  - The second small network lost 2 states of 218, where the first, taught on another surface's runs, lost 41 of 128.
  - **What it cost:** some 15 hours for the 170 boxes on seven or eight machines of four cores, 5 minutes a large network, half an hour a small one and twice, 15 minutes the liquid's states, 90 ice, 6 hours the last 72 boxes.
- Then: the molecule's own energy and charges, a large network on all of it, ice and liquid together, a small one from that, the 32 states and the cold ones, ice at rest, its waves and beyond them, and the last boxes drawn from the new runs, liquid and ice.
- **The molecule by itself is in** (`spread/liquid/R.surface`: its own energy and charges, nothing between molecules yet): 252 shapes, 0.0015 kcal/mol and 0.030 kcal/mol/A on those held out; at rest 0.9712 A and 104.34 degrees, -76.3934957 Ha where the solver itself says -76.3934957, a dipole of 1.813 D, charges -0.6337 and +0.3168 (W3's: -0.6283 and +0.3141).
- A box of eight takes 18 to 26 minutes with its forces on a machine of four cores.
- The two boxes of sixteen, both ice (`ic`, `ict200g0`), do not fit the 15 GB these machines have (stopped at 14.0) but go through with **disk for memory** (the owner's idea: `dd` a file, `mkswap`, `swapon`; sixteen gigabytes of it). `ic` was at 14.7 GB at its most, 1.5 of that on disk, and lost no time by it: 124 minutes, 102 of them the solve, beside a box of eight's 18 to 26.
  It holds each molecule by 15.45 kcal/mol, as it lies and not yet at rest for this functional; the ordered ice of eight waters `ib` by 15.41.
- Relativity in the solver was checked here before that: off, two molecules come out the same to every digit; its tests and the others' pass.

## Borrowed functions

A molecule in a liquid makes use of its neighbours' functions, and is held by that much too strongly. A pair of ammonias gains 0.06 kcal/mol so (the raw energy less that with each among the other's functions, cut at 0.1). In a liquid there are a dozen neighbours.
One molecule in a box of the last 36, with its neighbours there as functions alone (PBE, cut 0.1, `pc-ammonia/borrowed.txt`):

| kcal/mol a molecule | first neighbour | first four, together | their sum, one at a time | first 14, one at a time, summed |
|---|---|---|---|---|
| ammonia, 223 K, 0.678 g/cm3 (`l07`) | 0.025 | 0.077 | 0.096 | 0.28 |
| water, 330 K, 0.87 g/cm3 (`l12`) | 0.015 | 0.052 | 0.072 | 0.22 |

- By the same shares together the fourteen come to some 0.2 in ammonia and 0.15 in water. **That is the most it can be, not what is wrong**: the functions the cut takes away also hold molecules together, so the two errors go against one another. Of one box (`z05`, eight waters, `children/t20.md`) cut at 0.05
  instead of 0.1 the energy falls 0.013 kcal/mol a water, and that of a water by itself 0.055 (`basis-cut.md`): held 0.04 less, about 2 K of boiling.
- **Measured** (`spread/results-6` and `-1`; the shapes of a molecule alone by a fit good to 0.002 and 0.004): six boxes of water are held 0.049 to 0.059 kcal/mol a molecule less with the cut at 0.05 for 0.1, 0.062 by the density; five of ammonia 0.038 to 0.077, 0.109 by the density. **Boiling comes down 2.3 K for water (389.6 +- 1.4) and 3.2 for ammonia (265.1 +- 1.2)**, 3 and 4 at 10 bar.
  A box takes 840 to 1,200 s for 740 to 910 (water), 1,300 to 1,740 for 850 to 1,440 (ammonia), on four threads. A quarter of it is still in the finer one, by the pair of waters: some half a degree.

## 64 waters

The owner, 29 December: a solve of 64 waters on the PC, timed and checked, before the ice. 8,768 functions, a matrix of them 615 MB, and a machine with 16 GB: as it was the solve held some fifty matrices and would have wanted over 30 GB. What was there at the peak was looked at one allocation at a time, and now:

- **a box at the Gamma point can be solved by the solver for turning functions with none that turn** (`Settings::once`, `TURNS=none`), which holds a closed shell's matrices once. A small box comes out 1e-10 hartree from the other solver's and its forces 2.5e-8;
- **what is not wanted soon goes to a file** (`linear/aside.rs`): what the extrapolation remembers, a visit's own matrices, the full grids' last. Only from 128 MB each, so 27 waters are solved as before; the answer is the same to the bit;
- the overlap is held once and not four times, the exchange-correlation grid's lists not twice, and shells are named in four bytes and not eight. 64 waters' grids: 10.6 GB to about 6.

**64 waters now come to 10.4 GB** here through the set-up and the first densities, with the processor alone. The steps after that were not run here (its matrices are made in eight parts without a card, 5 GB more). Set-up is some four minutes on four threads.

On the PC, after the other functionals: `02498`, eight waters (`l12`) repeated twice along every side, whose energy must be eight times what the eight have when their functions turn in all seven other ways, so the solver is checked on the size itself; and `02499`, 64 waters of a liquid
at 330 K and 0.95 g/cm3, for the networks taught on boxes of 8 to be scored on. Both with forces. Arrangements: `surface/hundred/sixtyfour.txt`. The eight by themselves, in every way, solved here to 1e-7: **-614.98160259** hartree
(`simulation/trial/pc-water/l12-every-way.txt`), so the sixty-four must come to **-4919.852821**. The four ways the boxes are usually solved in have -614.981475 for the eight, 1.3e-4 above it: 0.01 kcal/mol a water.

## Ice

The owner, 29 December: freezing begins with ordinary (hexagonal) ice, its hydrogens in no order. `runs/substances/water/crystals/ice.py` puts oxygens where that crystal has them and draws an order of the hydrogens with two to every oxygen, one on every bond and no dipole; every length, angle and side is then the
engine's to find.

- **Boxes with three sides.** The simulation knew only cubes. A box is now an edge (of the cube that holds as much) and three sides over it (`Arrangement::sides`), in the networks, the charges, the walls, the rings' files and on the card; a cube's arithmetic is as it was, and a box of six cubes is six times
  the cube to 1e-10.
- **A crystal comes to rest** (`src/learned/crystal.rs`, `phys-crystal`): atoms and sides together, then its waves, and arrangements as they would be met at a temperature.
- **The networks hold it, though they were taught no ice.** Eight and sixteen waters: no wave grows, the lowest is 83 to 88 K. At rest 15.6 to 15.7 kcal/mol a molecule and 0.966 g/cm3 on the large network, 15.7 to 15.8 and 0.992 to 0.995 on the small one. The two disagree on the density by 3%, and neither has been shown to be right:
  `024995` has the electrons solve sixteen boxes of it.
- **What a freezing point will ask.** Freezing takes some 5.3 cal/mol/K, so a degree is 0.005 kcal/mol between liquid and ice, where the liquid's free energy is known to about 0.04 (1.5 K of boiling). As things stand freezing would come out to some 8 K. Within a degree wants the two
  set against each other directly, or far longer runs.
- **A first freezing point: about 290 K, and not yet to be leaned on** (measured 273.15). Ice's free energy by its waves alone, at the room it likes best at each temperature, with R ln 1.5 for the hydrogens' disorder; the liquid's from the runs of water; both on the small network, vdW-DF2. A lone molecule's own free energy joins them
  (`Waves::free`; a water's entropy at 298 K comes out 45.17 cal/mol/K for 45.10 measured). The ice has 0.919 g/cm3 at 273 K (0.917 measured), and melting takes 1.6 kcal/mol (1.44).

  | what is not certain | how much | in degrees |
  |---|---|---|
  | the liquid's free energy at 280 K, one run of it or the other | 0.22 kcal/mol apart | some 20 |
  | the ice's box: 16 waters or 64 | 0.09 | 16; 64 to a large one some 5 more, by 1/N |
  | the order of its hydrogens, two at 64 | 0.004 | under 1 |
  | the step from waves to the real crystal | not run; -0.04 classical, at 150 K, cubic | |
  | the network against the electrons on ice | not known until `024995` | |

  The liquid was the worst of it: its free energy is carried from the gas by way of 1000 K and is least known where it is coldest.
- **The cold liquid run twenty times longer: about 296 K** (30 December). 260, 280 and 300 K at 1.00 g/cm3, 330 at 0.99 and 375 at 0.965, twenty runs of 20 ps each of 27 waters (`simulation/trial/pc-water/cold`), their means with errors out of how the twenty scatter: 0.016 to 0.032 kcal/mol, where one run said
  0.06 to 0.07 and at 260 K scatters by 0.145. One run of a hundred (330 K) lost a molecule and is left out.

  | with the cold runs and | water less ice at 280 K, kcal/mol | freezes at, K |
  |---|---|---|
  | the PC's run | +0.109 | 294 |
  | the second run | +0.144 | 299 |
  | both | +0.121 | **296** |

  The two are 0.035 apart for 0.22 before: **the liquid now leaves some 4 K** and no longer leads. What does: the crystal beyond its waves, the size of its box, and the network on ice. Melting comes out at 2.3 kcal/mol for 1.44 measured, too much, which is what a crystal with too little freedom would do
  (or a functional that holds ice too well), so the step from waves to the real crystal is next. This is all on the small network and vdW-DF2, whose boiling point is 19 K high itself.
- **The ice's box: settled to a degree.** 216 waters, found at rest and their waves at four rooms in seven minutes (`simulation/trial/pc-water/cold/ice-sizes.txt`). Free energy at 280 K at the room ice likes best, kcal/mol a molecule over 8, 16, 64 and 216 waters: 7.069, 7.093, 7.028, 7.011. From 64 to 216 it falls
  0.017, some 0.004 of it chance in how the hydrogens lie, and by 1/N another 0.007 to a crystal without end: ice 0.02 to 0.025 better held than the 64 above, and **freezing some 3 K higher, near 299 K**.
- **The electrons' own ice: the networks above hold it far too well, and 290, 296 and 299 K are withdrawn** (30 December). Ten of the sixteen boxes are in, solved on the processor by child sessions while the PC is without power (`spread/results-7`, 12 to 19 minutes and 4 more for the forces). Of the energy and the forces, the
  networks less the electrons (`spread/ice-scored.txt`):

  | | at rest | swung as at 200 and 273 K | forces off, of some 370 meV/A |
  |---|---|---|---|
  | the run's small network, which every freezing point above is on | -1.6 kcal/mol a molecule | -0.9 to -1.3 | 63 to 180 |
  | its large one | -1.6 | -1.0 to -1.4 | 44 to 130 |
  | Y1, taught 119 boxes with some ice among them | **+0.13** | **+0.15 to +0.18** | **19 to 61** |

  A run of water is taught liquids, and what it says of a crystal it never saw is worth nothing. At 0.0077 kcal/mol a degree, 1 kcal/mol is over a hundred. By Y1 ice at rest is held 14.1 kcal/mol (the electrons a little more) and is 0.89 g/cm3 where the small network had 15.8 and 0.99.
- **So a crystal has to be among what is taught**, as any arrangement that is asked about has: boxes of it, swung as it would be met, beside the liquid's rounds. Being tried: a small network taught by Y1 on 7,300 arrangements of liquid and gas and 2,400 of ice, then liquid, ice and the last correction again on that one.
- **One that was shown ice** (`spread/liquid/W3.surface`: Y1's answers on 7,343 arrangements of liquid and gas and 2,403 of ice, 28 minutes with the machine shared): on the electrons' ten boxes it is +0.14 to +0.16 at rest, +0.14 to +0.23 swung, 18 to 61 meV/A, Y1's own miss and no more; on what was kept back 0.5 meV an atom and 26 meV/A.
  Its ice has 0.890 g/cm3 at rest.
- **The crystal beyond its waves, built** (`crystal::beyond`): the nuclei, rings of beads as in the liquid's runs, are held by the field of the crystal's waves, which is given up for the surface by degrees; what the two differ by is heard at Gauss's three stops. From the crystal's own waves and from waves a tenth
  faster it comes to one free energy, 15.036 and 15.031 +- 0.011 kcal/mol (old network, 280 K, 8 waters), a minute each. That test alone passes with the field counted 2% short, so two more hold it: tied wholly, the rings have the energy known of them; tied in part and with no bath they keep their energy, four times as well in half the step.
- **It is large: -0.5 kcal/mol for ice on the new network** (-0.7 on the old), **and -0.20 for a water by itself**, whose levels were found exactly on its stored energy (zero point 12.700 kcal/mol for the waves' 12.901; levels 1566, 3485 and 3591 cm-1). So ice gains 0.3 on the liquid by it, some 40 K: a freezing point by waves alone is worth nothing.
  The lone molecule's part is by a grid made for three atoms, outside the engine; another substance will need one of its own or a way that asks nothing of its shape.
- **A freezing point with ice taught and its nuclei whole: vdW-DF2 freezes water at about 235 K, give or take 10** (measured 273.15; 30 December, `spread/liquid`: `melt.py`).

  | step | freezes at, K |
  |---|---|
  | W3: four runs of the 32 states, fourteen of the cold ones; ice of 64 waters at three rooms and three temperatures | 238 (241 and 236 by either half of the liquid's runs) |
  | a box without end (216 waters lie 0.02 kcal/mol lower) | 241 |
  | the electrons less W3: ice -0.17, the liquid at over 0.85 g/cm3 -0.18 to -0.21 with some -0.03 more for its wider scatter | **230 to 237** |

  Melting takes 1.42 kcal/mol at that temperature (measured 1.44), and ice has 0.863 g/cm3 (0.917): the crystal has the right hold and too much room. Ice alone corrected would have said 267 K; the liquid is off by nearly as much. That both are is the charges': Y1 was taught beside another surface's charges than W3 carries.
  What is left in doubt: that last step, some 8 K; the liquid's runs, 3 K; the order of the hydrogens, 1 K. **Ice and liquid have to be taught, run and corrected together, on one surface**, as the new run will.
- **The lone molecule for any substance, and the freezing point in the engine** (30 December, `learned::alone`, `learned::freezing`; `phys-crystal hear`, then `CRYSTAL=.. phys-properties`). A molecule is held by weak springs at one way of lying, carried from its waves to its own energy by the crystal's way, and the springs are then taken off over every place and turn in closed form.
  It is right where the levels can be counted, turning and all: two atoms -0.093 +- 0.003 for -0.095 kcal/mol; a water -0.227 to -0.237 +- 0.01 to 0.02 with springs of 600, 1000 and 1600 K, for -0.223 with no turning and some -0.015 of turning.
  **The -0.20 above was too small**: its grid was too coarse (zero point 12.678 on finer ones, not 12.700), and it had no turning. By the new way a water of W3's is -0.237 +- 0.004 at 240 K and -0.247 +- 0.004 at 280.
  With that and all of W3's runs the engine says **230.3 +- 2.7 K** for W3 where the scripts said 238, melting taking 1.41 +- 0.13 kcal/mol; with the box's 3 K and the electrons' step, **vdW-DF2 freezes water at about 227 K, give or take 10**, in place of the 235 above.
  A crystal's `WAYS` (1.5 for ice, Pauling's count) is given with the crystal, as the crystal is.

