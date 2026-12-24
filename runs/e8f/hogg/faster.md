# Making the simulation shorter: ideas, and what each measured (2026-12-24)

Against the goal in `GOAL.md`: properties that hold from 1 to 5000 K and -20 to 1000 bar, stored, without simulating
the whole range. Time = (state points) x (samples a point) x (solves a sample) x (cost of a solve).

## 1. Few state points: store the free energy, not a table

Every property asked for is a derivative of one function, the free energy in temperature and volume: pressure, density,
energy, heat capacity, expansion, compressibility; and the boiling curve is where liquid and gas have it equal. So the
runs only have to pin down that function.

*Measured on the stand-in* (8 waters, one density, classical nuclei; a run also gives the heat capacity from its own
fluctuations):

| | predicted | run directly |
|---|---|---|
| 350 K, from the 300 K run alone, reweighted | -4.473 +- 0.014 | -4.509 +- 0.014 |
| 350 K, from the runs at 300 and 500 K | -4.480 | -4.509 |
| 400 K, from the runs at 300 and 500 K | -4.118 | -4.135 +- 0.015 |

**Runs 200 K apart give what lies between to 0.03 kcal/mol or better.** Reweighting one run alone reaches 50 K, not
100 (4% of samples count). A grid every 25 K and 25 bar over the range would be some 8,000 points; a liquid needs
perhaps ten to fifteen (three or four temperatures, three or four densities). That number is an estimate.

## 2. Different physics in different parts of the range

- **Gas at ordinary density needs no boxes:** one molecule's own levels and the pair (second virial coefficient, then
  the third) give it. *Measured with the real electrons*, second virial coefficient in cm3/mol from the overnight
  run (11 to 25 s a pair on the PC):

  | | 300 K | 400 K | 600 K | 1,200 K |
  |---|---|---|---|---|
  | water with water | -1,227 +- 144 | -375 +- 41 | -112 +- 16 | -16 +- 7 |
  | water with carbon dioxide | -119 +- 17 | -60 +- 11 | -17 +- 7 | 12 +- 5 |
  | carbon dioxide with itself | -35 +- 9 | -8 +- 8 | 16 +- 7 | 35 +- 5 |

  300 pairs each. Carbon dioxide has no dipole: what should pull two of them together is mostly dispersion, which is not
  in these solves, so its row is expected to be far too weak. The published values could not be fetched from this machine;
  the comparison is still to be made.

  One set of pairs serves every temperature, and the mixed set is all a gas mixture needs beyond the pure ones. Rigid
  molecules, classical nuclei, PBE without dispersion; the errors are the sampling's only. (`overnight/b2.py`)
- **Hot enough, the molecules come apart**, and the mixture of fragments follows from their energies and the engine's
  reaction equilibrium.
- **Cold**, the ring needs beads as 1/T (32 at 300 K is some 10,000 at 1 K): follow the free energy down from the
  coldest run by the crystal's or liquid's own vibrations rather than by rings.

Boxes are then for the liquid and the dense fluid only. (Reasoned, not measured.)

## 3. No forces: propose on the cheap surface, decide by one energy

The pilot's surface was too wrong to use as an answer. As a way of *proposing* arrangements it cannot make the answer
wrong: each proposal is taken or refused by one exact energy. Forces (37% of a step) go, and so does the time step.

*Measured on the stand-in*, 8 waters at 300 K, with surfaces of three qualities (error a box, on its test boxes):

| surface's error a box | proposals 0.1 to 0.2 ps long: taken | 0.4 ps: taken | 1 ps |
|---|---|---|---|
| 2.7 kcal/mol | 5% | | |
| 1.5 | 14% | 6% | none in 100 |
| 1.1 | | 17% | |

The averages agree with ordinary dynamics (-4.857 +- 0.008) within their errors. Taken 17% of the time is some 11
energies an independent sample, against 74 solves *with* forces for dynamics at 2 fs. **So perhaps 5 to 10 times
less, with a surface of 1.1; the pilot's is 1.3 to 2.3 a box, where the gain is small.** Every energy solved also teaches
the surface, so the rate rises as a run goes on. It does not carry to 64 waters as it is (the error grows with the box):
there, move a few molecules at a time. The autocorrelation times printed in the logs for the chains with few moves are
not to be trusted; the figure above is from the share taken.

## 4. Converge on a coarse grid, finish on the full one (`examples/coarse_first.rs`)

*Measured on the real solver*, two waters, grid 50/10/8 against 100/16/12:

| | iterations | seconds |
|---|---|---|
| full grid from the atoms | 9 | 34 |
| coarse grid from the atoms | 9 | 6 |
| full grid from the coarse answer | 4 | 15 |

**The first full iteration is already within 1e-6 Ha of the answer**, so an energy (idea 3) needs one: about 10 s
instead of 34. The set-up (17 s) is untouched. Over eight arrangements the coarse grid is 1.31 kcal/mol a pair off with
a scatter of 0.22: steady enough to turn away most bad proposals before the full grid is touched. A coarser one
(35/8/6) scatters by 0.69: too much. At 8 waters one box was 18.7 off; its scatter there is not measured.

### Built into the solver: `Settings::coarse`, on by default since 2026-12-25 (the owner's decision)

The coarse grids do the iterating and the full ones only say what the coarse ones lack. At a visit the full grids give
`F[D]` and the coarse ones `F_c[D]`; the coarse iterations then run on `F_c[D'] + (F[D] - F_c[D])` until they settle.
Where they settle `D' = D`, the correction is exact, and nothing of the coarse grids is left in the answer.

| to 1e-9 Ha, one water in a small basis | visits to the full grids | off the full-grid solve |
|---|---|---|
| open space | 2, against 11 iterations | -5e-10 Ha |
| in a box | 2, against 12 | -6e-10 |
| an electron short | 2, against 10 | 1e-10 |

(The coarse grids alone, 40/8/6 here, are 3.5e-3 off.) To 1e-7, from the free atoms, coarse grids 50/10/8:

| | full-grid iterations before | visits now | off |
|---|---|---|---|
| two waters, in a box (to 1e-7) | 8 | 2 | 1e-10 Ha |
| two waters, alone (to 1e-7) | 10 (to 1e-9) | 2 | 1e-10 |
| **eight waters, in a box** (to 1e-9) | 11 | 3; at the second it is 6e-9 off | |

**Eight waters, in seconds, this machine on one evening:** a full visit 165, a coarse iteration 30, the set-up 205. To
1e-7 that is 2 visits and 12 coarse iterations, some 900 with the set-up, where ten full iterations are some 1,850:
**half**. The two-water runs gain about as much (47 -> 24 s iterating). (The same night's other changes made every part
of this several times faster again: `forces-time.md`.)

At 1e-9 the energy is within 2e-10 of the known one and every force within 4e-6 hartree a bohr (they are some 0.01).

Two things made the coarse iterations fewer: their history is carried over from one visit to the next (a matrix without
the correction holds for any correction), and they stop when the energy still to come is steady.

**When to stop.** Two visits agreeing would need a third visit only to confirm the second. Instead the shifted matrix is
integrated along the coarse iterations' change of density, which says what the full energy has still to change by:
-1.9e-5, -3.4e-4 and -2.6e-5 at the first visits above where the truth was -1.92e-5, -3.46e-4 and -2.76e-5, and right to
1e-8 at the last. The solve stops when that is below the tolerance and the commutator passes as it did before. The
difference of the coarse *energies* was tried first and was nine times too large at the last visit: the coarse Coulomb
matrix is not quite the derivative of the coarse Coulomb energy.

`tests/linear.rs` (`iterating_on_coarse_grids_gives_the_full_grids_answer`) fails with the correction left out and with
the predicted change set to nothing.

## 5. Size: small boxes for the electrons, large ones for the cheap surface

The idea: solve few molecules with the electrons, and take the step to many from a cheap surface run at both sizes.
*Measured on the stand-in* at 300 K and one density, classical nuclei, against a cheap liquid with fixed charges and no
response (`faster/size/`; energies kcal/mol a water, pressures bar):

| molecules | stand-in: energy, pressure | cheap: energy, pressure | difference: energy, pressure |
|---|---|---|---|
| 8 (87 ps) | -4.857 +- 0.017, **-155 +- 109** | -6.856 +- 0.014, **-2,345 +- 127** | 1.999 +- 0.023, 2,190 +- 168 |
| 27 (70 ps) | -4.925 +- 0.013, 4,391 +- 95 | -7.098 +- 0.015, 2,732 +- 160 | 2.173 +- 0.020, 1,659 +- 186 |
| 64 (8 ps) | -4.913 +- 0.014, 4,497 +- 158 | -7.092 +- 0.018, 2,593 +- 275 | 2.178 +- 0.023, 1,903 +- 317 |

- **Eight molecules are too few.** The energy is 0.06 off, but the pressure is 4,600 bar off, in a range that ends at
  1,000. A density or a boiling point from an 8-molecule box would be wrong.
- **27 are enough** to these errors, in both: 27 and 64 agree.
- **The cheap surface mends the pressure and not the energy.** From 8 molecules, 4,600 bar become some 300 to 500; but the
  energy's difference moves by 0.17, three times what it was meant to mend. A cheap surface nearer the electrons' may do
  better; this one is not good enough to make 8 molecules serve.

One temperature, one density, a stand-in: the gas and the hot dense fluid have to be asked again. What a 27-water solve
costs: `forces-time.md`.

## 6. The graphics card, in single precision after all

Single precision failed before because the whole field was built in it. What can it carry? Asked on two waters, on the
processor, by rounding the coarse iterations' matrices to a chosen precision (`faster/coarse/`); single is 6e-8.

| each element of the matrices rounded to | result |
|---|---|
| 1e-7 of itself | **fails**: wanders by 1e-6 to 1e-4 Ha, never settles |
| 1e-8 | 2e-8 Ha off |
| 1e-9 | 6e-10 |
| **1e-7 of its change since the last iteration** | **the double-precision answer to 1e-10, in as many steps** |
| 1e-6 of its change | the same |
| 1e-5 of its change | fails |

The nearly redundant functions are why: they magnify an error in the matrix enormously. So the first field has to be
double, and after it the card can do the changes in single, with ten times to spare. **It works in principle; nothing
has been run on the card.** At best it takes away the coarse iterations and part of the second visit, a quarter to a
third of what is left of a step with forces.

## Not worth it

- Solving the electrons only approximately each step and carrying the density along (extended-Lagrangian dynamics):
  made for 0.5 fs steps, at odds with 2 fs ones.
