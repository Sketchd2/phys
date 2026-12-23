# One surface, derived once from full-box solves (exploration, 2026-12-23)

The owner asked to explore it. Nothing here is in the engine; whether this is the inner loop, and its form, is the
owner's decision.

## The idea

Hogg Method 1 needs the electrons' energy and forces about 1.3 million times for one 20 ps state point with 32
beads. Instead: solve a set of boxes, store the energy as a smooth function of where the nuclei are, and run the
simulation on that. It is the "derived once, with shortcuts stored" axiom: a stored rule that stays a function of its
conditions. How it differs from the pair laws it must not repeat: those chose an interaction form and fitted totals
from isolated pairs. Here every number comes from a whole box of liquid interacting at once, forces included, and no
form of interaction is assumed.

    E = sum over molecules of the lone molecule's own energy          (cheap: one-molecule solves)
      + the Coulomb energy of the lone molecules' clouds, any distance  (derived; exact long range)
      + sum over atoms of a smooth function of what is within 5 A       (learned from the boxes)

## The experiment

How many solves would it take, and can 8-water boxes teach a 64-water liquid? Asked of a stand-in with instant
answers: a flexible water with charges that respond to each other (so many-body and long-ranged), its constants typical
of published models. **A test object, not a law for the engine.** The learner is sparse Gaussian-process regression on
a density power spectrum (`surface/learn.py`). Boxes sampled at 300, 400 and 600 K; tests from separate runs at 300
and 400 K. Energies kcal/mol a water, forces kcal/mol/A (their size between molecules: 8.2 and 9.0).

| learned from | 8-water test: energy, force | 64-water test: energy, force |
|---|---|---|
| 30 boxes of 8, no long range | 0.079, 0.86 | -0.095 +- 0.045, 1.45 |
| 30 boxes of 8 | 0.058, 0.60 | -0.084 +- 0.030, 0.93 |
| 200 boxes of 8, no long range | 0.064, 0.67 | +0.002 +- 0.041, 1.25 |
| 200 boxes of 8 | 0.042, 0.48 | -0.035 +- 0.026, 0.76 |
| 200 of 8 and 20 of 27 | | +0.005 +- 0.024, 0.72 |
| 60 boxes of 27 | | -0.003 +- 0.025, 0.72 |
| 800 boxes of 8, twice the reference points | | **-0.003 +- 0.016, 0.54** |

Without taking the lone molecule's energy out first, 30 boxes gave 1.3 kcal/mol a water: the O-H bonds swamp the rest.

**The 64-water liquid run on it** (4.8 ps each, classical nuclei; intermolecular plus bond energy a water):

| | 300 K | 400 K | dU/dT, cal/mol/K |
|---|---|---|---|
| stand-in | -4.892 +- 0.021 | -4.078 +- 0.028 | 8.1 +- 0.4 |
| surface from 200 boxes | -5.067 +- 0.025 | -4.090 +- 0.030 | 9.8 +- 0.4 |
| surface from 800 boxes | -4.912 +- 0.034 | -3.973 +- 0.041 | 9.4 +- 0.5 |

- **200 boxes are not enough:** at 300 K its liquid settles 0.18 kcal/mol too low (3.6%). It finds arrangements where
  it over-binds (0.10 there against 0.04 on the test set). An error measured on somebody else's arrangements flatters a
  surface; it has to be checked where its own liquid goes.
- **800 boxes cure that:** within 0.021 at the arrangements the 200-box surface went to, and 0.014 at the stand-in's.
- **The heat capacity is not settled by these runs.** 800 boxes come out 2 standard errors from the stand-in in
  dU/dT, and 5 ps is too short to say whether that is the surface or the sampling. Longer runs are needed.

## What it would cost with the real solver

One 8-water box is about 45 minutes with forces on 4 cores (measured: 35 and about 10). 800 are 25 machine-days: a
day on 25 machines. Starting each from a neighbour's density is unmeasured and would lower it. One evaluation of the
surface for 64 waters took 65 ms in unoptimised Python: 1.3 million are a day. Against about 85 years.

## What the experiment does not settle

- The real electrons may be harder to learn than the stand-in. Published surfaces for water from DFT used from
  hundreds to a few thousand boxes, mostly of 64 waters (NequIP, arXiv 2101.03164; 3,200 structures in arXiv
  2402.16204).
- **Boiling needs the vapour too.** Surfaces taught only on liquid have been reported to fail for liquid and vapour
  together (discussed in arXiv 2402.16204). The set needs expanded boxes, pairs and single molecules, and surfaces.
- Quantum beads visit more stretched molecules than classical nuclei at the same temperature.
- The error of the electron level itself (which functional) passes straight through.
- A molecule keeps its atoms: no reactions.
- It is not specific to water: nothing in the learner names a substance, but every new substance needs its own boxes.

## The pilot on the engine's own electrons (2026-12-23/24): it missed the mark

Forty boxes of 8 waters (`examples/surface_box.rs`: PBE, cut 0.1, every function, redundant directions left out), on
eight machines: all converged in 10 to 12 steps, 32 to 55 min a box with forces. 105 lone molecules, fitted to 0.015
kcal/mol on held-out ones. The mark set beforehand: near the stand-in's 0.06 kcal/mol a water from 30 boxes.

Error on the ten test boxes (300 and 400 K; rms, kcal/mol a water and kcal/mol/A):

| boxes learned | real electrons: energy, force of 4.9 | the stand-in on the same boxes: energy, force of 8.1 |
|---|---|---|
| 8 | 0.314, 1.96 | 0.096, 1.27 |
| 15 | 0.288, 1.60 | 0.092, 0.92 |
| **30** | **0.291, 1.44** | **0.050, 0.61** |
| 30, settings picked by cross-validation | 0.260, 1.36 | 0.031, 0.38 |

- **Six times the stand-in's energy error, and not falling with more boxes.** The force error falls, slowly: about a
  quarter from 8 boxes to 30. Carried on at that rate, half of 1.44 would take some 600 boxes.
- It leaves 1.2 of 4.4 on a whole molecule's force even on boxes it has seen.
- **The solver is not at fault.** Finer angular, radial and multipole grids move two arrangements' difference by
  1e-6, 5e-6 and 1e-5 Ha. A lone molecule turned keeps its energy to 0.001 kcal/mol (0.045 in the box). In the box
  of 8, the energy's change along a path agrees with the forces to 0.2% (`restart.md`).
- What did not help: more radial functions, reach 4 or 6 A, explicit pair terms, charges that respond to their
  neighbours, leaving out the odd box below.
- **The stand-in was too easy a test**, and it chose the boxes: one at 600 K has hydrogens of two molecules 1.14 A
  apart, because it has no repulsion between them.

So the full set of 800 is **not** recommended with this learner. The forty boxes and lone molecules are kept
(`surface/pilot/`).
