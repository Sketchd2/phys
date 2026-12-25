# How seldom the electrons need solving: beads and steps, on the stand-in (2026-12-24)

Hogg Method 1 asks for the electrons on all 32 beads every 0.5 fs, about 1.3 million solves for 20 ps. Here the
energy is split into a cheap part, taken on every bead every 0.5 fs, and the rest ("the electrons"), taken on fewer
beads (ring-polymer contraction) and at longer steps (RESPA). Nothing is learned and no surface has to be right: the
rest is always solved. Tested on the stand-in water of `surface.md`, whose answers are instant. **It says what the
method costs in accuracy, not what real electrons do.**

8 waters, 11.75 bohr box, all nuclei quantum (32 beads), 300 and 350 K, energy a water in kcal/mol by the centroid
virial estimator. `beads/rp.py`. Check of the machinery: one bond of known quantum energy, 5.213 +- 0.002 against 5.176
for 32 beads exactly; the 0.7% is the 0.5 fs step, the same in every row below.

## Beads

One 120 ps run at each temperature, reweighted to each choice, which cancels most of the noise. Off the full 32 beads:

| the cheap part | electrons on | energy, 300 K | energy, 350 K | heat capacity (full: 11.9 cal/mol/K) |
|---|---|---|---|---|
| lone molecules | 1 bead | -0.030 +- 0.005 | -0.010 +- 0.003 | +0.40 +- 0.12 (3%) |
| lone molecules | 3 | +0.003 +- 0.002 | +0.010 +- 0.002 | +0.13 +- 0.07 |
| lone molecules | 5 | +0.009 +- 0.001 | +0.012 +- 0.001 | +0.07 +- 0.03 |
| **and their fixed charges** | **1 bead** | -0.010 +- 0.001 | -0.002 +- 0.002 | **+0.17 +- 0.05 (1.4%)** |
| and their fixed charges | 3 | +0.005 +- 0.001 | +0.008 +- 0.001 | +0.05 +- 0.02 |

**One bead is enough** at the 1 to 3% level.

## Steps

Direct runs of 200 ps, one bead, lone molecules as the cheap part (one or two runs each), off the reweighted answer for
that same choice (8.781 and 9.395):

| electrons every | energy, 300 K | energy, 350 K | heat capacity |
|---|---|---|---|
| 0.5 fs | +0.023 +- 0.012 | -0.034 +- 0.012 | 11.1 +- 0.3 |
| 1 fs | +0.014 +- 0.019 | -0.016 +- 0.017 | 11.7 +- 0.5 |
| **2 fs** | -0.002 +- 0.011 | +0.001 +- 0.010 | 12.3 +- 0.3 |
| **3 fs** | +0.044 +- 0.007 | +0.016 +- 0.011 | 11.7 +- 0.3 |
| 4 fs | +0.090 +- 0.009 | +0.079 +- 0.009 | 12.1 +- 0.3 |
| 5 fs | +0.084 +- 0.007 | +0.070 +- 0.009 | 12.0 +- 0.2 |
| 6 fs | +0.207 +- 0.016 | +0.220 +- 0.012 | 12.5 +- 0.4 |

- **2 fs costs nothing that shows; 3 fs about 1% of the binding; 6 fs is too long.** The errors are nearly the same at
  both temperatures, so they mostly cancel in the heat capacity, whose noise (3%) hides what is left.
- The 0.5 fs row's scatter, 2 to 3 of its own error bars, says the bars are somewhat too small.

## What it comes to

| | solves for 20 ps | 8 waters at 1,240 s (`restart.md`), one machine |
|---|---|---|
| as planned: 32 beads, 0.5 fs | 1,280,000 | 50 years |
| one bead, 2 fs | 10,000 | 144 days |
| one bead, 3 fs | 6,700 | 96 days |

**But 20 ps is not enough for a heat capacity at 8 waters.** 200 ps at each of two temperatures 50 K apart gave it to
3%; 20 ps would give about 9%. The energy itself, and so the heat of vaporisation, would come to 0.04 kcal/mol (1%).
Runs can be shared among machines. Larger boxes need less time for the same error but dearer solves.

## With real electrons: three beads, not one (2026-12-24)

The stand-in's O-H bonds hardly feel their neighbours; real ones do. So the engine's own solver was run on every bead
of eight rings of a hydrogen-bonded pair of waters at 300 K (32 beads, and the same ring contracted: 328 solves on the
owner's PC, all converged, 51 s each; `beads/real/`). Off all 32 beads, kcal/mol a pair, for pairs bound by 4.18 on
average:

| electrons on | real electrons | with fixed charges in the cheap part too | the stand-in, same rings |
|---|---|---|---|
| 1 bead | **-0.120 +- 0.022 (2.9%)** | -0.132 +- 0.018 | +0.009 +- 0.018 |
| 3 beads | -0.031 +- 0.020 (0.7%) | -0.032 +- 0.014 | -0.002 +- 0.010 |
| 5 beads | -0.030 +- 0.009 (0.7%) | -0.032 +- 0.007 | +0.002 +- 0.004 |

- **One bead over-binds in all eight**, by 0.05 to 0.21. The stand-in could not have shown it.
- **Three take off three quarters of that. Five are no better on average**, only steadier (scatter 0.025 against
  0.056): the 0.03 left is in the ring's faster motions, which neither follows.
- The fixed charges do not help here.
- So 20 ps is 30,000 solves at 2 fs, some 40 times fewer than planned. One bead would do where 3% of the binding, much
  the same at every temperature, is acceptable; whether it is the same at every temperature is not measured (these
  are all 300 K), nor is what 0.7% a pair becomes in the liquid, where each water has several neighbours.
- Eight pairs, taken from the stand-in's liquid. The step length with real electrons is still unmeasured.

## Hot, one bead does (2026-12-25)

The same question at 600 K: eight snapshots (`overnight/hot-rings.txt`, `hot.py`), 288 solves on the owner's PC and 576
of the lone molecules in the cloud, all converged. The pairs are bound by 3.14 on average (one is a repelling pair, two
are nearly loose). Off all 32 beads, kcal/mol a pair:

| electrons on | 300 K (above) | 600 K |
|---|---|---|
| 1 bead | -0.120 +- 0.022 | **0.000 +- 0.022** |
| 3 beads | -0.031 +- 0.020 | -0.002 +- 0.014 |

- What one bead gets wrong at 300 K is gone at 600 K: **three beads cold, one bead hot.** Where between the two it
  changes is not measured.
- It is one snapshot's scatter (0.063 and 0.039) that sets those errors, so a bias under about 0.04 would not show.
