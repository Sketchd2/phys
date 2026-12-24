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

## What the stand-in cannot say

Its O-H bonds hardly feel their neighbours. Real ones soften when hydrogen-bonded, which the lone molecule's energy does
not know, so the real remainder may vary more from bead to bead and need three beads or five. That is measurable:
the engine's solver on every bead of a few rings of two waters, about 75 s a solve, against the same rings contracted.
Longer steps with real solves also lengthen the restart (moves four times as large). Neither is measured.
