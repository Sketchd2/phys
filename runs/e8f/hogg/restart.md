# Starting each solve from the last step's answer (2026-12-24)

The direct route of Hogg Method 1: the electrons solved at every step, no surface. How much does a solve shorten when
the nuclei have moved only one step? `examples/restart.rs`, PBE, cut 0.1, every function. The path is 0.5 fs steps of
a 300 K liquid (moves of up to 0.045 bohr).

Two waters, to 1e-9, iterations a step after the first two:

| start | iterations |
|---|---|
| the free atoms' densities (as now) | 9 to 10 |
| the last step's orbitals | 7 to 8 |
| **the last two steps' continued to this one** (Kolafa's predictor) | **6 to 7** |
| three or four steps' | 6 to 7 |

Tolerance, with that start (against 1e-9):

| tolerance | iterations | energy off (Ha) | largest force off (Ha/bohr) |
|---|---|---|---|
| 1e-7 | 5 to 6 | 2e-9 | 1e-5 |
| 1e-5 | 3 to 4 | up to 1e-5 | up to 8e-4: not usable |

**Eight waters**, 1e-7, 4 cores, seconds:

| step | iterations | set-up | iterating | forces | all |
|---|---|---|---|---|---|
| 0, from the atoms | 10 | 119 | 945 | 457 | 1,521 |
| 1, from the last | 7 | 149 | 800 | 536 | 1,485 |
| 2, from the last two | 7 | 137 | 761 | 598 | 1,496 |

- **It saves 3 iterations of 10.** The machine ran slower during steps 1 and 2 (110 s an iteration against 94), which
  hid it; at step 0's speeds a step is about 1,240 s, 1.2x.
- Set-up and forces, 40% of a step, do not shorten at all.
- Step 1's second and third iterations go the wrong way (commutator 9e-3, 1.1e-2, 1.9e-2, 4.6e-4): the solver's
  extrapolation is misled by its first two points. One or two more iterations might come off there; not tried.
- The energy's change along the path agrees with the forces: -1.2615e-3 against -1.259e-3 and -2.223e-3 against
  -2.218e-3 Ha.

**What it means for a run.** 20 ps at 32 beads is about 1.3 million solves: at 1,240 s, 50 years on one machine for 8
waters. The restart is worth having and does not change that. What would is asking for far fewer solves.

## Fewer solves, each still exact (a proposal, not measured)

Two published devices do that without a learned surface having to be right. Both split the forces into a cheap part
and what is left, and solve the electrons only for what is left:

- **Fewer beads for the electrons.** Hydrogen's 32 beads are needed for its stiff bond, which the lone molecule's own
  energy already describes (0.015 kcal/mol). What the neighbours add varies little from bead to bead, and can be
  solved on one to a few.
- **Longer steps for the electrons.** The bonds step at 0.5 fs on the cheap part; the electrons are solved every 2 fs
  or so.

One bead and 2 fs together would be about 10,000 solves for 20 ps instead of 1.3 million, some 140 machine-days at
8 waters, and separate runs share it out. The solves correct the cheap part, so an imperfect one costs steps rather
than accuracy. The step length and bead count this system allows, and 64 waters, are unmeasured.
