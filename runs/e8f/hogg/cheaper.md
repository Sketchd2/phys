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
