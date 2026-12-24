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
  the third) give it. Pair solves take a minute.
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

## 5. Size: small boxes for the electrons, large ones for the cheap surface

What the electrons add to the cheap part is short-ranged once both carry the same charges, so it should settle in a
smaller box than the liquid does. Solve 8 to 27 molecules; take the step to a large N from the cheap surface at both
sizes. N is then found by running the cheap one larger until nothing moves. Not measured.

## 6. The graphics card, in single precision after all

Single precision failed before because the whole field was built in it. Between iterations only a small *change* in the
density has to be built, and a relative 1e-6 of a change of 1e-3 is 1e-9. The first field in double on the processor,
the changes in single on the card, which there is some 30 times its double speed. Not measured; it touches the iterations
only.

## Not worth it

- Solving the electrons only approximately each step and carrying the density along (extended-Lagrangian dynamics):
  made for 0.5 fs steps, at odds with 2 fs ones.
