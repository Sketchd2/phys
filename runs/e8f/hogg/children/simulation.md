# What the simulation on the learned surface costs (2026-12-26)

**In short.** The simulation is the smaller part of the 8 hours. Some 600 ps in all, over 21 temperatures and densities of 27 waters, would give
the boiling point to about 1 K as far as sampling goes. On a small network taught by the large one that is an
**estimated 3 hours of the PC's processor as the test scripts stand (fluid 2.4, ice 0.6), or minutes on the card**. What limits the answer is how
well the surface matches the electrons: at the error it has now, 24 solves leave the boiling point uncertain by some 5 to 9 K, and
freezing by tens.

Everything timed here was timed on this container: 4 cores of a Xeon at 2.1 GHz, no card. **Nothing was run on the PC or on any card.** Scripts:
`../simulation/`.

## 1. What a step costs

The network of `cheaper.md` (32 channels, two layers, 5 A), taught here on 57 boxes and the clusters: 53 meV/A off the electrons on six boxes
kept back. 27 waters at 1 g/cm3, energy and forces, `speed.py`:

| network (channels, L, layers, reach) | us an atom, one core | Mflop an atom | MB moved an atom |
|---|---|---|---|
| 64, 1, 2, 5 A | 5,480 | 35.6 | 30.6 |
| **32, 1, 2, 5 A (the one in use)** | **2,700** | **19.5** | **16.2** |
| 16, 1, 2, 5 A | 1,570 | 11.7 | 9.1 |
| 8, 1, 2, 5 A | 870 | 7.8 | 5.5 |
| 32, 1, 2, 6 A | 4,190 | 26.6 | 23.6 |
| 32, 1, 2, 4 A | 1,600 | 13.0 | 9.6 |
| 32, 0, 2, 5 A | 1,110 | 10.6 | 7.2 |
| 32, 0, 1, 5 A | 550 | 5.3 | 3.6 |
| 16, 0, 1, 5 A | 300 | 3.6 | 2.3 |
| 8, 0, 2, 4 A | 200 | 2.5 | 1.5 |

Two networks were timed at once in this table. Four cores together: 950 us an atom at 81 atoms, 1,000 at 648, 1,320 at 2,592. **Batching gains nothing on
a processor.**

**A small network taught by the large one** (`student.py`): one pass over the neighbours, products that do not turn, two dense layers.
700 arrangements of the large network's own liquid (8 waters, 300 and 600 K); a minute to ask the teacher, about a minute to teach, one core.

| numbers in it | off its teacher, meV/A: 8 waters, 27 waters | energy scatter, 27 waters, meV an atom | Mflop an atom | us an atom, one core |
|---|---|---|---|---|
| 127,682 | 27, 29 | 0.58 | 0.391 | 84 |
| **51,298** | **29, 31** | **0.56** | **0.225** | **69** |
| 51,298, from 150 arrangements | 38, 40 | 0.63 | 0.225 | 80 |
| 8,530 | 31, 33 | 0.65 | 0.103 | 85 |
| 13,058, reach 4 A | 35, 37 | 0.86 | 0.092 | 50 |

- **87 times less arithmetic and 39 times less time**, for 31 meV/A. If the two errors are independent, 53 becomes 61.
- The times wander by a third with what else the machine was doing (the smallest is not really slower than the one above it); the Mflop do not.
- The 27 waters were never shown to it. Both tests are at 600 K and 0.8 g/cm3: **thin gas, 1000 K and ice are not tested**, and it was taught
  none of them.
- **It moves the water properly:** 27 waters, 600 K, two copies of 10 ps: -6.244 kcal/mol a water (-6.29, -6.20) where the teacher gives -6.288
  (27 waters) and -6.267 (8). Nothing broke.

**On the RTX 2060: estimates, none measured.** Published speeds were read in search results only (the papers themselves could not
be opened from here):

| how | basis | us an atom, large network |
|---|---|---|
| ordinary PyTorch | MACE-OFF23 small, 252 ms for 1,490 atoms on an A800 (PMC12377527, table 3) = 169. It moves 15.0 MB an atom by the same count, ours 16.2. The 2060 has a third of the arithmetic (6.45 against 19.5 Tflop/s) and a sixth of the memory speed (336 GB/s against about 2,000) | 500 to 1,100: **no better than four cores here** |
| kernels written for the card | TurboMACE, 547,000 atom-steps a second on an A100 (arXiv 2612.15932) = 1.8, for another substance and network; three to six times slower on the 2060 | 5 to 11 at best; 10 to 40 is safer for our own first code |
| **the small network**, own kernel | 0.225 Mflop at 5% of 6.45 Tflop/s | **about 1** |

## 2. How much simulation the goal needs

**The method.** Every property is a slope of one function, the free energy over the ideal gas's. A run gives two of its slopes: energy and
pressure. So one smooth function (a Gaussian process, its lengths set by the data's own likelihood) is fitted to all the runs, and is
nothing at no density, exactly. Thin gas is joined to liquid through the hot fluid at 1000 K, where nothing boils on the way. The second virial
coefficient ties down the gas. Density, energy, heat capacity and the boiling line at every pressure are read off it. No run at the
boiling point, no line to follow step by step, no box with both phases in it.

**How many states** (`states.py`, `share.py`). Asked of the published equation of water (IAPWS-95), used **only as a test object with known answers**.
It boils at 373.1 K; the last two columns use the noise measured below:

| states | boiling point off, no noise | boiling, 600 ps in all | free energy at 273 K, 600 ps in all, as an error in freezing |
|---|---|---|---|
| 10 | 3.7 K | 8.8 K | not usable |
| 13 | 0.1 | 1.1 | 21 K |
| 15 | 0.2 | 1.3 | 32 |
| 18 | 0.5 | 1.2 | 19 |
| **21** (6 at 1000 K, 3 at 720, 3 each at 550, 420, 330, 260) | **0.0** | **0.7** | **4** |

With 2,000 ps, 21 states give 0.4 K and 3 K. Sharing the time by where it helps most, in place of equally, gives 0.5 K and 3 K at 600 ps. At 21 states
without noise the density is right to 0.04% and the heat capacity to 0.1 cal/mol/K. With the placeholder noise used before it was measured,
30 ps a state left the heat capacity uncertain by 0.6 cal/mol/K (3%) and the density by 0.4%.

**What a picosecond leaves** (`noise.py`, 21 runs of 40 ps, 27 waters of the stand-in, classical nuclei): 0.08 to 0.22 kcal/mol a water, and 25 bar (thin) to
1,600 bar (1000 K, squeezed); at 260 to 420 K, 500 to 1,500. The network's own liquid may remember for longer: not measured.

**The whole course, done** (`course.py`, `read_course.py`): 21 states of the stand-in, 840 ps. **It boils at 265.9 +- 0.3 K** at 1 atm and 326.7 +- 0.6 at 10 bar.
First halves of the runs 266.3, second 265.7. This shows that the method repeats itself, not that it is right: there is no other answer for
the stand-in to hold it against. Foretelling each state from the others works inside the range (a few hundredths of a kcal/mol)
and **fails at its corner**: 1000 K and 1.05 g/cm3 is missed by 4,000 bar of 27,500. So the states must enclose the range that is wanted.

**The rest of the choices**
- **Box:** 27 waters (`faster.md`). The noise for the same atoms times steps does not depend on it, so a larger box costs only the time to settle.
- **Beads for the network:** three below about 450 K, one above (`beads.md`: measured at 300 and 600 K only; the change-over is a guess). The molecule's own
  energy runs on all of them, 9,600/T, every 0.5 fs, and the network every 2 fs.
- **Negative pressure** is the same function read a little further. Nothing more to run, if the owner wants the stretched liquid.
- **Following the boiling line (Gibbs-Duhem)** and **reweighting to neighbours** are not needed: the one function does both. Direct coexistence was not
  tried: it needs hundreds of molecules, and only gives one temperature at a time.

### Freezing
Proposed: no interface. The crystal's free energy follows exactly from its own vibrations in the harmonic limit; the step to the real crystal is one
integral; runs at a few temperatures carry it up to melting; and freezing is where it meets the liquid's, which section 2's function already gives.

*Measured* (`ice.py`): cubic ice, 8 waters, 0.93 g/cm3, one order of the hydrogens, on the large network, classical nuclei, 5 ps each. The crystal holds:
its softest vibration is 63 /cm, none is unstable, and the oxygens stay within about 0.25 A of their places up to 270 K for those 5 ps.

| at 150 K, share of the real crystal | 0 | 0.25 | 0.5 | 0.75 | 1 (two runs) |
|---|---|---|---|---|---|
| real less harmonic, kcal/mol a water | +0.142 +- 0.015 | +0.038 +- 0.007 | -0.028 +- 0.007 | -0.106 +- 0.015 | -0.292 +- 0.046, -0.245 +- 0.024 |

**The step comes to -0.037 +- 0.006 kcal/mol**, smooth and small. The energy over the still crystal at 200 K is 1.79 +- 0.03 and at 270 K 2.62 +- 0.05, against 1.71 and 2.31 harmonic: the last
stretch to melting has to be run, not assumed. Carried to 273 K these errors make about 0.02 kcal/mol, or 4 K. Nine runs of 5 ps with 64 waters (eight times the
atoms) should leave about 0.007, or 1.3 K; shared among a few orders of the hydrogens. **No freezing point was computed**: the liquid's function was
not run on this network. The liquid's own share (4 K at 600 ps) and the electrons' correction are the larger errors.

## 3. What the electrons' own energies must still correct

`correct.py`. One network stands for the surface, another for the electrons, both moved with quantum nuclei; the difference D is over the whole box.

| surface, "electrons" | state | arrangements | scatter of D, s |
|---|---|---|---|
| two networks, same boxes, two seeds | 600 K, 8 waters | 400 | 0.50 kcal/mol = 0.42 kT |
| the same | 600 K, 27 waters | 100 | 0.85 = 0.71 kT |
| the same | 300 K, 8 waters | 180 | 0.41 = 0.68 kT |
| a poorer one (24 boxes), the first | 600 K, 8 waters | 400 | 0.98 = 0.82 kT |

- **The estimate is sound:** from the surface's arrangements alone, mean less half the variance gives 0.66 +- 0.02 kT where both ends together (Bennett) give 0.70;
  for the first pair -0.18 and -0.19.
- **Correct on 8 waters, not 27.** The scatter grows as the root of the box, and D a water agrees: -0.014 and -0.005 kcal/mol, with errors near 0.003. A 27-water solve costs ten
  times an 8-water one (8,100 s against 825) and tells 3.4 times as much, so 8 are three times better value. This holds for two networks of the same
  reach; **what the electrons do beyond that reach would not show here**.
- D forgets itself in 0.1 to 0.2 ps, so arrangements for the solves are free.

**Solves against s.** The error is kT sqrt(s^2/n + s^4/2n) a box; drawing n at random from the arrangements, with D stretched to each s, gives the same to a few per cent (24 solves: 0.24, 0.72, 1.5,
2.5 kT for s = 1, 2, 3, 4). The mean alone is off by s^2/2, which is 8 kT at s = 4; the exponential average is still 3 kT off there with 24.
8 waters; boiling at 373 K (0.026 kcal/mol a water is 1 K), freezing with half the solves on ice (0.0053 is 1 K):

| s, kT | boiling: 24 solves leave | solves for 2 K | for 1 K | freezing: 24 solves leave | solves for 5 K |
|---|---|---|---|---|---|
| 0.5 | 0.4 K | 1 | 4 | 2.8 K | 7 |
| 1 | 0.9 | 5 | 19 | 6.4 | 40 |
| 2 | 2.5 | 38 | 153 | 18 | 320 |
| 3 | 5.1 | 157 | 629 | 37 | 1,300 |
| 4 | 8.7 | 458 | 1,830 | 63 | 3,800 |

**Which s is ours? Not the networks' 0.4 to 0.8.** They learned from the same boxes and share their mistakes. Against the electrons, on the six boxes kept back,
the surface is off by -1.3, +3.4, +0.6, +0.8, -1.0 and +3.3 kcal/mol a box: 2.1 rms, which is **2.8 kT at 373 K and 3.9 at 273 K**, and the second network is wrong in the same direction on all
six. Those boxes are at six different states, so part of it may be a smooth drift and not scatter. The number that matters, the scatter at one state on the
surface's own arrangements, needs real solves.

Two consequences:
- **At s of 3, halving the scatter is worth ten times the solves.** A better surface pays more than more corrections.
- Every correcting solve also teaches, so the solves should be put back into the surface and the correction taken again.

## 4. A schedule

The PC is taken as 2.5 times slower than this container (the brief says 2 to 3).

| part | work | here | PC |
|---|---|---|---|
| 24 electron solves of 8 waters | 825 s each at today's cost | | **5.5 h** |
| teach the large network | about 14 min on two cores, measured | 7 min on 4 | 20 min |
| its liquid, and the small network | 700 labels 1 min, teaching 1 to 2 min; three rounds | 10 min | 25 min |
| fluid, 21 states, 630 ps | 315,000 steps x 81 atoms x 1.86 beads = 47 million atom-beads; 530 us an atom and step, of which network 130, charges' long range 190, own energy on every bead 120, moving the beads some 90 | 3.8 core-hours, 1 h | **2.4 h**, or minutes on the card (estimate) |
| ice, 64 waters, 45 ps in nine runs | 22,500 steps x 192 atoms, three beads for the network: 830 us an atom and step | 1.0 core-hour, 15 min | 0.6 h |
| **all of it** | | | **about 9.2 h with everything on the processor** |
| gas, fit, reading off | second virial from pairs on the surface | minutes | minutes |

**So on the processor it does not fit** beside 24 solves at today's cost, and with the fluid on the card, or the solves twice as fast, it does.
The table's fluid is priced as the test scripts run, less their slow list of pairs. **The charges' long range now costs more than the network**, and nobody has tried to make it cheaper.

What has to be true for 8 hours:
1. The fluid and ice run on the card or the charges' sum is made several times cheaper; or the other sessions bring a solve well under 825 s.
2. The surface's scatter s is about 1 to 2 kT by the end, with **the same 24 solves serving to teach and to correct**. At today's 3 to 4, the time fits and the answer is 5 to 9 K
   uncertain in boiling and useless for freezing.
3. The small network holds over thin gas, 1000 K and ice once taught them.
4. Three beads are enough at 260 K.

**The cheapest next measurement:** 12 solves of 8 waters at one state (373 K, near its own density) on arrangements the surface chose. 2.8 hours on the
PC, and it gives the s everything above hangs on.

## 5. How the engine would run it (nothing built)

| | for | against |
|---|---|---|
| **A. The small network in the engine's own Rust, and one WGSL shader** | sums, products, one smooth function; no dependency; same numbers on both; serves any elements | the large network and its teaching stay outside, in Python |
| B. The large network in Rust and WGSL | one network, no student | its tensor products are a project; 87 times the arithmetic |
| C. A Python program beside the engine, which only stores the results | works today | a user needs Python; the derivation is not the engine's |
| D. Teaching in the engine as well | everything derived by the engine | the gradient of a gradient by hand, for one small network |

I recommend A, with C for the teaching until D is wanted. In every case what the engine *stores* is section 2's function, not the network.

## For the owner

- **How exact must boiling and freezing be?** It decides the number of solves more than anything else here. Freezing to 5 K costs eight times what boiling to 2 K does at the same s.
- **Is a small network taught by the large one acceptable** as what moves the water, given that the electrons correct the end either way?
- **A, B, C or D** above.
- **Which crystal?** Ice's structure was given to these runs by hand. For the next substance something has to find it, and nothing planned does.
- **The disorder of ice's hydrogens** is worth R ln 1.5 = 0.81 cal/mol/K, some 40 K in the freezing point. It can be counted from the crystal by a rule for any
  substance, but the rule has to be chosen.
- The stretched liquid at negative pressure (still open in `GOAL.md`).

## What went wrong, and what is not done

- The stand-in's ice does not hold (oxygens 0.45 A away after 1.5 ps at 100 K), so freezing could not be carried through on it as boiling was.
- Direct coexistence and interface pinning: reasoned about, not tried. The gas's third virial coefficient: not needed below about 10 bar, not measured.
- Above 1000 K: outside this task.
- Ice was run with classical nuclei, 8 waters, and for 5 ps. The quantum crystal's free energy comes from the same vibrations by another formula; not tested.
- A corner of the range (1000 K, over 1 g/cm3) is far above 1,000 bar and could be left out; the states were not chosen again for that.
- The errors in "boiling, 600 ps" take the smoothness of the test object as known.

Sources, by search result only: [MACE-OFF23 timings](https://pmc.ncbi.nlm.nih.gov/articles/PMC12377527/table/T3), [TurboMACE](https://arxiv.org/pdf/2612.15932), [RTX 2060](https://www.techspot.com/specs/gpu/188332-nvidia-geforce-rtx-2060-6gb.html). The A100's and A800's own figures are from memory.
