# Matching any molecule without being told the answer (30 December 2026)

**Where it stands (1 January 2027):** stage 1 is counted (below). The owner said yes to the 100 hours of longer runs, after the young star. December begins them, from Wednesday 6 January, noon AEST: first the new rule, written and pushed; then two `top4` pairs, to see that trimming is quiet and memory suffices; then shares on the helpers' machines. Not decided: `exact-solver.md`, `crease.md`. Stages 2 and 3 wait.

**Next step (31 December):** the owner said yes to stages 1 to 3, to the list of section 1, to 3 K across compounds as the goal, and named **methanol** as the blind substance (nothing measured or published of it is looked up from now on). Stage 1 runs:
`blind/stage1/turn.sh N`, N = 1 to 6, 502 jobs of `blind/stage1/shares`; its counting is fixed beforehand in `blind/stage1/RULE.md`. When every job has its results: write and run `count.py` by that rule, report, then ice (stage 2), then methanol's rule, settings and seeds pushed before anything of it is run.

## In short

**What was asked.** What it takes to match any molecule without being told the right answer: no measured number, and no choosing a functional because it lands where it should.

**The answer.** Not by choosing or mixing functionals. By *working out* how strongly the molecules hold, with methods that have no adjustable constant and whose steps can be watched as they settle, and using a functional only to move the molecules about.

**The trial.** For water and ammonia the engine worked out such a reference for 78 pairs, 28 near threes and 16 farther ones, and I pushed what it chose and foretold before holding it against the measured boiling points.

| boiling at 1 atm, K | the seven functionals by themselves | foretold blind | measured | after finding what was left out (not blind) |
|---|---|---|---|---|
| water | 366 to 499 | **394.8** | 373.1 | 382.6 |
| ammonia | 250 to 395 | **250.9** | 239.8 | 245.5 |

- **It did not pass.** 22 K and 11 K too high, where it said its error was 6 at the best. The aim is one degree.
- **It did do what no functional could:** from seven that disagree by 130 K, six came to one place once corrected, scattered by 5 K (water) and 7 K (ammonia). (The seventh, PBE with the first kernel, is left out of that mean by the script, as it is the farthest off by far.) It threw out three functionals and could not choose between the rest.
- **Why it missed is mostly found, for water.** The liquid stretches each molecule a little, that costs energy, and *all seven functionals have that cost too small by the same amount* (12 K for water, perhaps 5 for ammonia). My count was of what is between molecules and left it out. As the functionals agree with each other on it, no comparison of them could ever have shown it.
- What is left is 10 K and 6 K, with one part known to be missing (three molecules' dispersion, up to 6 and 8 K, most likely in the right direction) and a draw of groups too small for better than 6.

**What I recommend.** Build that ledger properly, in four parts (the molecule itself, twos, what many do together, dispersion of threes), first for water and ammonia (about 4 days of a four-core machine, or 17 hours of six; most of it reasoned and not yet timed), then for a crystal, as the liquid alone cannot tell which functional freezes water right, and then **a trial on a substance nobody has looked up**, which decides. A first goal of
3 K of boiling with an honest error is what I would set; nothing here has shown yet that it can be reached, and one degree is at the edge. **It does not reach metals**, which need a road of their own.

**What is the owner's:** five decisions at the end of section 6, each with my recommendation; the first is the list in section 1 of what counts as outside influence.

## Stage 1 counted, twice (1 January 2027)

Boiling point foretold at one atmosphere. The measured ones are used here for judging and nowhere else.

| | water | ammonia | blind? |
|---|---|---|---|
| first count, as it came out (`stage1/count-*.txt`) | 389.5 +- 13.2 K | 272.7 +- 23.2 K | yes |
| **second, by the mended rule** (`count2-*.txt`) | **358.8 +- 16.7 K** | **235.4 +- 18.8 K** | the mend was written before it was counted, but after the first had been seen to be too high |
| with two cheap halves that were missing (`count3-*.txt`) | 363.7 +- 16.9 K | 244.6 +- 19.2 K | no: run after the second had been held against the measured |
| measured | 373.1 | 239.8 | |

**What it says.** The second lies 14 K too low for water and 4 K too low for ammonia, both within the error it states of itself; the first missed by 16 and 33, both
outside. The goal is 3 K and the error to match, and this is **five times short of it**. Before the count I had reckoned 365 and 246. That two cheap solves of
some eight minutes each moved ammonia by 9 K shows how thin the far threes are.

**What each part of the error costs, and what would bring the whole to 3 K** (every part then has to come to some 1.3 K). Hours are of a machine with four cores, reckoned from what stage 1 took and not tried.

| part | water | ammonia | what it takes | hours |
|---|---|---|---|---|
| groups drawn, and the simulations | 4.7 K | 3.6 K | some ten times the groups for the functionals, the two basis steps with them | 300 |
| coupled clusters' mean | 3.1 | 3.3 | six times the groups | 115 |
| trimmed clusters against whole ones | 9.7 | 10.7 | every near pair whole (24), ten more far and ten more near threes whole (40) | 65 |
| too few functions in the coupled clusters | 8.9 | 7.6 | the larger functions' change taken off as a correction and not only counted as an error, on every pair | 10; what is left, perhaps 3 K, wants a larger basis still: some 25 more to 1 or 2 K, `crease.md` |
| MP2 of the pairs carried past its largest functions: **left out of both counts**, put in later | 1.2 | 0.8 | with the row above, `crease.md` | |
| past CCSD(T): **a guess**, a third of the triples | 8.6 | 11.4 | **a program this project does not have** (triples in full, and quadruples), on a few small pairs | its method, days and hours: `exact-solver.md` |
| the molecule by itself | 0.8 | 5.4 | ammonia's own shape in a larger basis | a few |

**For the owner:** some 500 hours, which is six machines for three and a half days, would bring water to some 9 K and ammonia to 12 and no nearer: the fifth row alone is most of that. The
cheapest next step is rows 3 and 4 (75 hours: from 17 and 19 K to some 11 and 14). To say 3 K honestly the fifth row has to be measured and not guessed. Nothing of this is begun; it waits, with stages 2 and 3, for their word.

## The rule, written down before any energy of it was seen

Whoever wrote this had read `cheaper.md` and so knew which functional lands where on both boiling points. So the trial is blind by its
rule and not by its author: the groups were drawn by a seed (`blind/groups.py`), and the rule has no place for a judgement.

1. **What is asked.** For each liquid, the energy a molecule by which a functional holds pairs and threes more than the reference, over
   molecules as they lie in the runs' own boxes near the liquid at 1 atm by *our own* boiling points (water `l12 l13 l18 l19`, ammonia
   `l07 l08 l12 l13`): `D = sum over shells of (pairs a molecule) x (mean of functional less reference) + the same of threes`. Its error is the draw's.
2. **The reference.** Hartree-Fock + MP2, carried towards all functions by the known fall of its error with angular momentum, plus what
   CCSD(T) changes in a smaller set. No constant from anything measured.
3. **The choice of one.** For each liquid by itself: the functional with the smallest `|D|`. All whose `|D|` is within the error of it
   are said to be tied.
4. **The mixture.** Of every two functionals, the shares that make `D` nothing for this liquid; of those the pair whose errors, group by group, scatter least.
5. **What it foretells.** Each functional's boiling point moved by its `D` over the entropy of boiling that the run itself found.
   All the functionals so corrected must give one boiling point: how far they scatter is the system's own word on itself.
6. **A check with a known answer.** Between two functionals the pairs and threes must give the difference that the whole boxes gave.
   Where they do not, pairs and threes are not enough and the choice is not to be believed.

## 1. What is outside influence: a list to agree with or change

| | taken as | why |
|---|---|---|
| **a measured property of the substance**, or of any other, used to choose, weigh or tune | **out** | it is the answer |
| **published benchmark energies** (S22, S66, CCSD(T) tables) used the same way | **out** | not measured, but somebody else's answers. For judging our own programs only, and named each time |
| **functionals with constants fitted to molecules**: optB88-vdW and optB86b-vdW (fitted by their authors to the binding of 22 pairs of molecules, a water and an ammonia pair among them) | **out** as a choice; may be asked for comparison | the fit is outside influence once removed |
| functionals with a constant from **atoms**: vdW-DF1 (one constant of revPBE's exchange, fitted to atoms' exchange energies), vdW-DF2 (rPW86, refitted to a form for exchange) | **the owner's to say**; harmless here | the constants are of exact exchange, which can be worked out and is not measured. In this design the functional is only what is corrected, so its birth hardly matters |
| functionals from **exact conditions**: PBE exchange with the first kernel, vdW-DF-cx, rev-vdW-DF2 (one constant from the gradient expansion, one from an older exchange's limit) | **in** | nothing of a molecule is in them. rev-vdW-DF2's *selection* because it does well for both our liquids would be outside influence |
| **the uniform electron gas** by quantum Monte Carlo, inside every functional | **in** | worked out, not measured |
| **ladders that approach the exact answer**: Hartree-Fock, MP2, coupled clusters; random phase; quantum Monte Carlo | **in** | no constant. *Which rung* must be picked by how the rungs settle, not by where they land |
| scaled forms of these (spin-scaled MP2 and the like) | **out** | the scales are fitted |
| nuclear masses, sizes and charges, Planck's constant, the electron's mass, the speed of light | **in**, accepted already | they are not of the substance. (Hartree-Fock and the rest need only the first three) |
| tolerances, function sets, sampling | **in, if set by the engine's own convergence** | the hand-set widest exponents used today are a stand-in, and say so |

**One more, and it is the subtle one:** a person who knows the measured value and stops refining when the number comes near it. The guard is order of work:
the rule and the tolerance are written and committed first, and the comparison comes last. The engine can enforce that; this trial did it by hand.

## 2. What it could judge itself by

| judge | needs | how it fails, and would it know | published | reaches |
|---|---|---|---|---|
| **A better theory on small pieces** of the same substance (pairs, threes, a few fours), the cheap one corrected towards it | coupled clusters for pairs (built today), a wide function set | pieces too few: *seen*, as pairs and threes must add up to what whole boxes say between two functionals. Function set too small: *seen* as it grows. The better theory itself wrong: seen only by the next rung | liquid water by CCSD(T) corrections on clusters agrees with experiment in structure, movement and density [a, b]; MB-pol, built of pairs and threes by CCSD(T), has 1.004 g/cm3 and 10.9 kcal/mol for 0.997 and 10.52, nuclei classical [c] | pairs, liquids, molecular crystals, mixtures, ions; bonds one molecule at a time; **not metals** |
| **Convergence along a ladder** (MP2, CCSD, CCSD(T)) | the same | a ladder can seem settled and not be: large flat molecules, where CCSD(T) and quantum Monte Carlo part by up to 8 kcal/mol [d] | crystals: a CCSD(T)-based sum 3.1 kJ/mol mean error [e], MP2 7.5 [f] | where electrons are not shared by many atoms; metals not |
| **Independent roads agreeing** (random phase or Monte Carlo against coupled clusters) | a second full method | both wrong alike; otherwise the gap *is* an honest error | random phase with corrections 3.7 to 5.4% on crystals, 13.7% bare, always too weak [g] | all, metals too |
| **Exact conditions** | nothing | satisfied by functionals that differ by 100 K here; tells nothing of the size of the error | all our "in" functionals pass, and water boils from 391 to 499 K by them | all, but blunt |
| **The spread of functionals** | nothing; we have it | they can all be wrong one way: for ammonia the seven boil from 250 to 395 K. No bound | | all; a warning light only |

Sources, read as search extracts only (the sites themselves are closed to this machine): a arXiv:2211.16619; b JCTC 21, 11710 (2025), arXiv:2508.13391; c arXiv:1609.02884 and its tables; d arXiv:2009.08927, 2412.16405;
e PMC12159999 (2025); f arXiv:2307.14514; g arXiv:1606.06868. **None was found that carries this to a boiling point within a degree, and none for liquid ammonia at all.**

## 3. How near it has to be

Boiling moves by the hold of a molecule over the entropy of boiling. By the engine's own runs that is **0.026 kcal/mol a kelvin for water and 0.022 for ammonia**; freezing is
some 0.005 (water, `cheaper.md`), as only the *difference* between liquid and ice counts and melting takes little entropy.

| road | what it leaves out, kcal/mol a molecule | kelvin of boiling, about | from |
|---|---|---|---|
| any one functional | up to 3 | 100 | measured here, against one another |
| MP2 for pairs, top3 functions, extrapolated | 0.1 (water), 0.45 (ammonia) of coupled clusters' change; 0.1 of functions | 4 to 20 | measured here |
| with CCSD(T) on pairs, and the fourth rung | what lies past CCSD(T): not known here; a few hundredths by what is published of small pairs (memory) | 1 to 2 | |
| three molecules' dispersion, if left out | up to 0.15 (water), 0.19 (ammonia) | 6 to 8 | an undamped estimate, `triple.py`; two constants from memory |
| what many do together, by Hartree-Fock instead of MP2 | 0.04 +- 0.05, -0.01 +- 0.05 (near threes only) | 2 | measured here |
| the draw: 39 pairs and 20 threes | see section 5 | 5 to 15 | measured here; falls as one over the root of the number, faster if fitted (`smooth.py`) |

**So a degree of boiling is at the edge of what this ladder can honestly give, and a degree of freezing is not in reach of it by adding up energies**: that asks 0.005 of a hold of 10 to 14.
What helps is that much is the same in liquid and ice and falls out of the difference; how much has not been measured. Two or three degrees of boiling, *with an error the engine states itself*, is what I would set as the first goal; the trial has not shown it.

## 4. What it costs, and what is missing

Measured on four cores, no card, every part of a group among the whole group's functions:

| | water | ammonia |
|---|---|---|
| a pair: MP2 with top2, top3, top4 | 29, 59, 340 s | 49, 104, 616 s |
| a pair by all seven functionals | 46 s | 67 s |
| a pair by CCSD(T), top2 | 480 s | 1,270 s |
| a three: MP2 top2; functionals | 226; 188 s | 408; 348 s |
| the molecule itself: 64 shapes by the functionals and MP2, 20 by CCSD(T) | 0.7 h | 1.6 h |

CCSD(T) grows as the sixth to seventh power of the size, so a three of waters would take about two hours (reckoned, not run). Two hundred pairs, a third of them by CCSD(T), and two hundred threes by MP2
come to **some 20 hours a substance of water's size on this machine, and near twice that for ammonia**. The goal is eight for everything, so this has to become some ten times faster.

| missing | what is there | size of the work |
|---|---|---|
| **exact exchange in a box** (Hartree-Fock of a repeated box) | Hartree-Fock of a molecule or a group, density fitted; the boxes' own Coulomb and grids | the largest: exchange reaches far in a repeated box and wants a cut or a screened form that is shown to converge. Weeks of a person; first try groups carved from boxes, which needs nothing new |
| **coupled clusters fast enough** | a plain CCSD(T), right to 2e-7 hartree (today, 363 lines) | the four-empty-orbital integrals are made anew each turn and the parts of a pair are done one after another; a card, single precision for the triples and orbitals trimmed to the pair are the known ways. Not tried here |
| a **set of functions that widens by itself** | top2 to top4, grown by the engine from each element, but the widest functions were set by hand | a rule for them: small, needs care |
| **three molecules' dispersion** | MP2 has none; CCSD(T) of a three has it | no new code, only time: some tens of threes |
| forces by any of it | none | not needed if the correction is asked of finished boxes, as is done between functionals now |
| MP2 in a box | none | large, and not needed if beyond Hartree-Fock everything is pairs |
| random phase | none | large, but the only one of these that reaches metals. Its own error is bigger than a degree by far |

## 5. The trial

### The choice, written down and pushed before it is held against anything measured (30 December 2026, 21:30 UTC)

By the rule at the top, carried out by `blind/choose.py`; its whole output is `blind/choice-water.txt` and `blind/choice-ammonia.txt`.

| | water | ammonia |
|---|---|---|
| **chosen alone** | **vdW-DF-cx**, off by -0.03 +- 0.35 kcal/mol a molecule | **vdW-DF-cx**, off by -0.26 +- 0.36 |
| tied with it | vdW-DF2, rev-vdW-DF2 | rev-vdW-DF2, vdW-DF1, vdW-DF2 |
| **the mixture** | **0.78 rev-vdW-DF2 + 0.22 optB88-vdW** | the same, **0.78 and 0.22** |
| the mixture without the two fitted to molecules (section 1) | 0.91 rev-vdW-DF2 + 0.09 PBE-vdW-DF1 | the same, 0.91 and 0.09 |
| **boiling at 1 atm it foretells** | **394.8 K**, the six scatter by 4.6 | **250.9 K**, the six scatter by 7.4 |
| the check with a known answer (rule 6) | holds: worst 0.36 out where the draw errs by 0.37; none past 1.4 of its errors | holds: worst 0.26 out where the draw errs by 0.20; none past 1.4 |

**What the system says of its own error, also before the comparison.** The scatter of the six is too kind, as all of them share one reference and one draw of groups. The best known `D` is good to 0.14 to 0.16 kcal/mol, so the
boiling points are no better than **+- 6 K**, and by the poorer ones 14. Two things are left out on purpose and known: the dispersion of three molecules (at the most 6 K for water and 8 for ammonia; between molecules packed on all sides it mostly pushes
apart, so it would *lower* both) and whatever lies past CCSD(T).

**Which one to pick is not settled by this trial.** Three or four functionals are tied; it can throw out PBE-vdW-DF1, optB88-vdW and optB86b-vdW and no more. That the energy of *each* corrected functional comes to about one place is the stronger outcome: before the correction the six lay over 62 K (water) and 49 K (ammonia), after it over 12 and 19.

### Held against what is measured, after the commit above (`227c9662`)

| boiling at 1 atm, K | foretold, blind | the engine's own word on its error | measured | out by |
|---|---|---|---|---|
| water | 394.8 | 6 at the best | 373.1 | **+22** (0.56 kcal/mol a molecule too strong) |
| ammonia | 250.9 | 6 at the best | 239.8 | **+11** (0.25) |

**It did not come out within a degree, and water missed by more than the error it stated.** That is the finding, and what follows does not change it: a system that states 6 and is 22 out has left something out that it did not know of.

### Why it missed: the molecule itself was not in the ledger

**Found after the comparison and because of it, so none of this is blind.** No measured number is used in it, and it is an omission of physics and not a dial: the ledger counted what is *between* molecules. But a molecule in a liquid is stretched and bent by its neighbours (water's bond is 0.018 bohr longer than in the gas in the
runs' own boxes, ammonia's too), that costs energy, and a functional can have that cost wrong. Rule 6 could not see it, as the known answer was also of what is between molecules.

A molecule's shapes in the liquid and in the gas, both with the nuclei's own quantum motion and drawn through the ring as the runs do (`lone.py`), 64 of each substance solved by the seven functionals and by MP2 with top2 to top4, and 20 by CCSD(T) (`lone_count.py`):

| liquid less gas, one molecule, kcal/mol | the seven functionals | the reference | all seven hold the liquid too strongly by |
|---|---|---|---|
| water | 0.36 to 0.39 | 0.69 | **0.31 +- 0.02** |
| ammonia | 0.18 to 0.23 | 0.32 | **0.12 +- 0.11** |

**All seven make a molecule too cheap to stretch, by the same amount, and agree with each other on it to a few hundredths.** Comparing functionals, which is all that was done before today, can never show such an error. For water it is sure; the step from the third to the fourth set of functions still moved it by 0.04 to 0.1. For ammonia, with 96 liquid molecules to count over and not 7,680, it is one error of the draw and no more. (From memory: that functionals of this kind make a bond too cheap to stretch is known in print for water.)

| boiling at 1 atm, K (`after.py`) | blind | with the molecule itself | measured |
|---|---|---|---|
| water | 394.8 | **382.6** | 373.1 |
| ammonia | 250.9 | **245.5** | 239.8 |

What is left is 10 K for water and 6 for ammonia, with an error of the draw of 6 at the best, and three molecules' dispersion still out, which would lower them by up to 6 and 8. **Ammonia now agrees with what is measured within what the ledger knows of its own error; water is outside the best of that (6 K) and inside it only with the missing dispersion counted. The error itself is still far from a degree.** Agreement that comes after
looking is worth less than agreement before it; stage 3 below is there for that.

### What the trial can be blamed for

- Its author had read which functional lands where. The rule and the seed were pushed before any energy was seen; the choice before the comparison.
- The farther threes (`t2`) were added after rule 6 had failed without them, and before anything was held against a measured number. With them it holds.
- The rule lists optB88-vdW and optB86b-vdW among what may be mixed, while section 1 puts them out. Both mixtures are given.
- Half of the near threes drawn were solved (12 of 24, and 2 of 8 closed ones), 6 and 2 pairs of the first two shells by CCSD(T).
- The correction is put on boxes that vdW-DF2 moved, once, and not on boxes the better surface would have made.
- The quick part of the nuclei's motion is not in the molecule's term: only the slow waves the runs draw.

### Could it have told apart the two that freeze 120 K apart?

rev-vdW-DF2 and vdW-DF2 boil at 393 and 392 K in the runs and freeze at 349 and 227 (`cheaper.md`, 31 December). **No.** In the liquid the trial puts them 0.01 +- 0.18 apart for water (the whole boxes say 0.25): alike, which is right, and says nothing of ice. The runs
have rev-vdW-DF2 holding ice 1.5 kcal/mol harder and the liquid 0.7. A gap of that size in a crystal is several times what a draw of this size errs by, so the same ledger over *ice's* pairs and threes should see it; that is stage 2. A system that judges by the liquid alone cannot be trusted for freezing.

## 6. What I would build

**One design: the functional only moves the molecules; how strongly they hold is worked out, in four parts, each by the cheapest method that is good enough for it, and never compared with anything measured.**

| part of a molecule's hold | by | why that is enough |
|---|---|---|
| the molecule itself, bent and stretched by the liquid | CCSD(T), some twenty shapes, fitted | small and smooth; no functional has it right and comparing functionals does not show it (section 5) |
| two molecules | MP2 widened towards all functions, and CCSD(T) for a share of the near ones; fitted as a smooth function of the pair | nearly all that is beyond Hartree-Fock is here |
| what many do together | Hartree-Fock: of threes now, of the whole box later | MP2 changed it by 0.04 and -0.01 |
| dispersion of three | CCSD(T) of some tens of threes | in nothing else; at the most 0.15 to 0.19 |

It is put on the finished boxes as the "last correction" is today, so the runs, the networks and `analyse.rs` stay as they are. It would replace *choosing* a functional altogether: which one moved the molecules should then not matter, and **that several of them give one answer
is a check on it**, one part of an error the system states itself. The others are the draw's scatter, the last rung's step, and whole boxes against sums of groups.

| stage | what it would show | cost |
|---|---|---|
| **1. Close the ledger** for water and ammonia: CCSD(T) for threes and more near pairs, three times the draw, the four parts in one program | whether the four parts, with nothing chosen, come within the error they state. Water and ammonia are known by now and so **no longer blind**: this is a debugging stage | some 100 hours of four cores, as 300 jobs that need nothing of each other (17 hours on six machines). 70 of them are CCSD(T) of 20 threes, reasoned by scaling and not yet run; a few days of work |
| **2. A crystal** by the same four parts: ice, and ammonia's | whether it tells rev-vdW-DF2 (freezes at 349 K) from vdW-DF2 (227), which the liquid cannot | about the same again |
| **3. A blind trial that is one**: a substance no session has looked up, its rule and answer pushed before anybody opens a table | the honest test, and the one that decides | the runs of a new substance, plus stage 1's cost |
| **4. Ten times faster**: groups on the card, orbitals trimmed to the pair, the pair's correction learned from fewer | a substance within the eight hours | weeks; not before stage 3 has come out well |
| 5. Hartree-Fock of a whole box | takes away the sum over threes and its draw | weeks; only if stage 1 shows that the sum is what limits |

**Not built, and why:** *choosing or mixing functionals by the groups* - it cannot separate the best three or four, and the error they share stays in. *Random phase* - the way for metals, and only for them: this design **does not reach metals**, as they have no molecules to take apart. *Quantum
Monte Carlo* - scatters by more than a degree unless run for very long; a referee for stage 3 at most. *Exact conditions* and *the spread of functionals* - warning lights: the functionals agree to 0.03 on the molecule's own cost and are all wrong by ten times that.

### What is the owner's to decide

1. **The list of section 1.** I recommend it as it stands: constants of exact electron theory in, anything fitted to molecules or to a measured property out.
2. **Whether the hold is worked out this way instead of by choosing a functional.** I recommend yes, up to stage 3, and to decide on the rest by how that comes out.
3. **What accuracy counts as done.** I recommend 3 K of boiling for a first goal, *with the stated error containing the truth*, and one degree as an aim: section 3 says why one is at the edge of it.
4. **Which substance is the blind one.** I recommend that the owner names it: small, and with all its electrons paired (methanol, hydrogen sulphide, carbon dioxide are the kind). The sessions know many boiling points by heart, so what keeps it blind is the order of work: everything automatic, rule and answer pushed first.
5. **Metals.** I recommend a road of their own, and no waiting for this one.

