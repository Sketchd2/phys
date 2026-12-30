# Matching any molecule without being told the answer (30 December 2026)

**Next step:** `blind/resume.sh` starts whatever of the queue is neither done nor running (`run.sh`, then `run2.sh`, then `run3.sh`; what has an answer is
skipped, and each result is pushed as it comes). When `results/done`, `done2` and `done3` are all there: check that no group is missing,
let `choose.py` count the farther threes (`t2..`, `farther-counts.txt`), run it for `water` and `ammonia`, **commit the choice before** it is held against anything
measured, then compare; fill in the places marked `@@`; the last checks (the whole suite, the wasm check; each test of `coupled.rs` has been seen to fail on a planted fault); merge `claude/e8f-orchestrator`; tell December.

**Found so far (30 December, midday; nothing chosen yet):**
- The coupled clusters built for this (`src/electrons/coupled.rs`, off) agree with an outside program on the same functions to 3e-8 Hartree for H2 and 2e-7 for water.
- Nearest pairs alone mislead: three functionals look right there, and all seven are too strong on pairs in the second shell. The reference is
  within 0.01 kcal/mol of an outside program in a published set on three of those; on a near hydrogen bond it is some 0.1 short, which `run2.sh` measures.
- Of near threes, what MP2 adds to Hartree-Fock is 0.04 +- 0.05 (water, 8 threes) and -0.01 +- 0.05 (ammonia, 6) kcal/mol a molecule, while the functionals differ
  there by up to 1. **What many do together is Hartree-Fock's; what is beyond it is nearly all in pairs.**
- Pairs and near threes do not give back what whole boxes say between two functionals: ammonia is out by up to 0.87 with 0.16 the draw's error. Rule point 6 so fails for now; the farther threes (17 and 24 a molecule) are to say why.
- Three molecules' dispersion, in neither MP2 nor any functional, is at the most 0.15 (water) and 0.19 (ammonia) kcal/mol a molecule (`triple.py`, an estimate with two numbers from memory): 6 and 8 K.
- What a pair has beyond Hartree-Fock is smooth: six numbers fitted to 38 pairs foretell the next near one to 0.21 kcal/mol (water) where the mean is out by 0.60 (`smooth.py`).
- **Leaning to:** Hartree-Fock of the whole box, and the ladder (MP2, coupled clusters) for pairs and near threes, on top of the cheap functional that moves the molecules. Missing: exact exchange in a box, the coupled clusters' speed, a derived function set. Not for metals.

@@TOP@@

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
What helps is that much is the same in liquid and ice and falls out of the difference; how much has not been measured. Two or three degrees of boiling, *with an error the engine states itself*, is what I would promise.

## 4. What it costs, and what is missing

Measured on four cores, no card, every part of a group among the whole group's functions:

| | water | ammonia |
|---|---|---|
| a pair: MP2 with top2, top3, top4 | 29, 59, 340 s | 49, 104, 616 s |
| a pair by all seven functionals | 46 s | 67 s |
| a pair by CCSD(T), top2 | 480 s | 1,270 s |
| a three: MP2 top2; functionals | 226; 188 s | 408; 348 s |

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

@@REST@@ (5: why; 6 the recommendation)
