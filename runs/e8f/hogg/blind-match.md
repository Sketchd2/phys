# Matching any molecule without being told the answer (30 December 2026)

**Next step:** `blind/resume.sh` starts whatever of the queue is neither done nor running (`run.sh`, then `run2.sh`, then `run3.sh`; what has an answer is
skipped, and each result is pushed as it comes). When `results/done`, `done2` and `done3` are all there: check that no group is missing,
let `choose.py` count the farther threes (`t2..`, `farther-counts.txt`), run it for `water` and `ammonia`, **commit the choice before** it is held against anything
measured, then compare; fill in the places marked `@@`; the last checks (a planted fault the additivity test sees, the whole suite, the wasm check); merge `claude/e8f-orchestrator`; tell December.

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

@@REST@@
