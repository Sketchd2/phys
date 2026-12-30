# Matching any molecule without being told the answer (30 December 2026)

**Next step:** the reference's convergence and cost on the standard pairs, then the drawn groups (`blind/*-pairs.txt`, `*-threes.txt`)
with `blind_reference` and `blind_partners`, then the choice by the rule below, committed before it is held against anything measured.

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
