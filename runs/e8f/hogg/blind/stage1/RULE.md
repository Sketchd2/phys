# How stage 1 is counted, written down on 31 December 2026 before its results are looked at

Stage 1 is not blind: water and ammonia are known, and the first trial's miss is known. It is here to make the ledger whole and to fix, in this file and in
`count.py`, the rule that methanol will be done by. **Nothing below may be changed for methanol once stage 1 is counted, but for a mistake that is said out loud.** No measured number is used anywhere in it.

**Asked for:** by how much each functional `f` holds the liquid too weakly, `D_f`, kcal/mol a molecule, and its error. `D_f` is the sum of:

1. **Groups.** For each kind (p0 to p3, t0 to t3; `draw.py`): how many a molecule has, times the mean of `f` less the reference. The reference of a group is
   Hartree-Fock (top3 for a pair, top2 for a three) + MP2's correlation (a pair: `(27 c3 - 8 c2)/19` and the wider rung's share `r4 (c3 - c2)` of the first trial; a three: top2) + coupled clusters less MP2: the mean of the kind's `few`, less the mean of what `few` is off by (`few` less `full`, over all pairs that have both, and over all threes that have both).
2. **Farther pairs** than the last edge, as the sixth power of the distance falls, from p3.
3. **The molecule itself**, `lone_count.py`: the liquid's shapes less the gas's.

**The boiling point.** Each functional's own by its whole boxes, `T_f`, moved by `D_f` over the entropy of boiling. That is as many answers as there are functionals, of *one* thing. They are put together with the weights that make the
error least: `w = C^-1 1 / (1' C^-1 1)`, `C` being how the draw's errors go together from functional to functional (by neighbours in the draw's order) and 1.5 K of each run's own on the diagonal. Whole boxes come in by `T_f`, and with them all that more than three molecules do, so far as functionals differ in it.
**Only functionals that section 1 lets in** take part: PBE with the first kernel, vdW-DF1, vdW-DF-cx, vdW-DF2, rev-vdW-DF2. The two fitted to molecules are shown and not used.

**The error it states**, of one standard deviation, the root of the sum of squares of:

| | how |
|---|---|
| the draw | `w' C w` with the runs' own in it |
| coupled clusters' mean of each kind | its scatter, by the number done |
| what `few` is off by | the scatter of `few` less `full`, by the number done; for a three, times how many a molecule has |
| functions too few for coupled clusters | what top3 changes of `few` for some pairs, as large as it is found |
| what is past CCSD(T) | a third of what the triples give, over all kinds. **A guess**, and named so |
| the molecule itself | `lone_count.py`'s, and a third of its step from MP2's third to fourth set |

If the answers of the five, with these weights or without, scatter by more than twice what the draw says, something is left out and the answer is not to be believed: that is the check in place of the old rule 6.

**Which pairs top3 is tried on** (31 December, before any result was looked at): the first two of each kind, in the draw's order, that have a `few` (`shares/8.jobs`). What is compared is coupled clusters less MP2, both in top3, with the same in top2, both with few orbitals.

## A mistake in the rule, found in the first count (31 December, 18:20 UTC), said out loud

The first count (`count-water.txt`, `count-ammonia.txt`: 389.5 +- 13 K, 273 +- 23 K) stands as it came out by the rule above. It takes what `few` is off by, +0.017 kcal/mol, off every pair alike. That was
measured on **near** pairs only (p0 and one of p1), and a molecule has 23 to 27 pairs in p2 and p3, where coupled clusters less MP2 is itself 0.00 to 0.01: the rule gives p3 a step of -0.27 and -0.38 where the
groups themselves say -0.02 to -0.06. It is seen in the ledger alone, by the far pairs' step being larger than the near ones'; that both answers are above the measured ones was known when it was looked for, and is not what shows it.

**Put in its place, written before it is run:** what `few` is off by is measured **in each kind by itself**, for p0 to p3 on the first two of the kind in the draw's order that have a `few`, of each substance (`shares/11.jobs`,
sixteen pairs in `full`), with those of the first trial put where their distance says. A kind's offset is the mean of its own, its error their scatter by their number (two at the least; the scatter pooled over the kinds of
one substance if a kind has fewer than three). For threes: t0, t1 and t2 from the three there are, pooled; t3 from one more in `full` (water t300 or the first with a `few`), or nothing taken off if that is less than its error.
Everything else stays.

**And looked into, not a rule:** `few3` jumps by 0.03 to 0.07 on two ammonia pairs, one of them 7 A apart where nothing can change so much: an orbital at the edge of what is kept, in for the pair and out for a molecule or the other way.
The same pairs with three times as many kept (`LEAST=1e-5`) say how much of that row is this.

**What came of the looking into (18:52 UTC), and what follows from it.** With `LEAST=1e-5` the two jumps are gone: ammonia p001 +0.071 becomes +0.006 (top2 -0.002), p302 +0.026 becomes -0.002 (-0.001). One orbital more or
less in the pair than in its two molecules made them. So the row "functions too few" is taken from `fine3` (top3, 1e-5) less `full` (top2, all orbitals), on the same sixteen pairs, instead of from `few3` less `few`:
`shares/13.jobs` are the twelve not done yet. Four of the sixteen had been seen when this was written. It stays an error and is not used to move the answer.

## Two cheap halves that were missing (1 January 2027, 01:20 UTC, written before they were run)

The second count (`count2-*.txt`: water 358.8 +- 16.7 K, ammonia 235.4 +- 18.8 K) is the count by the rule and stands. It had been seen, and held
against what is measured, when this was written. Its error table showed that `few less full` of the far threes, which moves water by some 10 K, rests on
one group, t300; for t304 and t308 the dear half (`full`) was done and the cheap half (`few`) was never listed. Share 14 is those two. The rule is
not touched; what it gives with them goes to `count3-*.txt`, and is **no blind number**, whichever way it goes.
