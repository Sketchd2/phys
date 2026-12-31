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
