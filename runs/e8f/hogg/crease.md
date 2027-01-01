# The crease where two electrons meet: what building it in would take (1 January 2027)

Asked for by the owner, **on paper only; nothing is built or run**. Section 2 is counted from what stage 1 already holds (`blind/stage1/layers.py`);
hours and days are reckoned.

## 1. In short, for the owner

Where two electrons meet, the true function has a crease, and smooth shapes draw it badly. How steep the crease is follows from the equations, so it can be put in as a
shape of its own, with nothing measured. This is known as F12 and it works.

**But I would not build it next.** I said it aimed at the row "too few functions" (8.9 K for water, 7.6 K for ammonia). Looking into our own numbers,
most of that row can be had from a longer run of the programs we have: some 25 hours, against a day or two of writing and then some 50 hours. Both would leave 1 to 2 K. The
crease becomes worth its writing for larger molecules, methanol first, where the longer run no longer fits.

## 2. What the row is made of

What the larger set (`top3`) changes over `top2`, all pairs of a molecule together, from the eight pairs of each substance that have both:

| layer | water | ammonia | does the crease help? |
|---|---|---|---|
| MP2 (pairs of electrons, first look) | not in this row: carried on to endless functions by a rule | the same | yes, fully |
| CCSD less MP2 (pairs of electrons, in full) | **+12.6 K** | **+8.1 K** | yes, in its full form only |
| (T) (threes of electrons) | -3.7 K | -0.4 K | **no** |
| the row | 8.9 K | 7.6 K | |

- So the row is nearly all the pairs of electrons in full. The change has the same sign on fourteen of the sixteen pairs, and is nothing on the other two, far ones: it is an error of one kind that can be taken off, and not chance.
- The easy form of the method, which mends MP2 alone, **would do nothing for this row**. The full form is wanted.
- If what is left falls as the cube, which is the law for the crease, a further 5.3 K (water) and 3.4 K (ammonia) lie beyond `top3`.

**A row that was missing from my error table.** MP2 of the pairs is itself carried past `top3` by a rule: by 3.7 K for water and 2.4 K for ammonia. No error was put down for that. Taken as a third of it, 1.2 and 0.8 K, it
changes the stated errors by less than 0.1 K, but it belongs there and is now in `blind-match.md`.

## 3. Two ways to mend it

| | more shapes still (`top4`) | the crease built in (CCSD-F12) |
|---|---|---|
| new program | none: `blind_reference` with `BASIS=top4`, trimmed at 1e-5 | yes, section 4 |
| writing and proving, by a session | none; an hour for the count | one to two days |
| hours, four cores, near pairs (24 each) of both substances | some 25 | some 20, and 50 for all pairs |
| what it leaves of the row | 1 to 2 K: what lies past `top4`, 2.2 and 1.4 K by the cube's law, is taken off and a third of it may be wrong, with trimming's noise | 1 to 2 K: the threes, which it does not mend, and the chosen width |
| does it check itself? | yes: three sets in a row show whether the cube's law holds | yes: `top2` and `top3` must agree |
| methanol | two of them want some 1.5 times the functions and have 14 filled orbitals for 8: some 15 times the work, 5 to 10 hours a pair | `top2` is enough: an hour or so a pair |

Hours from: `top2` with all orbitals took 0.12 h a water pair and 0.30 h an ammonia pair, `top3` trimmed 0.05 and 0.11; `top4` taken as six times that, the
crease as twice `top2`. Whether trimming stays quiet with `top4` has to be seen on two pairs first.

**With row 4 brought to 1.5 K**, and every other row as `blind-match.md` and `exact-solver.md` have them at the end, water and ammonia would stand at **some 3.7 K** each, where I last said 4 to 5.

## 4. What the crease would take to build

The pair of electrons `i j` gets, beside its smooth shapes, one more: `(3/8 + 1/8 swap) f(r)` times the two orbitals, with all that the smooth shapes already hold taken out of it. `f(r) = -exp(-g r)/g` rises
with slope 1 where the two meet, so a pair of opposite spins gets the slope 1/2 and a pair of like spins 1/4, as the equations demand. Those two numbers are fixed by theory and are not adjusted.

1. **Integrals over f.** `exp(-g r)` is written as some six bell curves (a fit to a formula and to nothing measured). Then `f`, `f^2`, `f/r` and the square of its slope are all bell curves of `r`, some over `r`. In `integrals.rs` only the
   innermost function, made by `hermite_coulomb`, is another; everything round it stays. The smallest part.
2. **A second set of shapes** to work out products that reach outside the first set. Made by the engine's own rule for fitting sets, and doubled to see that nothing moves.
3. **The pair's table**: the energies of the new shape with itself, with the repulsion, and with the smooth ones. Some eight sums over both sets; the work of a few steps of CCSD, done once.
4. **Coupling to CCSD**: the new shapes' strength held fixed, they add terms to the equations of the pairs, and the energy gains one. In a new file beside `coupled.rs`.
5. **The threes** stay as they are, and are carried past `top3` by the cube's law, as now.

**One choice must not come from outside:** the width `g`. Papers give values that suit each common set. Here it is the one that makes the pair energy of the molecule by itself lowest, which has a true lowest point; no one picks it.
How much the answer moves when `g` is a quarter more or less goes into the error.

**How each step would be proved:** bell curves against plain summing on a grid; the strength 0 gives our CCSD to the last digit; helium and hydrogen, two electrons, where a long ladder of our own sets gives
the end to compare with; `top2` and `top3` with the crease agree, and with `top2, 3, 4` carried on without it; two far molecules are twice one; each shown to fail on a planted fault.

**Where it comes from:** from memory, no paper opened and no one's program. To be looked up before it is written: the crease itself, Kato (1957); building it in, Kutzelnigg (1985); `exp(-g r)` and the fixed strengths, Ten-no (2004);
the second set, Valeev (2004); coupling to CCSD, Adler, Knizia and Werner (2007), and Hattig, Tew and Kohn (2010).

## 5. What I would do, for the owner to decide

1. Put `top4` in the 75 hours already proposed, for the 24 near pairs of each substance: **100 hours instead of 75**, no new program. Two pairs first, to see that trimming is quiet.
2. Then the exact solver (`exact-solver.md`), since by then the guess for the threes and fours is the largest row.
3. The crease when methanol's turn comes, if its pairs prove too dear without it.

Nothing of this is begun.
