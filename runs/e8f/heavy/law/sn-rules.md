# The rules of tin's search, written before it is run

31 December 2026, before tin's law has been taught. White and grey tin have been solved here by hand (`tin/curves*.txt`), so whoever runs this knows the answer the search ought to give. These rules are committed first so that they cannot be bent towards it; if one has to change, the change and its reason are committed before the run it applies to.

**Taught on:** the 35 cells of `law/sn-1.txt` and nothing else (7 of them kept back as a check, by their numbers). No solve in `tin/` goes in. **White tin's pattern is in none of them, so white is the blind trial. Grey tin's is not blind:** it is the pattern called diamond, one of the five simple ones `cells.py` begins every metal with, and c11 and c12 are that, stretched to 48 and 68 A³ an atom. Finding grey therefore shows less than finding white does, and where grey comes in the order is the electrons' matter. One thing did come from outside the search: the room the cells were made round, 28.5 A³ an atom, the solver's own for white tin. They reach from 0.8 to 2.4 times that.

**The law:** `EVEN=1 metal_teach sn-1.txt 50 5 6800`, the mean of the five networks. The same numbers as copper's.

**The search:** `metal_search sn-1.txt 50 SOLVED 12 8 1,2 NETS`, with 300 K and no pressure, all as for copper.
- 12 starts with symmetry and 12 without for each number of atoms, for each of seeds 1 and 2.
- *The same crystal:* energies within 2e-6 hartree an atom and room and distances within 0.003, as `Way` has it.
- *It ends* when two numbers of atoms running give nothing lower, and not before 4 atoms or twice the lowest crystal's atoms; at 8 it stops whatever has happened, and then says that nothing larger was looked at.
- *Ranked* by free energy with the waves at 300 K. One whose waves do not hold is kept and marked.

**Then the electrons:** the five lowest and the five least like anything taught are solved, each at the size the law gives it, and taught, and the law is taught and searched again. A crystal of the search's own finding may be taught; that is how it learns.

**It is finished** when a round's electrons put no new crystal lowest, and both seeds have found the lowest. If two are within what the electrons' own settings leave, they are given as undecided.

**What is found is pushed before it is set beside white and grey tin.** "White" and "grey" are not said of any find before that.

**If it fails,** by coming to rest with atoms fallen into one another or by not finding white, that is reported as what the first law gave. Copper's first law fell in for want of cells with close pairs; tin's has none nearer than about 5.4 bohr. If it falls in, close pairs are drawn by copper's rule (`metal_draw`, `CLOSE`), and that is a second round and not a change of rule.

## Changed after the first round's search, before anything was asked of the electrons

What the first round found is in `sn-search-1.txt`, pushed as it came. Two rules did not say what to do with it:

1. **Four of the five "least like anything taught" are the same nothing:** atoms so far apart that the law sees no neighbour (nearest 10.9 bohr and more). They counted as different because their room differs, and room is part of the sameness rule. *Now:* finds whose energy is that of an atom with nothing near it, to 4e-6 hartree, are one find, and it is asked for once, as one atom to a cell. The list of the least like goes on past them.
2. **The two seeds' lists differ** (the lowest of each was met by neither the other), and only the first seed's were printed. *Now:* the lists are of every seed's finds together.

Neither says anything of white or grey tin or of any energy. The numbers and the seeds are as they were.

**The lone atom, put right (31 December):** it was asked with the next 11 bohr away, and the electrons put that 0.6 eV below one with the next at 18 (2.72 and 3.32 eV above the lowest crystal; 3.29 at 14). So 11 was not alone. Both are taught: f41 as what it is, f45 as the lone atom. Its electrons are paired here, as in every cell; a real lone tin atom's are not, so **this is not the heat of boiling tin**, only what the law needs to know that atoms hold together.

## The second round, before its law is taught

- Taught on the 35 cells and the eleven of `sn-2.txt` (f35 to f45); kept back by the same rule, their numbers, which now takes f39 and f44 too.
- **One change:** the starts' room stays the first round's, 153.862 to 780.041 bohr³ an atom (`ROOM=`). It was to be what the taught cells have, and the lone atoms would carry it to 4124, so that most starts would be scattered atoms and not crystals.
- All else as before, seeds 1 and 2 among it. Both seeds' finds are listed together, as said above.

**A second change, before any find of this round was seen** (a search was begun on the law as it was, and stopped unread): the law's lessons now begin from what a lone atom has (f45), and not from the cells' mean: `LONE=f45 EVEN=1 metal_teach`. Begun from the mean the law can hardly learn that atoms hold together, and was 2.8 eV off the lone atom though it had been shown it.
It is chosen by the cells kept back, meV an atom off:

| kept back | from the mean (`sn-teach-2-mean.txt`) | from the lone atom (two starts) |
|---|---|---|
| crystals unlike the taught | 305 | 122 |
| the search's finds | 206 | 66 |
| crystals moved about | 27 | 34 |
| jumbled | 25 | 41 |
| slab | 67 | 42 |

Neither column says anything of white tin.

## What the second round's search found, and what is asked next

`sn-search-2.txt`, as it came. **The lowest find is false:** two atoms have fallen in to 2.34 A (4.4 bohr), and nothing nearer than 5.5 bohr had been taught. So, as the rules say above, close pairs are drawn by copper's rule (`metal_draw`, six of four atoms, r56 to r61, 3.8 to 4.9 bohr). The two seeds found different lowest crystals again. Under the false one, four crystals lie within 1.7 meV of each other on the law, which is far less than its error, so their order is for the electrons to say.

Asked of the electrons (`sn-3.txt`, `asked-sn3.sh`): the five lowest, the false one among them; the five least like anything taught; the six close pairs. The third law is taught on all of these as well, from the lone atom, and searched with the same room, seeds and numbers.
