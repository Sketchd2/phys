# Copper, tin and bronze: the plan for the rest

Written 30 December 2026. What was measured is said to be; **every time and size below that is not so marked is an estimate**. The measurements are in `copper-tin.md`.

## What is wanted, and which step gives it

| wanted | from |
|---|---|
| density, heat capacity, heat of fusion, melting over pressure | steps 1 to 3 |
| boiling over pressure, heat of vaporisation | steps 3 and 4 |
| what tin does to each of these in copper | step 5 |
| strength | step 6 |
| conduction of heat, and resistivity | step 7 |

As for water: the electrons are solved for a few small cells, a network is taught by them, long runs of many atoms are made on the network, and a last correction
is taken by asking the electrons about arrangements out of those very runs. What is stored is a free energy as a function of temperature, density and share of tin, and what is read off it.

## The steps

**1. The law of copper.** 35 cells of 4 to 8 atoms, 7 of them kept back to score it (being solved on six machines). Then a second round of about 40, drawn from the law's own runs of crystal and liquid.
How many are wanted is read from the kept-back error as the number grows, and not assumed. *A crystal must be among what is taught beside the liquid:* water's networks, taught liquid alone, were 1.6 kcal/mol wrong on ice.

**2. The law of tin.** The same with white and grey tin, once the settings are shown to hold.

**3. Melting.** The crystal's free energy is had whole by what was built for ice (its waves, then what it is beyond them). The liquid's comes from two ways that must agree:
by way of the hot thin fluid, as for water; and by crystal and liquid side by side in one long box of about a thousand atoms, whose balance is the melting point. *To be built:* the second way.
**First of all, before any long run,** the crystal's energy is set against the liquid's for a few cells asked of the electrons: water has shown that two functionals that boil alike can freeze 120 K apart, by how hard each holds the crystal.
What pressure does to melting then follows from the heat and the change of volume. Heat capacities are the slopes of the same function, with the electrons' own part from their levels.

**4. Boiling.** A metal's vapour is single atoms and a few pairs. The metal solver pairs all spins and is wrong for atoms far apart, so the gas is not taken from the law: the free atom is solved with its spins apart (the engine does so already),
and the pair is a small solve of its own. The vapour's free energy is then exact, and the boiling point is where liquid and vapour balance.

**5. Bronze.** Cells with 1, 2 and 4 tins in 8 atoms, crystal and liquid, about 60, taught together with copper's and tin's own. Runs in which copper and tin atoms also change places find how the tin spreads itself.
Freezing of a mixture is two curves, where it begins and where it ends, and both come from the free energy over the share of tin. *To be built:* the changing of places, and reading the two curves.

**6. Strength.** The stiffness of each crystal, by straining it on the law, with some strains asked of the electrons. `Material` today takes stiffness from the energy that holds the solid together; these would be
stored in its place for metals. Cast metal is grains lying every way, so their mean is stored. **What tin does to strength has no law in the engine** (question 4).

**7. Conduction.** The levels about the Fermi energy on many waves (`denser` gives them), and how fast an electron is scattered, by atoms moved as heat moves them and by tin in copper's places. From these the resistivity, and the electrons' heat with it.
In cold copper an electron goes a hundred atoms or more between scatterings, far past any cell here, so the crystal is done by rates; in the liquid and in bronze it goes a few atoms, and there the cell itself can be asked. The two must agree on hot copper, which both can do. *To be built:* both.

## How near it can come

| what | what it does to melting | to boiling |
|---|---|---|
| 1 meV an atom between crystal and liquid | about 10 K for copper, 7 for tin | |
| 1 meV an atom between liquid and vapour | | about 1 K |
| settings of tin, 2 meV an atom each (measured) | up to some 15 K, less where both sides share it | some 2 K |

(Reckoned from how much disorder melting and boiling bring to a metal, some 1.2 to 1.7 and 11 to 13 of Boltzmann's constant an atom.)

- **So a degree on melting is not in reach by this route**, for it is 0.1 meV an atom. Some 10 to 30 K before PBE's own error is what I expect.
- **PBE's own error comes on top and no work here removes it.** Published work says PBE melts metals too low (aluminium), and that tin's comes out far too low; it gives the figure only for another functional, SCAN, which is still too low
  ([arXiv:1904.12961](https://arxiv.org/pdf/1904.12961), by search excerpt). A published run gives copper about 1300 K for 1358, its functional not confirmed ([arXiv:2601.05003](https://arxiv.org/pdf/2601.05003), by excerpt).
- **Tin's vapour wants a part the engine leaves out.** The lone tin atom is held lower by its spin and its motion acting on one another, by about 0.3 eV (worked out from its measured levels, from memory, to size the thing and not to be used).
  The metal gains some too, how much is not known here. Left out, tin could boil up to some 300 K too high. Copper's atom has no such part to first order.

## Times

One cell, measured, four cores: copper, 4 atoms with forces 25 minutes and 7.8 GB; 8 atoms 95 minutes and 13.3 GB. White tin, 4 atoms without forces 36 minutes and 5.8 GB.

| step | electron solves, hours of one machine | on six machines | building and runs |
|---|---|---|---|
| tin's two crystals (item 1) | 12 to 15 | not split | |
| 1, copper's second round | 60 | half a day | half a day |
| 2, tin | 120 | a day | half a day |
| 3, 4, melting and boiling, last corrections | 60 | half a day | a day |
| 5, bronze | 120 | a day | a day and a half |
| 6, strength | 15 | a few hours | half a day |
| 7, conduction | 60, the least sure | half a day | two days |
| **in all** | **about 450** | **about four days** | **about six days** |

The two overlap in part: **about a week with six machines, about three weeks with one.** The solves are nearly all of it and split perfectly. The owner's PC would help from 2 January if the card can take these solves, which has not been tried.

## Questions for the owner, with what I recommend

1. **How near is near enough for metals?** Water's aim is a degree. *Recommended:* take what this route gives (10 to 30 K, and PBE's error on top), store it with its error, and not spend machines on a degree that PBE does not have.
2. **PBE for tin?** It is the decided one for metals, and published work has it melting tin much too low. *Recommended:* keep PBE through copper and tin, see how far off tin is, and only then ask about another. Changing it means solving every cell again.
3. **Tin's spin and motion acting on one another (spin-orbit)?** It is not in the engine and touches tin's boiling point and heat of vaporisation. *Recommended:* add it for the lone atom and as a last correction to the metal, when step 4 is reached; not in the main solver.
4. **What tin does to bronze's strength needs a law.** Tin atoms are too large for copper's places and pin the slips by which metal bends. *Recommended:* the elastic theory of a misfitting atom against a slip, its misfit in size and stiffness both taken from step 5. It would be a new law in `PHYSICS.md`.
5. **How much tin?** Bronze as it was cast has up to some 12% by weight in one crystal, copper's. Past that come other crystals with cells of their own. *Recommended:* the liquid at every share, the solid only as copper's crystal with tin in it and pure tin, and say plainly that the crystals between are not there.
6. **Which crystal is given, not found**, as for ice. *Recommended:* the same here: packed cubic copper, white and grey tin, each given and the best of them taken at each temperature.
7. **The settings of `solver.md` section 9** are still unanswered (grid, cut of 0.1, width of filling); all of this uses them. *Recommended:* as there. For tin both have been checked: a finer grid moves the gap between its crystals by 2 meV an atom, a cut of 0.05 by nothing.
