# What condenses round a young star: the solids, from their electrons

1 January 2027, for `docs/PLAY.md` Phase 6 item 16. What is wanted is when rock and iron go from vapour to solid at a disc's thin pressures.
For each solid that asks three things: its energy against its vapour's (the molecules below), how stiff it is (its waves, and so its heat), and the same for the vapour.

**The vapour, in gas that is mostly hydrogen:** magnesium and iron as atoms, silicon as SiO, oxygen as H2O. So

- `2 Mg + SiO + 3 H2O -> Mg2SiO4 + 3 H2`, `Mg + SiO + 2 H2O -> MgSiO3 + 2 H2`, `SiO + H2O -> SiO2 + H2`, `Mg + H2O -> MgO + H2`, `Fe -> Fe`.

That other molecules (MgO, FeO, SiO2 as vapour) are few is to be checked against the same energies and not taken from here.

## What runs

`examples/crystal_rounds.rs`: the whole loop of section 4 of `../copper-tin.md` in one program, by itself. It solves cells by their electrons, teaches a law, searches it, asks the
electrons of what it found, and goes round again until two rounds running find nothing lower. No crystal is named to it: the silicate's is to be found, as the owner asked of every crystal.
Where its starts are drawn comes from the solver's own numbers: SiO by itself is shortest at about 2.87 bohr, so no two atoms begin nearer than 2.8, and an atom has twice to six times that length's
cube (45 to 140 bohr^3). For iron, which has no molecule solved here, copper's: 80.6 bohr^3 at rest, taken from 0.7 to 2.3 of it, and no nearer than 3.6.

## Two things it cannot say, known before it runs

1. **Iron is no magnet here.** The solver has both spins alike; iron's do not pair (E12, not built). The true crystal is at or below what is found, so the heat of iron's vaporising found here is **the least it can
   be**, and the temperature it condenses at likewise. The atom it is set against has its spins apart (the basis file's own energy, below), which the solver for atoms does have.
2. **The silicate's own crystal may need more atoms than are tried** (`MOST`, 10 atoms in a cell). If so what is found lies above it, and again the condensing temperature is the least it can be.

## What to do with the results

1. **`round-NN.txt`** of each: the last one's `the electrons' lowest` is the crystal so far for each formula. Look first at the lines `the law before had it ... off`: under about 50 meV an atom the law may be believed.
   "ended" means two rounds gave nothing lower; if it did not end, run it again as it is.
2. **The energy of each solid against its vapour.** The energies there are on atoms with their electrons paired (`a000`..), which are not real atoms. Take a cell's own `free` in `solved.txt` and set it against:
   the atoms' energies with their spins apart, the first line of `../basis/Z-1e-4-relativistic.txt` (Mg -200.305341, Fe -1272.926444 hartree), and the molecules' of `vapour.txt` here, at the least of each length and angle.
   The molecules are solved with nothing cut from their functions (cut 0), for a molecule alone has no neighbours' functions to lean on; magnesium's atom loses 75 meV by the cut.
3. **Waves:** the lowest three cells again with twice as many (`metal_cell`, `apart:0.25@half`), for how far the energy moves. Magnesium oxide is the quick one, 2 atoms.
4. **Stiffness:** `metal_search` with the last `law-NN-*.large` gives each crystal's waves and its free energy at any `KELVIN=`; the vapour's from the molecules' masses, lengths and their slopes in `vapour.txt`.
5. **The curve:** at a pressure and a temperature, the solid is there if its free energy is under its vapour's, each molecule at its own share of the pressure. That is the rule to store, with the version the owner asked for.
