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

## The jobs for the PC

`OUT` is where each writes, each answer whole; each goes on from there if run again with the same words. From the repository's top, for the basis files are read from it.

| | program and settings | reckoned | what it answers |
|---|---|---|---|
| star-iron | `UNITS=26 ROOM=55,190 LEAST=3.6 MOST=4 FIRST=32 APART=0.35 ROUNDS=8`, `crystal_rounds`, no arguments | 20 to 30 h, 5 GB | iron's crystal and its energy, both spins alike |
| star-rock | `UNITS="12,12,14,8,8,8,8 12,14,8,8,8 14,8,8 12,8" ROOM=45,140 LEAST=2.8 MOST=10 ROUNDS=20`, `crystal_rounds`, no arguments | as long as is given; a round 5 to 8 h, 10 GB | the crystals and energies of Mg2SiO4, MgSiO3, SiO2 and MgO on one law |
| tin-rest | `RELATIVISTIC=1 FORCES=1`, `metal_cell runs/e8f/heavy/law/sn-3.txt OUT/solved.txt 1e-4 0.1 0.01 200,24,16 apart:0.3@half r57 r58 f50 f51` | 1 to 2 h, 6 GB | the last of tin's third asking |

Measured on 4 cores: an iron cell of one atom 13 min (60 ways), a silicate of seven atoms 24 min and 4.7 GB, MgO 5 min. The hours suppose the PC twice as fast, which is not measured.
Tried here: the first cells of both, and the whole round (teaching, searching, asking) on copper's 68 solved cells, `../law/cu-round-3.txt`: 4 and 5 minutes. The search on the oxides' law has not been timed.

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

## The vapour, done (1 January, `vapour.txt`: cut 0, cold energies)

| | length, A | wave, 1/cm | energy, hartree |
|---|---|---|---|
| H2 | 0.751 | 4347 | -1.166359 |
| SiO | 1.526 | 1220 | -365.302784 |
| H2O | O-H 0.972, angle 104.0 | not worked out: nine arrangements with forces are there for it | -76.450693 |

Each is the least of a smooth curve through what was solved (a cubic in the length; for water a square in length and angle). **Box:** in one 24 bohr a side and not 18, SiO is 11.8 meV higher and water 4.0, since each
feels its next ones' pull: so SiO by itself lies some 10 to 20 meV above the table. Against the several eV a silicate holds together by, that is small, and it can be taken off by a third, larger box.
