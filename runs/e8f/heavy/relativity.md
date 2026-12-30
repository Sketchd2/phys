# Relativity (stage E10): measured in single atoms, then built into the solvers

Branch `claude/heavy-relativity`, 29 and 30 December 2026. Sections 1 to 7 are the measurements the owner decided E10 on (30 December: the
method of section 6's option A, for every element, **off until the functional is changed**). Section 8 is what was then built and what it gives.

**Which mend stands (the orchestrator, the same evening):** this branch's, 00fa891d, not `claude/heavy-solver`'s ddb8303b. On the merged tree H, C, N, O, Ne, Cl and Ar
come out the same to the bit in LDA and PBE, and iron -1261.218795 (LDA), tin -6019.951346 (LDA) and -6024.875784 (PBE), with 4, 2 and 2 unpaired. It is slow on some:
iron in PBE to 1e-5 had not finished in 300 s, its ion still unsettled after about 550 rounds.

**Next step:** none here; the build is finished and off. To switch it on, with the new functional: `dressed::BY_DEFAULT` to `true`, and every
stored basis and answer made again. Left open: section 8's last list.

Energies in hartree unless said; 1 mHa = 0.63 kcal/mol = 0.027 eV. Programs: `examples/heavy_*.rs`; raw output: `logs/`;
all treatments on all atoms: `tables.md` (made by `tables.py`).

## In short

1. **Iron, nickel, silver and tin came out of `element::derive` as the wrong atoms, and are mended** (commit 00fa891, by
   itself). Nothing to do with relativity. Hydrogen to argon, copper and krypton are the same to the last bit; potassium
   to xenon all settle. **The other child had made the same mend apart from this one, and the two conflict**: section 1.
2. **Relativity matters well before Z = 36**, the figure in the plan. Copper's 3d-4s gap shrinks by 43%, its ionisation
   energy rises 3%; iron and nickel 1.5% and 1.9%. At chlorine and oxygen it is worth about 0.2 kcal/mol of a bond, and
   between two water molecules 0.003 to 0.006 kcal/mol.
3. **One treatment does what the exact one does**: the exact two-component operator, decoupled in the free atom's own
   field. In seven atoms its ionisation and promotion energies are within 0.002 mHa of the spin-free Dirac equation. The
   usual X2C-1e misses by up to 0.39 mHa, Douglas-Kroll to second order by 0.57, ZORA in the atom's field by 0.40.
4. It carries over to molecules atom by atom (0.001 to 0.016 kcal/mol from the whole-molecule operator). The two cheaper
   ways of carrying it over do not.

## 1. The atoms as they are

`element::derive(z, f, 1e-4)` before and after the mend, against a second solver (`relativity.rs`, relativity off) in a
much larger basis, told the occupation. Hartree, unpaired electrons:

| | before | after | larger basis | after is high by |
|---|---|---|---|---|
| Fe, LDA | -1255.33062, 0, no d electrons | **-1261.21880, 4, d6.39 s1.61** | -1261.21885 | 0.05 mHa |
| Fe, PBE | -1257.59438, 0 | -1263.43626, 4, d6.34 s1.66 | -1263.43627 (this solver) | 0.01 |
| Ni, LDA | -1493.38050, 0, no d electrons | **-1505.66110, 2, d9 s1** | -1505.66125 | 0.15 |
| Ni, PBE | -1495.86526, 0 | -1508.07683, 2 | -1508.07695 | 0.12 |
| Ag, LDA | -5194.70653, 3 | **-5195.01757, 1, d10 s1** | -5195.01766 | 0.09 |
| Ag, PBE | -5199.27368, 3 | -5199.58155, 1 | -5199.58163 | 0.08 |
| Sn, LDA | -6019.93280, 0 | **-6019.95135, 2, s2 p2** | -6019.95140 | 0.05 |
| Sn, PBE | -6024.85233, 0 | -6024.87558, 2 | -6024.87570 | 0.12 |
| Cu, Kr | -1637.78101, 1; -2750.13326, 0 | the same to the bit | -1637.78117; -2750.13329 | 0.16; 0.03 |

**What was wrong** (`logs/spin-probe.txt`): the spin was chosen on s and p functions, before any d function was there; and
with d functions the filling swung between 3d and 4s for ever, never settled, and was read as infinite energy.

**The mend** (`src/electrons/share.rs`, called from `atom.rs`; `element.rs`):

* The spin is tried with every angular momentum from the start.
* A filling that has changed its mind more than 20 times is taken over: electrons are held in each angular momentum while the
  field settles, then moved from the highest level that has any to the lowest with room until the two are equal (Janak: that
  is the energy's minimum) or one runs out. No smearing width, no configuration. The unpaired number stays whole.
* From there the field is extrapolated (Anderson) and not only damped: nickel with half an electron too many, electrons
  held, sloshed 0.9 hartree wide for ever under damping, and `derive` answered with 193 functions instead of 106.
* An atom that does not settle says so on standard error and is counted in `ElementBasis::unsettled`.

**It is the minimum**: iron from `atom` and from the second solver told its fractions agree to 3e-6, and a tenth of an electron
either way costs 0.35 and 0.37 mHa (`tests/relativity.rs`).

**Nothing light moved**: H to Ar, Cu and Kr, LDA and PBE, at 1e-4 and at the 1e-5 `molecule::element_basis` uses, every
field compared exactly: 80 of 80 the same (`examples/heavy_unmoved.rs`). An atom that settles never reaches the new code.

**Planted**: sharing off, damping only, spin on s and p only; each fails a test in `tests/heavy_atoms.rs`, and all but the
nickel ion's were also run on the old code, where they fail.

**The row, potassium to xenon, LDA** (`logs/row.txt`): 36 of 36 settle, 5 to 91 s each. The spin is the measured atom's
except for Ti 4 (2 measured), V 5 (3), Zr 4 (2) and Rh 1 (3). That is the functional, not the search: solved directly, the
measured spin lies 10 to 35 mHa higher in LDA and in PBE alike (`logs/spins.txt`). Local functionals are known to favour d
over s in these atoms ([Maniar and others 2024](https://arxiv.org/abs/2409.07438) and what it cites). Measured spins are
from memory, not looked up.

**Two mends of one thing.** The other child, not knowing of this one, made the same mend on `claude/heavy-solver`
(ddb8303). Both compared on the same machine:

| | this one, 00fa891 | the other, ddb8303 |
|---|---|---|
| Fe, Co, Ni derived (LDA; Ni also PBE) | -1261.218795, -1380.183348, -1505.661098, -1508.076826 | the same to every printed digit, same spins; same function counts for Fe and Ni |
| `tests/heavy_atoms.rs` | pass | pass (but for the `unsettled` lines, which it lacks) |
| steps: Fe; Ni anion LDA, PBE | 96; 221, 215 | 207; 341, 205 |
| Fe and Ni forced to no unpaired electrons (LDA) | -1261.13542, -1505.65556 | -1261.12492, -1505.64513: some 10 mHa higher |
| an atom that does not settle | said, and counted | silent infinite energy, as before |
| size | 263 lines in a file of its own, and Anderson mixing | 67 lines in `atom.rs`, damping 0.2 |

A cherry-pick of either onto the other's branch conflicts in `atom.rs` and `element.rs`. Neither is wrong for a ground
state; I would keep this one, for the lower excited spins and because it says when it fails. Not merged by me: it is the
orchestrator's to choose.

**What it shares with smearing in a molecule or metal.** Both rest on one condition: levels with a part of an electron are
equal. Smearing meets it through a width, for many levels at once, and its answer goes to this one's as the width goes to
zero. Holding occupations and moving pairs suits an atom's few levels and would not scale to a band. What could be common is
the extrapolation and the test that levels, not only the energy, have stopped. A molecule's first density already takes
fractions, from `ElementBasis::occupation`, so nothing there needs changing.

**Against published values.** In NIST's own functional (Vosko-Wilk-Nusair, `tests/support/nist_functional.rs`; the
engine's Perdew-Wang puts copper 12 mHa and tin 21 mHa higher, which is why the engine's totals do not match NIST's
as they stand):

| | here | NIST | |
|---|---|---|---|
| O, LSD | -74.527410 | -74.527410 | |
| Cl, LSD | -458.671463 | -458.671463 | |
| Fe d6s2, LSD | -1261.223289 | -1261.223291 | |
| Ni d8s2, LSD | -1505.615104 | -1505.615106 | |
| Cu, LSD | -1637.793356 | -1637.793358 | |
| Kr | -2750.147937 | -2750.147940 | |
| Ag, LSD | -5195.037346 | -5195.037351 | |
| Sn, LSD | -6019.972334 | -6019.972345 | |
| Ne, Ar, PBE | -128.8664271, -527.3461177 | -128.8664277, -527.3461288 | Lehtola 2023 |
| Xe | -7228.856095 | -7228.856107 | |
| Xe, PBE | -7234.23315 | -7234.25448 | Lehtola 2020; 21 mHa apart, see "not done" |

## 2. The exact reference

The radial Dirac equation for each j, in a kinetically balanced basis on the same `r^l exp(-a r^2)`, point nucleus or
Gaussian. Hydrogen-like ions of Z = 1, 29 and 50 against the exact formula: within 1e-6 of each level, 4e-6 for
j = l - 1/2, which starts at a point nucleus as a fractional power of r that no such function follows. Against NIST's
relativistic atoms (their speed of light, their relativistic exchange, open shells shared over j by states):

| | here | NIST RLDA |
|---|---|---|
| O | -74.508653 | -74.508653 |
| Cl | -459.877335 | -459.877336 |
| Fe | -1269.229075 | -1269.229080 |
| Ni | -1516.846860 | -1516.846867 |
| Cu | -1650.910389 | -1650.910397 |
| Kr | -2784.199217 | -2784.199238 |
| Ag | -5305.487737 | -5305.487822 |
| Sn | -6165.265490 | -6165.265632 |

Every valence level compared agrees to the last digit NIST prints (tin: 5s -0.395936, 5p -0.153892 and -0.136895, 4d
-0.976190 and -0.937712). Tests: `tests/relativity.rs`, `electrons::relativity::tests`; each was checked against a planted
defect. One gap was found that way (a wrong spin-free average passed everything) and has its own test.

The scalar reference below is this equation with spin-orbit left out and nothing else, on our basis. NIST's own
scalar column (ScRLDA) is an approximation to that and lies 0.9 hartree from it for tin.

## 3. The candidates

Same atoms, basis, grid and functional; only the treatment differs. Largest miss, in **mHa**, against the spin-free
Dirac equation over O, Cl, Fe, Ni, Cu, Ag, Sn, LDA and PBE (configurations in `examples/heavy_candidates.rs`):

| | ionisation | promotion | outer levels | outer radii |
|---|---|---|---|---|
| no relativity | 22.0 | 38.3 | 27.7 | 5.4% |
| X2C-1e, decoupled in the bare nucleus | 0.23 | 0.39 | 0.24 | 0.05% |
| **X2C decoupled in the free atom's field** | **0.001** | **0.002** | **0.000** | **0.002%** |
| Douglas-Kroll-Hess, second order | 0.36 | 0.57 | 0.46 | 0.08% |
| ZORA, live potential | 49.8 | 22.7 | 0.25 | 0.06% |
| ZORA, live, scaled | 0.14 | 0.35 | 0.19 | 0.06% |
| ZORA, kernel frozen to the atom | 0.19 | 0.40 | 0.25 | 0.06% |
| *spin-orbit, which all of them leave out* | 0.33 | 0.38 | 0.33 | 0.01% |

* Copper's 3d-4s gap and tin's 5s-5p gap are the differences of the "outer levels"; the winner has both exactly.
* **Totals** carry a constant per atom that cancels in every difference: 0.32 (X2C-1e) to 7.7 hartree (ZORA) in copper.
* **ZORA depends on where the potential's zero is.** Lowering it by half a hartree, as neighbours do, moves its total by
  1.0 mHa in oxygen, 6 in chlorine, 22 in copper, 84 in tin. X2C does not move in any digit. ZORA is usable only with
  its kernel frozen to each atom.
* **The winner's one trick:** the repulsion that the live calculation replaces must be that of the atom's own
  *two-component* density. Subtracting the four-component one instead loses the advantage (0.09 mHa in copper).
* **Where it stops being exact** (`logs/stress.txt`): Fe2+, Fe3+, Cu2+, Sn2+, Sn4+ within 0.003 mHa; O6+ 0.14; a 2p hole
  in iron 0.34; a 1s hole in iron 45. Chemistry does not go there.

**What each needs in three dimensions**

| | new matrices | forces | periodic box |
|---|---|---|---|
| X2C in the atom, atom by atom | `p V p`, V the sum of neutral free atoms | X and R of an atom are constants, so only derivatives of T, V and `p V p` | the atoms are neutral, so the sum is short-ranged and needs no Ewald part |
| X2C-1e, whole molecule | `p V p` of the nuclei | the derivative of the decoupling itself, a response equation | bare charges: `p V p` needs its own Ewald sum; one decoupling per k point |
| Douglas-Kroll 2 | `p V p`, in the basis that diagonalises p^2 | as X2C-1e, and longer | as X2C-1e |
| ZORA, atom's kernel | one kinetic-like matrix, on the grid | its derivative on the grid | short-ranged |

`p V p` needs **no new kind of integral**: a shell's gradient is shells one up and one down in l, and the nuclear
attraction between those is what `integrals::one_electron` computes (done so in `examples/heavy_molecules.rs`). The
atoms' electrons' part was done on the integration grid. In a box the engine's nuclear attraction is already a
short-ranged Gaussian integral plus a smooth part. The force statements are from the equations and were not built.

**Carrying the atom's answer into a molecule** (kcal/mol; relativity's part, first order on the PBE density, which is good
to about 6% of itself at oxygen; `logs/molecules.txt`):

| | whole molecule | transformed by atom | own blocks only | through overlaps | bare nuclei |
|---|---|---|---|---|---|
| HCl taken apart | -0.211 | -0.210 | -0.358 | +0.453 | -0.227 |
| HCl stretched 0.125 A | +0.004 | +0.005 | -0.055 | +0.348 | -0.002 |
| H2O taken apart | -0.229 | -0.227 | -0.772 | +0.123 | -0.260 |
| H2O bent 5.5 degrees | +0.011 | +0.011 | +0.027 | +0.017 | +0.011 |
| Cl2 taken apart | -0.187 | -0.203 | -0.368 | +102 | -0.205 |
| Cl2 stretched 0.112 A | -0.038 | -0.039 | -0.064 | +38 | -0.047 |
| two waters, 2.9 A | +0.006 | +0.002 | +0.240 | -3.1 | +0.014 |
| two waters, 2.7 A | +0.003 | -0.000 | -0.086 | -2.9 | +0.014 |

W4 theory has -0.25 for HCl. HCl repeated on a finer grid moved nothing by more than 0.0005. "Transformed by atom"
is known in the literature as DLU (Peng and Reiher 2012), "own blocks" as DLH; they too find the second about a hundred
times worse. "Through overlaps" was my own idea of a stored operator and is wrong: relativistic kinetic energy is not
local to a nucleus, so hydrogen's correction acts on chlorine's core.

## 4. What relativity is worth (PBE, spin-free Dirac less none)

| | ionisation | promotion (which) | outer levels, mHa | mean radii |
|---|---|---|---|---|
| O | -0.30 mHa (-0.19 kcal/mol) | +2.0 (2s to 2p) | 2s -1.7, 2p +0.3 | 2s -0.11% |
| Cl | -0.55 (-0.35) | +6.6 (3s to 3p) | 3s -5.9, 3p +0.6 | 3s -0.40% |
| Fe | +4.8 (+3.0) | +10.9 (4s to 3d) | 4s -3.3, 3d +10.0 | 4s -1.2%, 3d +0.7% |
| Ni | +6.3 (+4.0) | +14.1 (4s to 3d) | 4s -4.4, 3d +12.6 | 4s -1.5%, 3d +0.7% |
| Cu | +8.7 (+5.5) | -15.8 (3d to 4s) | 4s -6.3, 3d +6.4 | 4s -2.1%, 3d +0.7% |
| Ag | +21.1 (+13.3) | -38.0 (4d to 5s) | 5s -15.2, 4d +17.2 | 5s -5.2%, 4d +1.3% |
| Sn | -2.1 (-1.3) | +30.7 (5s to 5p) | 5s -26.9, 5p +2.7 | 5s -4.0%, 5p -0.4% |

The 3d-4s gap in LDA: copper 30.1 to 17.1 mHa, nickel 138 to 121, iron 97 to 83. Tin's 5s-5p: 225 to 255.

**Where it starts to matter:**

* **Between molecules, at 0.005 to 0.04 kcal/mol:** not for water (0.003 to 0.006). Nothing heavier was tried.
* **Inside molecules:** about 0.2 kcal/mol of a bond at oxygen and chlorine: too large to ignore at 0.04, far below PBE's
  own error.
* **A metal's binding, at a few per cent:** from the first transition row on. A published comparison has copper's lattice
  1% and silver's 2.4% shorter with relativity (cited in Csonka et al. 2009). For iron, nickel and tin I found no
  published pair of numbers, and I have measured atoms, not metals.
* So the plan's "beyond about Z = 36" is too late for iron, nickel and copper.

**Two effects no scalar treatment decides**, both smaller than relativity itself but larger than the best candidates' errors:

* *Relativity in the exchange functional* (MacDonald and Vosko; NIST has it, the comparisons above do not): it lowers copper's
  ionisation by 0.65 mHa, silver's by 0.94, nickel's by 0.50, iron's by 0.42, tin's by 0.01. That is 4 to 9% of what relativity adds
  to the four transition metals' ionisation, and nothing that matters for tin.
* *Spin-orbit*: splits tin's 5p by 17 mHa (0.46 eV) and silver's 4d by 21, but moves ionisation by 0.33 mHa at most.

The nucleus's size moves tin's total by 0.15 hartree and its valence energies by 0.03 mHa at most.

## 5. The basis with relativity

The search `derive` makes, on the right configurations (`logs/basis.txt`):

| | without | with (X2C) | tightest s | contracted + free, without polarisation |
|---|---|---|---|---|
| Fe | 30 s, 23 p, 17 d | 34, 24, 17 | 1.6e7 to 2.3e8 | 35, 35 |
| Ni | 30, 23, 17 | 34, 24, 17 | the same | 35, 35 |
| Cu | 30, 23, 17 | 34, 24, 17 | the same | 46, 45 |
| Sn | 37, 30, 23 | 44, 36, 23 | 2.0e8 to 2.2e10 | 42, 42 |

* **Only tight primitives are added, and a molecule does not see them**: they go into the contracted functions, whose number
  does not change. With a nucleus of real size tin needs 38 s, tightest 3.9e8, instead of 44 and 2.2e10.
* **The contraction must be made with relativity.** Orbitals contracted without it leave copper 2.8 and tin 48 hartree too
  high and move the last s level by 2.3 and 11.8 mHa, which is a third or more of the effect sought.
* **Tin is not small, as an earlier version of this report said.** Its 93 functions were derived on the wrong atom. As it is
  derived now (LDA; PBE), polarisation included, with the count as Cartesians, which is how the solver counts, in brackets:
  Sn 126 (163); 135 (172). Fe 118 (152); 114 (147). Ni 106 (139); 107 (140). Ag 131 (174); 134 (177). Cu, unchanged, 101 (133); 107. Water has 137.
* The table's last column was made on unpolarised atoms at whole configurations (Fe d6 s2, Ni d8 s2), so it is good for the
  comparison with and without relativity but not as a count: **that comparison has not been repeated on the mended atoms.**

## 6. E10: the options

| | for | against |
|---|---|---|
| **A. Exact two-component, decoupled in each free atom, transformed atom by atom** | errors 100 times below the others in atoms; forces with constant X and R; short-ranged in a box; derived once per element and stored, which is how the engine stores everything | needs `p V p` and its gradient; up to 0.016 kcal/mol from the whole-molecule operator in Cl2, 0.005 between waters |
| B. X2C-1e over the whole molecule | the common one, only the nuclei in it | 0.1 to 0.4 mHa in valence energies; forces need a response equation; bare charges in a box |
| C. Douglas-Kroll-Hess 2 | long used | worse than B at the same cost |
| D. ZORA, kernel frozen to the atom | one matrix, easiest in a box | 0.1 to 0.4 mHa; core levels far off; gauge trouble if the freezing is ever relaxed |
| E. None | nothing to do | 1.5 to 3% in the ionisation of iron, nickel and copper, 8% in silver |

**Recommendation: A, for every element, from hydrogen up,** switched on as one change. Using it only for heavy atoms would
put a boundary by hand where nature has none.

*What A costs.* (1) Section 1's mend, which is made. (2) `derive` run with relativity, storing X, R and the atom's
two fields; the atomic part exists on this branch and takes seconds an element. (3) `p V p` and its gradient in the molecular
solver, then in the box. (4) **Every stored answer changes** (oxygen's total by 0.06 hartree, water's binding by 0.23
kcal/mol), so everything derived so far on light molecules is either redone or knowingly kept without relativity. Between
water molecules the change is at or below what the project resolves. (5) Run time was not measured in the solver; the
operator is made once per geometry, not once per iteration.

**Decisions that go with it, also the owner's:** when to switch it on, given (4); whether exchange gets its relativistic
correction (it is known without a fitted constant for LDA only; PBE has no agreed form, and I would leave it out and record the
0.4 to 0.9 mHa); and whether the nucleus gets its measured size (I would say yes: it needs the radius as a
measured input, and it makes tin's basis smaller).

## 7. What was wrong, and what was not done

* My first "decoupled in the atom" was no better than ZORA until the two-component field was used (section 3).
* The stored operator through overlaps gave HCl a relativistic binding of 11 kcal/mol before I saw why.
* An oxygen anion did not converge in the stress test (an extra electron is unbound in a spherical, unpolarised LDA or
  PBE atom); its line in `logs/stress.txt` means nothing.
* **Not explained:** *Xenon in PBE* is 21 mHa from the published total. It is not the basis or the grid: the same
  basis gives NIST's LDA total for xenon to 0.012 mHa, and the PBE total moves by at most 0.05 mHa over spacing, range
  and points (`logs/xenon.txt`, `examples/heavy_xenon.rs`). That leaves this engine's PBE at xenon's densities (argon
  agrees to 0.01 mHa) or the published number, which came to me through a search summary; the paper's site is refused
  from this container. Reading its table for xenon and krypton (-2753.41609 here) settles it.
* (Since done, section 8.) *Forces, the box and any metal*: nothing was built in the solvers. Copper's dimer against its published bond would
  be the first test of A, once heavy atoms run in three dimensions.
* (Since done, section 8.) *Molecules self-consistently*: section 3's are first order on the non-relativistic density.
* ZORA's kernel used only the part of PBE's potential that multiplies the density; its LDA rows have no such gap.
* No run needs the owner's PC.

## 8. Built into the solvers, off

`src/electrons/dressed.rs`: one matrix added to the one-electron part of the dense solver, the linear one (isolated, in a box, with functions that turn, with
waves and levels filled in part) and the radial atom that derives a basis, and one term added to each gradient. `Problem::relativistic` asks for it;
`dressed::BY_DEFAULT`, which is `false`, is what everything that does not say gets.

**Off, every answer is the same to the bit:** a water by the dense and the linear solver, in a box, turning and in waves; eight waters in a box with
all forces (`logs/unmoved-before.txt`, `-after.txt`, `dressed_unmoved`); the bases of hydrogen to argon in LDA and PBE at two tolerances, 72 of 72
(`heavy_unmoved`, but for the new line `relativistic: false`). Bases are cached by element, functional and relativity; a checkpoint and a grown basis's state carry it in
their keys only when it is on, so old files still read and none is shared.

### Against what is known

| | without | with | relativity's part | published part |
|---|---|---|---|---|
| copper's lattice constant, A | 3.670 | **3.631** | -0.039 | -0.040 (3.663 to 3.623) |
| copper's bulk modulus, GPa | 126.5 | **140.9** | +14.4 | +15 (127 to 142) |
| Cu2's bond, A | 2.251 | 2.214 | -0.037 | about -0.05 (perturbative, not PBE) |
| Cu2 taken apart, kcal/mol | 48.9 | 52.4 | +3.4 | about +1.5 (+0.065 eV, the same source) |
| HCl taken apart, kcal/mol | 108.9 | 108.6 | -0.243 | -0.25 (W4 theory) |
| water taken apart | 242.6 | 242.4 | -0.249 | (section 3: -0.23) |
| Cl2 taken apart | 70.5 | 70.4 | -0.175 | (section 3: -0.19) |
| two waters, 2.7 and 2.9 A | -3.09, -4.00 | | +0.009, +0.011 | (section 3: +0.003, +0.006) |

Copper on `solver.md`'s settings (6x6x4 by mirrors, cut 0.1, width 0.01, 200 points; `metal.txt`, `eos.py`, cold energy; four points and a cubic, so no error of its own). The
published metal is `solver.md`'s [4], and like its other sources was read through search excerpts only. Molecules: `examples/dressed_molecules.rs`,
`logs/dressed-molecules.txt`, each solve in its own basis at 1e-4, atoms not made spherical. Between two waters the bases differ by about as much as
relativity does: on one density it is +0.006 and +0.009.

**Atoms in the engine against the spin-free Dirac atom** (LDA, ionisation; `examples/dressed_atoms.rs`, `logs/dressed-atoms.txt`): He +0.003 mHa, O -0.007, Ne 0.000, Ar 0.000,
Fe -0.002, Ni -0.003, Cu -0.001, Ag 0.000, Sn -0.004. The three-dimensional matrix of one atom is the radial one's to 2e-12.

**Forces against slopes, hartree a bohr:** relativity's own part in a water, in each of the four linear solvers, to 2e-7; the matrix's with copper, oxygen
and hydrogen, isolated and in a turning box, to 6e-8; Cu2 -0.0024793 against -0.0024680, a miss of 1.1e-5 that is the grid's, being 1.1e-5 without
relativity too; an atom of copper moved in its metal 0.0047957 against 0.0047980.

**Time** (four cores). Copper at 6x6x4: 820 s a solve against 748 (the machine was shared). Eight waters with forces: 125 s against 85, of which the matrix is 6 to 9 s and its gradient 8 to 9; the rest
is relativity's larger bases, and deriving them, which I did not take apart. An element's field takes 0.2 to 9 s, once.

### What was wrong on the way

* **"Transformed atom by atom" as section 3 had it is not enough for a heavy pair in a full basis.** It changes only an atom's own functions. A neighbour's
  tail in a nucleus's field is then not renormalised, and Cu2 in all its primitives came out at -3563 hartree instead of -3311, the metal at
  -1748 instead of -1655. Now an atom's *field* changes every function that overlaps the atom's.
* My first form of that let every atom also apply what motion alone does, so it was counted once an atom; Cu2 was bound by 0.107 hartree instead of 0.084. It is now
  taken once, about a function's own centre. Against the whole molecule decoupled at once, first order: within 0.0015 kcal/mol in water, HCl, Cl2, Cu2 and two waters.
* The atoms' fields are sums of Gaussian charges, and the potential decoupled in and the one taken away must be fitted as one and their difference; each by itself left a false
  force on a water's hydrogens. What is left moves a water's forces by 3e-6 hartree a bohr from one good fit to another.
* A contraction made for one treatment must not be used with the other: HCl then seems to gain 10 kcal/mol.

### Inputs and choices

* **The nucleus** has a Gaussian charge of root-mean-square radius 0.836 A^(1/3) + 0.570 fm: the line through *measured* radii in Johnson and Soff, At. Data Nucl. Data Tables 33,
  405 (1985), as used by Visscher and Dyall, ibid. 67, 207 (1997); A is the measured atomic weight. The only new measured input.
* **No relativistic exchange**, by the owner's decision. Left out, of an ionisation energy: iron 0.42 mHa, nickel 0.50, copper 0.65, silver 0.94, tin 0.01.
* The field an atom is decoupled in is LDA's whatever the functional, with equal spins.
* **The card:** the matrix and its gradient are made on the processor and handed to whatever solves; `gpu/` compiles unchanged and has not been run with it.
* Tests: `tests/dressed.rs` (5) and two in `dressed.rs`. Each was seen to fail on a planted defect. One defect
  went unseen by all: the nuclei near a pair looked for round the wrong image. The search reaches 16 bohr or more, so in boxes of 7 bohr it left nothing out.

### For PHYSICS.md, which I was told not to edit

> *Relativity without spin.* The electrons' kinetic energy and their nuclei's pull are those of the exact two-component operator: the Dirac equation less its spin part,
> decoupled in each free atom's own field and carried to the molecule or crystal. No constant is fitted; the speed of light and the measured size of
> the nucleus are its inputs. Left out: spin-orbit coupling (which matters for tin and beyond), relativistic exchange and retardation. Off until the functional is changed.

### Open

* Spin-orbit coupling is not here and was not asked for. Nothing measures what it is worth to tin.
* Tin and silver were checked as atoms only. No metal but copper was run.
* A polarisability's response is reckoned without relativity.
* Cu2's binding rises by more than twice the published perturbative figure, which was not PBE's; I have no PBE number to hold it against.

## Sources

NIST's site is closed to this machine, so its numbers were read through a web search that quotes its pages; our own
results agreeing to 1e-6 is the check on them.

* NIST Standard Reference Database 141, Kotochigova, Levine, Shirley, Stiles and Clark:
  [index](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations),
  [O](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-6),
  [Cl](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-15),
  [Fe](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-25),
  [Ni](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-27),
  [Cu](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-28),
  [Kr](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-35),
  [Ag](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-45),
  [Sn](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-48),
  [relativistic exchange](https://math.nist.gov/DFTdata/atomdata/node5a.html)
* PBE atoms: Lehtola 2023, [arXiv:2302.06284](https://arxiv.org/pdf/2302.06284); Lehtola 2020, Phys. Rev. A 101, 012516
* Peng and Reiher 2012, [Local relativistic exact decoupling](https://arxiv.org/pdf/1204.2770)
* Karton and others, [W4 theory](https://arxiv.org/pdf/physics/0608123)
* Csonka and others 2009, [arXiv:0903.4037](https://arxiv.org/pdf/0903.4037), citing a BAND study for copper and silver
