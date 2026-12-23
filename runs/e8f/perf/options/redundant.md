# Leaving out redundant directions, not functions (2026-12-23)

**Built, off by default:** `Inverse::WithoutRedundant(least)` (`src/electrons/linear/mod.rs`). The owner keeps every
function ("we are making a general solution, not just one for water"), so the solver has to take a basis that is
nearly or wholly dependent. The overlap is diagonalised once a solve; combinations of functions with eigenvalue below
`least` are left out, and their levels are put above every other so that they stay empty. Nothing in it names a
substance or a function. It is the dense solver's rule (1e-8).

Two hydrogen-bonded waters, 11.75 bohr box, to 1e-9 (`clean_factor` with `REDUNDANT=`):

| threshold | cut 0.05 (330): left out | energy above 1e-9's (Ha) | uncut (428): left out | energy above 1e-9's |
|---|---|---|---|---|
| the solver as it was | - | -4e-12 | - | **refused** |
| 1e-9 | 0 | 0 | 72 | 0 |
| **1e-8** | 6 | 5.1e-6 | 85 | 8.2e-6 |
| 1e-7 | 11 | 9.1e-6 | 94 | 1.4e-5 |
| 1e-6 | 25 | 3.4e-4 | 111 | 3.7e-4 |

- **The uncut basis solves in the box for the first time**: -152.7814727560 at 1e-8.
- **Up to 1e-7 the energy hardly depends on the threshold; at 1e-6 it does.**
- **Jumps.** Which directions fall below the threshold changes as atoms move. One direction is worth 0.6e-6 to
  0.9e-6 Ha at 1e-8 (the table, divided), about a thousandth of kT at 300 K. This is an estimate from the thresholds,
  not a path followed across a change.
- **Forces.** First oxygen, x, cut 0.05, 1e-8: 0.0189378 against the energy's slope 0.0189252 (central differences,
  0.005 bohr, 6 left out on both sides): 1.3e-5 Ha/bohr. The mirror plane holds to 2e-12.
- **Eight waters, cut 0.1, every function** (1,096; orientations the solver refused at 1.6e-6): 24 left out, gate
  4.0e-8, converged in 25 steps, -611.0384404814 Ha, forces done. 57 min with other work on the machine.
- **Eight waters uncut** (1,712): 621 left out, gate 3.1e-8. Run for two steps only, to show it is accepted: about
  215 s a step after 33 min of set-up, 12 GB of 15. It keeps 1,091 directions, where cut 0.1 keeps 1,072: at the
  liquid's density most of what the cut removes was redundant.

**Cost.** One dense eigensolve of the overlap a solve: seconds at 8 waters, but it grows as the cube of the basis
(18 min at 4,384 functions, measured earlier), so 64 waters need another way to find the directions.

**Test:** `tests/linear.rs::a_redundant_basis_solves_with_the_redundant_directions_left_out`. A basis the others refuse
keeps the dense solver's 48 of 51 and lands 5.4e-13 from its energy; with nothing redundant it is the Newton-Schulz
solve to 3.4e-13. It fails (13 Ha) if the left-out directions are put below the levels instead of above. It does not
notice if the commutator is not projected onto what is kept.
