# Dispersion: the sum without its kink, and which exchange goes with it (2026-12-25)

`docs/PLAY.md` E7 left two things to the owner's decision "from the boiling points": the exchange partner and how fine
the final grid is. This has the measurements for both that pairs of molecules can give.

## The grid is no longer a question

The kernel depends on `|r - r'|`, which has a kink where the two points meet, and a sum over a grid converges slowly
over a kink. The kink is a uniform gas's, whose integral is known (`vdw::Own`): each point's own gas is subtracted from
the sum and put back exactly. Nothing is fitted; the correction is zero on a grid that makes no error. The non-local
part of the binding, counterpoise corrected, kcal/mol:

| | 12, 4 | 20, 6 | 30, 8 | 40, 10 | 50, 12 |
|---|---|---|---|---|---|
| water dimer (S22), the sum as it was | 2.000 | 1.790 | 1.703 | 1.661 | 1.643 |
| **the kink taken off** | 1.643 | **1.611** | 1.606 | 1.605 | 1.605 |
| carbon dioxide pair `cc001`, as it was | 0.980 | 0.890 | 0.884 | | |
| **the kink taken off** | 0.949 | **0.882** | 0.880 | | |

- That is the binding of one pair, each molecule compared with itself in the same place. **It is not the hardest
  test.** A molecule alone must have one energy however it lies against the grid's fixed directions, and as its bonds
  stretch the error must stay the same. Spread over eight orientations, and the largest error over bonds stretched by
  6% (carbon dioxide) and 10% (water) either way, kcal/mol a molecule (plain PBE's own spread is 0.002 and 0.0004):

| grid | points an atom | turning: CO2 | water | stretching: CO2 | water |
|---|---|---|---|---|---|
| 20, 6 as it was (the field's until now) | 1,440 | 0.32 | 0.25 | 0.26 | 0.15 |
| 50, 12 as it was (the final energy's) | 14,400 | 0.033 | 0.047 | 0.05 | 0.03 |
| 20, 6 kink off | 1,440 | 0.050 | 0.022 | 0.008 | 0.012 |
| 20, 8 kink off | 2,560 | 0.014 | 0.004 | | |
| **20, 10 kink off** | 4,000 | **0.004** | **0.002** | **0.001** | **0.003** |
| 30, 12 kink off | 8,640 | 0.001 | 0.001 | | |

- **So (20, 10) with the kink off (`NonlocalSpec::smooth`)**: ten times better than the old final grid on a quarter of
  its points. One grid serves the field, the forces and the energy, with no finer one at the end.
- The potential is the energy's derivative to 1e-12, forces and boxes included (`tests/{vdw,box_vdw,electrons}.rs`).
- It is off unless asked for, the grids being the owner's settled choice.
- The bindings recorded in `PLAY.md` E7 come down with it: vdW-DF2 4.86 to 4.82, vdW-DF1 3.96 to 3.93, the PBE-exchange
  form 5.55 to 5.51.

On the card (`gpu/src/{rows,own}.wgsl`) the plain sum moves the dimer's binding by 0.004 kcal/mol, from single precision.

## In a box

Two waters in 11.75 bohr with rev-vdW-DF2 in the field: three visits to the full grid (nine without the coarse stage),
the same energy to 1e-10. The force on a hydrogen is off the energy's slope by 7.2e-6 hartree/bohr at a step of 0.01
bohr and 2.2e-6 at 0.003: the level PBE's own forces are at.
