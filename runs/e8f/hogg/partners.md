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

## Which exchange: the gas (2026-12-25)

Second virial coefficients, cm3/mol, from the pairs of `overnight/pairs.txt` (`partners/b2.py`, energies in
`partners/pairs/`): how much two molecules attract, over every distance and orientation at once. Each partner on the
PBE density, the grid (20, 10) without the kink. The errors are the draw's own; the zero (below) adds perhaps 10 at 300 K.

| **carbon dioxide** | pairs | 300 K | 400 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| reference, classical | | **-121** | **-60** | **-13** | **6** | **23** |
| PBE, no dispersion | 298 | 20 +- 2 | 34 +- 1 | 45 +- 1 | 49 +- 1 | 51 +- 0 |
| PBE exchange, DF1 kernel (unfitted) | 250 | -687 +- 16 | -345 +- 7 | -147 +- 4 | -80 +- 2 | -28 +- 1 |
| vdW-DF1 (revPBE) | 250 | -286 +- 10 | -158 +- 6 | -65 +- 3 | -28 +- 2 | 3 +- 1 |
| vdW-DF-cx | 250 | -212 +- 10 | -117 +- 6 | -44 +- 4 | -15 +- 3 | 10 +- 2 |
| vdW-DF2 (rPW86) | 250 | -138 +- 7 | -67 +- 5 | -14 +- 3 | 7 +- 2 | 24 +- 1 |
| rev-vdW-DF2 (B86R) | 250 | -73 +- 3 | -29 +- 2 | 6 +- 1 | 20 +- 1 | 32 +- 1 |

| **water with carbon dioxide** | pairs | 300 K | 400 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| reference, classical | | **-187** | **-85** | **-24** | **-3** | **12** |
| PBE, no dispersion | 300 | -78 +- 5 | -30 +- 3 | 3 +- 2 | 15 +- 1 | 24 +- 1 |
| PBE exchange, DF1 kernel (unfitted) | 300 | -835 +- 36 | -366 +- 13 | -147 +- 5 | -81 +- 3 | -33 +- 2 |
| vdW-DF1 (revPBE) | 300 | -317 +- 11 | -166 +- 6 | -70 +- 3 | -35 +- 2 | -6 +- 1 |
| vdW-DF-cx | 300 | -241 +- 11 | -129 +- 6 | -53 +- 3 | -24 +- 2 | -0 +- 1 |
| vdW-DF2 (rPW86) | 300 | -264 +- 15 | -123 +- 7 | -43 +- 4 | -15 +- 3 | 6 +- 2 |
| rev-vdW-DF2 (B86R) | 300 | -158 +- 7 | -75 +- 4 | -22 +- 2 | -2 +- 2 | 13 +- 1 |

| **water** | pairs | 300 K | 400 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| reference, classical | | **-1,330 to -1,460** | **-372 to -395** | **-99 to -108** | **-41 to -47** | **-9 to -11** |
| PBE, no dispersion | 300 | -1156 +- 106 | -350 +- 26 | -101 +- 8 | -45 +- 5 | -10 +- 3 |
| PBE exchange, DF1 kernel (unfitted) | 300 | -4024 +- 386 | -961 +- 75 | -255 +- 17 | -125 +- 8 | -51 +- 4 |
| vdW-DF1 (revPBE) | 300 | -924 +- 64 | -353 +- 21 | -126 +- 8 | -65 +- 5 | -23 +- 3 |
| vdW-DF-cx | 300 | -934 +- 66 | -341 +- 20 | -117 +- 7 | -59 +- 5 | -20 +- 3 |
| vdW-DF2 (rPW86) | 300 | -1582 +- 142 | -466 +- 35 | -136 +- 11 | -64 +- 6 | -19 +- 3 |
| rev-vdW-DF2 (B86R) | 300 | -1217 +- 106 | -375 +- 27 | -111 +- 9 | -51 +- 5 | -13 +- 3 |

References: carbon dioxide from its standard equation of state (Span-Wagner, by CoolProp), its quantum part small; the mixed
one the classical value of a high-level surface (Hellmann 2019, table 1), good to 11 at 300 K. **Water is measured as a
quantum gas and ours is a classical one of rigid molecules, which binds more.** The one published calculation of both on
the same accurate surface (Garberoglio et al., Faraday Discuss. 2018, table 1; CCpol, rigid) has, classical against
quantum, -1,330 against -1,061 at 300 K, -372 against -331 at 400, -99 against -93 at 600 and -41 against -40 at 800. The
range above is from that to the measured value (IAPWS-95: -1,201, -349, -100, -44, -10) times the ratio.

- **Something is needed:** PBE alone has carbon dioxide *repelling* at 300 K.
- **Three are out:** the unfitted PBE-exchange form, published vdW-DF1 and vdW-DF-cx bind carbon dioxide two to six
  times too strongly.
- **Two are left, one on each side.** vdW-DF2 binds all three a little too much, rev-vdW-DF2 all three too little,
  except hot water:

| off the reference | 300 K: CO2 | mixed | water | 600 K: CO2 | mixed | water |
|---|---|---|---|---|---|---|
| vdW-DF2 | -17 (14%) | -77 (41%) | -120 to -250 (8-19%) | -1 | -19 | -28 to -37 |
| rev-vdW-DF2 | +48 (40%) | +29 (16%) | +110 to +240 (8-17%) | +19 | +2 | -3 to -12 |

- Functions borrowed from the other molecule are still in these: about 0.035 kcal/mol a bound pair for water (seven
  pairs), 0.03 mixed (seven) and 0.02 at most for carbon dioxide (ten). Without them everything binds 3 to 6% less at 300 K,
  which helps vdW-DF2 and not the other.
- Nothing here is fitted by us. vdW-DF2's exchange was fitted by its authors to exchange energies; rev-vdW-DF2's has
  its small-gradient constant from the gradient expansion and its other from an older exchange's large-gradient limit.

### The zero

0.01 kcal/mol at every distance is about 14 cm3/mol at 300 K, so the pairs' zero has to be right to thousandths. A lone
molecule lying along a grid axis is 0.006 (PBE) to 0.017 off the rest, so the reference is forty orientations'
mean; and two molecules 30 A apart still have -0.005 (carbon dioxide), -0.003 (mixed), -0.004 (water) of the
solver's own, the same for every partner to 0.0001, which is taken off.
