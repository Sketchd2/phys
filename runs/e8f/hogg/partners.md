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

## Which exchange: the gas (2026-12-25, a third of the pairs)

Second virial coefficients, cm3/mol, from the pairs of `overnight/pairs.txt` (`partners/b2.py`): how much two molecules
attract, over every distance and orientation at once. Each partner on the PBE density, the grid (20, 10) without the
kink. The errors are the draw's own; the zero (below) adds perhaps 10 at 300 K.

| **carbon dioxide** | pairs | 300 K | 400 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| reference | | **-121** | **-60** | **-13** | **6** | **23** |
| PBE, no dispersion | 298 | 20 +- 2 | 34 +- 1 | 45 +- 1 | 49 +- 1 | 51 +- 0 |
| PBE exchange, DF1 kernel (unfitted) | 129 | -677 +- 21 | -342 +- 10 | -147 +- 5 | -81 +- 3 | -28 +- 2 |
| vdW-DF1 (revPBE) | 129 | -286 +- 12 | -159 +- 8 | -66 +- 4 | -29 +- 3 | 3 +- 2 |
| vdW-DF-cx | 129 | -210 +- 13 | -116 +- 8 | -44 +- 5 | -15 +- 3 | 10 +- 2 |
| vdW-DF2 (rPW86) | 129 | -140 +- 10 | -69 +- 7 | -15 +- 4 | 6 +- 3 | 23 +- 2 |
| rev-vdW-DF2 (B86R) | 129 | -72 +- 4 | -29 +- 3 | 6 +- 2 | 20 +- 1 | 32 +- 1 |

| **water with carbon dioxide** | pairs | 300 K | 400 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| reference | | **-187** | **-85** | **-24** | **-3** | **12** |
| PBE, no dispersion | 300 | -78 +- 5 | -30 +- 3 | 3 +- 2 | 15 +- 1 | 24 +- 1 |
| PBE exchange, DF1 kernel (unfitted) | 75 | -885 +- 72 | -372 +- 26 | -146 +- 10 | -81 +- 6 | -33 +- 4 |
| vdW-DF1 (revPBE) | 75 | -340 +- 21 | -176 +- 11 | -74 +- 6 | -37 +- 4 | -8 +- 3 |
| vdW-DF-cx | 75 | -263 +- 21 | -138 +- 12 | -57 +- 7 | -26 +- 5 | -2 +- 3 |
| vdW-DF2 (rPW86) | 75 | -259 +- 28 | -118 +- 13 | -39 +- 6 | -13 +- 4 | 7 +- 3 |
| rev-vdW-DF2 (B86R) | 75 | -163 +- 14 | -77 +- 8 | -22 +- 5 | -3 +- 3 | 13 +- 2 |

| **water** | pairs | 300 K | 400 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| reference | | **-1201** | **-349** | **-100** | **-44** | **-10** |
| PBE, no dispersion | 300 | -1156 +- 106 | -350 +- 26 | -101 +- 8 | -45 +- 5 | -10 +- 3 |
| PBE exchange, DF1 kernel (unfitted) | 100 | -3943 +- 624 | -947 +- 111 | -248 +- 24 | -120 +- 12 | -47 +- 6 |
| vdW-DF1 (revPBE) | 100 | -1039 +- 144 | -371 +- 42 | -122 +- 14 | -60 +- 8 | -19 +- 5 |
| vdW-DF-cx | 100 | -979 +- 133 | -343 +- 39 | -110 +- 13 | -52 +- 8 | -15 +- 5 |
| vdW-DF2 (rPW86) | 100 | -1641 +- 260 | -470 +- 59 | -131 +- 16 | -59 +- 9 | -16 +- 5 |
| rev-vdW-DF2 (B86R) | 100 | -1204 +- 182 | -367 +- 45 | -104 +- 14 | -45 +- 8 | -9 +- 5 |

References: water and carbon dioxide from their standard equations of state (IAPWS-95 and Span-Wagner, by CoolProp); the
mixed one is the classical value of a high-level surface (Hellmann 2019, table 1), good to 11 at 300 K. **Water's is a
quantum gas and ours a classical one of rigid molecules, which binds more.** The one published calculation of both on
the same accurate surface (Garberoglio et al., Faraday Discuss. 2018, table 1; CCpol, rigid) has, classical against
quantum, -1,330 against -1,061 at 300 K, -372 against -331 at 400, -99 against -93 at 600 and -41 against -40 at 800. **So
water's target here is about -1,330 to -1,460 at 300 K, -372 to -395 at 400, -99 to -108 at 600**, the second of each being the
measured value times the published ratio. The others are heavy enough for it to matter little.

- **Something is needed:** PBE alone has carbon dioxide *repelling* at 300 K.
- **Three are out:** the unfitted PBE-exchange form, published vdW-DF1 and vdW-DF-cx bind carbon dioxide two to five
  times too strongly, and the mixed pair 1.4 to 5 times.
- **Two are left, and neither is right for all three.** vdW-DF2 has carbon dioxide right at every temperature and
  water within its errors, and binds the mixed pair about 40% too strongly at 300 K. rev-vdW-DF2 has the mixed pair and
  water right within their errors, and carbon dioxide 40% short. Which is the better for water waits for water's errors
  and its quantum part.
- Nothing here is fitted by us. vdW-DF2's exchange was fitted by its authors to exchange energies; rev-vdW-DF2's has
  its small-gradient constant from the gradient expansion and its other from an older exchange's large-gradient limit.
- The same pairs serve every partner, so the *differences* between them are better known than the errors say.
- Still to come: the other 600 pairs, which would bring water's error at 300 K from about 16% to 9%.

### The zero

0.01 kcal/mol at every distance is about 14 cm3/mol at 300 K, so the pairs' zero has to be right to thousandths. A lone
molecule lying along a grid axis is 0.006 (PBE) to 0.017 off the rest, so the reference is forty orientations'
mean; and two molecules 30 A apart still have -0.005 (carbon dioxide), -0.003 (mixed), -0.004 (water) of the
solver's own, the same for every partner to 0.0001, which is taken off. Functions borrowed from the other molecule bind
carbon dioxide by at most 0.02 (ten pairs across the well; not measured for water).
