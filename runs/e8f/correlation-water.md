# Water's correlation energy, measured (owner's request, 2026-12-04)

What a picture of separate clouds (Hartree-Fock) leaves out: MP2 less Hartree-Fock, the
engine's own basis (214 functions a molecule) and frozen cores, at the geometries the fleet
already solved.

**One molecule** (`examples/correlation_energy.rs`): Hartree-Fock -76.0649629640 hartree,
MP2 correlation **-0.27631 hartree = -173.4 kcal/mol = -7.52 eV**, 0.36% of the total energy
and about 35 hydrogen bonds' worth, nearly all of it inside the molecule and the same in gas
and liquid.

**Between two molecules** (`species/water/full-water.txt`, 12 pairs, counterpoise; kcal/mol;
the separation is between the oxygens):

| O..O (A) | electrostatic | exchange | HF beyond both | HF total | MP2 total | correlation | uncorrected |
|---|---|---|---|---|---|---|---|
| 2.25 | -8.432 | 27.130 | -3.625 | 15.072 | 10.705 | -4.367 | -4.770 |
| 2.37 | -2.375 | 15.551 | -1.721 | 11.455 | 8.925 | -2.530 | -2.799 |
| 2.54 | -3.879 | 13.630 | -1.925 | 7.825 | 5.650 | -2.175 | -2.471 |
| 2.71 | -0.740 | 9.207 | -1.716 | 6.751 | 4.653 | -2.098 | -2.415 |
| 2.76 | -2.139 | 3.397 | -0.518 | 0.740 | -0.388 | -1.128 | -1.297 |
| 3.04 | -0.989 | 1.963 | -0.305 | 0.669 | -0.049 | -0.718 | -0.855 |
| 3.07 | -1.971 | 1.931 | -0.435 | -0.475 | -1.028 | -0.554 | -0.698 |
| 3.13 | -4.190 | 2.034 | -0.690 | -2.846 | -3.618 | -0.773 | -0.954 |
| 3.48 | 1.652 | 0.998 | -0.262 | 2.388 | 1.632 | -0.756 | -0.889 |
| 3.63 | -0.412 | 0.512 | -0.149 | -0.049 | -0.599 | -0.550 | -0.650 |
| 3.78 | -1.560 | 0.156 | -0.088 | -1.492 | -1.628 | -0.136 | -0.210 |
| 3.82 | -1.527 | 0.179 | -0.108 | -1.457 | -1.658 | -0.201 | -0.284 |

- Correlation is attractive in every pair: -0.14 to -4.37 kcal/mol.
- The most bound pair (3.13 A): 21% of its binding is correlation (-0.77 of -3.62).
- Two pairs (2.76 and 3.04 A) are repulsive at Hartree-Fock and bound only with correlation;
  at 3.63 A correlation is 92% of the binding.
- At contact (2.25-2.71 A) it is -2.1 to -4.4, 16-23% of the exchange repulsion: it offsets the
  wall, so a repulsion fitted to totals absorbs it.
- Counterpoise moves it by 0.07-0.40, a measure of what the basis still lacks.

Caveats: MP2 is second order in correlation (for water pairs it is usually close to the far
costlier coupled-cluster answer, which is not measured here); the interaction's correlation is
mostly dispersion but also corrects the electrostatics and induction; and the pairs are the
fleet's sampled geometries, not the dimer's minimum (O..O about 2.91 A).
