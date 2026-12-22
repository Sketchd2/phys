# Factoring the density before the noise is amplified (2026-12-22)

**Setting:** `Settings::clean_density`, on by default since 2026-12-22 by the owner's decision. **Probe:** `examples/clean_factor.rs`.

The purified projector `X` is nearly clean in the orthonormal basis; `D = Z X Z^T` amplifies what noise it has
where the basis is nearly dependent, and the density factor then refuses `D`. Here `X ~ U U^T` is factored first, at
the electron count's rank, `L = Z U` is made orthonormal in the overlap (three small Newton-Schulz steps), and
`D = L L^T`, `W = L (L^T F L) L^T` are used throughout.

Two hydrogen-bonded waters, engine basis, 11.75 bohr box, both routes solved to 1e-9:

| | cut 0.1 (274) | cut 0.05 (330) |
|---|---|---|
| factor accepted, direct | 0 of 44 | 0 of 46 |
| factor accepted, clean | 44 of 44 | 46 of 46 |
| remainder over largest diagonal, clean | 2e-16 | 1e-16 to 6e-16 |
| steps, both | 21 | 22 |
| energy, clean less direct (Ha) | -2.0e-11 | +2.0e-11 |
| largest force difference (Ha/bohr) | 5.1e-8 | **3.9e-5** |

The cut-0.1 column was run before `L` was made orthonormal; the cut-0.05 column is with it.

**The direct route's forces were the ones in error at 0.05.**
- The first oxygen's x slope, by central differences of the solved energy at 0.005 bohr: 0.0189240. Clean 0.0189302
  (6.1e-6 off), direct 0.0188909 (3.3e-5 off). What the 6.1e-6 is made of (the step's own truncation or not) was not
  separated.
- The dimer has a mirror plane. The force across it on the four atoms in it should be zero: clean 7.6e-11, direct
  2.5e-6. The mirrored hydrogens agree to 2.2e-11 clean, 2.0e-6 direct.

**Speed.** Alone and alternated, three steps, factor on against off, clean density both times, cut 0.05: Coulomb
25.6 -> 24.6 and 25.4 -> 22.4 s, exchange-correlation 7.3 -> 6.6 and 7.1 -> 6.3 s: 4 to 13%. The whole solves, run
two at a time: Coulomb and exchange-correlation 440 -> 396 s (0.05), 271 -> 243 s (0.1), 1.11x. The 1.33-1.45x
measured on eight waters used an exactly low-rank density, which this one is; it has not been measured in a solve at
eight waters, because of the next section.

## Found on the way: eight waters do not pass the solver's conditioning gate in the box

`max |Z^T S Z - I|` must be under 1e-6. This is the solver as it was, and does not depend on the density's route.

| box | functions | gate |
|---|---|---|
| 8 waters, 11.75 bohr, cut 0.1 | 1096 | 1.6e-6, refused |
| 8 waters, 11.75 bohr, cut 0.05 | 1320 | 1.0, refused |
| 2 waters, 7.40 bohr (the same density), cut 0.1 | 274 | 7.8e-6, refused |
| 2 waters, 11.75 bohr, uncut | 428 | 1.0, refused |

The earlier pass at 0.05 was for eight waters as a cluster (`examples/setup_check.rs`), not in a box. The timings of
the box's stages do not take a solve step, so they did not meet this.

## Tests

`tests/linear.rs::a_density_from_its_factor_is_the_same_density_and_a_cleaner_one`, on a nearly dependent basis:
direct `D S D - D` 3.2e-9, clean 1.1e-11. With the orthonormalising left out it fails (energy 7.7e-9 off).
