# Relativity in single atoms

Running report (branch `claude/heavy-relativity`). Nothing here decides E10; it measures what the choice rests on.

**Next step:** write `src/electrons/relativity.rs` (radial solver: Dirac, spin-free Dirac, X2C, DKH2, ZORA), then part 2.

## 1. The atoms as they are

`element::derive(z, f, 1e-4)`, run by `examples/heavy_atoms.rs`; outputs in `logs/derive-*.txt`.

**Iron and nickel come out with no d electrons at all**, silver with three unpaired electrons and tin with none. Two
causes, both probed (`examples/heavy_spin.rs`, `logs/spin-probe.txt`):

1. The spin is chosen on a basis of s and p functions only, so an atom with an open d shell chooses the spin it would
   have if it could not have one.
2. At that spin, adding d functions makes the self-consistent field swing whole shells between 3d and 4s for ever
   (Fe with none unpaired: not converged in 500 steps). `derive` takes "not converged" as infinite energy, and so
   "d does not help". It has no way to put a fraction of an electron in each of two levels that meet, which is what the
   minimum is.

## 2. The exact reference

`src/electrons/relativity.rs` solves the radial Dirac equation for each j in a kinetically balanced basis of the same
`r^l exp(-a r^2)`. Against NIST (their functional, their speed of light) in `logs/nist.txt` and `tests/relativity.rs`:
tin's Dirac total -6165.265490 against -6165.265632, valence levels equal to the last printed digit (1e-6 hartree).
