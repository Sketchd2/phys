# Splitting a molecule's polarisability among its atoms: the candidates reviewed

Owner's request, 2026-12-04: "Check all the candidates, and review the results." Measured with
`examples/split_candidates.rs` on water, methanol and ethanol; the full output of each is
`species/<name>/split-<name>.out`, and every energy it used is in `split-<name>.cache`.
Which form the law takes is the owner's decision; this records what was measured.

## What was compared

All at Hartree-Fock, the one level every candidate's data can be had at, with the same
induced-dipole model (`induction::molecular_polarisability`) and the same Levenberg-Marquardt
fit on logs:

| candidate | fitted to | unknowns |
|---|---|---|
| tensor/class | the molecule's 3x3 tensor (what `phys-polar` does now) | one per symmetry class |
| tensor/element | the same tensor | one per element |
| partition | each atom's own response to a uniform field, by Hirshfeld partition of the density change | one per class |
| probe | the induction energy of a point charge (q = 0.1) at 5.0 bohr from the nearest atom | one per class |
| pairs | the pair files' Hartree-Fock induction, `E_hf(cp) - E_HL` | one per class |

Scored on probe charges at 4.0 and 6.5 bohr, which no candidate was fitted to: the rms error
of the predicted induction energy, relative to the rms of the true one.

## Results

Held-out error, 4.0 bohr / 6.5 bohr:

| candidate | water | methanol | ethanol |
|---|---|---|---|
| tensor/class | 15.8% / 5.7% | 11.5% / 10.0% | 10.3% / 6.0% |
| tensor/element | 15.8% / 5.7% | 11.1% / 9.9% | 9.5% / 4.7% |
| partition | 21.0% / 10.6% | 14.8% / 9.3% | 18.7% / 14.3% |
| **probe** | **8.1% / 5.6%** | **3.3% / 4.0%** | **4.1% / 3.0%** |
| pairs | 57.7% / 688% | 25.2% / 29.7% | fails (NaN) |

How far each misses the molecule's own tensor (rms over the 9 components, bohr^3), and the
probe fit's mean against the true mean:

| candidate | water | methanol | ethanol |
|---|---|---|---|
| tensor/class | 0.032 | 0.000 | 0.000 |
| tensor/element | 0.032 | 0.008 | 0.203 |
| partition | 0.200 | 1.18 | 2.34 |
| probe | 0.510 (mean +10.1%) | 0.667 (mean +5.5%) | 0.614 (mean +3.2%) |
| pairs | 557 | 3.06 | 6.41 |

## Reading it

- **The probe fit predicts what a neighbouring charge feels best**, on every molecule and at
  both distances: 2-3 times smaller error than the tensor fit at 4.0 bohr, where neighbours in
  a liquid actually sit. It is not a lucky draw: it wins on all six held-out shells.
- **Its cost is the tensor.** Its molecular mean comes out 3-10% high, falling with size. A
  model that reproduces the near field exactly cannot also reproduce the uniform-field tensor
  exactly; the model (point dipoles, one per atom) is too simple for both.
- **The tensor fit is still underdetermined.** Ethanol's hydroxyl hydrogen comes out at
  0.097 bohr^3 (the other hydrogens 2.2-3.4), the same collapse that hung `phys-polar` on
  diethyl ether. One value per element avoids the collapse here and predicts about as well,
  but it did not cure diethyl ether (oxygen 0.000) or chlorobenzene (rms 3.8).
- **The partition is the most physical-looking and the least accurate.** Its atoms add up to
  the tensor (to 0.001), but once they are coupled through the dipole model the molecule
  over-responds by 4-12%, and it is worst at short range.
- **The pair files are not usable for this.** `E_hf(cp) - E_HL` carries more than induction
  (charge transfer, the clouds' own errors), so fitting polarisabilities to it runs away:
  water's oxygen to 974 bohr^3, an ethanol class to zero.

## Cost

- tensor fits: free (the 19 fields `phys-polar` already solves).
- partition: 6 extra Hartree-Fock solves.
- probe: two Hartree-Fock solves per position. Ethanol's 62 positions were 124 solves, about
  5.5 hours on one 4-core machine, 40 minutes on ten. For pentane or hexane it is several times
  that, and the probes are Hartree-Fock where the law's tensor is MP2.

## What a decision would need

The probe fit's own training data is the same kind of quantity it is scored on (at another
distance), which favours it; the tensor fits are scored on something they never saw. That is
the point of the test (the law uses these numbers for neighbours, not for uniform fields), but
it is worth knowing when weighing it.

Not measured, and the obvious next candidate if the owner wants one: **fit to the probes and the
tensor together**, so the mean is kept and the split is pinned by the near field. It also gives
a route to MP2: take the split's shape from Hartree-Fock probes and scale it to the MP2 tensor.
