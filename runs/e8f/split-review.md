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

The joint fit, measured below at the owner's request, is that candidate.

## Probes and tensor together (owner's request, 2026-12-04)

Added to `split_candidates`: one least squares over the training probes' fractional residuals
and the tensor's nine components relative to its mean, the tensor weighted by w (1, 3, 10).
Also "probe, scaled": the probe fit's split with every atom multiplied by one factor until the
model's mean is the tensor's. No new solves; all from the same cached energies.

Held-out error, 4.0 bohr / 6.5 bohr, and the model's mean against the true one:

| candidate | water | methanol | ethanol |
|---|---|---|---|
| tensor/class | 15.8 / 5.7%, exact | 11.5 / 10.0%, exact | 10.3 / 6.0%, exact |
| probe | 8.1 / 5.6%, +10.1% | 3.3 / 4.0%, +5.5% | 4.1 / 3.0%, +3.2% |
| **joint w=1** | 9.3 / 3.8%, +8.0% | **3.0 / 2.9%**, +2.5% | **3.9 / 1.5%**, +1.3% |
| **joint w=3** | 13.0 / 3.1%, +3.0% | 3.4 / 2.2%, +1.2% | 4.2 / 1.3%, +0.8% |
| joint w=10 | 15.4 / 5.3%, +0.4% | 5.3 / 3.0%, +0.3% | 5.3 / 2.1%, +0.2% |
| probe, scaled | 14.6 / 5.8%, exact | 5.4 / 3.2%, exact | 4.8 / 2.1%, exact |

- **Fitting both is better than either alone.** On methanol and ethanol, joint w=1 predicts the
  held-out probes as well as the probe fit at 4.0 bohr and better at 6.5 (ethanol 1.5% against
  3.0%), while its mean is 1-3% high instead of 3-6%. Adding the tensor does not cost the near
  field; it steadies the far one.
- **w=3 holds the mean to 0.8-3% and costs little** on the alcohols (4.0 bohr within 0.3 points
  of w=1). Water is where the two disagree most: its 4.0 bohr error rises from 8.1% to 13.0% as
  the tensor is pulled in, so for a three-atom molecule the point-dipole model cannot satisfy
  both and the weight is a real choice.
- **No class collapses** in any joint fit (the smallest is the hydroxyl hydrogen at 1.6-1.8
  bohr^3, against 0.097 from the tensor alone).
- **The individual values are still not unique.** Methanol's carbon moves 6.7 -> 3.3 -> 5.5
  bohr^3 across the weights while the predictions barely change; the probes pin what a
  neighbour feels, not each atom. That matters only if a per-atom value is read as physical.
- Scaling the probe split to the exact mean is worse than fitting jointly at every weight on
  the alcohols.

So, measured: **a joint fit at w between 1 and 3** gives the best near-field prediction with the
mean within a few per cent, and is free of the collapse. The weight, and whether it is taken to
MP2 by scaling to the MP2 tensor, are the owner's to choose.
