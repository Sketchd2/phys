# The grid Coulomb (Becke multicentre Poisson), measured

`electrons::linear::poisson`, in the linear solver, against the exact and fitted Coulomb.
Snapshot `runs/e8d/ewald/core_B7/bulk-water-298.snap`; run with
`target/fast/examples/local_coulomb SNAP N grid 200` (grid 200 radial, 24 theta, lmax 20).

| waters | full fit (Eh) | grid (Eh) | grid - fit | Coulomb s | total s | peak GB |
|---|---|---|---|---|---|---|
| 1 | | -76.3877861961 | at the exact answer | 78 | 83 | |
| 2 | -152.7773964168 | -152.7773911560 | +5.3e-6 | 473.8 | 502.6 | 2.675 |
| 4 | -305.5650000197 | killed (out of memory) | | | killed at 366 s | >14.0 (anon RSS at kill; 15 GB limit) |
| 8 | | not run | | | | projected >70 |

On one water the fit sits 1.7e-6 below exact Coulomb, so the 2-water grid is within about
2e-6 of exact. Grid convergence on one water's E_J: +8.8e-5 (70,12,8), +5.8e-5 (100,16,12),
+5.1e-6 (150,20,16), +1.5e-8 (200,24,20).

Cost: 2 waters is 6x one water's Coulomb time. The potential is evaluated at every grid point
from every atom's expansion, O(points x atoms), so it grows as N^2 until the far field goes
through a local expansion (FMM). The 4-water grid run was killed by the kernel's out-of-memory killer 366 s in, at 13.97 GB anonymous
RSS against a 15 GB machine, before its first SCF line; so memory, not time, is what stops it.
2 to 4 waters took peak memory up by more than 5.2x (2.675 GB to over 14.0 GB), an exponent of at
least 2.4, and 8 waters at that rate needs more than 70 GB, so it was not run. The full fit on
4 waters converged in 12 iterations: 859 s total, Coulomb 457.7 s, 8.403 GB peak.

Measured scaling of the grid Coulomb time: only 1 and 2 waters completed, giving 473.8 / 78 =
6.1x per doubling, an exponent of 2.6 from those two points. 4 and 8 waters give no time points,
so this exponent is not confirmed over the wider range. Raw last lines are in `grid-coulomb.txt`.

## Queued: a fast multipole method for the distant part (owner, 2026-12-05)

Behind the rest working: start it once the grid Coulomb runs four waters to the right answer and its
stages have been timed and tightened (child session "Hogg 1: grid Coulomb on 4 waters, timed and
sped up"). It replaces the every-atom-at-every-point potential sum, beyond where an atom's density
reaches, with multipole-to-local translations over a tree of boxes, so the potential stage becomes
O(N). It is only worth its complexity once the potential is the stage that grows fastest; at grid 100
it was not (1 -> 2 waters: Poisson solve 6.8x, matrix 8x, potential 4x).
