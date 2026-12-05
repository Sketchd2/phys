# The grid Coulomb (Becke multicentre Poisson), measured

`electrons::linear::poisson`, in the linear solver, against the exact and fitted Coulomb.
Snapshot `runs/e8d/ewald/core_B7/bulk-water-298.snap`; run with
`target/fast/examples/local_coulomb SNAP N grid 200` (grid 200 radial, 24 theta, lmax 20).

| waters | full fit (Eh) | grid (Eh) | grid - fit | Coulomb s | total s | peak GB |
|---|---|---|---|---|---|---|
| 1 | | -76.3877861961 | at the exact answer | 78 | 83 | |
| 2 | -152.7773964168 | -152.7773911560 | +5.3e-6 | 473.8 | 502.6 | 2.675 |

On one water the fit sits 1.7e-6 below exact Coulomb, so the 2-water grid is within about
2e-6 of exact. Grid convergence on one water's E_J: +8.8e-5 (70,12,8), +5.8e-5 (100,16,12),
+5.1e-6 (150,20,16), +1.5e-8 (200,24,20).

Cost: 2 waters is 6x one water's Coulomb time. The potential is evaluated at every grid point
from every atom's expansion, O(points x atoms), so it grows as N^2 until the far field goes
through a local expansion (FMM). 4 and 8 waters run on a child to measure the curve.
