# How one PBE solve grows with the number of waters

For Hogg Method 1 (`runs/e8f/hogg-method-1.html`, "The cost, and the route to closing it"). The
three-week figure there was scaled by the cube of the basis from one ethanol Hartree-Fock solve.
This file replaces that scaling with timings measured on this engine.

**Machine:** `nproc` 4, Intel Xeon Processor @ 2.10GHz, 15.7 GB, no swap.
**Solve:** `Molecule::problem(Functional::Pbe)` and `scf::solve(&p, 200, 1e-10)`. This is the
engine's default basis, 214 functions per water, so 64 waters is 13,696 functions. Coulomb is
density-fitted.
**Program:** `examples/hogg_timing.rs`. Each size runs in its own process, so `VmHWM` is that
size's own peak. Raw lines are in `timing.txt` and the log is in `run.log`.
**Clusters:** the N molecules nearest molecule 0 of a snapshot, by nearest image, so each cluster
contains every smaller one. The task named `runs/e8f/species/water/liquid`, but the only snapshot
there is a vapour at 1130 K and 0.0196 g/cm³. The owner chose to time both that vapour and a real
liquid, `runs/e8d/ewald/core_B7/bulk-water-298.snap` (216 molecules at 1.0 g/cm³).

## Measured

Times are in seconds. Total = setup (building the problem) + the five parts of `Solution.timing`.

| set | N | functions | iter | total | setup | integrals | grid | Coulomb | xc | diag | peak GB | dominant |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| liquid 298 K | 1 | 214 | 9 | 14.3 | 6.4 | 1.8 | 0.05 | 0.49 | 4.7 | 0.74 | 0.22 | xc |
| liquid 298 K | 2 | 428 | 11 | 79.8 | 6.2 | 12.0 | 0.13 | 5.0 | 47.9 | 8.0 | 1.49 | xc |
| liquid 298 K | 4 | 856 | 12 | 1095 | 6.0 | 71.0 | 0.73 | **605.7** | 298.3 | 80.9 | 8.40 | Coulomb |
| vapour 1130 K | 1 | 214 | 9 | 13.1 | 6.1 | 1.4 | 0.05 | 0.53 | 4.2 | 0.74 | 0.22 | xc |
| vapour 1130 K | 2 | 428 | 10 | 64.0 | 6.7 | 12.3 | 0.14 | 4.3 | 33.0 | 7.0 | 1.44 | xc |
| vapour 1130 K | 4 | 856 | 10 | 610 | 7.4 | 73.9 | 0.70 | **291.5** | 150.5 | 66.2 | 8.36 | Coulomb |

Every solve converged. Size 8 was not run for either set, because the stopping rule fired:

- **Liquid 8:** predicted 15,033 s (4.2 h), over the 3 h limit.
- **Vapour 8:** predicted 5,805 s (1.6 h), which is within the time limit, but 48.6 GB, which is
  over the machine's memory. The probe below shows that memory prediction is wrong. The time
  prediction is too low for the same reason.

## Exponents (time ∝ N^p)

"All" is a least-squares fit over N = 1, 2, 4. "2→4" is the local exponent between the last two
sizes.

| part | liquid, all | liquid, 2→4 | vapour, all | vapour, 2→4 |
|---|---|---|---|---|
| total | 3.13 | 3.78 | 2.77 | 3.25 |
| integrals | 2.65 | 2.57 | 2.86 | 2.59 |
| grid | 1.93 | 2.49 | 1.90 | 2.32 |
| Coulomb | 5.14 | **6.93** | 4.55 | **6.08** |
| exchange-correlation | 3.00 | 2.64 | 2.58 | 2.19 |
| diagonalisation | 3.39 | 3.34 | 3.24 | 3.25 |
| peak memory | 2.61 | 2.49 | 2.61 | 2.54 |

## Coulomb's jump is the memory budget, not a scaling law

`Fitted::new` stores as much of the three-centre table as fits in half of free memory. On this
machine that is about 8 GB. Every Coulomb build rebuilds the rest. The `--table N` mode of the same
program measured how much is stored:

| set | N | stored fraction | peak GB |
|---|---|---|---|
| liquid | 2 | 1.000 | 1.35 |
| liquid | 4 | 0.733 | 7.68 |
| liquid | 8 | 0.093 | 8.28 |
| vapour | 4 | 0.841 | 7.75 |
| vapour | 8 | 0.122 | 8.31 |

At 4 waters, 27% of the liquid table and 16% of the vapour table was rebuilt on every iteration.
That is why Coulomb went from 1→2 at p ≈ 3.3 to 2→4 at p ≈ 6–7.

Peak memory does not keep growing. It stops at the budget, and the excess turns into rebuild time.
So vapour 8 would have peaked at about 8 GB, not 48.6 GB. Its time would have exceeded 5,805 s,
because 88% of its table would be rebuilt on every iteration. The memory exponent of 2.5 is
therefore how big the table is *if stored*, not what the process will use.

Liquid is about twice as dear as vapour at 4 waters: Coulomb 606 against 292 s and xc 298 against
150 s. The basis is the same, and 12 iterations against 10 explains only part of the difference.
Overlap screening removes less where molecules touch.

## Projection to 64 waters (13,696 functions), liquid

This takes each part's own measured local exponent from the liquid set, applied from N = 4 out
to 64 (×16). It is a projection from three measured sizes; no size above 4 was measured.

| part | basis | seconds at 64 |
|---|---|---|
| integrals | p = 2.57 | 8.7e4 (1.0 d) |
| grid | p = 2.49 | 7e2 |
| exchange-correlation | p = 2.64 | 4.5e5 (5.2 d) |
| diagonalisation | p = 3.34 | 8.6e5 (9.9 d) |
| Coulomb, table stored | p = 3.34 (1→2, fully stored), from N = 2 | 5.3e5 (6.1 d) |
| **sum, table stored** | | **1.9e6 s, about 22 days** |

- **What storing the table would take:** peak memory grows at p = 2.49, so 8.4 GB × 16^2.49 ≈
  8,400 GB, about 8 TB.
- **On a 16 GB machine,** the table is rebuilt every iteration. Coulomb's 2→4 exponent of 6.9
  then gives 1.3e11 s. That number has no meaning as a cost, but it shows that on any machine
  short of terabytes, the Coulomb rebuild is the wall, not the eigensolver.
- **A single power law** over all three liquid points (p = 3.13) gives 5.5e6 s, about 64 days.
  The 2→4 total exponent (3.78) gives 3.9e7 s. Both mix the stored and rebuilt regimes.

So the three-week estimate is about right only if a machine can hold an 8 TB table. Even then,
diagonalisation, which scales as N^3.3, is the largest part. On ordinary memory, a 64-water solve
cannot be done this way.

Not measured here:

- **Periodicity:** these are clusters, and a box has neighbour images.
- **How iterations grow past 12.**
- **Any size above 4.** Liquid 8 is predicted at more than 4 h and was not run under the 3 h rule.
  Running it would give the first measured point fully in the rebuilt regime. Whether to run it is
  the owner's call.
