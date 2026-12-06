# Can the exchange-correlation build be made local? (2026-12-06)

The timing (`timing8.txt`) put exchange-correlation at three-fifths of a projected 64-water step,
growing as N^3.04 over 1 to 4 waters. The linear solver still calls the dense solver's
`scf::exchange_correlation` unchanged, and `linear/mod.rs` plans stage 2 as making it local, "so no
step is worse than linear". Before building that, `examples/xc_reach.rs` measured how many basis
functions each grid batch must carry, with no solve, so it reaches sizes the solver cannot.

The build costs about `points x k^2` per batch (`X = Phi D` and `Phi^T A`, `k` the batch's functions),
so `sum np k^2` is its work. Over 1, 2, 4 waters that work grows by 7.6x and 7.0x per doubling
(exponents 2.92, 2.81), against the measured time's 3.41 and 2.67: the model accounts for the time.

## Batches on the current basis

A function is kept where its value-and-gradient bound (the one `scf::Batches` uses, at 1e-12) can
exceed `tau` anywhere in the batch's box. Mean `k` per point, and work in units of 1e9:

| waters | functions | points | k at 1e-12 | 1e-8 | 1e-4 | work 1e-12 | 1e-8 | 1e-4 |
|---|---|---|---|---|---|---|---|---|
| 1 | 214 | 72,922 | 182 | 178 | 170 | 2.7 | 2.7 | 2.5 |
| 2 | 428 | 143,478 | 357 | 345 | 315 | 20.7 | 19.6 | 17.1 |
| 4 | 856 | 272,310 | 692 | 656 | 576 | 145.5 | 132.5 | 105.3 |
| 8 | 1,712 | 512,305 | 1,354 | 1,261 | 1,066 | 1,019 | 893 | 656 |
| 16 | 3,424 | 964,510 | 2,599 | 2,384 | 1,926 | 6,928 | 5,881 | 3,936 |

At 16 waters a point still sees 76% of all functions, and 8 to 16 waters is still 6.8x (exponent
2.77). Screening at 1e-8 saves 15% there and at 1e-4, far looser than anything the Coulomb skip
measured as safe, 43%; neither changes the growth. A local exchange-correlation build cannot reach
linear scaling at these sizes on this basis, because nothing in it is local yet.

## Why: the basis reaches 20-40 bohr

`examples/xc_reach_shells.rs`, one water's 54 shells. Most carry a primitive of exponent 0.025-0.05,
and the hydrogens' d shells go to 0.0111. Where the bound falls below 1e-8:

| reach at 1e-8 | shells |
|---|---|
| over 30 bohr | hydrogen d, exponent 0.0111 (four shells, 24 functions) |
| 20-30 bohr | 12 shells (O p, d, f with 0.025-0.033; H p, d with 0.028-0.033) |
| 10-20 bohr | most of the rest |

Neighbouring waters are about 5.5 bohr apart, so a 64-water cluster, about 30 bohr across, is
inside the reach of most of the basis.

## With the diffuse primitives left out of the bound (an estimate, not a basis)

`FLOOR=a`: primitives with exponent below `a` are left out of the bound, so a shell made only of
them drops out. Nothing is renormalised; this estimates the reach of a basis without them, not that
basis's accuracy. Work at 1e-8, units of 1e9:

| waters | current | floor 0.05 | floor 0.1 | k at 1e-8, floor 0.1 |
|---|---|---|---|---|
| 4 | 132.5 | 71.6 | 43.6 | 363 |
| 8 | 893 | 455 | 245 | 635 |
| 16 | 5,881 | 2,745 | 1,225 | 1,043 |

Floor 0.1 cuts the 16-water work to a fifth, and 8 to 16 waters grows 5.0x (exponent 2.3) rather than
6.8x: the functions start to stop reaching across the cluster, but at 16 waters they still do.

## What this means

- Screening the exchange-correlation sums the way `PoissonSpec::skip` screens the Coulomb's would
  give a constant factor, about 15% at 1e-8, not a change of exponent.
- How local the build can be is set by the basis, and which basis the liquid uses is the owner's
  decision (`linear/mod.rs`). The same diffuse functions are behind the four-water cycle
  (`grid-coulomb.md`) and probably the eight-water near-dependence (`timing8.txt`).
- A cluster has grid points far outside it, in batches whose boxes are large and see every function.
  A periodic box (stage 3) has none; this measurement does not separate how much of `k` they carry.
