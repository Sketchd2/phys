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

## The screened build, measured (Settings::xc_skip, 2026-12-06)

Built at the owner's request (`src/electrons/linear/xc.rs`): each grid batch leaves out of its
**density** sums the functions whose bounded contribution keeps each spin's density within `skip`
and each gradient component within `2 skip` at every point. Its **matrix** sum is not screened. A
first version screened that too, by Cauchy-Schwarz within `skip` per element per batch. It passed
every bound on a converged density, but in the solve one water at 1e-6 went from -76.29 to -22.59
hartree in one step and never converged (`xcskip/matrix-screened-x1-1e-6.log`). The engine's basis is
nearly dependent (overlap's smallest eigenvalue 3.0e-9), and a matrix that is no potential's
is amplified along its near-null combinations. `PoissonSpec::skip` screens the Coulomb's matrix the
same way.

Grid 100, Coulomb unscreened, one run at a time (`xcskip/`; the four-water reference is `skip/s4-0.log`):

| waters | xc_skip | energy | - unscreened | steps | density work kept | xc s | total s |
|---|---|---|---|---|---|---|---|
| 1 | 0 | -76.3877258280 | 0 | 9 | 1 | 2.8 | 10.0 |
| 1 | 1e-8 | -76.3877258281 | -1e-10 | 9 | 0.947 | 2.9 | 10.0 |
| 1 | 1e-6 | -76.3877258347 | -6.7e-9 | 9 | 0.919 | 2.8 | 9.5 |
| 2 | 0 | -152.7772714761 | 0 | 11 | 1 | 33.4 | 84.9 |
| 2 | 1e-8 | -152.7772714762 | -1e-10 | 11 | 0.906 | 20.7 | 71.0 |
| 2 | 1e-6 | -152.7772714872 | -1.11e-8 | 11 | 0.846 | 19.7 | 68.7 |
| 4 | 0 | -305.5647961938 | 0 | 12 | 1 | 311.0 | 751.2 |
| 4 | 1e-8 | -305.5647961939 | -1e-10 | 12 | 0.868 | 230.1 | 642.1 |
| 4 | 1e-6 | -305.5647962001 | -6.3e-9 | 12 | 0.794 | 203.4 | 596.2 |

Every run converged in the unscreened run's steps. The energy moves 1e-10 at 1e-8 and under 1.2e-8
in total at 1e-6, on every size: far smaller than the Coulomb skip's (1.43e-7 at 1e-8 on four waters).

**Most of the time saved is not the screen.** With nothing screened (skip 1e-300) the new build gives
the same energy as `scf::exchange_correlation`, and is faster: two waters in the solve, 21.9 and 22.7 s
of exchange-correlation against 34.2 and 34.2 s (fast profile), 22.3 and 21.5 against 36.0 and 34.5
(release), with 1e-8 at 21.6. `examples/xc_compare.rs` on one density, two waters: identical to the
last bit (energy and every matrix element), 2.02 s against 3.24 s on four cores and 7.6 against 10.0 s
on one. Under callgrind (single-threaded) the new build executes about 13% *more* instructions
(18.9e9 against 16.7e9 inclusive), so the difference is how the two use memory, not their arithmetic;
the cause is not pinned down. The screen's own share at 1e-8 is about 3% on two waters.

So on four waters the build at 1e-8 takes 230 s against the dense build's 311 s (26% less), of which
the screen is a small part. The exponent is unchanged, as the reach measurement above said it would be.
