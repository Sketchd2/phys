# What a periodic water box costs at liquid density

Asked for before the 64-water box is attempted (`periodic.md`, pieces 1-5): the isolated water in a
30-50 bohr box took about 100 s to build its Poisson grid, and the question is what the box's
stages cost when the box is a liquid. Measurement only: nothing in `src/` was changed or
instrumented.

**Machine:** `nproc` 4 (Intel Xeon @ 2.10 GHz), 15.7 GB, no swap. Each configuration ran in its own
process, one at a time, so `VmHWM` ("peak") is that run's own. `/usr/bin/time` is not installed;
peak is read from `/proc/self/status` after each stage. Run to run the same stage varied by about
10% (the 8-water grid took 336.7, 296.6, 299.6 and 304.4 s in four runs); a one-minute `cargo build`
overlapped the start of the 27-water grid and the start of the 64-water grid.

**Program:** `examples/box_cost.rs` (`cargo run --release --example box_cost -- SIDE BASIS RADIAL
STAGES`). Logs: `box-cost/*.log`.

**Waters:** oxygens on a simple cubic lattice, spacing 203^(1/3) = 5.877 bohr (one water per 203
bohr^3), offset half a spacing from the cell's corner, so the edges are 11.754, 17.631 and 23.509
bohr for 2^3, 3^3 and 4^3 waters. Each water has `tests/box_coulomb.rs`'s shape (O-H 1.804 bohr,
O at the origin, H at (0, +-1.43, 1.1)), turned about its oxygen by a uniform random rotation
(Shoemake's quaternion from an xorshift generator seeded `0x9E3779B97F4A7C15`, drawn in lattice
order). O-O is 5.877 bohr everywhere; the closest atoms of different waters, by minimum image,
are 2.914, 2.559 and 2.763 bohr apart.

**Bases:** *small* is `tests/box_coulomb.rs`'s `water()` (exponents from 0.3, a d on O, a p on each
H): 33 functions per water, grid scales 1.0 (O) and 0.6 (H). *engine* is
`Molecule::problem(Functional::Pbe)`: 214 functions per water, and its own grid scales.

**Settings:** matrix grid `periodic::grid(radial 100, theta 16, prune)`; `BoxSpec { poisson:
PoissonSpec { radial, ..PoissonSpec::default() }, width: 1.5 }`, which is theta 16, lmax 12,
matrix_radial 100. "Radial 200" means only `radial` changed, as `tests/box_coulomb.rs` does, not
the (200, 24, 20) set of `examples/local_coulomb.rs`. Density for `build` and the
exchange-correlation: 0.11 on the diagonal and 0.01 within each water's own block, scaled to
tr(D S) = 10 per water with the box's overlap; exchange-correlation is PBE, closed shell, `skip`
0. The cluster comparison is the same waters with no images: `molecular_pruned(100, 16, prune)`
(Becke) and `GridCoulomb::new` / `build` at the same `PoissonSpec`, with the same density pattern
scaled by the cluster's overlap.

## Measured, small basis

Seconds; peak in GB is the largest after that stage.

| stage | 8 waters | 27 waters | 64 waters | 8 to 27 | 27 to 64 |
|---|---|---|---|---|---|
| cell functions | 264 | 891 | 2112 | | |
| `periodic::grid` (matrix / XC grid) | 336.7 (296.6-336.7) | 1197.7 | 3023.7 | N^1.04-1.15 | N^1.07 |
| its points | 530,584 | 1,802,406 | 4,286,084 | linear | linear |
| `BoxCoulomb::new`, radial 100 | 305.5 | 1180.3 | 3290.7 | N^1.11 | N^1.19 |
| its Poisson points | 924,008 | 3,129,728 | 7,432,237 | linear | linear |
| its reciprocal vectors (half space) | 3021 | 10,188 | 24,250 | linear (volume) | linear |
| `BoxCoulomb::nuclear` | 3.71 | 13.52 | not run | N^1.06 | |
| one `BoxCoulomb::build` | 49.1 | 234.4 | 785.4 | N^1.28 | N^1.40 |
| one `exchange_correlation_screened` | 3.64 | 13.04 | not run | N^1.05 | |
| its images and batches | 0.64 | 2.94 | not run | | |
| `periodic::overlap_kinetic` | 0.01 | 0.03-0.05 | 0.11 | | |
| peak | 0.51 | 1.47 | 3.01 | | |

At radial 200 (8 waters): `BoxCoulomb::new` 582.5 s for 1,844,906 Poisson points (1.91x radial
100 for 2.00x the points), peak 0.63 GB; one `build` 50.5 s against 49.1 at radial 100.

The 64-water run did the grid, `new` and one `build` only, and finished in 118 min 20 s, inside the
two-hour limit by 100 s; `nuclear` and the exchange-correlation were not attempted at 64 for that
reason.

### `BoxCoulomb::new`, split from outside

`new` was not instrumented. Its stages were re-run separately, in its order, with the public
functions it calls (`periodic::share` over every atom's radial shells times its sphere,
`box_basis`, `box_batches` for each grid, `overlap_kinetic`); what is left of `new` after them is
the harmonics, the reciprocal vectors and one reciprocal sum (the nuclei's smooth potential at the
matrix grid).

| part of `new` (radial 100) | 8 waters | 27 waters |
|---|---|---|
| Stratmann share at the Poisson grid's candidate points | **310.6** (1,228,800 candidates) | **1172.2** (4,147,200) |
| `box_basis` | 0.01 (4865 functions, 2489 shells) | 0.04 (8742, 4426) |
| `box_batches`, Poisson grid | 0.90 (8192 batches, 227 functions each, at most 486) | 6.44 (32,768; 222; 528) |
| `box_batches`, matrix grid | 0.67 (8192; 232; 510) | 3.65 (16,384; 237; 562) |
| `overlap_kinetic` | 0.01 | 0.05 |
| sum | 312.2 | 1182.4 |
| `new` whole | 305.5 | 1180.3 |

The parts add up to `new` to within the run-to-run spread, so the rest (reciprocal vectors and one
reciprocal sum over the matrix grid) is a few seconds at most at 27 waters. **The share is 99% of
`new`.** Per candidate point it costs 1.01 ms of one core at 8 waters and 1.13 ms at 27: constant,
so `new` grows with the number of points, which is linear in N, with the constant set by how many
atoms and images each point's share has to look at. `periodic::grid` is the same function at the
matrix grid's points (2.5 ms of one core per kept point at 8 waters) and is likewise all share.

### Against the cluster (Becke)

| | 8 box | 8 cluster | 27 box | 27 cluster | 64 box | 64 cluster |
|---|---|---|---|---|---|---|
| matrix grid | 336.7 | 3.05 (722,963 points) | 1197.7 | 119.3 (2,234,507) | 3023.7 | 1729.1 (5,060,463) |
| `new` | 305.5 | 5.95 | 1180.3 | 184.2 | 3290.7 | 2626.9 |
| one `build` | 49.1 | 6.05 | 234.4 | 78.6 | 785.4 | 612.5 |
| peak | 0.48 | 0.51 | 1.30 | 1.47 | 3.01 | 3.05 |

The box's grids cost 110x and 51x the cluster's at 8 waters, 10x and 6.4x at 27, and 1.75x and
1.25x at 64: the box grows linearly and the cluster's Becke grid and `GridCoulomb::new` as N^3.0
and N^2.8 from 8 to 27 and N^3.1 from 27 to 64, so the ratio closes with size and would cross
somewhere beyond 64. One build costs 8x the cluster's at 8 waters, 3x at 27 and 1.3x at 64 (the
cluster's build grows as N^2.4 from 27 to 64, the box's as N^1.4). The cluster's 64-water run used
112 min of CPU in 83 min of wall time on 4 cores, so most of its time is serial; the box's stages
used 3.9 of the 4 cores (458 min of CPU in 118 min). (The energies differ
by construction: the box is in the `G != 0` convention.)

## Engine basis (214 functions per water)

| 8 waters, engine basis | |
|---|---|
| `periodic::grid` | 299.6 and 304.4 s, 521,077 points, 0.09 GB (the same as the small basis: the share does not see the basis) |
| `BoxCoulomb::new`, radial 100 | 392.0 s, points (914,299, 521,077, 3021), **peak 12.42 GB** |
| `BoxCoulomb::nuclear` | **killed** by the kernel (out of memory, 15.7 GB) before it printed |
| box functions the matrix grid sees | **299,676** (61,047 shells) for 1712 in the cell, against 4865 for 264 with the small basis |
| matrix batches | 17.4 s; 4096 batches of 127 points, **110,287 functions each** (at most 133,477), against 232 with the small basis |
| one value per kept function per point | 460 GB |

The engine basis's diffuse primitives reach far enough (`shell_reach` at the batches' 1e-12 screen)
that each of its shells has on average 141 images within reach of the grid, against 17 for the
small basis, and every point's batch carries 110 thousand functions. Nothing past `new` fits in
this machine's memory at 8 waters, so the engine basis was not tried at 27 or 64.

## Where the time goes

- **Setup: Stratmann's share, in both grids.** It is 99% of `BoxCoulomb::new` and all of
  `periodic::grid`, at about 1 ms of one core per candidate point, measured. Why, from reading `periodic::share`
  rather than measured: each point enumerates every atom and image within `q^2` times its nearest
  atom's distance (`q` = 4.56, so about 20 times), and for each competing atom loops over that
  whole list; at liquid density the nearest atom is close, but the number of atoms and images in
  that sphere is set by the density, not by the box. So both stages are linear in N
  with a large constant: 64 waters spent 50 min on the matrix grid and 55 min on the Poisson grid
  on 4 cores.
- **Per step: the Coulomb build.** 49, 234 and 785 s for 8, 27 and 64 waters, rising as N^1.3 to
  N^1.4, and the same at radial 100 and 200 (49.1 and 50.5 s at 8 waters), so it is not the Poisson
  grid's point count. It was timed whole; which of its parts (the radial solves, the short
  potential summed over images at the matrix grid, the reciprocal sum, the matrix) grows faster than
  linearly was not separable from outside. One reciprocal sum over the matrix grid is a few seconds
  at 27 waters (from `new`'s remainder), so it is not that one.
- **The rest is small** with the small basis: `nuclear` 3.7 and 13.5 s, exchange-correlation 3.6
  and 13.0 s, `overlap_kinetic` and the batches under 10 s, all linear.
- **Memory** is modest with the small basis (3.0 GB at 64 waters) and does not fit with the engine
  basis at 8 waters, because of the number of image functions per point.

## The engine basis after folding and per-primitive screening (2026-12-16)

Two changes since the table above, both exact: each box batch folds its images into the cell
functions they stand for (`Batches::values`), and the short-range nuclear attraction screens each
primitive pair by its own product. 8 waters, engine basis, matrix grid radial 100.

| | uncut | cut 0.05 | cut 0.1 |
|---|---|---|---|
| functions per water | 214 | 165 | 137 |
| image functions a batch sees | 110,287 | 16,470 | 6,898 |
| functions a batch carries, folded | 1,647 (at most 1,710) | not run | not run |
| `BoxCoulomb::new`, folded | 468 s, peak 9.2 GB (out of memory before) | not run | not run |
| screened attraction, (primitive pair, image, nucleus) before | not finished in 20 min of counting | 2.7e11 | 3.4e10 |
| the same, screened by each primitive pair's own product | | 5.7e9 (47x fewer) | 1.3e9 (26x fewer) |
| screened attraction, time (per-primitive) | not finished | 2008 s | 368 s |

Before the per-primitive screen, the uncut nuclear matrix ran 70 minutes without finishing, and the
0.1 cut's screened attraction more than 40. Logs: `box-cost/8-engine-*`.

## The twelve sets, collated (2026-12-21)

The owner asked on 2026-12-19 for the current method and three variants at cuts 0, 0.05 and 0.1. The variants are 2a
hybrid, 2b narrow nuclei (nuclear width 0.75) and 2c combined. The workload is
`CUT=<cut> box_cost 2 engine 100 ...`: 8 waters, the engine basis, 4 cores, one cloud container each. Each set's own
write-up is in `box-cost/<method>-cut<cut>.md`.

**Where each number comes from:**
- Stages through build are from each set's first run, at 2bfeead3f for the current method and e39eb790 for the
  variants.
- Current uncut is the exception. Its nuclear and build are from current-cut0-nuclear.md, at 71e91bc51, after the
  nuclear restructure, the tabulated Boys function and the Hermite arrays.
- Forces and xc are from the reruns after the owner's gradient fix. Most ran at 10d546eb, which has the analytic
  partition gradient and the primitive-pair screen. Narrow uncut ran at 2b27479a, which adds fbdfe370e's
  one-electron gradient (verified 2.14x faster at cut 0.1).
- Current uncut's forces and xc were **estimated, not run**, by the owner's decision of 2026-12-20 21:35 AEST,
  because they would have measured the old gradient:
  - one-electron about 44,000 s (5x the hybrid's, the ratio measured at cut 0.05);
  - grid electrostatics about 2,300-2,600 s;
  - xc about 550 s.

Seconds:

| method | cut | grid | new | nuclear | build | forces 1e | forces grid | xc | E_xc | total | source of forces/xc |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|--:|---|
| current | uncut | 324.1 | 418.6 | 7,698 | 1,045 | *~44,000* | *~2,300-2,600* | *~560* | | *~56k* | nuclear and build at 71e91bc51; forces and xc estimated |
| current | 0.05 | 346.2 | 405.6 | 1,983 | 346.9 | 4,633 | 1,313 | 168.7 | -27.438740 | 9,196 | forces, xc at 10d546eb |
| current | 0.1 | 264.9 | 280.5 | 381.4 | 177.1 | 645.9 | 693.9 | 71.3 | -28.659112 | 2,515 | forces, xc at 10d546e |
| 2a hybrid | uncut | 274.6 | 356.3 | 17,315 | 856.0 | 8,955 | 2,583 | 566.4 | -26.040327 | 30,906 | forces, xc at 10d546eb |
| 2a hybrid | 0.05 | 288.6 | 320.1 | 832.6 | 270.4 | 934.3 | 1,084 | 148.2 | -27.438740 | 3,878 | forces, xc at 10d546eb |
| 2a hybrid | 0.1 | 348.0 | 381.1 | 222.8 | 186.9 | 430.4 | 843.7 | 87.8 | -28.659112 | 2,501 | forces, xc at 10d546eb |
| 2b narrow | uncut | 281.5 | 367.4 | 30,328 | 918.7 | 11,574 | 2,385 | 512.4 | -26.040327 | 46,367 | forces, xc at 2b27479a (fbdfe370e's one-electron gradient) |
| 2b narrow | 0.05 | 255.3 | 282.8 | 823.8 | 261.5 | 1,420 | 1,103 | 170.0 | -27.438740 | 4,316 | forces, xc at 10d546eb |
| 2b narrow | 0.1 | 251.9 | 271.2 | 150.5 | 151.5 | 257.1 | 771.9 | 83.8 | -28.659112 | 1,938 | forces, xc at 10d546eb |
| 2c combined | uncut | 307.7 | 402.7 | 14,440 | 911.9 | 4,964 | 2,295 | 511.4 | -26.040327 | 23,834 | one run, forces and xc at 10d546e |
| 2c combined | 0.05 | 362.7 | 446.0 | 637.8 | 374.6 | 750.6 | 1,474 | 174.2 | -27.438740 | 4,220 | forces, xc at 10d546e |
| 2c combined | 0.1 | 320.8 | 381.6 | 186.9 | 178.1 | 300.3 | 899.5 | 86.4 | -28.659112 | 2,354 | forces, xc at 10d546e |

**Reading it:**
- The cut decides almost everything. Uncut, nuclear alone is 2-8 h and the forces' one-electron half 1.4-12 h. At
  0.1 no stage takes more than 15 min.
- E_xc depends only on the cut. Every method agrees to the printed digits at each cut, since the methods differ only
  in the electrostatics.
- The numbers above are a snapshot of the code as of 2026-12-19/20. The overnight work of 2026-12-20/21 cut most
  stages again (runs/e8f/perf/REPORT-2026-12-21.md). At cut 0.1, with the current method:
  - grid 265 -> about 20 s;
  - new 280 -> about 32 s;
  - nuclear 381 -> about 90 s;
  - forces 1340 -> about 560 s.

  The end-to-end measurement is runs/e8f/perf/end-to-end.md.
