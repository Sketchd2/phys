# Overnight performance work, 2026-12-20 to 21

**The owner's instruction (2026-12-20 19:40 AEST):** after the profilers are complete (both methods), refine the
hotspots as the axioms allow, without needing the owner. Report at 06:00 AEST on 2026-12-21 (20:00 UTC on the 20th)
with what was optimised. Use child sessions for parallel testing.

**Times:** AEST (UTC+10) in anything written for the owner. Logs stay in UTC.

## Rules this work keeps

- **Axioms.**
  - Nothing tabulated that was not derived.
  - No special cases.
  - The physics is unchanged.
- **Every change is checked before it is committed.**
  - The fast tests that cover the code must pass.
  - A planted defect must fail them; record the number.
  - For a change meant to be bit-identical, compare a checksum.
  - Otherwise, measure the change at rounding level.
- **Slow tests and timing go to child sessions.**
  - Use a full commit id. A short one failed checkout twice on 2026-12-19/20.
  - Time old against new alternately, on one machine. Container-to-container noise is 10-15%.
- **Nothing is deferred silently.**
  - A problem found goes into this file and the report as found.
  - Anything beyond a speed change, such as a law, an accuracy trade, or a test that has to change meaning, waits
    for the owner.
- **Workload:** `CUT=0.1 box_cost 2 engine 100 <stages>` (8 waters), and the uncut basis where it matters.
- **Profiling:** `scripts/sample.sh` and `scripts/sample-report.py` (gdb, whole run), and the real-profiler child's
  method once it reports (claude/profiler-compare).

## Hotspots found (gdb whole-run sampler, cut 0.1, 2026-12-20)

| stage | time | where | idea |
|---|---|---|---|
| grid | 316 s | `periodic::share`, `grid::stratmann_s` (~all) | Stratmann's exact screening (a point near enough its own atom has share 1); stop the product at zero; distances between atoms computed per point |
| new | 333 s | the same `share` (~all) | the same fix |
| forces, grid electrostatics | 1025 s | `Harmonics::at` 30%, `Short::at` 14%, its closure 10%: the short-range potential's gradient by central differences, 6 of every 7 evaluations | analytic gradient of sum u_lm(r) Y_lm |
| forces, grid electrostatics | | `product_nt` 13%, `values` 7%, share_gradient/stratmann ~14% | needed work; maybe later |
| forces, one-electron | 300-330 s | after fbdfe370e (was 680) | Hermite tables |
| nuclear, build, xc | | being sampled now (c01b) | |

Smaller items seen in passing:
- `Short::at` allocates a `Vec` of four weights per call.
- `Harmonics::at` does atan2, plus sin and cos per m, where a recurrence on x/rho and y/rho would do.

## Status

**Profiling.** Both methods are complete (20:30 AEST). perf and the gdb sampler agree on every stage
(runs/e8f/hogg/profiler-compare.md). nuclear: Boys and Hermite. build: product_nt 32%, Harmonics/Short ~25%.
xc: product_nt 38%, basis values.

1. **ebb277679: Stratmann's screening in the box partition.**
   - Bit-identical: the grid checksum is unchanged.
   - Grid stage 76.9 s against about 320 s (one run, not alternated).
   - Tests pass; screening at mu > -0.3 fails four periodic tests.
   - A first version tested s == 1, was not bit-identical (shares of 1 + 2e-16), and was fixed before commit.
   - Verifying: session_016vymdwZD1QZJF7cf7qbpCd (claude/verify-screening).
2. **f8bb6f9f2: Harmonics::at's azimuth by recurrence; Short::at without a Vec.**
   - Rounding only.
   - Tests pass; a flipped sine sign fails two grid-Coulomb tests.
   - Verifying: session_016vymdzQxkXmsxZHY7grBEw (claude/verify-harmonics).
3. **957afcb1c: the analytic gradient of the short-range potentials** (forces' grid electrostatics, which used
   central differences at 1e-6, 6 of every 7 evaluations).
   - New unit tests: the harmonics' values match `at` to 9.1e-15; their gradient matches differences to 2.1e-7;
     the short gradient matches differences to 2.6e-8.
   - Both unit tests fail with the projection left out, and with a sign flipped.
   - the_box_electrostatic_gradient_is_its_derivative gives 9.60e-8 (9.64e-8 before), in 60 s; its label says
     about 10 min.
   - Verifying: session_016vymdzR1Ercwv9YC9hV5Ju (claude/verify-shortgrad).
4. **product_nt: tried AVX-512 and a 4x8 tile, dropped.**
   - The four-wide AVX kernel already runs at 18.0 GFLOP/s on one core. That is the ceiling for a separate multiply
     and add, four wide, at 2.3 GHz.
   - FMA would break the bit-identity, so it was not tried.
   - Measured with a microbenchmark (127 x 1031 x 1031) across 12 interleaved runs:
     - AVX-512 4x8: best 14.9 GFLOP/s;
     - AVX 4x4 (current): best 16.2 GFLOP/s;
     - AVX 4x8: best 16.6 GFLOP/s.
   - Bits were identical in all three (7925ed4872fbf5a7).
   - The host was noisy (10-18 GFLOP/s run to run). No variant beat the current one clearly, so nothing was
     committed.
5. **A fresh profile of HEAD (1bd64f940), every stage at cut 0.1, perf 19 Hz.** Ran alongside builds, so the times
   are inflated; the shares are what matter.

   | stage | s | top (innermost function) |
   |---|--:|---|
   | grid | 77.6 | share 92%, atoms_near 7% |
   | new | 119.1 | share 86% (260 s before the screening) |
   | nuclear | 213.0 | hermite_coulomb_into 27%, boys_tabulated 23%, product_nt 11% |
   | build | 337.2 | product_nt 39%, `at` 25%, at_shells 9% |
   | forces | 407.3 + 590.0 | share_gradient 18%, closures 30%, Hermite 15%, product_nt 12% |
   | xc | 84.4 | product_nt 44%, at_shells 14% |

6. **bbfa6d83c: a short potential's radial values stored node-major.**
   - Bit-identical: J and the grid gradient hash the same.
   - Planted defect (two rows swapped): the unit tests pass, because they only check self-consistency; two slow
     box_coulomb tests fail.
   - Timing: child session_016vymdxkJY76bTm3pWwyCFu (claude/verify-shortlayout).
7. **b3ae0c47b: a cell function zeroed by a nearer atom is found before its product** (share, share_gradient).
   - Bit-identical: grid weights and gradient hash the same.
   - Small case, alternated: grid 7.7/8.6 -> 1.9 s, new 4.1 -> 1.1 s.
   - Planted defect: three periodic tests fail.
   - Verifying: child session_016vymdzZHZSd6GtmL8oqJ8z (claude/verify-zerocell).
8. **8a081230c: the forces' adjoint source accumulated node-major.** This was the largest single line of the grid
   electrostatics, 17%.
   - Bit-identical.
   - Small case, alternated: 21.3/21.8 -> 16.4/18.4 s.
   - Gradient test 9.60e-8 as before; a planted defect gives 2.32e-2.
9. **6c4c8c584: the Legendre recurrence in Harmonics with l outermost.** The m chains were serial, with a
   division per step.
   - Bit-identical.
   - Small case, alternated: build 4.89/5.27 -> 3.93/4.44 s; grid electrostatics 17.8/20.1 -> 15.6/18.1 s.
   - Planted defect: both unit tests fail.
10. **e196b9404: the screened attraction from one Hermite recursion on the seeds' difference** (nuclear, and
    forces' one-electron).
    - Rounding-level. Against 60-digit arithmetic it is no worse than the two tables: worst 3.0e-15 against
      8.5e-15 of the table scale.
    - Cut 0.1, nuclear stage, alternated: 132.8/142.6 -> 100.0/107.6 s.
    - New unit test. A planted defect fails it and two screened-attraction tests.
    - Verifying, with 8a08123 and 6c4c8c5, plus the full suite and the slow gradient tests: child
      session_016vymdwJiNj5hBfgdZBfhJe (claude/verify-hermite-seeds).
11. **Profile of nuclear at 6c4c8c5, cut 0.1, line tables.** By the same run's clock, grid took 21 s and new
    39.7 s; at the start of the night they were 250 and 260 s.
    - nuclear: Hermite 26%, Boys 23%, product_nt 11%, basis values 9%, images_within 6%.
    - Both partition stages: share's remaining product loop about 60%, atoms_near about 25%.
12. **948f513bc: image ranges as arrays.** Bit-identical; grid and new 2-3% faster.
13. **c49a7fc2f: each nucleus's pull in one pass over its table** (forces, one-electron).
    - Bit-identical.
    - Cut 0.1, alternated: 228.4/229.0 -> 171.7/166.2 s.
14. **2ab80b929: each shell's coordinate powers once** (basis values: build, xc, forces).
    - Bit-identical.
    - Cut 0.1, alternated: build 187/164 -> 178/146 s; xc 92/78 -> 88/70 s.
15. **In test: product_nt_upper for the potential matrix** (build, nuclear). The block is symmetric and was
    averaged from both triangles. Now only the upper one is computed and mirrored. Rounding-level.
16. **End-to-end child:** 42c658995 against 2ab80b929, every stage, alternated:
    session_016vymdyU5FroKgu4CHq4Qd9 (claude/end-to-end).

17. **31857ea37: product_nt_upper for the potential matrix.** Rounding-level; E_J agrees to 17 digits.
    - Cut 0.1, alternated: nuclear 95.1/110.0 -> 88.1/100.8 s (7-8%).
    - Build is within noise. Its products are mostly the density on the Poisson grid, which this does not touch.

18. **5a240f806 verified locally:** full suite at 2b3940f9 fails only the six known tests.
19. **End-to-end in (2.50x, two pairs), and 31857ea verified** (full suite 641 pass, all 10 slow box tests). The
    report is written: runs/e8f/perf/REPORT-2026-12-21.md.
20. **Running:** an indicative uncut nuclear and build at b2f487e38, session_016vymdysY8jvugRvoZNErre
    (claude/uncut-nuclear-head). It is compared with 7698 s / 1045 s at 71e91bc51.

### Tried and dropped (measured, not committed)

- **AVX-512 / 4x8 tiles in product_nt:** no gain over the four-wide kernel, which is at its non-FMA peak.
- **Skipping Poisson-grid points whose adjoint weight c is zero, in the forces:** a probe found every one of
  289,972 points nonzero.
- **Gathering only q * r_own's atoms for the own-cell test** (bit-identical): grid and new within 2%. Not worth
  the code.
- **One reciprocal for at_with_gradient's 507 divisions by r:** no measurable gain on the small case (noise
  either way).
- **Reusing each batch's gathered D sub-block when the next batch has the same functions:** 4,727 distinct
  function lists in 8,192 Poisson batches. Only 18% match the batch a worker takes next, so under 1% of build.
- **Pruning images_within's search box by partial sums** (bit-identical, nuclear hash the same): 78.3/78.1 ->
  78.0/83.6 s, no gain.
- 5a240f806: the Hermite recursion as three loop nests. Bit-identical. 0.77x in isolation, about 5% of nuclear and of
  the one-electron gradient. Committed.

### For the owner (not done: each is an accuracy or interface choice)

- **A low-rank density:** the grid density sum_ij phi_i D_ij phi_j is most of build's product_nt (39%), half
  of xc's, and the forces' x = phi D.
  - An SCF density is 2 C C^T over the occupied orbitals: 40 for 8 waters, against about 1031 functions per
    batch.
  - Passing C rather than D would make that product about 25x cheaper, exactly, with no threshold.
  - It is an interface change through the solver.
  - The box_cost benchmark's density is full rank (0.11 diagonal, 0.01 blocks), so the benchmark would not
    show it.
- **Screening the forces' density product by contribution,** as xc already does with `skip`: an accuracy
  trade.

### Verification results in (merged)

| commit | what | measured by the child (cut 0.1, alternated) | values |
|---|---|---|---|
| ebb277679 | Stratmann screening | grid 256 -> 70.5 s (3.64x); new 269 -> 81.8 s (3.29x) | identical; tests pass |
| f8bb6f9f2 | harmonics recurrence | grid electrostatics 1.12x raw; build flat (untouched stages ran 10% slow on new) | identical to printed digits |
| 957afcb1c | analytic short gradient | grid electrostatics 848 -> 697 s (1.216x) | first atom within 3.8e-10 |
| bbfa6d83c | Short node-major | build 0.87, one-electron 0.92 (untouched; noise), grid electrostatics 0.90 | identical |
| b3ae0c47b | zero-cell pre-scan | grid 0.267, new 0.393, grid electrostatics 0.759 | identical; slow gradient tests pass |

## For the owner in the morning

- 20:12 AEST: the current-uncut forces rerun (old gradient code) was killed by a container restart after about 13 h
  in forces with nothing printed. Switching it to the faster gradient was blocked by auto mode. Settled at 21:35 AEST:
  the owner chose to estimate it rather than run it (STATE.md), and the session was told to stop.
