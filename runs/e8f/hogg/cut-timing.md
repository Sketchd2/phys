# The linear solver timed in the cut bases

Hogg Method 1 (`src/electrons/linear`) on 1, 2, 4 and 8 waters of `runs/e8d/ewald/core_B7/bulk-water-298.snap`. Water's
basis is cut by dropping every primitive with an exponent below 0.05 or below 0.1 (`PHYS_BASIS_CUT`, see `hogg/basis-cut.md`).
The settings are the uncut timing's: grid 100, Coulomb and exchange-correlation unscreened, 4 cores, 15 GB, one run at a time
(`cut-timing/run.sh CUT 1 2 4 8`, `PHYS_PROFILE=1`). The logs are in `cut-timing/`; the uncut numbers are from the "Timing on
the current code" section of `grid-coulomb.md` (`timing8.txt`). Which basis the liquid uses is the owner's decision. This
page only measures.

**Both cuts pass the conditioning gate at 8 waters, and both converge**, where the uncut basis aborts in setup. Each cut
basis takes about **twice the steps** of the uncut one: 19 to 32 steps against 9 to 12. A cut basis is cheaper per step
and dearer per solve at 0.05; at 0.1 it is cheaper either way at 4 waters (518.9 s against 625.5 s uncut).

## Cut at 0.05

| waters | functions | energy (Eh) | - uncut (Eh) | steps | converged | total s | peak GB |
|---|---|---|---|---|---|---|---|
| 1 | 165 | -76.3877226474 | +3.18e-6 | 20 | true | 16.1 | 0.093 |
| 2 | 330 | -152.7772660394 | +5.44e-6 | 23 | true | 108.8 | 0.248 |
| 4 | 660 | -305.5647844251 | +1.18e-5 | 26 | true | 841.4 | 0.824 |
| 8 | 1320 | -611.1447255511 | | 32 | true | 7733.3 (resumed, see below) | 3.092 |

**The 8-water run was resumed.** It was cut off by a two-hour time limit after step 25, and restarted from its breakpoint,
which held steps 1 to 24. The resumed run printed step 25's energy, -611.1446825684, identical to the first run's to every
digit. The first part's log is `c0.05-8.part1.log` and the resumed part is `c0.05-8.log`. Neither is one uninterrupted
run, so the figures are put together like this:

- **Per-stage means** use the first part's builds for steps 1 to 24 and the resumed part's for steps 25 to 32, so 32 builds
  for 32 steps, with step 25 counted once.
- **Total 7733.3 s** is the first part's stage times through step 24 (Coulomb 3873.1, exchange-correlation 1635.1,
  purification 304.3) plus the resumed run's total_s, 1920.8. That leaves out the first part's setup, which is about 1 s,
  and any time outside the three stages.
- **Peak 3.092 GB** is the resumed part's. The first part never printed a peak.

The first part's Poisson builds ran at about 111 s each late on, against about 96 s in the resumed part. The 8-water
Poisson mean of 100.4 s mixes the two.

Per step, by stage (seconds):

| waters | Poisson solve | potential | matrix | exchange-correlation | purification | Poisson points | potential points x atoms |
|---|---|---|---|---|---|---|---|
| 1 | 0.235 | 0.100 | 0.185 | 0.225 | 0.060 | 152,668 | 103,614 x 3 |
| 2 | 1.361 | 0.370 | 1.313 | 1.391 | 0.257 | 296,629 | 203,794 x 6 |
| 4 | 10.419 | 1.535 | 8.469 | 10.304 | 1.519 | 566,916 | 386,355 x 12 |
| 8 | 100.369 | 5.256 | 55.406 | 67.253 | 12.788 | 1,086,301 | 726,054 x 24 |

## Cut at 0.1

| waters | functions | energy (Eh) | - uncut (Eh) | steps | converged | total s | peak GB |
|---|---|---|---|---|---|---|---|
| 1 | 137 | -76.3876328839 | +9.29e-5 | 19 | true | 10.8 | 0.085 |
| 2 | 274 | -152.7771427770 | +1.287e-4 | 21 | true | 73.0 | 0.212 |
| 4 | 548 | -305.5646106144 | +1.856e-4 | 24 | true | 518.9 | 0.640 |
| 8 | 1096 | -611.1444933907 | | 27 | true | 3602.2 | 2.221 |

All four ran uninterrupted. At 8 waters the 0.1 cut is 2.32e-4 Eh above the 0.05 cut.

Per step, by stage (seconds):

| waters | Poisson solve | potential | matrix | exchange-correlation | purification | Poisson points | potential points x atoms |
|---|---|---|---|---|---|---|---|
| 1 | 0.158 | 0.100 | 0.100 | 0.158 | 0.037 | 152,668 | 103,614 x 3 |
| 2 | 0.976 | 0.386 | 0.948 | 0.990 | 0.143 | 296,629 | 203,794 x 6 |
| 4 | 6.896 | 1.429 | 5.779 | 6.671 | 0.750 | 566,916 | 386,355 x 12 |
| 8 | 50.433 | 5.919 | 32.959 | 37.922 | 5.341 | 1,086,301 | 726,054 x 24 |

## How the numbers were taken

The Coulomb stages are the means of the "grid Coulomb:" lines, one per build and one build per step. Exchange-correlation
and purification are each run's total divided by its steps. The log prints to 0.1 s, so the 1-water entries are only good
to about half their value:

- the potential (0.1 s in every build at both cuts);
- the 0.1 cut's 1-water matrix (0.1 s in every build);
- purification at 1 water.

Exponents that use 1 water are less certain for this reason, which is one reason to read the 2-8 fit beside the 1-8 one.

**The exchange-correlation build was made about a third faster since the uncut timing**, and the change is bit-identical.
Compare its exponent with the uncut one, not its absolute time. The other stages' absolute times are also smaller per step
than uncut at the same size, because the cut bases have fewer functions: 165 or 137 against 214 per water.

## Exponents and a projection to 64 waters

The pairwise columns are log2 of the ratio between consecutive sizes. The fits are least squares on log time against log N.
The uncut fit is over 1, 2, 4 only, because the uncut 8 waters did not run.

The 64-water projection is the 8-water time times 8 to the fitted exponent (64 = 8 x 8). The uncut projection was the
4-water time times 16 to its 1-4 exponent: **about 161,000 s, or 45 h, a step**.

### Cut at 0.05

| stage | 1 -> 2 | 2 -> 4 | 4 -> 8 | fit 1-8 | fit 2-8 | uncut fit 1-4 | 64 waters per step, fit 2-8 | fit 1-8 |
|---|---|---|---|---|---|---|---|---|
| Poisson solve | 2.53 | 2.94 | 3.27 | 2.92 | 3.10 | 2.83 | 63,573 s | 43,081 s |
| potential | 1.89 | 2.05 | 1.78 | 1.92 | 1.92 | 1.72 | 282 s | 285 s |
| matrix | 2.83 | 2.69 | 2.71 | 2.74 | 2.70 | 2.72 | 15,187 s | 16,413 s |
| exchange-correlation | 2.63 | 2.89 | 2.71 | 2.76 | 2.80 | 3.04 | 22,602 s | 20,728 s |
| purification | 2.10 | 2.57 | 3.07 | 2.58 | 2.82 | 2.24 | 4,501 s | 2,718 s |
| **step** | | | | | | | **106,145 s (29.5 h)** | **83,225 s (23.1 h)** |

### Cut at 0.1

| stage | 1 -> 2 | 2 -> 4 | 4 -> 8 | fit 1-8 | fit 2-8 | uncut fit 1-4 | 64 waters per step, fit 2-8 | fit 1-8 |
|---|---|---|---|---|---|---|---|---|
| Poisson solve | 2.63 | 2.82 | 2.87 | 2.78 | 2.85 | 2.83 | 18,728 s | 16,269 s |
| potential | 1.95 | 1.89 | 2.05 | 1.96 | 1.97 | 1.72 | 356 s | 345 s |
| matrix | 3.24 | 2.61 | 2.51 | 2.77 | 2.56 | 2.72 | 6,761 s | 10,465 s |
| exchange-correlation | 2.65 | 2.75 | 2.51 | 2.65 | 2.63 | 3.04 | 8,984 s | 9,330 s |
| purification | 1.96 | 2.39 | 2.83 | 2.39 | 2.61 | 2.24 | 1,221 s | 774 s |
| **step** | | | | | | | **36,049 s (10.0 h)** | **37,182 s (10.3 h)** |

## What it shows

**Nothing has reached linear scaling by 8 waters.** Every stage's 4 -> 8 exponent is between 1.78 and 3.27. In both cuts the
Poisson solve, the matrix and exchange-correlation stay near N^2.5 to N^3. The potential stays near N^2. In the 0.05 cut,
the Poisson solve and purification steepen with size (3.27 and 3.07 from 4 to 8), so its 2-8 projection is the larger of
its two.

**Exchange-correlation is now flatter than it was uncut**: 2.76 or 2.80 (0.05) and 2.65 or 2.63 (0.1), against 3.04
uncut over 1-4. **The Poisson solve is the largest stage** at 8 waters in both cuts and in every projection.

**Projected to 64 waters, one step takes 23-30 h at the 0.05 cut and about 10 h at the 0.1 cut**, against about 45 h
uncut. A solve multiplies that by its step count:

- 32 steps at 8 waters for the 0.05 cut (rising with size: 20, 23, 26, 32);
- 27 steps for the 0.1 cut (19, 21, 24, 27);
- 12 for the uncut basis at 4 waters.

At the 8-water step counts the arithmetic per solve is:

| basis | per step at 64 waters | steps | per solve |
|---|---|---|---|
| 0.05 cut | 23-30 h | 32 | about 740-940 h |
| 0.1 cut | 10 h | 27 | about 270-280 h |
| uncut | 45 h | 12, its 4-water count | about 540 h |

So the 0.05 cut's doubled step count more than cancels its cheaper step. The 0.1 cut's still comes out at about half the
uncut figure. The step counts are still rising with size, so these are lower bounds. Why the cut bases need more steps was
not part of this measurement.

## Correction: the step counts (orchestrator, 2026-12-09)

The cut runs take about twice the uncut steps because they start from a different guess, not because of
the cut: `PHYS_BASIS_CUT` sets `problem.guess = None` (the free-atom guess is laid out for the full
basis), so a cut solve starts from the core Hamiltonian. The uncut basis started the same way
(`PHYS_BASIS_CUT=0`, which keeps every function and also drops the guess) takes **21 steps on one water
(26.6 s) and 26 on two (205.7 s)**, against 9 and 11 from the free-atom guess. On equal terms the 0.05
cut (20, 23) and the 0.1 cut (19, 21) take slightly fewer steps than uncut.

So compare **per step**, as the exponents and the 64-water per-step figures above do: about 23-30 h
(0.05) and 10 h (0.1) against 45 h uncut. The per-solve figures above mix the two guesses and overstate
the cuts' cost. In dynamics each solve starts from the previous step's density, so the guess matters
little there; a cut basis given a free-atom guess of its own would remove the difference for single solves.

## With the free-atom guess

The same runs repeated after the correction above: the same settings and script, but on the code where
`Problem::without_primitives_below` cuts the basis and carries the free-atom guess. The logs are in
`cut-timing-guess/`. All eight runs ran uninterrupted, with no resume. The energies match the first set to every printed
digit, apart from two that differ by 1e-10 Eh in the last digit: 0.05 cut at 2 waters (...0393 against ...0394), and
0.1 cut at 8 waters (...3908 against ...3907).

**From the guess, the cut bases take the uncut step counts**:

| waters | 0.05 cut | 0.1 cut | uncut |
|---|---|---|---|
| 1 | 9 | 9 | 9 |
| 2 | 11 | 10 | 11 |
| 4 | 12 | 11 | 12 |
| 8 | 13 | 13 | did not run |

### Cut at 0.05, free-atom guess

| waters | functions | energy (Eh) | steps | converged | total s | peak GB |
|---|---|---|---|---|---|---|
| 1 | 165 | -76.3877226474 | 9 | true | 7.0 | 0.092 |
| 2 | 330 | -152.7772660393 | 11 | true | 45.1 | 0.249 |
| 4 | 660 | -305.5647844251 | 12 | true | 370.0 | 0.838 |
| 8 | 1320 | -611.1447255511 | 13 | true | 2901.1 | 3.106 |

| waters | Poisson solve | potential | matrix | exchange-correlation | purification |
|---|---|---|---|---|---|
| 1 | 0.222 | 0.100 | 0.156 | 0.233 | 0.056 |
| 2 | 1.164 | 0.318 | 1.182 | 1.200 | 0.236 |
| 4 | 10.267 | 1.375 | 7.992 | 9.667 | 1.308 |
| 8 | 90.823 | 5.015 | 53.608 | 61.608 | 10.692 |

### Cut at 0.1, free-atom guess

| waters | functions | energy (Eh) | steps | converged | total s | peak GB |
|---|---|---|---|---|---|---|
| 1 | 137 | -76.3876328839 | 9 | true | 5.8 | 0.084 |
| 2 | 274 | -152.7771427770 | 10 | true | 33.1 | 0.210 |
| 4 | 548 | -305.5646106144 | 11 | true | 211.0 | 0.584 |
| 8 | 1096 | -611.1444933908 | 13 | true | 1622.9 | 2.117 |

| waters | Poisson solve | potential | matrix | exchange-correlation | purification |
|---|---|---|---|---|---|
| 1 | 0.200 | 0.100 | 0.111 | 0.178 | 0.033 |
| 2 | 0.930 | 0.320 | 0.930 | 0.950 | 0.130 |
| 4 | 5.945 | 1.227 | 5.245 | 5.855 | 0.700 |
| 8 | 46.708 | 5.138 | 32.192 | 34.923 | 4.792 |

The grid point counts are the first set's: Poisson 152,668 / 296,629 / 566,916 / 1,086,301, and potential 103,614 x 3 /
203,794 x 6 / 386,355 x 12 / 726,054 x 24. The means are taken in the same way as before, with one build per step.

### Exponents and the 64-water projection, free-atom guess

The 64-water projection is the 8-water time times 8 to the fitted exponent, as above.

| stage | 0.05: 1->2 | 2->4 | 4->8 | fit 1-8 | fit 2-8 | 0.1: 1->2 | 2->4 | 4->8 | fit 1-8 | fit 2-8 | uncut fit 1-4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Poisson solve | 2.39 | 3.14 | 3.15 | 2.92 | 3.14 | 2.22 | 2.68 | 2.97 | 2.63 | 2.83 | 2.83 |
| potential | 1.67 | 2.11 | 1.87 | 1.91 | 1.99 | 1.68 | 1.94 | 2.07 | 1.90 | 2.00 | 1.72 |
| matrix | 2.93 | 2.76 | 2.75 | 2.80 | 2.75 | 3.07 | 2.50 | 2.62 | 2.70 | 2.56 | 2.72 |
| exchange-correlation | 2.36 | 3.01 | 2.67 | 2.71 | 2.84 | 2.42 | 2.62 | 2.58 | 2.55 | 2.60 | 3.04 |
| purification | 2.09 | 2.47 | 3.03 | 2.52 | 2.75 | 1.96 | 2.43 | 2.78 | 2.39 | 2.60 | 2.24 |

| stage, 64 waters per step (s) | 0.05, fit 1-8 | 0.05, fit 2-8 | 0.1, fit 1-8 | 0.1, fit 2-8 |
|---|---|---|---|---|
| Poisson solve | 39,097 | 62,627 | 11,031 | 16,624 |
| potential | 264 | 314 | 267 | 331 |
| matrix | 18,275 | 16,377 | 8,891 | 6,556 |
| exchange-correlation | 17,416 | 22,663 | 6,982 | 7,784 |
| purification | 2,032 | 3,253 | 695 | 1,073 |
| **step** | **77,085 (21.4 h)** | **105,235 (29.2 h)** | **27,865 (7.7 h)** | **32,368 (9.0 h)** |

The per-step projections agree with the first set's (0.05: 23.1-29.5 h; 0.1: 10.0-10.3 h) to within the spread between
the two fits.

The 0.1 cut's 1-8 fit is lower here, 7.7 h against 10.3 h. Its Poisson solve's 1 -> 2 slope is 2.22, against 2.63 in
the first set, which lowers its 1-8 exponent. The 1-water stage times are near the log's 0.1 s print resolution, so the
2-8 fits are the steadier of the two.

The exchange-correlation and purification means are each run's total divided by its steps. With fewer steps, the early,
far-from-converged steps carry more weight in those means than in the first set.

### Per solve, from the free-atom guess

The per-solve figure is the per-step projection times the 8-water step count. The step count still rises slowly with size
(9, 11 or 10, 12 or 11, 13), so these are lower bounds.

| basis | per step at 64 waters | steps (8 waters) | per solve |
|---|---|---|---|
| 0.05 cut | 21.4-29.2 h | 13 | about 280-380 h |
| 0.1 cut | 7.7-9.0 h | 13 | about 100-117 h |
| uncut | about 45 h | 12 (4 waters; 8 did not run) | about 540 h |

On equal guesses, a single solve at 64 waters projects to about half the uncut cost at the 0.05 cut and about a fifth at
the 0.1 cut. The per-solve table in "What it shows" above mixes the two guesses, as the correction says; this one
replaces it.
