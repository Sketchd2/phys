# Box cost: narrower nuclear Gaussians (0.75), engine basis, uncut, 8 waters

**Settings:** `CUT=0 NUCLEAR_WIDTH=0.75 target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`
on branch `claude/box-narrow-cut0` (`src/` as checked out, unchanged). The split line reads `compensating width 1.5,
nuclear width 0.75, grid below 0`. 8 waters, edge 11.754 bohr, engine basis, 1712 functions (214 per water), 432 shells,
uncut. Matrix grid radial 100, Poisson radial 100 (theta 16, lmax 12). See `../box-cost.md` for the configuration.

**Machine:** `nproc` 4, 15.7 GB, no swap. Run started 07:21:47 UTC on 2026-12-19, alone on the machine; the stages
used all 4 cores (393% CPU when sampled).

| stage | time (s) | peak VmHWM (GB) | printed |
|---|---|---|---|
| `periodic::grid` | 281.46 | 0.093 | 521,077 points |
| images | box_basis 0.02, matrix batches 17.08 | 4.235 | 299,676 image functions (61,047 shells); 4096 batches of 127 points, 1647 functions each, at most 1710; 6.87 GB of values |
| `BoxCoulomb::new` | 367.43 | 9.212 | points (914,299, 521,077, 3021) |
| `BoxCoulomb::nuclear` | **30,327.76** (8 h 25 min) | 10.608 | tr V D = -28.154292 |
| one `build` | 918.73 | 10.608 | E_J = 2.197325 |
| forces | stopped, see below | | |
| xc | not reached | | |

## What went wrong

- **forces and xc were stopped, by the owner's decision.** At 14:00 UTC the owner decided to fix the box forces (the
  one-electron gradient lacked the energy's primitive-pair screen, and the partition gradient was taken by numerical
  differences) and rerun forces separately, at commit `10d546eb` on `claude/e8f-orchestrator`. This run reached
  `forces` after the build line (about 16:23 UTC) and printed nothing further. Stopping it was blocked by this session's
  auto-mode permission check. The container was then restarted while the session was idle, which ended the process.
  Its forces and xc numbers do not exist. The grid-to-build numbers above are kept.
- The forces and xc rerun at `10d546eb` (`grid,new,forces,xc`, same environment) goes in
  `narrow-cut0-forces.log`, and its section is added below when it ends.

## Forces and xc at `10d546eb`: not finished

`CUT=0 NUCLEAR_WIDTH=0.75 /tmp/fix/target/release/examples/box_cost 2 engine 100 grid,new,forces,xc`, built from a
worktree at `10d546eb` (the analytic partition gradient and the gradient's primitive-pair screen), run from this
branch's directory. The split line reads nuclear width 0.75, grid below 0 both times.

| | attempt 1 (`narrow-cut0-forces-attempt1.log`) | attempt 2 (`narrow-cut0-forces-attempt2.log`) |
|---|---|---|
| started (UTC) | 21:12 | 21:38 |
| grid | 318.98 s, 0.093 GB | 247.96 s, 0.093 GB |
| new | 394.62 s, 8.782 GB | 325.28 s, 8.782 GB |
| forces | started about 21:24; the container restarted by about 21:33, nothing printed | started about 21:48; ran until the container restarted at 03:20:31, **about 5 h 31 min, nothing printed** |
| forces peak | not sampled | VmRSS = VmHWM 9.27 GB, flat from 21:49 to the end, with 6.7 GB of MemAvailable left |
| xc | not reached | not reached |

**The restarts were not this run running out of memory.** Attempt 2 was sampled every 10 s (VmRSS, VmHWM, MemAvailable)
into `narrow-cut0-forces-attempt2.mem`. Its last sample, ten seconds before the restart, has 9.27 GB resident and 6.7 GB still
available. The session's container restarted three times during this work (once while idle after 16:23, at about 21:33,
and at 03:20), which ended the run each time. Why it restarted was not measured from inside.

## Attempt 3, to the 12-hour limit

After the 03:20 restart the orchestrator confirmed (in a message sent at 01:12 and delivered after the restart) that
forces on the uncut basis is expected to be long, and said to carry on to the limit with the sampler running. For
comparison it gave the uncut fixed forces at 3.2 h for the hybrid (8955 + 2583 s) and 2.0 h for the combined method.
Attempt 3 (`narrow-cut0-forces-attempt3.log`, `-attempt3.mem`; attempt 2's files are now `-attempt2.log`/`.mem`):

| | attempt 3 |
|---|---|
| started (UTC) | 03:21:45 |
| grid | 279.48 s, 0.093 GB |
| new | 363.06 s, 8.782 GB |
| forces | started about 03:33; **stopped at the 12-hour limit, 09:10:24, after 5 h 37 min, nothing printed** |
| forces peak | VmRSS = VmHWM 9.27 GB, flat throughout, 6.7 GB available |
| CPU | 23 h 03 min of CPU in 5 h 48 min of wall time (3.97 cores) |
| xc | not reached |

**Forces at width 0.75, uncut, did not finish within the 12-hour limit counted from 21:10.** Attempt 2 ran it for
5 h 31 min and attempt 3 for 5 h 37 min, about 11 h in all across two separate starts, and neither printed. Each attempt
recomputes forces from the beginning, so the stage takes more than 5 h 37 min on this machine, about 2.8 times the
combined method's uncut forces and 1.75 times the hybrid's. How much longer is not measured: forces does not report
partial progress, and the two halves (one-electron and grid electrostatics) are timed only when the whole stage ends.
**No forces values, half times, or xc time exist for this configuration.** I stopped attempt 3 myself at the limit
(`kill` of its own pid).

The orchestrator's messages lifting the limit (sent 03:48) and asking for a rerun on newer code (sent 09:05) reached
this session only at 09:11, after attempt 3 had been stopped. Attempt 4 runs on `2b27479a`, whose one-electron
gradient is 2.14x faster with identical forces (`fbdfe370e`), and has no time limit.

## Forces and xc at `2b27479a`: finished (attempt 5)

`CUT=0 NUCLEAR_WIDTH=0.75 /tmp/fix2/target/release/examples/box_cost 2 engine 100 grid,new,forces,xc`, built from a
worktree at `2b27479a` (the analytic partition gradient of `10d546eb`, plus `fbdfe370e`'s one-electron gradient,
2.14x faster with identical forces), with no time limit (the owner's decision). Attempt 4 on the same code started
09:12:54 UTC and was ended by a container restart at about 10:18, 52 min into forces, at a flat 9.27 GB with 6.7 GB
available (`narrow-cut0-forces-attempt4.log`/`.mem`). Attempt 5 (`narrow-cut0-forces.log`, `.mem`) started 10:18 UTC
and finished at 14:30:00.

| stage | time | peak (printed, GiB) | printed |
|---|---|---|---|
| grid | 257.63 s | 0.093 | 521,077 points |
| new | 333.92 s | 8.782 | points (914,299, 521,077, 3021) |
| forces, one-electron | **11,574.29 s** (3 h 13 min) | | |
| forces, grid electrostatics | **2,384.61 s** (40 min) | 9.053 | |
| forces, both | 13,958.90 s (3 h 53 min) | 9.053 | net 7.01e-13; first atom (-0.736340, -0.202089, -0.249304) |
| xc, images and batches | 14.11 s | | 299,676 box functions, 4096 batches, 1647 functions each |
| xc, `exchange_correlation_screened` | **498.24 s** | 9.505 | E_xc = -26.040327 |

The printed peaks are VmHWM in GiB (kB / 1024^2). The sampler's kB agree: 9,492,392 kB (9.05 GiB) through forces and
9,966,648 kB (9.50 GiB) at the end. Memory was flat at 9.27 GB through the one-electron half and rose to 9.49 GB at
about 13:40 UTC, which is where the grid electrostatics began, by the printed times.

Against the earlier attempts: attempt 2 (10d546eb) and attempt 3 (10d546eb) ran forces 5 h 31 min and 5 h 37 min
without finishing. At 2b27479a the whole stage took 3 h 53 min, of which the one-electron half is 83%.
