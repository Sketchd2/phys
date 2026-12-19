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
