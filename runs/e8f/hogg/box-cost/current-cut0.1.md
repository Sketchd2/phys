# The periodic box's current method at 8 waters, engine basis, cut 0.1 (in progress)

**Run in progress. This is an interim record.** The final version replaces it.

**Settings:** `CUT=0.1 target/release/examples/box_cost 2 engine 100 grid,images,new,nuclear,build,forces,xc`
at commit 2bfeead (folding and per-primitive screening in). 8 waters, edge 11.754 bohr, engine basis
cut at exponent 0.1: 1096 functions (137 per water), 304 shells. Matrix grid radial 100, theta 16;
`BoxSpec` radial 100, theta 16, lmax 12, width 1.5. Density as in `../box-cost.md`.

**Machine:** `nproc` 4 (Intel Xeon @ 2.30 GHz), 15.7 GB, no swap. Started 2026-12-19 07:05:49 UTC.
Log: `current-cut0.1.log`.

| stage | time (s) | peak (GB) | |
|---|---|---|---|
| `periodic::grid` | 264.86 | 0.093 | 521,077 points |
| images and matrix batches | 0.01 + 3.27 | 0.413 | 51,029 box functions (13,652 shells); 4096 batches of 127 points, 1031 functions each folded (at most 1094) |
| `BoxCoulomb::new` | 280.46 | 0.962 | points (914,299, 521,077, 3021) |
| `BoxCoulomb::nuclear` | 381.39 | 1.494 | tr V D -94.418273 |
| one `build` | 177.14 | 1.494 | E_J 13.781249 |
| forces | not finished | RSS 1.12 | more than 3.4 h so far, about 3.9 cores busy |
| xc | not reached | | |
