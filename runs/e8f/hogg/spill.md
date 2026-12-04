# Spilling the fitted-Coulomb table to disk vs rebuilding it

For Hogg Method 1. `timing.md` found that at 4 waters the liquid's Coulomb time is dominated by
rebuilding the 27% of the three-centre table that does not fit in half of free memory. That
measurement had no `PHYS_SPILL_DIR` set. This file measures the same solve with the remainder
spilled to disk instead.

**Machine:** `nproc` 4, Intel Xeon Processor @ 2.30GHz, 15.7 GB (16,473,424 kB), no swap. Disk:
`/dev/vda`, ext4, a 252 GB virtual block device with 56 GB free. This is **not** the machine
`timing.md` was measured on, which was a 2.10GHz Xeon. Compare the two rows below with each other,
not with `timing.md`.

**Program:** `examples/hogg_timing.rs` without changes, built with `cargo build --release --example hogg_timing`. Each run used
`hogg_timing runs/e8d/ewald/core_B7/bulk-water-298.snap <tag> --sizes 4 --out runs/e8f/hogg/spill.txt`.
The two runs went one after the other on this machine, never at the same time:

- (a) `liquid298-rebuild`, with no `PHYS_SPILL_DIR`. It ran from 22:07:28 to 22:19:37 UTC.
- (b) `liquid298-spill`, with `PHYS_SPILL_DIR=/tmp/spill-hogg` (empty at the start, on `/dev/vda`)
  and `PHYS_SPILL_MAX_GB=10`. It ran from 22:20:12 to 22:27:09 UTC.

The raw lines are in `spill.txt`.

## Measured

The cluster is the same four molecules in both runs (0, 47, 15, 17): 856 functions and 3748
auxiliary functions, with 842 kept. Times are in seconds.

| run | iter | total | setup | integrals | grid | Coulomb | xc | diag | peak GB | energy (Ha) |
|---|---|---|---|---|---|---|---|---|---|---|
| (a) rebuild | 12 | 729.10 | 4.38 | 42.30 | 0.40 | **345.99** | 249.56 | 68.48 | 8.408 | -305.5649935258 |
| (b) spill | 12 | 416.54 | 4.53 | 55.90 | 0.36 | **73.79** | 210.36 | 64.67 | 8.668 | -305.5649935258 |

- **Coulomb:** rebuild / spill = 345.99 / 73.79 = **4.69×**. Spilling saves 272.2 s of Coulomb
  time, 22.7 s per iteration.
- **Total:** 729.10 / 416.54 = **1.75×**.
- **Integrals** went up by 13.6 s, because the spill file is written inside `Fitted::new`, which
  falls in `timing[0]`. The file was written once. It grew to its full size between about 22:20:50
  and 22:21:12, sampled every 5 s.
- **Energy** is the same to all 10 printed decimals, as it should be, since the spill holds exact
  64-bit values. Both runs converged in 12 iterations.
- **Bytes on disk:** the spill file `phys-fit-<pid>-0.bin` was **2,878,464,000 B (2.88 GB)**.
  That is under the 10 GB cap. It is the 27% of the table that did not fit in memory, so the whole
  table is about 2.88 / 0.267 ≈ 10.8 GB.
- **Read speed** of that file after the run, measured with `dd bs=64M`:
  - `iflag=direct` (bypasses the page cache): **2.7 GB/s**
  - through the page cache, with the file already cached: **7.8 GB/s**

  The file was left in `/tmp/spill-hogg` after the process exited. This note records that and
  changes nothing about it.
- **xc** was 39 s faster in (b) with identical work. I do not know why. It may be run-to-run noise
  on a shared virtual machine. Treat about 15% as the noise level on one part between two runs.

## What this implies, and what is inferred

Everything below is **inferred**, not measured.

- **The reads in (b) were probably served from RAM, not from the disk.** The process peaked at
  8.7 GB on a 15.7 GB machine, which leaves room for the 2.9 GB file to stay in the page cache
  after it was written. `free` after the run showed 5 GB in buff/cache. Each iteration reads
  2.88 GB. Over 12 iterations that is 34.5 GB, which takes about 4 s at the cached rate or about
  13 s at the direct-disk rate. Either way it is a small part of the 73.8 s of Coulomb in (b).
  The ratio measured here is therefore the case where the spill fits in the page cache.
- **Rebuilding costs about 20× more per byte than reading from disk on this machine.** Rebuilding
  2.88 GB cost 22.7 s per iteration, which is about 0.13 GB/s, against 2.7 GB/s for direct reads.
  This assumes that the cost per rebuilt byte at larger sizes is similar to the cost at 4 waters.
  Screening changes with size, so that is not certain.
- **At 8 waters (liquid)** the `--table` probe in `timing.md` stored 9.3% of the table. The table
  is then roughly 8 GB / 0.093 ≈ 85 GB, and roughly 77 GB of it would have to go to disk. That has
  three consequences:
  - The default 40 GB cap would refuse it, and so would the 10 GB cap used here. The decision is
    all or nothing: when the remainder is over the cap, *all* of it is rebuilt, not just the part
    over the cap (`Fitted::new_within_spill`).
  - This disk has 56 GB free, which is also too little.
  - The file could not stay in the page cache, so every iteration would read about 77 GB at
    roughly 2.7 GB/s, about 29 s per iteration. Rebuilding the same 77 GB at 0.13 GB/s would take
    about 600 s per iteration.

  So spilling should still win by about 20×, but only on a machine with more than about 80 GB of
  local disk and a cap raised to match. If the virtual disk is slower than `dd` shows when it is
  not cached on the host, the per-iteration time grows in proportion.
- **At 16 waters and above** the table grows with a memory exponent of about 2.5 (`timing.md`):
  roughly 480 GB at 16 waters and roughly 2.7 TB at 32 waters. Spilling then turns into a question
  of how much disk there is and how fast it reads. At a few GB/s the read time per iteration
  reaches minutes and then tens of minutes. That is still well under a rebuild, but it is no longer
  small next to xc and diagonalisation.
