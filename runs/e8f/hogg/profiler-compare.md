# A real sampling profiler against the gdb sampler

Is `scripts/sample.sh` (gdb attached every few seconds) telling the truth
about where box_cost spends its time? Here it is compared with perf on the
same binary and the same two workloads. The binary is
`CARGO_PROFILE_RELEASE_DEBUG=line-tables-only cargo build --release --example box_cost`
at 42c6589, on one 4-core container (kernel 6.18.44-fc, `perf_event_paranoid` 2).

- **Test A:** `target/release/examples/box_cost 1 small 50 grid,new,forces`
- **Test B:** `CUT=0.1 target/release/examples/box_cost 2 engine 100 grid,new,forces`

Each test was run once under perf and once under `scripts/sample.sh <pid> <out> <log> 2`,
one run at a time, with nothing else running. Test A was also run three times
with no profiler.

## Verdict

**The two methods agree on what dominates every stage**, in both tests. At the
function level the top entries match in order. In test B they agree to within
1 to 3 percentage points. In test A they differ by up to 8 points, which is
what gdb's 21 to 81 busy thread-samples per stage allow. At the line
level, the same eight or nine lines lead every grid and new stage in both
methods. Lines of a few per cent change places, and the tenth place differs.

- **grid and new are the same work.** About 47% of the time is in
  `grid.rs:197-205 stratmann_s` and 38-40% in `periodic.rs:191-195 share`,
  with 11% in `periodic.rs:184 {closure#1}`. `BoxCoulomb::new` spends about 97%
  of its time weighting its own Poisson grid's points with `periodic::share`,
  the same partition code the grid stage runs. Both methods show this.
- **forces, test A:** `poisson.rs at` (47-53%), then `box_coulomb.rs:131 at`
  (13-15%). Lines 209 and 214 lead in both methods.
- **forces, test B:** `poisson.rs at` 23% in both, `hermite_coulomb_into` 10%
  in both, then `box_coulomb.rs at`, `one_electron_pair_gradient` and
  `linalg.rs:430 product_nt_body` at 8.4-9.5% each. The top ten functions are
  the same ten in both methods, and every one agrees to within 0.7 points.

**Where they differ:**

1. **Resolution.** gdb took 39 samples of test A and 716 of test B. perf took
   31,087 and 284,161. With gdb, test A's new stage is 6 samples (21 busy
   thread-samples). That is enough for its top two functions and nothing else.
   Below about 3%, gdb's ranking is noise. perf still resolves entries of 0.2%.
2. **Cost.** gdb slowed test A by 16% (2 s interval). perf slowed it by 2.7%.
   Details are below.
3. **Idle time.** gdb samples every thread, including blocked ones, so it
   reports waiting directly. In test A that is the main thread, one per sample.
   perf samples on `task-clock`, which fires only on a running thread, so a
   blocked thread never appears. perf shows idleness only as missing samples.
   Busy threads per sample agree: test B forces 3.84 from perf (186,134 over
   988 s at 49 Hz) against 3.78 from gdb (1,756 over 464). Test B grid is 3.93
   against 3.92.
4. **`grid.rs:0`.** perf puts about 2% of the grid and new stages on line 0 of
   `stratmann_s`. These are instructions the line table gives no line.
   gdb resolves a stopped thread's PC through its own lookup and never reports
   line 0, so those samples land on a neighbouring line.
5. **Stage boundaries.** gdb reads them from the log as it runs. For perf they
   are computed from the printed durations. Test B's durations leave 2.6 s of
   its 1508 s untimed, so perf's boundaries drift up to 2.6 s late. That is
   about 1% of the shortest stage. The script assigns samples past the last
   boundary to the last stage, and samples before `basis_s` to setup.

## Recommendation

**Use perf by default.** It costs 2-3% rather than 16% and gives 100 to 200
times the busy thread-samples. Its stage times are close to an unprofiled run's, so one
perf run serves as both the timing and the profile. Run it with
`--call-graph dwarf`, and rank with `scripts/perf-samples.py` and
`scripts/sample-report.py`, not with `perf report`. In this binary perf's own
report is misleading in two ways: perf 6.8 does not demangle Rust's v0 symbols,
and grouped by symbol it folds inlined code into its caller. It puts 43.8% of
test A on `share` because `stratmann_s` is inlined into it.

**Use gdb when:**
- perf is not installed and installing a package is not possible. gdb needs
  nothing beyond itself.
- you need to attach to a run that is already going and cannot be restarted.
  `perf record -p PID` does this too, but only where perf is installed.
- you want to see idle and waiting threads directly.
- the run is long and the recording must stay small. gdb wrote 0.3 MB
  compressed for test B. perf wrote a 2.3 GB recording at 49 Hz, which
  converts to a 3.5 MB trimmed text file.

At its 4 s default, gdb's cost would be roughly halved, to about 9%, and its
sample count halved with it. It is not "a few per cent", as `sample.sh`'s header
says. Each attach stops the process for about 0.4 s: the 2 s runs cycled every
2.41 s in both tests.

## Getting a profiler working here

### samply: installs, but `record` refuses

`cargo install samply` builds and installs samply 0.13.1 in about 2 minutes.
`samply record --save-only -o prof.json.gz -- <command>` then exits with
code 1 before recording:

```text
'/proc/sys/kernel/perf_event_paranoid' is currently set to 2.
In order for samply to work with a non-root user, this level needs
to be set to 1 or lower.
You can execute the following command and then try again:
    echo '1' | sudo tee /proc/sys/kernel/perf_event_paranoid
```

This check is samply's own. The session runs as root with `CAP_PERFMON` and
`CAP_SYS_ADMIN`, which `perf_event_open` accepts at paranoid 2, as perf shows
below. samply reads the sysctl and stops anyway, and it has no option to skip
the check. The kernel setting was left alone, as instructed.

`samply import perf.data --save-only -o x.json.gz` works: it turned test A's
perf recording into a 225 KB Firefox Profiler file. Viewing that file needs
`samply load` and a browser, which a container does not have.
`--unstable-presymbolicate` produced no symbol sidecar here.

### perf: works from Ubuntu's package

```sh
apt-get update
apt-get install -y linux-tools-6.8.0-100-generic     # Ubuntu 24.04; any 6.8 linux-tools works
P=/usr/lib/linux-tools/6.8.0-100-generic/perf         # call the binary directly, see below
```

`/usr/bin/perf` is a wrapper that refuses to run on a kernel with no matching
package: `WARNING: perf not found for kernel 6.18.44-fc ... You may need to
install ... linux-tools-6.18.44-fc-v3140`. No such package exists, so call the
versioned binary directly. Building perf from the kernel tools source was not
needed.

There is no hardware PMU in this VM. `perf stat` reports `instructions` as
`<not supported>`, and `perf record` falls back to the software event
`task-clock`. That event samples on-CPU time, which is what a profile wants.

### Running it

```sh
# record: 99 Hz for a short run, 49 Hz and 8 KB stack copies for a long one
$P record -F 99 --call-graph dwarf,16384 -o A.perf.data -- target/release/examples/box_cost 1 small 50 grid,new,forces > A.log
CUT=0.1 $P record -F 49 --call-graph dwarf,8192 -o B.perf.data -- target/release/examples/box_cost 2 engine 100 grid,new,forces > B.log

# convert into sample.sh's format (stages from the log's durations), then rank as usual
PERF=$P scripts/perf-samples.py A.perf.data target/release/examples/box_cost A.log 2 > A.samples
scripts/sample-report.py A.samples --log-lines 2          # grid; 3 = new, 4 = forces; --src for functions
```

Frame pointers are not needed. The DWARF unwinder handled every stack here, and
the deepest project frame is at most a dozen frames from the thread's start.
The cost of DWARF unwinding is in the size of the recording:

| run | rate | stack copy | samples | perf.data | conversion |
|---|--:|--:|--:|--:|--:|
| test A, 83 s | 99 Hz | 16 KB | 31,087 | 493 MB | 2 s |
| test B, 1509 s | 49 Hz | 8 KB | 284,161 | 2,288 MB | 22 s |

`scripts/perf-samples.py` (new, in this commit) runs `perf script`, expands
every frame into its inlined callers with `llvm-addr2line`, and writes rows in
`sample.sh`'s format. Function names are shortened to gdb's style, and the
`<log lines>` column is derived from time. `sample-report.py` therefore ranks
both recordings with exactly the same rule: the innermost frame in `src/` or
`examples/`.

## Cost and sample counts

Stage times in seconds, as box_cost prints them. "forces" is one-electron plus
grid electrostatics.

| run | grid | new | forces | wall | samples (thread-samples) |
|---|--:|--:|--:|--:|--:|
| A, no profiler, run 1 | 23.98 | 12.74 | 44.10 | 80.8 | — |
| A, no profiler, run 2 | 24.00 | 12.78 | 44.00 | 80.8 | — |
| A, no profiler, run 3 | 24.05 | 12.88 | 44.59 | 81.5 | — |
| **A, no profiler, mean** | **24.01** | **12.80** | **44.23** | **81.0** | — |
| A, perf 99 Hz | 24.14 (+0.5%) | 12.83 (+0.2%) | 45.24 (+2.3%) | 83.2 (+2.7%) | 31,087 |
| A, gdb every 2 s | 28.06 (+16.9%) | 14.67 (+14.6%) | 50.87 (+15.0%) | 93.9 (+15.9%) | 39 (195) |
| B, perf 49 Hz | 251.98 | 263.11 | 986.89 | 1508.6 | 284,161 |
| B, gdb every 2 s | 294.24 | 305.45 | 1115.93 | 1722.1 | 716 (3,580) |

The three unprofiled runs of test A agree to within 1.4% on every stage, so the
gdb run's 15-17% is cost rather than noise. perf's 2.3% on forces is at the edge
of that noise.

Test B was not run without a profiler. Under gdb it is 16.8%, 16.1% and 13.1%
slower than under perf, stage by stage. That matches test A's ratio, which
suggests perf's cost on B is also a few per cent. For an outside reference,
`verify-gradient-timing.md` saw this stage vary 15% between unprofiled runs on
another day.

## Side by side

In each table, gdb is on the left and perf on the right. A † marks an entry
missing from the other method's top ten. Shares are of busy thread-samples, as
`sample-report.py` prints them, and paths are under `src/electrons/`. The full
top-25 listings are in `profiler-compare/{A,B}-report-{lines,functions}.txt`.

### Test A, by source line

**grid** — gdb: 12 samples over 27 s; 47 busy thread-samples, 12 idle or waiting; perf: 9275 samples over 24 s; 9275 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs:197  stratmann_s` | 23.4% | `grid.rs:197  stratmann_s` | 18.5% |
| 2 | `linear/periodic.rs:184  {closure#1}` | 14.9% | `linear/periodic.rs:195  share` | 18.2% |
| 3 | `linear/periodic.rs:191  share` | 14.9% | `linear/periodic.rs:184  {closure#1}` | 11.7% |
| 4 | `linear/periodic.rs:195  share` | 12.8% | `linear/periodic.rs:192  share` | 11.6% |
| 5 | `linear/periodic.rs:192  share` | 8.5% | `grid.rs:204  stratmann_s` | 10.3% |
| 6 | `grid.rs:205  stratmann_s` | 6.4% | `linear/periodic.rs:191  share` | 9.7% |
| 7 | `grid.rs:204  stratmann_s` | 6.4% | `grid.rs:203  stratmann_s` | 7.2% |
| 8 | `grid.rs:203  stratmann_s` | 6.4% | `grid.rs:205  stratmann_s` | 5.7% |
| 9 | `grid.rs:199  stratmann_s` | 2.1% | `grid.rs:199  stratmann_s` | 2.2% |
| 10 | `linear/periodic.rs:144  atoms_near` † | 2.1% | `grid.rs:0  stratmann_s` † | 2.0% |

**new** — gdb: 6 samples over 12 s; 21 busy thread-samples, 6 idle or waiting; perf: 4613 samples over 12 s; 4613 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs:197  stratmann_s` | 23.8% | `linear/periodic.rs:195  share` | 18.8% |
| 2 | `linear/periodic.rs:195  share` | 23.8% | `grid.rs:197  stratmann_s` | 18.2% |
| 3 | `linear/periodic.rs:191  share` | 19.0% | `linear/periodic.rs:184  {closure#1}` † | 11.1% |
| 4 | `grid.rs:204  stratmann_s` | 19.0% | `linear/periodic.rs:192  share` | 10.6% |
| 5 | `linear/periodic.rs:192  share` | 4.8% | `grid.rs:204  stratmann_s` | 10.3% |
| 6 | `grid.rs:199  stratmann_s` | 4.8% | `linear/periodic.rs:191  share` | 9.9% |
| 7 | `grid.rs:205  stratmann_s` | 4.8% | `grid.rs:203  stratmann_s` † | 7.4% |
| 8 |  |  | `grid.rs:205  stratmann_s` | 6.0% |
| 9 |  |  | `grid.rs:199  stratmann_s` | 2.5% |
| 10 |  |  | `grid.rs:0  stratmann_s` † | 1.9% |

**forces** — gdb: 21 samples over 48 s; 81 busy thread-samples, 21 idle or waiting; perf: 17199 samples over 46 s; 17196 busy thread-samples, 3 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `linear/poisson.rs:209  at` | 22.2% | `linear/poisson.rs:209  at` | 18.6% |
| 2 | `linear/box_coulomb.rs:131  at` | 14.8% | `linear/poisson.rs:214  at` | 15.3% |
| 3 | `linear/poisson.rs:214  at` | 13.6% | `linear/box_coulomb.rs:131  at` | 13.2% |
| 4 | `linear/periodic.rs:411  {closure#2}` | 4.9% | `linear/box_coulomb.rs:949  {closure#4}` | 5.4% |
| 5 | `linear/poisson.rs:221  at` | 3.7% | `linear/periodic.rs:411  {closure#2}` | 3.3% |
| 6 | `linear/box_coulomb.rs:949  {closure#4}` | 3.7% | `linear/poisson.rs:221  at` | 2.8% |
| 7 | `linear/poisson.rs:222  at` † | 2.5% | `linear/poisson.rs:197  at` † | 2.6% |
| 8 | `linear/poisson.rs:208  at` † | 2.5% | `linear/poisson.rs:202  at` † | 2.2% |
| 9 | `linear/periodic.rs:426  share_gradient` | 2.5% | `linear/periodic.rs:426  share_gradient` | 2.1% |
| 10 | `grid.rs:213  stratmann_slope` † | 2.5% | `linear/periodic.rs:437  share_gradient` † | 2.0% |


### Test A, by function

**grid** — gdb: 12 samples over 27 s; 47 busy thread-samples, 12 idle or waiting; perf: 9275 samples over 24 s; 9275 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs  stratmann_s` | 44.7% | `grid.rs  stratmann_s` | 46.3% |
| 2 | `linear/periodic.rs  share` | 36.2% | `linear/periodic.rs  share` | 39.7% |
| 3 | `linear/periodic.rs  {closure#1}` | 14.9% | `linear/periodic.rs  {closure#1}` | 11.7% |
| 4 | `linear/periodic.rs  atoms_near` | 4.3% | `linear/periodic.rs  atoms_near` | 1.6% |
| 5 |  |  | `linear/periodic.rs  {closure#2}` † | 0.6% |
| 6 |  |  | `linear/periodic.rs  {closure#0}` † | 0.0% |

**new** — gdb: 6 samples over 12 s; 21 busy thread-samples, 6 idle or waiting; perf: 4613 samples over 12 s; 4613 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs  stratmann_s` | 52.4% | `grid.rs  stratmann_s` | 46.6% |
| 2 | `linear/periodic.rs  share` | 47.6% | `linear/periodic.rs  share` | 39.5% |
| 3 |  |  | `linear/periodic.rs  {closure#1}` † | 11.1% |
| 4 |  |  | `linear/periodic.rs  atoms_near` † | 1.8% |
| 5 |  |  | `linear/box_coulomb.rs  {closure#1}` † | 0.9% |
| 6 |  |  | `scf.rs  new` † | 0.1% |
| 7 |  |  | `linear/box_coulomb.rs  {closure#0}` † | 0.0% |
| 8 |  |  | `linear/box_coulomb.rs  new` † | 0.0% |
| 9 |  |  | `scf.rs  shell_bound` † | 0.0% |

**forces** — gdb: 21 samples over 48 s; 81 busy thread-samples, 21 idle or waiting; perf: 17199 samples over 46 s; 17196 busy thread-samples, 3 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `linear/poisson.rs  at` | 53.1% | `linear/poisson.rs  at` | 47.4% |
| 2 | `linear/box_coulomb.rs  at` | 14.8% | `linear/box_coulomb.rs  at` | 17.3% |
| 3 | `linear/box_coulomb.rs  {closure#4}` | 11.1% | `linear/box_coulomb.rs  {closure#4}` | 11.8% |
| 4 | `linear/periodic.rs  {closure#2}` | 6.2% | `linear/periodic.rs  share_gradient` | 8.4% |
| 5 | `linear/periodic.rs  share_gradient` | 6.2% | `linear/periodic.rs  {closure#2}` | 4.4% |
| 6 | `grid.rs  stratmann_slope` | 3.7% | `grid.rs  stratmann_s` † | 3.7% |
| 7 | `linear/periodic.rs  atoms_near` | 2.5% | `grid.rs  stratmann_slope` | 2.1% |
| 8 | `linear/box_coulomb.rs  {closure#0}` | 1.2% | `linear/periodic.rs  {closure#1}` | 2.0% |
| 9 | `linear/periodic.rs  {closure#1}` | 1.2% | `linear/periodic.rs  atoms_near` | 0.9% |
| 10 |  |  | `linear/box_coulomb.rs  {closure#0}` | 0.7% |


### Test B, by source line

**grid** — gdb: 122 samples over 292 s; 478 busy thread-samples, 122 idle or waiting; perf: 48496 samples over 252 s; 48496 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs:197  stratmann_s` | 22.0% | `linear/periodic.rs:195  share` | 19.3% |
| 2 | `linear/periodic.rs:195  share` | 20.1% | `grid.rs:197  stratmann_s` | 17.8% |
| 3 | `grid.rs:203  stratmann_s` | 11.7% | `linear/periodic.rs:184  {closure#1}` | 10.7% |
| 4 | `linear/periodic.rs:184  {closure#1}` | 10.3% | `linear/periodic.rs:192  share` | 10.0% |
| 5 | `linear/periodic.rs:192  share` | 9.2% | `grid.rs:203  stratmann_s` | 9.9% |
| 6 | `grid.rs:204  stratmann_s` | 8.8% | `grid.rs:204  stratmann_s` | 9.7% |
| 7 | `linear/periodic.rs:191  share` | 7.9% | `linear/periodic.rs:191  share` | 9.2% |
| 8 | `grid.rs:199  stratmann_s` | 3.3% | `grid.rs:205  stratmann_s` | 4.9% |
| 9 | `grid.rs:205  stratmann_s` | 2.9% | `grid.rs:199  stratmann_s` | 3.0% |
| 10 | `linear/periodic.rs:232  {closure#2}` † | 0.8% | `grid.rs:0  stratmann_s` † | 2.1% |

**new** — gdb: 127 samples over 303 s; 487 busy thread-samples, 124 idle or waiting; perf: 49330 samples over 263 s; 49330 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs:197  stratmann_s` | 20.7% | `linear/periodic.rs:195  share` | 19.2% |
| 2 | `linear/periodic.rs:195  share` | 20.3% | `grid.rs:197  stratmann_s` | 17.4% |
| 3 | `linear/periodic.rs:184  {closure#1}` | 11.5% | `linear/periodic.rs:184  {closure#1}` | 10.6% |
| 4 | `grid.rs:204  stratmann_s` | 10.1% | `linear/periodic.rs:192  share` | 9.6% |
| 5 | `linear/periodic.rs:192  share` | 10.1% | `grid.rs:204  stratmann_s` | 9.6% |
| 6 | `grid.rs:203  stratmann_s` | 9.2% | `grid.rs:203  stratmann_s` | 9.3% |
| 7 | `linear/periodic.rs:191  share` | 8.4% | `linear/periodic.rs:191  share` | 9.0% |
| 8 | `grid.rs:205  stratmann_s` | 3.9% | `grid.rs:205  stratmann_s` | 5.0% |
| 9 | `grid.rs:199  stratmann_s` | 1.8% | `grid.rs:199  stratmann_s` | 3.0% |
| 10 | `scf.rs:1120  shell_bound` † | 0.8% | `grid.rs:0  stratmann_s` † | 2.2% |

**forces** — gdb: 464 samples over 1113 s; 1756 busy thread-samples, 488 idle or waiting; perf: 186134 samples over 988 s; 186117 busy thread-samples, 17 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `linear/poisson.rs:209  at` | 9.4% | `linear/poisson.rs:209  at` | 8.6% |
| 2 | `linear/poisson.rs:214  at` | 7.7% | `linear/poisson.rs:214  at` | 7.7% |
| 3 | `linear/box_coulomb.rs:131  at` | 7.2% | `linalg.rs:430  product_nt_body` | 7.5% |
| 4 | `linalg.rs:430  product_nt_body` | 6.9% | `linear/box_coulomb.rs:131  at` | 7.3% |
| 5 | `linear/box_coulomb.rs:949  {closure#4}` | 3.5% | `integrals.rs:1185  one_electron_pair_gradient` | 2.2% |
| 6 | `integrals.rs:1185  one_electron_pair_gradient` | 2.6% | `integrals.rs:125  hermite_coulomb_into` | 2.2% |
| 7 | `integrals.rs:125  hermite_coulomb_into` | 2.0% | `linear/box_coulomb.rs:949  {closure#4}` | 2.0% |
| 8 | `integrals.rs:1183  one_electron_pair_gradient` † | 1.8% | `linear/periodic.rs:400  {closure#1}` † | 1.9% |
| 9 | `integrals.rs:140  hermite_coulomb_into` † | 1.7% | `integrals.rs:1184  one_electron_pair_gradient` † | 1.8% |
| 10 | `linear/poisson.rs:221  at` † | 1.7% | `values.rs:51  at_shells` † | 1.5% |


### Test B, by function

**grid** — gdb: 122 samples over 292 s; 478 busy thread-samples, 122 idle or waiting; perf: 48496 samples over 252 s; 48496 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs  stratmann_s` | 49.4% | `grid.rs  stratmann_s` | 47.9% |
| 2 | `linear/periodic.rs  share` | 37.4% | `linear/periodic.rs  share` | 38.7% |
| 3 | `linear/periodic.rs  {closure#1}` | 10.3% | `linear/periodic.rs  {closure#1}` | 10.8% |
| 4 | `linear/periodic.rs  atoms_near` | 1.9% | `linear/periodic.rs  atoms_near` | 1.9% |
| 5 | `linear/periodic.rs  {closure#2}` | 0.8% | `linear/periodic.rs  {closure#2}` | 0.7% |
| 6 | `linear/periodic.rs  {closure#0}` | 0.2% | `linear/periodic.rs  {closure#0}` | 0.0% |
| 7 |  |  | `linear/periodic.rs  grid` † | 0.0% |
| 8 |  |  | `linalg.rs  set` † | 0.0% |

**new** — gdb: 127 samples over 303 s; 487 busy thread-samples, 124 idle or waiting; perf: 49330 samples over 263 s; 49330 busy thread-samples, 0 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `grid.rs  stratmann_s` | 46.0% | `grid.rs  stratmann_s` | 46.9% |
| 2 | `linear/periodic.rs  share` | 39.0% | `linear/periodic.rs  share` | 38.0% |
| 3 | `linear/periodic.rs  {closure#1}` | 11.5% | `linear/periodic.rs  {closure#1}` | 10.7% |
| 4 | `linear/periodic.rs  atoms_near` | 1.2% | `linear/periodic.rs  atoms_near` | 1.9% |
| 5 | `scf.rs  shell_bound` | 0.8% | `linear/box_coulomb.rs  {closure#1}` | 1.0% |
| 6 | `linear/box_coulomb.rs  {closure#1}` | 0.8% | `scf.rs  shell_bound` | 0.6% |
| 7 | `integrals.rs  new` | 0.4% | `scf.rs  new` † | 0.3% |
| 8 | `integrals.rs  from_elem<f64,_alloc::alloc::Global>` † | 0.2% | `integrals.rs  new` | 0.2% |
| 9 |  |  | `integrals.rs  overlap_kinetic_block` † | 0.2% |
| 10 |  |  | `linear/periodic.rs  {closure#0}` † | 0.0% |

**forces** — gdb: 464 samples over 1113 s; 1756 busy thread-samples, 488 idle or waiting; perf: 186134 samples over 988 s; 186117 busy thread-samples, 17 idle or waiting

| # | gdb | % | perf | % |
|--:|---|--:|---|--:|
| 1 | `linear/poisson.rs  at` | 23.2% | `linear/poisson.rs  at` | 22.8% |
| 2 | `integrals.rs  hermite_coulomb_into` | 10.1% | `integrals.rs  hermite_coulomb_into` | 10.0% |
| 3 | `linear/box_coulomb.rs  at` | 8.9% | `linalg.rs  product_nt_body` | 9.5% |
| 4 | `integrals.rs  one_electron_pair_gradient` | 8.8% | `linear/box_coulomb.rs  at` | 9.3% |
| 5 | `linalg.rs  product_nt_body` | 8.8% | `integrals.rs  one_electron_pair_gradient` | 8.4% |
| 6 | `linear/box_coulomb.rs  {closure#4}` | 5.5% | `linear/box_coulomb.rs  {closure#4}` | 5.5% |
| 7 | `values.rs  at_shells` | 5.2% | `values.rs  at_shells` | 5.2% |
| 8 | `linear/periodic.rs  share_gradient` | 5.0% | `linear/periodic.rs  share_gradient` | 5.1% |
| 9 | `boys.rs  boys_tabulated` | 4.7% | `boys.rs  boys_tabulated` | 4.5% |
| 10 | `grid.rs  stratmann_s` | 3.9% | `grid.rs  stratmann_s` | 3.4% |


## Files

In `profiler-compare/`:
- `{A,B}-{gdb,perf}.log`, `.time`, `A-plain-{1,2,3}.log`: each run's output,
  plus its start and end in Unix time.
- `{A,B}-gdb.samples.gz`: `sample.sh`'s recordings, whole.
- `{A,B}-perf.samples.gz`: `perf-samples.py`'s output, trimmed after each
  thread-sample's first project frame. That is all `sample-report.py` reads, and
  the trimmed file reproduces the full one's rankings exactly. The perf.data
  recordings (0.5 and 2.3 GB) are not committed.
- `{A,B}-report-{lines,functions}.txt`: `sample-report.py --top 25` for both
  methods and every stage.
- `A-samply.log`: samply's refusal.
