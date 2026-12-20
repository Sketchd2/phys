#!/usr/bin/env python3
"""Where a stage of a sampled run spent its time (scripts/sample.sh).

    scripts/sample-report.py SAMPLES [--stage N | --log-lines K] [--frame F] [--top T] [--src]

A sample's <log lines> is how many lines the run's log had printed. For a
program that prints one line as each stage ends, --stage N keeps the samples
taken while stage N ran, the ones with N - 1 lines printed. --log-lines K
picks the same samples directly. With neither, every sample is kept.

Each sample counts every thread once, at the innermost frame that is in this
project's source (src/ or examples/). With --frame F it counts frame F of each
thread instead, whatever its source. A thread whose innermost frame is a wait
(a futex, a join, a sleep or a poll) is counted as idle or waiting rather than
at the line that is waiting: the main thread spends a parallel stage waiting
for its workers inside the project's own source, and that is not time spent on
the line. --src lists files and functions, and the
default lists file:line.

The share is of busy thread-samples: the time the threads that were working
spent on each line.
"""
import argparse
import collections
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples")
    ap.add_argument("--stage", type=int)
    ap.add_argument("--log-lines", type=int)
    ap.add_argument("--frame", type=int)
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--src", action="store_true", help="group by file and function rather than by line")
    a = ap.parse_args()
    want = a.log_lines if a.log_lines is not None else (a.stage - 1 if a.stage is not None else None)

    # (sample, thread) -> frames, innermost first
    threads = collections.defaultdict(list)
    times = {}
    for row in open(a.samples):
        p = row.split(None, 6)
        if len(p) < 7:
            continue
        t, n, lines, th, fr, loc, fn = p
        if want is not None and int(lines) != want:
            continue
        times[int(n)] = int(t)
        threads[(int(n), th)].append((int(fr), loc, fn.strip()))

    counts = collections.Counter()
    idle = 0
    for frames in threads.values():
        frames.sort()
        if frames and any(w in frames[0][2].lower() for w in ("futex", "wait", "join", "sleep", "poll")):
            idle += 1
            continue
        pick = None
        if a.frame is not None:
            pick = next((f for f in frames if f[0] == a.frame), None)
        else:
            pick = next((f for f in frames if f[1].startswith(("src/", "examples/"))), None)
        if pick is None:
            idle += 1
            continue
        key = f"{pick[1].rsplit(':', 1)[0]}  {pick[2]}" if a.src else f"{pick[1]}  {pick[2]}"
        counts[key] += 1

    busy = sum(counts.values())
    if not times:
        sys.exit("no samples match")
    span = max(times.values()) - min(times.values())
    print(f"{len(times)} samples over {span} s; {busy} busy thread-samples, {idle} idle or waiting")
    for key, c in counts.most_common(a.top):
        print(f"{c:6d}  {100.0 * c / busy:5.1f}%  {key}")


if __name__ == "__main__":
    main()
