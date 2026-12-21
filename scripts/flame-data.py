#!/usr/bin/env python3
"""Turn a whole-run sample file (scripts/sample.sh's format, or
scripts/perf-samples.py's) into compact JSON for a flame graph and a flame
chart.

    scripts/flame-data.py SAMPLES LOG [--bins N] [--min-share F] > flame.json

    SAMPLES  rows `<time> <n> <loglines> <thread> <frame> <file:line> <fn>`,
             frame 0 innermost
    LOG      the run's log as box_cost prints it; each stage line ("grid: ...",
             "new ...", "nuclear: ...") names the stage whose samples carry
             that many log lines less one

A thread's stack is its frames in this project (src/, examples/), outermost
first, with the innermost frame appended when it is outside the project
(`exp`, `__powidf2`), so library time shows under its caller. The worker
threads' wrapper frame (`scf::parallel_interleaved`'s closure) is dropped
from the top of each stack. A thread whose
innermost frame is a wait (futex, join, sleep, poll) is idle and left out, as
scripts/sample-report.py leaves it out.

Output:
- `graph`: per stage and for the whole run, a call tree `[name, samples,
  children]`. Nodes below `--min-share` of their stage are dropped, and
  their samples stay in the parent's own time.
- `chart`: the run in time bins. Each bin holds its stage, its busy thread
  count, and the dominant call path: the most common outermost frame, then
  the most common next frame among the samples under it, and so on. This is
  what a flame chart shows when there is more than one thread.
"""
import argparse
import collections
import json
import os
import re
import sys

WAIT = ("futex", "wait", "join", "sleep", "poll")


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOURCES = {}
FN = re.compile(r"^(\s*)(?:pub(?:\([^)]*\))?\s+)?(?:const\s+|unsafe\s+|async\s+)*fn\s+(\w+)")


def enclosing_fn(path, line):
    """The function a closure at `path:line` is written in: the nearest `fn`
    above it that is indented less than the line. The source must be the
    profiled binary's."""
    if path not in SOURCES:
        try:
            SOURCES[path] = open(os.path.join(ROOT, path)).read().split("\n")
        except OSError:
            SOURCES[path] = []
    src = SOURCES[path]
    if not (0 < line <= len(src)):
        return None
    here = len(src[line - 1]) - len(src[line - 1].lstrip())
    for i in range(line - 1, -1, -1):
        m = FN.match(src[i])
        if m and len(m.group(1)) < here:
            return m.group(2)
    return None


def short(loc, fn):
    f, _, ln = loc.partition(":")
    if f.startswith(("src/", "examples/")):
        if fn.startswith("{closure") and ln.isdigit():
            outer = enclosing_fn(f, int(ln))
            if outer:
                return f"{fn} in {outer} · {os.path.basename(f)}"
        return f"{fn} · {os.path.basename(f)}"
    return fn


def stage_names(log):
    names = {}
    k = 0
    for line in open(log):
        k += 1
        m = re.match(r"(grid|new|nuclear|build|forces|xc|cluster[^:]*)\b", line)
        if m:
            names[k - 1] = m.group(1)
    return names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples")
    ap.add_argument("log")
    ap.add_argument("--bins", type=int, default=1200)
    ap.add_argument("--min-share", type=float, default=0.0005)
    a = ap.parse_args()

    names = stage_names(a.log)
    threads = collections.defaultdict(list)
    meta = {}
    for line in open(a.samples):
        f = line.rstrip("\n").split(" ", 6)
        if len(f) < 7:
            continue
        t, n, ll, tid, fr, loc, fn = f
        key = (int(n), tid)
        threads[key].append((int(fr), loc, fn))
        meta[key] = (float(t), int(ll))

    stacks = []  # (time, stage name, tuple of names outermost first)
    for key, frames in threads.items():
        frames.sort()
        if frames and any(w in frames[0][2].lower() for w in WAIT):
            continue
        proj = [(loc, fn) for _, loc, fn in frames if loc.split(":")[0].startswith(("src/", "examples/"))]
        if not proj:
            continue
        st = [short(loc, fn) for loc, fn in reversed(proj)]
        # The worker threads' own wrapper (`scf::parallel_interleaved`'s
        # closure) tops every worker stack and says nothing about the work.
        while len(st) > 1 and re.match(r"\{closure#\d+\}( in \w+)? · scf\.rs$", st[0]):
            st = st[1:]
        inner = frames[0]
        if not inner[1].split(":")[0].startswith(("src/", "examples/")):
            st.append(inner[2])
        t, ll = meta[key]
        stacks.append((t, names.get(ll, "setup"), tuple(st)))

    if not stacks:
        sys.exit("no busy samples")
    tmax = max(s[0] for s in stacks)
    order = []
    for _, sname, _ in sorted(stacks):
        if sname not in order:
            order.append(sname)

    # Flame graph: a tree per stage and for the whole run.
    def tree(items):
        root = {}
        total = 0
        for st in items:
            total += 1
            node = root
            for name in st:
                c = node.setdefault(name, [0, {}])
                c[0] += 1
                node = c[1]
        floor = max(1, a.min_share * total)

        def emit(name, v, kids):
            ch = [emit(k, x[0], x[1]) for k, x in sorted(kids.items(), key=lambda kv: -kv[1][0]) if x[0] >= floor]
            return [name, v, ch]

        return emit("all", total, root)

    graph = {"whole run": tree(s for _, _, s in stacks)}
    for sname in order:
        graph[sname] = tree(s for _, n, s in stacks if n == sname)

    # Flame chart: the dominant path in each time bin.
    width = max(1.0, (tmax + 1) / a.bins)
    bins = collections.defaultdict(list)
    for t, sname, st in stacks:
        bins[int(t // width)].append((sname, st))
    chart = []
    for b in sorted(bins):
        items = bins[b]
        sname = collections.Counter(s for s, _ in items).most_common(1)[0][0]
        sts = [st for _, st in items]
        path = []
        depth = 0
        while True:
            c = collections.Counter(st[depth] for st in sts if len(st) > depth and tuple(st[:depth]) == tuple(path))
            if not c:
                break
            name, cnt = c.most_common(1)[0]
            if cnt < 0.2 * len(sts):
                break
            path.append(name)
            depth += 1
        chart.append([round(b * width, 3), sname, len(items), path])

    # Stage spans from the samples.
    spans = []
    for sname in order:
        ts = [t for t, n, _ in stacks if n == sname]
        spans.append({"name": sname, "start": min(ts), "end": max(ts) + 1, "samples": len(ts)})

    print(json.dumps({"bin": width, "seconds": tmax + 1, "stages": spans, "graph": graph, "chart": chart}, separators=(",", ":")))


if __name__ == "__main__":
    main()
