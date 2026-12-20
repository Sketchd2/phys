#!/usr/bin/env python3
"""Turn a `perf record --call-graph dwarf` recording into scripts/sample.sh's
format, so scripts/sample-report.py ranks it with exactly the same rules.

    scripts/perf-samples.py PERF_DATA BINARY LOG STAGE_LOG_LINES > OUT

    PERF       the perf binary to run (env PERF, default `perf`)
    LOG        the run's log, as box_cost prints it
    STAGE_LOG_LINES  how many lines the log held when the first stage began
               (box_cost prints 2 header lines, so 2)

Each perf sample is one thread at one instant, so it becomes one
(sample number, thread) group of rows. Its <log lines> is not read from the
log while it ran (perf cannot); it is derived from time: the first sample is
taken as the start, the basis build ("basis_s X" on the log's first line)
as setup with no lines printed, and each stage line of LOG that carries a duration
("NAME: ... 23.98 s") advances the boundary by that many seconds. box_cost
prints its stages back to back, so the boundaries are the cumulative sums.

Frames are expanded into their inlined callers with llvm-addr2line, which is
what gdb prints as separate frames, and a return address is looked up one byte
back, as gdb does. Frames outside BINARY (libc, libm, the kernel) keep perf's
symbol and have no file:line.

perf samples on task-clock, which only fires while a thread is on a CPU, so a
blocked thread is never sampled: there are no idle rows, and the busy shares
sample-report.py prints are directly comparable with gdb's.
"""
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"


def strip_generics(name):
    """`a::b<T, U>::{closure#0}` -> `a::b::{closure#0}`, as gdb prints it."""
    out, depth = [], 0
    for c in name:
        if c == "<":
            depth += 1
        elif c == ">" and depth:
            depth -= 1
        elif depth == 0:
            out.append(c)
    return "".join(out)


def stage_bounds(log):
    """Cumulative stage durations, in seconds, from the log's stage lines."""
    out = []
    for line in open(log):
        m = re.match(r"^(\w+)( \(.*?\))?: (.*)$", line)
        if not m or m.group(1) == "split":
            continue
        # The stage's duration: the first "<number> s" on its line, or, for
        # forces, the sum of the parts it reports.
        ds = [float(x) for x in re.findall(r"([0-9.]+) s\b", m.group(3))]
        if not ds:
            continue
        out.append(sum(ds) if m.group(1) == "forces" else ds[0])
    # Before the first stage, box_cost builds the basis and prints how long
    # that took on its first line as "basis_s X"; samples then are setup.
    first = open(log).readline()
    m = re.search(r"basis_s ([0-9.]+)", first)
    acc, bounds = (float(m.group(1)) if m else 0.0), []
    for d in out:
        acc += d
        bounds.append(acc)
    return bounds, (float(m.group(1)) if m else 0.0)


def main():
    data, binary, log, first = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    perf = os.environ.get("PERF", "perf")
    bounds, setup = stage_bounds(log)
    syms = {}
    for line in subprocess.run(["nm", binary], capture_output=True, text=True).stdout.splitlines():
        p = line.split()
        if len(p) == 3:
            syms.setdefault(p[2], int(p[0], 16))
    script = subprocess.run(
        [perf, "script", "-i", data, "--no-demangle", "--no-inline", "-F", "tid,time,ip,sym,symoff,dso"],
        capture_output=True, text=True).stdout

    samples = []  # (time, tid, [(vaddr or None, sym, dso)])
    cur = None
    bname = os.path.basename(binary)
    for line in script.splitlines():
        if not line.strip():
            continue
        if not line.startswith("\t"):
            m = re.match(r"^\s*(\d+)\s+([0-9.]+):", line)
            if m:
                cur = (float(m.group(2)), m.group(1), [])
                samples.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(r"^\s*([0-9a-f]+)\s+(.*?)\s+\((.*)\)\s*$", line)
        if not m:
            continue
        symoff, dso = m.group(2), m.group(3)
        leaf = not cur[2]
        vaddr = None
        sm = re.match(r"^(.*)\+0x([0-9a-f]+)$", symoff)
        if os.path.basename(dso) == bname and sm and sm.group(1) in syms:
            vaddr = syms[sm.group(1)] + int(sm.group(2), 16) - (0 if leaf else 1)
        cur[2].append((vaddr, sm.group(1) if sm else symoff, dso))

    addrs = sorted({f[0] for s in samples for f in s[2] if f[0] is not None})
    resolved = {}
    for i in range(0, len(addrs), 20000):
        chunk = addrs[i:i + 20000]
        r = subprocess.run(["llvm-addr2line", "--output-style=JSON", "-i", "-f", "-C", "-e", binary],
                           input="\n".join(hex(a) for a in chunk), capture_output=True, text=True).stdout
        for a, line in zip(chunk, r.splitlines()):
            frames = []
            for s in json.loads(line).get("Symbol", []):
                f = s.get("FileName") or "?"
                if f.startswith(ROOT):
                    f = f[len(ROOT):]
                loc = f"{f}:{s.get('Line', 0)}" if f != "?" else "?"
                # The last path segment, as gdb prints a Rust frame, so the
                # two methods' keys match.
                fn = strip_generics(s.get("FunctionName") or "?").rstrip(":").split("::")[-1]
                frames.append((loc, fn.replace(" ", "_") or "?"))
            resolved[a] = frames or [("?", "?")]

    t0 = min(s[0] for s in samples)
    for n, (t, tid, frames) in enumerate(samples, 1):
        rel = t - t0
        # Past the last boundary is still the last stage: the printed
        # durations leave a little untimed work between stages (2.6 s of
        # 1508 s in the 8-water run), so the boundaries drift that much late.
        stage = next((k for k, b in enumerate(bounds) if rel < b), len(bounds) - 1)
        if rel < setup:
            stage = -first  # log lines 0: nothing printed yet
        k = 0
        for vaddr, sym, dso in frames:
            expanded = resolved[vaddr] if vaddr is not None else [("?", sym.replace(" ", "_"))]
            for loc, fn in expanded:
                print(f"{int(rel)} {n} {first + stage} {tid} {k} {loc} {fn}")
                k += 1


if __name__ == "__main__":
    main()
