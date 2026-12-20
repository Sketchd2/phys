#!/usr/bin/env bash
# Whole-run stack sampler: where a running process spends its time, recorded
# once for the whole run, so any stage can be looked at afterwards without
# running it again.
#
#   scripts/sample.sh PID OUT [LOG] [INTERVAL]
#
# Every INTERVAL seconds (default 4) it attaches gdb to PID, reads every
# thread's stack and appends one line per frame to OUT:
#
#   <unix time> <sample number> <log lines> <thread> <frame> <file:line> <function>
#
# <log lines> is how many lines LOG held at that moment (0 when no LOG is
# given). A program that prints one line as each stage ends, as box_cost does,
# is then in stage <log lines> + 1 at that sample, which is how
# scripts/sample-report.py picks a stage out of the recording.
#
# Build the program with line tables so the frames carry file:line; release
# speed is unchanged:
#
#   CARGO_PROFILE_RELEASE_DEBUG=line-tables-only cargo build --release --example box_cost
#
# Each sample stops the process for about 0.4 s while gdb reads the stacks
# (measured in runs/e8f/hogg/profiler-compare.md: +15.9% wall at a 2 s
# interval), so the default 4 s interval costs about 9%. perf costs 2.7% and
# takes 100-200x the samples; prefer it where it can be installed (see that
# file and scripts/perf-samples.py), and use this to attach to a run already
# going. The sampler stops by itself when PID exits.
set -u
pid=${1:?usage: sample.sh PID OUT [LOG] [INTERVAL]}
out=${2:?usage: sample.sh PID OUT [LOG] [INTERVAL]}
log=${3:-}
interval=${4:-4}
depth=${SAMPLE_DEPTH:-12}
n=0
while kill -0 "$pid" 2>/dev/null; do
    n=$((n + 1))
    now=$(date +%s)
    lines=0
    if [ -n "$log" ] && [ -f "$log" ]; then
        lines=$(wc -l < "$log")
    fi
    gdb -p "$pid" -batch -ex "thread apply all bt $depth" 2>/dev/null | awk -v t="$now" -v n="$n" -v l="$lines" '
        /^Thread / { th = $2; next }
        /^#[0-9]+ / {
            fr = substr($1, 2)
            rest = $0
            sub(/^#[0-9]+ +/, "", rest)
            sub(/^0x[0-9a-f]+ in /, "", rest)
            loc = "?"
            if (match(rest, / at [^ ]+:[0-9]+$/)) { loc = substr(rest, RSTART + 4, RLENGTH - 4) }
            fn = rest
            sub(/ \(.*$/, "", fn)
            sub(/ at [^ ]+$/, "", fn)
            gsub(/ /, "_", fn)
            if (fn == "") { fn = "?" }
            print t, n, l, th, fr, loc, fn
        }' >> "$out"
    sleep "$interval"
done
