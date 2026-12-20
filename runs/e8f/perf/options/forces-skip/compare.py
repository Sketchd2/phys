#!/usr/bin/env python3
"""Compare each forces-skip log against the unset run with the same density."""
import re, sys, math, os
D = os.path.dirname(os.path.abspath(__file__))
def load(name):
    p = os.path.join(D, name + ".log")
    if not os.path.exists(p): return None
    f, kept, t1, t2 = {}, None, None, None
    for l in open(p):
        m = re.match(r"PREC force (\d+) (\S+) (\S+) (\S+)", l)
        if m: f[int(m[1])] = [float(m[i]) for i in (2, 3, 4)]
        m = re.match(r"PREC forceskip kept (\S+)", l)
        if m: kept = float(m[1])
        m = re.match(r"forces: one-electron (\S+) s, grid electrostatics (\S+) s", l)
        if m: t1, t2 = float(m[1]), float(m[2])
    return dict(f=f, kept=kept, t1=t1, t2=t2) if t2 is not None else None
rows = [("guess", "unset", "guess-unset"), ("guess", "unset (again)", "guess-unset2")] + \
       [("guess", s, "guess-" + s) for s in ("1e-10", "1e-8", "1e-6", "1e-4")] + \
       [("idem", "unset", "idem-unset")] + [("idem", s, "idem-" + s) for s in ("1e-8", "1e-6")]
print("| density | skip | grid electrostatics (s) | one-electron (s) | kept | max |dF| | rms dF | |d net F| | max |F| |")
print("|---|---|---|---|---|---|---|---|---|")
for dens, skip, name in rows:
    r, ref = load(name), load(dens + "-unset")
    if r is None or ref is None: continue
    d = [r["f"][a][k] - ref["f"][a][k] for a in ref["f"] for k in range(3)]
    mx = max(abs(x) for x in d); rms = math.sqrt(sum(x * x for x in d) / len(d))
    dn = max(abs(sum(r["f"][a][k] for a in r["f"]) - sum(ref["f"][a][k] for a in ref["f"])) for k in range(3))
    fm = max(abs(x) for a in ref["f"] for x in ref["f"][a])
    kept = "-" if r["kept"] is None else f"{r['kept']:.4f}"
    print(f"| {dens} | {skip} | {r['t2']:.2f} | {r['t1']:.2f} | {kept} | {mx:.2e} | {rms:.2e} | {dn:.2e} | {fm:.3f} |")
