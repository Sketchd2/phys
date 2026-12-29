"""Third-order Birch-Murnaghan through metal.txt's energies, a line for each setting that has four lattice constants or more.
python3 runs/e8f/heavy/eos.py [metal.txt]"""
import re, sys, collections
B = 0.529177210903
def solve(m, y):
    n = len(y); a = [r[:] + [v] for r, v in zip(m, y)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(a[r][i])); a[i], a[p] = a[p], a[i]
        for r in range(n):
            if r != i:
                f = a[r][i] / a[i][i]; a[r] = [x - f * z for x, z in zip(a[r], a[i])]
    return [a[i][n] / a[i][i] for i in range(n)]
def fit(pts):
    # E is a cubic in x = V^(-2/3); the energies less the first keep their digits.
    c = pts[0][0] ** 3 / 4 / B ** 3
    xs = [(a ** 3 / 4 / B ** 3 / c) ** (-2 / 3) - 1 for a, _ in pts]; e0 = pts[0][1]
    ys = [e - e0 for _, e in pts]; k = 4
    q = solve([[sum(x ** (i + j) for x in xs) for j in range(k)] for i in range(k)], [sum(y * x ** i for x, y in zip(xs, ys)) for i in range(k)])
    x = 0.0
    e = lambda x: sum(c * x ** i for i, c in enumerate(q))
    d = lambda x: q[1] + 2 * q[2] * x + 3 * q[3] * x * x
    lo, hi = min(xs), max(xs)
    if d(lo) * d(hi) > 0: return None
    for _ in range(100):
        m = (lo + hi) / 2
        if d(lo) * d(m) <= 0: hi = m
        else: lo = m
    x = lo; u = 1 + x; V = c * u ** -1.5
    # V d2E/dV2 at the least, x = (V/c)^(-2/3) - 1.
    dx = -2 / 3 * u / V; curv = (2 * q[2] + 6 * q[3] * x) * dx * dx
    off = max(abs(e(x) - y) for x, y in zip(xs, ys))
    return (4 * V) ** (1 / 3) * B, V * curv * 29421.02648, e(x) + e0, off
sets = collections.OrderedDict()
for line in open(sys.argv[1] if len(sys.argv) > 1 else "runs/e8f/heavy/metal.txt"):
    head, a, rest = [x.strip() for x in line.split("|")]
    if "shift -" in head and "settled true" in rest:
        sets.setdefault(head, []).append((float(a), *(float(re.search(k + r" (-?[\d.]+)", rest)[1]) for k in ("free", "cold"))))
for head, p in sets.items():
    if len(p) > 3:
        print(head)
        for name, k in (("free", 1), ("cold", 2)):
            r = fit(sorted((x[0], x[k]) for x in p))
            print("   ", name, "%d points: a %.4f A, B %.1f GPa, E %.6f, worst off the curve %.1e" % (len(p), *r) if r else "no least inside")
