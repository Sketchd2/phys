"""Tin's two crystals from their curves: python3 fit.py. The energy at no warmth of the electrons (`cold`, half the warmth taken back) on the finer waves; meV and A^3 an atom.
Grey: a Birch-Murnaghan curve of third order through its points. White: the same in size, with a square and a cube in how tall the box is, and one term for both."""
import glob, math
P = {}
for f in ['curves.txt', 'curves-2.txt', 'curves-3.txt']:
    for l in open(f):
        if l.startswith('cell '):
            assert 'settled true' in l, l
            P[l.split()[1]] = float(l.split('denser waves')[1].split('cold ')[1].split()[0]) / 4 * 27211.386
zero = P['g36']
P = {k: e - zero for k, e in P.items()}
def solve(A, b):
    n = len(b); M = [r[:] + [y] for r, y in zip(A, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(M[k][i])); M[i], M[p] = M[p], M[i]
        for k in range(n):
            if k != i:
                f = M[k][i] / M[i][i]; M[k] = [x - f * y for x, y in zip(M[k], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]
def least(rows, y):
    n = len(rows[0])
    return solve([[sum(r[i] * r[j] for r in rows) for j in range(n)] for i in range(n)], [sum(r[i] * e for r, e in zip(rows, y)) for i in range(n)])
off = lambda rows, y, c: [sum(a * b for a, b in zip(r, c)) - e for r, e in zip(rows, y)]
GPA = 0.1602177  # a meV per A^3 is this many GPa
def rest(e, low, high):
    for _ in range(200):
        a, b = low + (high - low) / 3, high - (high - low) / 3
        if e(a) < e(b): high = b
        else: low = a
    return (low + high) / 2
def bulk(e, v, h=0.05): return v * (e(v + h) - 2 * e(v) + e(v - h)) / h ** 2 * GPA
def grey(names):
    x = [float(n[1:]) for n in names]; rows = [[v ** (-2 * k / 3) for k in range(4 if len(x) > 4 else 3)] for v in x]; s = [[c * 36 ** (2 * k / 3) for k, c in enumerate(r)] for r in rows]
    y = [P[n] for n in names]; c = least(s, y); e = lambda v: sum(q * (36 / v) ** (2 * k / 3) for k, q in enumerate(c))
    v = rest(e, 33, 41); return v, e(v), bulk(e, v), max(map(abs, off(s, y, c)))
def white(names, terms):
    p = [(float(n[1:3]), float(n[4:])) for n in names]
    row = lambda v, t: [1, (28 / v) ** (2 / 3) - 1, ((28 / v) ** (2 / 3) - 1) ** 2, ((28 / v) ** (2 / 3) - 1) ** 3, (t - .54) * 10, ((t - .54) * 10) ** 2, (t - .54) * (v - 28), ((t - .54) * 10) ** 3][:terms]
    s = [row(*q) for q in p]; y = [P[n] for n in names]; c = least(s, y); e = lambda v, t: sum(a * b for a, b in zip(row(v, t), c))
    best = lambda v: rest(lambda t: e(v, t), .48, .62)
    f = lambda v: e(v, best(v)); v = rest(f, 25, 32)
    return v, best(v), f(v), bulk(f, v), max(map(abs, off(s, y, c)))
g = sorted(n for n in P if n[0] == 'g'); w = sorted(n for n in P if n[0] == 'w')
print({k: round(P[k], 2) for k in g + w})
def show(name, r, height=None):
    v, *mid, b, o = r
    t, e = (mid if len(mid) == 2 else (2 ** .5, mid[0]))
    a = (4 * v / t) ** (1 / 3)
    print(f"{name}: {v:.2f} A^3, a {a * (2 ** .5 if height is None else 1):.3f} A" + ("" if height is None else f", c {a * t:.3f}, c/a {t:.4f}") + f", {e:+.2f} meV, B {b:.1f} GPa, furthest off {o:.2f}")
show('grey', grey(g))
show('white', white(w, 8), 1)
for n in g: show(f'grey without {n}', grey([k for k in g if k != n]))
for n in w: show(f'white without {n}', white([k for k in w if k != n], 8), 1)
