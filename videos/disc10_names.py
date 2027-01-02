# Who is who in disc 10: which of the first hundred rocks every rock is, and is
# made of, at every save, and for each hit and near miss which two met, where,
# and from which way. None of it is in the record as such; it is worked out:
#   - a save keeps its rocks in order. A hit leaves its product in the place of
#     one of the two, takes the other out, and puts any more pieces at the end.
#     So two saves are laid beside each other in order, and the same rock is the
#     one on the same path.
#   - which way two rocks came together is the difference of their two speeds
#     where their paths, in the save before, come nearest. The size of it is
#     checked against the speed the record gives.
# What cannot be had is which side of the line between them the blow fell.
#   python3 videos/disc10_names.py DATA     writes DATA/names.npz
import sys, csv
import numpy as np
import disc10 as D

def shape(a):
    k = D.path(a); return k, np.c_[k['A'], k['e'][:, None] * k['P'], np.cross(k['P'], k['Q'])]
def align(a, b, sa, sb):
    """The likeliest pairing of two lists that keep their order."""
    n, m = len(a), len(b)
    c = np.minimum(1, (np.abs(sa[:, None] - sb[None]) * [3, 2, 2, 2, 1, 1, 1]).sum(-1)) + .25 * (np.abs(a[:, None, 6] - b[None, :, 6]) > 1e-7)
    T = np.zeros((n + 1, m + 1)); T[:, 0] = np.arange(n + 1) * .7; T[0] = np.arange(m + 1) * .7; W = np.zeros((n + 1, m + 1), int); W[1:, 0] = 1; W[0, 1:] = 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            q = (T[i - 1, j - 1] + c[i - 1, j - 1], T[i - 1, j] + .7, T[i, j - 1] + .7); W[i, j] = z = int(np.argmin(q)); T[i, j] = q[z]
    i, j, out = n, m, {}
    while i or j:
        z = W[i, j]
        if z == 0: i -= 1; j -= 1; out[i] = j
        elif z == 1: i -= 1
        else: j -= 1
    return out
TH = np.linspace(0, 2 * np.pi, 361)[:-1]
def meet(k, p, q):
    """Where two paths come nearest, the speed of q against p there, and how near."""
    def one(z):
        g = {s: k[s][z:z + 1] for s in ('A', 'e', 'P', 'Q', 'b')}; x = D.at(g, TH[None])[0]; e = k['e'][z]
        f = k['n'][z] * k['A'][z] * D.AU / (1 - e * np.cos(TH)); return x, f[:, None] * (-np.sin(TH)[:, None] * k['P'][z] + np.sqrt(1 - e * e) * np.cos(TH)[:, None] * k['Q'][z])
    (x, v), (y, w) = one(p), one(q); d = np.linalg.norm(x[:, None] - y[None], axis=-1)
    # Two paths may come near in more than one place: the caller is given the nearest of each side.
    u = d.argmin(1); near = d[np.arange(360), u]; low = [i for i in range(360) if near[i] <= near[i - 1] and near[i] < near[(i + 1) % 360]]
    return [(near[i], w[u[i]] - v[i], (x[i] + y[u[i]]) / 2) for i in sorted(low, key=lambda i: near[i])[:4]]

def main(data):
    D.start(f'{data}/r10.bin', f'{data}/r10.csv')
    rows = [[*map(float, r)] + [0] for r in csv.reader(open(f'{data}/r10.csv'))]
    two = [r for r in ([*map(float, r)] for r in csv.reader(open(f'{data}/r10.pass'))) if 1.43e7 < r[0] < 1.697e7 and r[1] > 1.1 and r[2] > .2]
    Y = D.Y; HY = np.array([r[0] for r in rows]); new = 100
    live = [dict(id=i, m=.025, of=np.eye(100)[i] * .025) for i in range(100)]; names = [np.arange(100)]; made = [np.eye(100, dtype='f4')]; hits = []
    def find(live, k, r, at, among):
        want = np.sqrt(max(1e4, r[3] ** 2 - r[4] ** 2)); best = None
        one = [z for z in range(len(live)) if abs(live[z]['m'] - r[1]) < 1.3e-5]; other = [z for z in range(len(live)) if abs(live[z]['m'] - r[2]) < 1.3e-5]
        a1, a2 = [z for z in one if live[z]['id'] in among], [z for z in other if live[z]['id'] in among]
        if a1 and a2 and len({*a1, *a2}) > 1: one, other = a1, a2  # those that the next save shows changed
        for p in one:
            for q in other:
                if p == q or len(one) > 1 and len(other) > 1 and abs(r[1] - r[2]) < 1e-7 and q < p: continue
                P, Q = live[p].get('at'), live[q].get('at')
                if P is None or Q is None or P == Q: c = (9., np.array([1., 0, 0]), np.array([1., 0, 0])); s = 6
                else:
                    c = min(meet(k, P, Q), key=lambda c: c[0] / .02 + 2 * abs(np.log(np.linalg.norm(c[1]) / want))); s = c[0] / .02 + 2 * abs(np.log(np.linalg.norm(c[1]) / want))
                s += 4 * ((live[p]['id'] not in among) + (live[q]['id'] not in among))
                if best is None or s < best[0]: best = s, p, q, c, want
        return best
    for i in range(len(Y) - 1):
        a, b = D.F[i][1], D.F[i + 1][1]; h = np.flatnonzero((HY > Y[i]) & (HY <= Y[i + 1]))
        if len(h) or len(a) != len(b) or (a[:, 6] != b[:, 6]).any():
            (k, sa), (_, sb) = shape(a), shape(b); to = align(a, b, sa, sb)
            for z, q in enumerate(live): q['at'] = z
            among = {live[z]['id'] for z in range(len(a)) if z not in to or abs(a[z, 6] - b[to[z], 6]) > 1e-7}; keep = {live[z]['id']: to[z] for z in to}
            for n in h:
                r = rows[n]; f = find(live, k, r, a, among)
                if f is None:  # one of the smaller pieces of the hit just before, which the record does not list, falls back on a bigger one
                    p = min(range(len(live)), key=lambda z: abs(live[z]['m'] - r[1])); part = next(x['of'] for x in reversed(live) if x['m'] < 0); live.append(dict(id=new, m=r[2], of=part * r[2])); new += 1
                    f = 9, p, len(live) - 1, (9., None, None), 1.
                s, p, q, c, want = f; P, Q = live[p], live[q]
                if c[0] == 9: c = (9., -hits[-1][3]['v'], hits[-1][3]['x'])  # pieces of one hit meeting again: back along the way they went
                hits.append((n, P['id'], Q['id'], dict(of=(P['of'] / P['of'].sum(), Q['of'] / Q['of'].sum()), v=c[1], x=c[2], gap=c[0], want=want)))
                whole = P['of'] + Q['of']; part = whole / whole.sum(); big, second = r[7], r[8]
                P['of'] = P['of'] + Q['of'] * (big - P['m']) / Q['m'] if 0 <= big - P['m'] <= Q['m'] * 1.01 else P['of'] / P['of'].sum() * big; P['m'] = big
                live = [x for x in live if x is not Q]
                if second > 0: live.append({**Q, 'm': second, 'of': Q['of'] / Q['of'].sum() * second})
                live.append(dict(id=None, m=-1, of=part))  # whatever smaller pieces the next save has
            after = [None] * len(b); left = [x for x in live if x['m'] > 0]; part = next((x['of'] for x in reversed(live) if x['m'] < 0), None)
            for x in list(left):  # first the ones on the same path, then the ones of the same mass
                j = keep.get(x['id'])
                if j is not None and after[j] is None and abs(b[j, 6] - x['m']) < 1.3e-5: after[j] = x; left = [y for y in left if y is not x]
            for x in list(left):  # a near miss can carry a little rock across
                j = keep.get(x['id'])
                if j is not None and after[j] is None and abs(b[j, 6] / x['m'] - 1) < .1: after[j] = x; left = [y for y in left if y is not x]
            for j in range(len(b)):
                if after[j] is None:  # two that fell back together and were not written down
                    w = next(((x, y) for x in left for y in left if x['m'] >= y['m'] and x is not y and abs(x['m'] + y['m'] - b[j, 6]) < 2.5e-5), None)
                    if w and not any(abs(x['m'] - b[j, 6]) < 1.3e-5 for x in left): after[j] = {**w[0], 'm': b[j, 6], 'of': w[0]['of'] + w[1]['of']}; left = [x for x in left if x is not w[0] and x is not w[1]]
                if after[j] is None:
                    x = min(left, key=lambda x: abs(x['m'] - b[j, 6]), default=None)
                    if x is not None and abs(x['m'] - b[j, 6]) < 1.3e-5: left = [y for y in left if y is not x]; after[j] = x
                    else: after[j] = dict(id=new, m=b[j, 6], of=(part if part is not None else np.ones(100) / 100) * b[j, 6]); new += 1
            live = [dict(id=x['id'], m=float(b[j, 6]), of=x['of'] / x['of'].sum() * b[j, 6]) for j, x in enumerate(after)]
        names.append(np.array([x['id'] for x in live]))
    last = np.array([x['of'] for x in live]); ms = []
    for r in two:
        i = int(np.searchsorted(Y, r[0])) - 1; a = D.F[i][1]; k, _ = shape(a); p, q = int(np.argmin(abs(a[:, 6] - r[1]))), int(np.argmin(abs(a[:, 6] - r[2]))); want = np.sqrt(max(1e4, r[3] ** 2 * 0 + 1e4))
        ms.append((names[i][p], names[i][q], *min(meet(k, p, q), key=lambda c: c[0])))
    return names, hits, last, ms, two, rows

if __name__ == '__main__':
    import pickle
    names, hits, last, ms, two, rows = main(sys.argv[1]); pickle.dump(dict(names=names, hits=hits, last=last, ms=ms), open(f'{sys.argv[1]}/names.pkl', 'wb'))
    ok = [h for h in hits if h[3]['gap'] < 9]; r = np.array([np.linalg.norm(h[3]['v']) / h[3]['want'] for h in ok]); g = np.array([h[3]['gap'] for h in ok])
    print(len(ok), 'hits named;', 'speed from the paths over speed in the record, 10 25 50 75 90%:', np.percentile(r, [10, 25, 50, 75, 90]).round(2), 'gap', np.percentile(g, [50, 90]).round(4))
    for n in (191, 203, 255): h = hits[n]; print(n, h[1], h[2], round(float(np.linalg.norm(h[3]['v']) / h[3]['want']), 2))
    print('misses', [(int(m[0]), int(m[1]), round(float(m[2]), 4), round(float(np.linalg.norm(m[3])))) for m in ms]); o = np.argsort(-D.F[-1][1][:, 6])[:3]
    print('biggest at the end', names[-1][o], D.F[-1][1][o, 6].round(3), 'made of how many first rocks', [(last[z] > 1e-4).sum() for z in o])
