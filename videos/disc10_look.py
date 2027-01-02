# How a hit of disc 10 is looked at: from the star, straight out at where it
# happened, with the disc's north up and the star's light from behind the
# camera; the two coming together from the way they did; and every one of the
# first hundred rocks in a colour of its own, which it keeps, and which shows as
# patches in whatever swallows it. disc10_names.py works out who, where and which
# way. The colours and where the patches lie are ours. So is which side of the
# line between the two the blow falls on, which the record does not say.
import pickle, colorsys
import numpy as np
import disc10 as D
G = 6.674e-11; EARTH = 5.972e24
LIGHT = np.array([-.30, .34, 1.]); LIGHT /= np.linalg.norm(LIGHT)  # the star is just behind, over the shoulder
def start(data):
    global N, HUE, BIG, NEXT
    N = pickle.load(open(f'{data}/names.pkl', 'rb')); g = np.random.default_rng(10); HUE = np.zeros((100, 3))
    # Colours that rocks have: rust, sand, ochre, olive, slate, grey, plum and near black.
    KINDS = [(.03, .50, .42), (.07, .45, .55), (.10, .38, .66), (.13, .50, .55), (.20, .26, .45), (.38, .16, .42), (.52, .20, .46), (.60, .24, .50), (.08, .07, .62), (.0, .05, .38), (.92, .20, .42), (.05, .30, .28)]
    for i in range(100):
        h, s, v = KINDS[g.integers(len(KINDS))]; HUE[i] = colorsys.hsv_to_rgb((h + g.normal() * .012) % 1, min(.75, max(.03, s + g.normal() * .05)), min(.8, max(.25, v * 1.12 + g.normal() * .05)))
    last = D.F[-1][1][:, 6]; BIG, NEXT = (int(N['names'][-1][z]) for z in np.argsort(-last)[:2])
    HUE[BIG] = (.27, .43, .66); HUE[NEXT] = (.82, .62, .36); HUE[39] = (.66, .30, .20)  # the three the story is about, well apart
    line = [argb(bright(c)) for c in HUE]; line[BIG], line[39], line[NEXT] = 0xff3987e5, 0xffe2714a, 0xffe9c27c
    D.LINES_IN = lambda i: [line[z] if z < 100 else 0xff8f8b82 for z in N['names'][i]]; D.K.clear()
def bright(c):
    """A rock's colour as a thin line or a dot shows it: the same hue, stronger and lighter."""
    h, s, v = colorsys.rgb_to_hsv(*c); return np.array(colorsys.hsv_to_rgb(h, min(.72, s * 1.35), .62 + .38 * v))
def argb(c): return 0xff000000 | int.from_bytes(bytes(int(min(1, max(0, v)) * 255) for v in c), 'big')
def who(n):
    """The two of a clip, heavier first: their names, what they are made of, the way and the place."""
    if n[0] == 'h': k = N['hits'][int(n[1:])]; return k[1], k[2], k[3]['of'], k[3]['v'], k[3]['x']
    a, b, _, v, x = N['ms'][int(n[1])]; of = N['hits'][191 if int(n[1]) < 3 else 203][3]['of']; return a, b, of, v, x
VIEW = {}
def view(n, F, a):
    """Turns a clip's own axes to across, up and towards the star, and gives each bit its colour."""
    if n in VIEW: return VIEW[n]
    one, other, of, v, x = who(n); M = [F[0, s, 3].astype(float) ** 3 for s in (a, ~a)]
    mid = lambda k, s: (F[k, s, :3] * (F[k, s, 3:4] ** 3)).sum(0) / (F[k, s, 3] ** 3).sum()
    r0 = (mid(0, ~a) - mid(0, a)).astype(float); dt = STEP; go = ((mid(1, ~a) - mid(1, a)) - r0) / dt; mu = G * EARTH * MASS[n]
    h = np.cross(r0, go); ev = np.cross(go, h) / mu - r0 / np.linalg.norm(r0); e = np.linalg.norm(ev); ev /= e; qv = np.cross(h / np.linalg.norm(h), ev); e = max(e, 1.0001)
    come = ev * np.sqrt(1 - 1 / e ** 2) + qv * (e - 1 / e); come /= np.linalg.norm(come)  # the way it came from far off, before the two bent each other's paths
    g = np.random.default_rng(int(n[1:]) + (1000 if n[0] == 'm' else 0)); want = v / np.linalg.norm(v)
    side = lambda c, z: (lambda q: q / np.linalg.norm(q))(z - c * (z @ c))
    s0 = side(come, r0); A = np.stack([come, s0, np.cross(come, s0)]); s1 = side(want, SIDE.get(n, g.normal(size=3))); B = np.stack([want, s1, np.cross(want, s1)])
    out = x / np.linalg.norm(x); across = np.cross(out, [0, 0, 1.]); across /= np.linalg.norm(across); up = np.cross(across, out); w = np.radians(TURN.get(n, 0)); Ry = np.array([[np.cos(w), 0, np.sin(w)], [0, 1, 0], [-np.sin(w), 0, np.cos(w)]]); T = Ry @ np.stack([across, up, -out]) @ B.T @ A
    col = np.zeros((F.shape[1], 3))
    for s, f, me in zip((a, ~a), of, (one, other)):  # patches, each of one of the first rocks that are in it, as much of each as there is
        p = F[0, s, :3] - mid(0, s); rad = np.linalg.norm(p, axis=1).max(); c = g.normal(size=(140, 3)); c *= (rad * g.random(140) ** (1 / 3) / np.linalg.norm(c, axis=1))[:, None]
        order = np.searchsorted(np.cumsum(f) / f.sum(), (np.arange(140) + g.random()) / 140).clip(0, 99); near = np.argmin(((p[:, None] - c[None]) ** 2).sum(-1), 1); own = HUE[me] if me < 100 else (HUE * f[:, None]).sum(0) / f.sum(); col[s] = own * OWN + HUE[g.permutation(order)[near]] * (1 - OWN)
    if len(VIEW) > 12: VIEW.pop(next(iter(VIEW)))
    VIEW[n] = T, col, Ry @ LIGHT; return VIEW[n]
OWN = .68  # how far a world keeps to its own colour: the rest is what it has swallowed
TURN = {'h203': 68}  # from the star this one comes straight at the camera, and nobody would see them touch: it is seen from the side, in degrees
MASS = {}; STEP = 1.; SIDE = {}
