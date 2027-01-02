# The long film of disc 10: thirty million years of a disc of rock, from the
# saves of a rehearsal (claude/planet-rehearsal-saves, r10.bin and r10.csv).
#
#   python3 videos/disc10.py r10.bin r10.csv OUT.mp4 [--high 720] [--still s,s,...]
#
# The saves are 0.05 years apart for the first ten years and 5,000 years apart
# after. In the first ten each rock is carried round between saves on its own
# Kepler path, which is what it did. After that nothing says where on its path a
# rock was between saves, so none is drawn going round: each is drawn as its
# whole path, and one save fades into the next. Nothing is made up between them.
# Needs skia-python, numpy and ffmpeg.
import sys, os, csv, bisect, subprocess
import numpy as np, skia
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
AU, MU, YEAR = 1.495978707e11, 6.6743e-11 * 1.989e30, 3.15576e7
FPS, W, H = 30, 1920, 1080
BG, INK, DIM, GRID, HOT, COOL = 0xff0b0c10, 0xffffffff, 0xffb4b3aa, 0xff2c2d33, 0xff3987e5, 0xffd8d3c4
args = sys.argv[1:]
opt = lambda k, d: args[args.index(k) + 1] if k in args else d
HIGH = int(opt('--high', '720'))
Z = HIGH / H

# (seconds, year at the end of it). The pace is steady within each.
PACE = [(15, 10), (20, 2e5), (22, 1e6), (32, 1.495e7), (10, 1.508e7), (9, 1.69e7), (12, 1.702e7),
        (12, 2.3615e7), (6, 2.37e7), (8, 2.761e7), (10, 2.769e7), (8, 3e7), (20, 3e7)]
T0 = np.cumsum([0] + [p[0] for p in PACE]); Y0 = np.array([0] + [p[1] for p in PACE], float)
LONG = float(T0[-1])
def year(t): return float(np.interp(t, T0, Y0))
def pace(t):
    i = min(bisect.bisect_right(T0, t) - 1, len(PACE) - 1); return (Y0[i + 1] - Y0[i]) / PACE[i][0]

LINES = [  # start, end, words. The engine's numbers, but for the last but one's Earth and Venus.
    (0.6, 5.2, 'A star, and 100 rocks going round it.\nTogether they weigh two and a half Earths.'),
    (5.8, 10.4, 'The only rules are gravity,\nand what happens when two of them hit, or nearly do.'),
    (10.9, 14.8, 'In the ninth year, the first two hit and join.'),
    (15.6, 20.6, 'Now it speeds up. They go round too fast to see,\nso each line is the whole path of one rock.'),
    (21.2, 26.2, 'Their gravity pulls each other’s paths out of shape.\nPaths cross, and rocks meet.'),
    (26.8, 33.6, 'Most of the first hits are gentle enough to join.'),
    (36.0, 41.0, 'After 200,000 years, one rock is well ahead.\nThe more it weighs, the harder it pulls.'),
    (42.0, 46.0, 'From here on, fewer than half the hits\nend in one rock.'),
    (46.4, 49.6, 'Some only graze. Others leave pieces.'),
    (50.0, 56.0, 'By a million years, it weighs seven tenths of an Earth.'),
    (57.8, 63.0, 'Faster again: nearly half a million years a second.'),
    (63.4, 68.8, 'The big one keeps sweeping up what crosses its path.\nThe rest are stirred into wilder ones.'),
    (69.4, 75.8, 'After 6.4 million years, it weighs as much as the real Earth.'),
    (81.0, 87.0, 'For millions of years, nothing large happens.'),
    (89.4, 93.4, 'Slowing down. Two of the largest are about to meet.'),
    (94.0, 98.6, 'They graze, at 9.6 kilometres a second,\nand both come out of it.'),
    (100.2, 107.0, 'Almost two million years later,\nthe same two meet again.'),
    (109.0, 113.8, 'This time they don’t miss.'),
    (114.2, 119.8, 'The two become one world, and nearly all of it melts.'),
    (121.0, 127.0, 'What is left goes on colliding, and breaking.'),
    (132.4, 137.4, 'Farther out, a second world is growing.'),
    (146.6, 151.0, 'One more great hit makes it.'),
    (151.5, 155.6, 'Two worlds, out of a hundred rocks.'),
    (164.6, 170.4, 'Thirty million years on: one world of 1.43 Earths,\none of 0.56, and 92 small rocks.'),
    (171.0, 177.0, 'This was a rehearsal: no gas, and every rock the same stuff.\nThe real one will begin from gas and dust.'),
    (177.6, 183.4, 'It isn’t finished. This same disc goes on from here.'),
]

def load(p):
    b = open(p, 'rb').read(); i = 0; F = []
    while i + 8 <= len(b):
        y = float(np.frombuffer(b, '<f4', 1, i)[0]); c = int(np.frombuffer(b, '<u4', 1, i + 4)[0])
        if i + 8 + 28 * c > len(b): break
        F.append((y, np.frombuffer(b, '<f4', 7 * c, i + 8).reshape(c, 7).astype(float))); i += 8 + 28 * c
    return F

def path(a):
    """Size, stretch, the two axes of the oval, and where on it each rock is."""
    x, v, m = a[:, :3] * AU, a[:, 3:6], a[:, 6]
    r = np.linalg.norm(x, axis=1); A = 1 / (2 / r - (v * v).sum(1) / MU)
    h = np.cross(x, v); ev = np.cross(v, h) / MU - x / r[:, None]; e = np.linalg.norm(ev, axis=1)
    P = ev / e[:, None]; Q = np.cross(h / np.linalg.norm(h, axis=1)[:, None], P)
    b = A * np.sqrt(np.maximum(0, 1 - e * e))
    E = np.arctan2((x * Q).sum(1) / b, (x * P).sum(1) / A + e)
    return dict(A=A / AU, e=e, P=P, Q=Q, b=b / AU, M=E - e * np.sin(E), n=np.sqrt(MU / A**3), m=m)
def at(k, E):
    return (k['A'][:, None] * (np.cos(E) - k['e'][:, None]))[..., None] * k['P'][:, None] + (k['b'][:, None] * np.sin(E))[..., None] * k['Q'][:, None]

LINES_IN = None  # the colour of every rock's path at a save, where they are told apart (disc10_look.py)
def start(p, c):
    global F, Y, HITS, GREAT, BIG, TY, K
    F = load(p); Y = np.array([f[0] for f in F]); K = {}
    HITS = np.array([float(r[0]) for r in csv.reader(open(c))])
    GREAT = [[float(v) for v in r[:4]] for r in csv.reader(open(c)) if float(r[2]) > .045]
    BIG = np.array([(np.sort(f[1][:, 6])[::-1].tolist() + [0] * 5)[:5] for f in F])
    face = lambda n: skia.Typeface.MakeFromFile(os.path.join(HERE, 'fonts', n))
    TY = {k: face(f'IBMPlex{n}.ttf') for k, n in dict(sb='Serif-Bold', s='Serif-Regular', mb='Mono-Bold', m='Mono-Regular').items()}
def kept(i):
    if i not in K:
        if len(K) > 40: K.clear()
        K[i] = path(F[i][1])
        if LINES_IN: K[i]['col'] = LINES_IN(i)
    return K[i]

def paint(c, **k):
    return skia.Paint(AntiAlias=True, Color=c, **k)
def text(cv, s, x, y, size, face, color=INK, mid=False, right=False, edge=0, alpha=1):
    f = skia.Font(TY[face], size); w = f.measureText(s)
    x = x - w / 2 if mid else x - w if right else x
    if edge:
        p = paint(BG, Style=skia.Paint.kStroke_Style, StrokeWidth=edge, StrokeJoin=skia.Paint.kRound_Join); p.setAlphaf(alpha); cv.drawString(s, x, y, f, p)
    p = paint(color); p.setAlphaf(p.getAlphaf() * alpha); cv.drawString(s, x, y, f, p)
smooth = lambda u: (lambda v: v * v * (3 - 2 * v))(min(1, max(0, u)))
CX, CY = 610, 505
def eye(t):
    """How the disc is looked at: leaning back, turning slowly, and drawing away as it spreads."""
    lean, turn = np.radians(52), np.radians(-20 + 0.28 * t)
    return lean, turn, 430 - 145 * smooth((t - 15) / 40)
def flat(p, t):
    lean, turn, big = eye(t); c, s = np.cos(turn), np.sin(turn)
    x = p[..., 0] * c - p[..., 1] * s; y = p[..., 0] * s + p[..., 1] * c
    return np.stack([CX + big * x, CY - big * (y * np.cos(np.pi / 2 - lean) + p[..., 2] * np.sin(np.pi / 2 - lean))], -1)
RING = np.linspace(0, 2 * np.pi, 97)
def size(m): return 46 * np.cbrt(m)

def ovals(cv, k, t, fade, faint=1):
    if fade <= .01: return
    xy = flat(at(k, np.broadcast_to(RING, (len(k['m']), 97))), t); top = int(np.argmax(k['m']))
    for i in np.argsort(k['m']):
        m = k['m'][i]; big = i == top and m > .06
        p = paint(int(k['col'][i]) if 'col' in k else HOT if big else COOL, Style=skia.Paint.kStroke_Style, StrokeWidth=float(1 + 4.2 * np.sqrt(m)))
        p.setAlphaf(float(fade * faint * (1 if big else min(.85, (.24 if 'col' in k else .13) + 1.5 * np.sqrt(m) * .55))))
        g = skia.Path(); g.addPoly([skia.Point(float(a), float(b)) for a, b in xy[i][:-1]], True); cv.drawPath(g, p)

def frame(j):
    t = j / FPS; y = year(t); i = max(0, min(len(F) - 1, bisect.bisect_right(Y, y) - 1)); n = min(i + 1, len(F) - 1)
    k = kept(i); f = (y - Y[i]) / (Y[n] - Y[i]) if n > i else 0
    s = skia.Surface(round(W * Z), HIGH); cv = s.getCanvas(); cv.clear(BG); cv.scale(Z, Z)
    cv.save(); cv.clipRect(skia.Rect.MakeLTRB(0, 96, 1216, 905))
    lines = smooth((t - 13.5) / 2)
    if y <= 10 and t < T0[1]: ovals(cv, k, t, 1, .22 + .78 * lines)
    else:
        if pace(t) < 1.5e5:
            u = smooth((f - .5) * 1.6 + .5)  # a save holds, then fades into the next
            ovals(cv, k, t, 1 - u); ovals(cv, kept(n), t, u)
        else:  # the paths swing round faster than the pictures come: the last third of a second of them, together
            back = sorted({max(0, bisect.bisect_right(Y, year(t - z / FPS)) - 1) for z in range(10)})
            for z, b in enumerate(back): ovals(cv, kept(b), t, .12 + .3 * (z + 1) / len(back))
    glow = skia.Paint(AntiAlias=True, Shader=skia.GradientShader.MakeRadial((CX, CY), 46, [0xffffffff, 0xffffe3a8, 0x66ffb44a, 0x00ff9020], [0, .16, .34, 1]))
    cv.drawCircle(CX, CY, 46, glow)
    dots = 1 - lines
    if dots > 0:
        M = k['M'] + k['n'] * (y - Y[i]) * YEAR; E = M.copy()
        for _ in range(12): E = E - (E - k['e'] * np.sin(E) - M) / (1 - k['e'] * np.cos(E))
        xy = flat(at(k, E[:, None]), t)[:, 0]; top = int(np.argmax(k['m']))
        for q in range(len(xy)):
            p = paint(COOL); p.setAlphaf(dots); cv.drawCircle(float(xy[q, 0]), float(xy[q, 1]), float(size(k['m'][q]) * .5), p)
    cv.restore()
    # how far is far
    bar = eye(t)[2]; cv.drawLine(60, 868, 60 + bar, 868, paint(DIM, StrokeWidth=2)); text(cv, 'the Earth’s distance from the Sun', 60, 892, 19, 's', DIM)
    # the count
    X, R = 1265, 1860
    text(cv, 'Re: Creation · real engine output', 60, 60, 21, 'm', DIM)
    yy = f'{y:,.1f}' if y < 10 else f'{int(y // 1000) * 1000:,}' if y >= 1000 else f'{int(y):,}'
    text(cv, 'year ' + yy, X, 82, 46, 'mb')
    q = pace(t); still = t >= T0[-2]
    say = 'stopped' if still else f'one second is {q:.1f} years' if q < 10 else f'one second is {float(f"{q:.2g}"):,.0f} years'
    text(cv, say, X, 116, 21, 'm', DIM)
    text(cv, f'{len(k["m"])} rocks · {int((HITS <= y).sum())} hits so far', X, 146, 21, 'm', DIM)
    g = [h for h in GREAT if h[0] <= y]
    if g:
        since = next(z for z in range(j, -1, -1) if z == 0 or year(z / FPS) < g[-1][0]); new = 1 - smooth((j - since) / FPS / 3)
        text(cv, f'last big hit: {g[-1][1]:.2f} + {g[-1][2]:.2f} Earths, {g[-1][3] / 1000:.1f} km/s', X, 176, 21, 'm', DIM)
        text(cv, f'last big hit: {g[-1][1]:.2f} + {g[-1][2]:.2f} Earths, {g[-1][3] / 1000:.1f} km/s', X, 176, 21, 'm', INK, alpha=new)
    # every rock, by how far out it is and how stretched its path is
    L, Rr, T, B = X + 34, R, 246, 560
    text(cv, 'Every rock, sized by its true radius', X, 224, 23, 's')
    px = lambda a: L + (Rr - L) * a / 2.5
    py = lambda e: B - 48 - (B - 48 - T) * e / .8
    for v in (0, .5, 1, 1.5, 2, 2.5): cv.drawLine(px(v), T, px(v), B, paint(GRID)); text(cv, f'{v:g}', px(v), B + 24, 18, 's', DIM, mid=True)
    for v, w in ((0, 'round'), (.7, 'stretched')):
        cv.drawLine(L, py(v), Rr, py(v), paint(GRID)); text(cv, w, Rr, py(v) - 7, 17, 's', DIM, right=True)
    text(cv, 'average distance from the star (Earth’s = 1)', (L + Rr) / 2, B + 52, 19, 's', DIM, mid=True)
    cv.save(); cv.clipRect(skia.Rect.MakeLTRB(L - 30, T - 20, Rr + 4, B))
    o = np.argsort(-k['m']); near = []
    for z, w in enumerate(o):
        m = k['m'][w]; r = float(size(m) * .62); x0, y0 = float(px(k['A'][w])), float(py(k['e'][w]))
        cv.drawCircle(x0, y0, r + 1, paint(BG)); cv.drawCircle(x0, y0, max(r, 1.1), paint(HOT if z == 0 and m > .06 else 0xff9b998f))
        if z < 2 and m > .13: near.append((x0, y0, m))
    for x0, y0, m in near: text(cv, f'{m:.2f}', x0, y0 + 7, 20, 'mb', INK, mid=True, edge=5)
    cv.restore()
    # what the five biggest weigh
    T, B = 690, 905; text(cv, 'What the five biggest weigh (Earth = 1)', X, 664, 23, 's')
    qx = lambda v: L + (Rr - L) * v / 3e7
    qy = lambda m: B - (B - T) * m / 1.5
    for v in (0, .5, 1, 1.5): cv.drawLine(L, qy(v), Rr, qy(v), paint(GRID)); text(cv, f'{v:g}', L - 8, qy(v) + 6, 18, 's', DIM, right=True)
    for v in (0, 1, 2, 3): text(cv, f'{v * 10}' + (' million years' if v == 3 else ''), qx(v * 1e7) if v < 3 else Rr, B + 26, 18, 's', DIM, mid=0 < v < 3, right=v == 3)
    for r in (4, 3, 2, 1, 0):
        g = skia.Path(); last = float(qy(BIG[0, r])); g.moveTo(float(qx(0)), last)
        for z in np.flatnonzero(np.diff(BIG[:i + 1, r])) + 1:
            g.lineTo(float(qx(Y[z])), last); last = float(qy(BIG[z, r])); g.lineTo(float(qx(Y[z])), last)
        g.lineTo(float(qx(y)), last)
        cv.drawPath(g, paint(HOT if r == 0 else 0xff9b998f, Style=skia.Paint.kStroke_Style, StrokeWidth=3.4 if r == 0 else 1.8))
    cv.drawCircle(float(qx(y)), float(qy(BIG[i, 0])), 6, paint(INK))
    for a, b, words in LINES:
        if a <= t <= b:
            al = smooth((t - a) / .4) * smooth((b - t) / .4); row = words.split('\n')
            for z, w in enumerate(row): text(cv, w, CX, 972 + 50 * z - (0 if len(row) > 1 else -22), 39, 'sb', INK, mid=True, edge=9, alpha=al)
    text(cv, 'directed by me, coded by AI', R, 1004, 21, 'm', DIM, right=True)
    text(cv, 'Dots and lines are far thicker than true.', R, 1034, 18, 's', DIM, right=True)
    return s.makeImageSnapshot()

def piece(a):
    n, lo, hi, out = a; part = f'{out}.{n}.mp4'
    p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgra', '-s', f'{round(W * Z)}x{HIGH}', '-r', str(FPS), '-i', '-',
                          '-c:v', 'libx264', '-threads', '1', '-preset', 'veryfast', '-crf', '20', '-pix_fmt', 'yuv420p', part], stdin=subprocess.PIPE)
    for j in range(lo, hi): p.stdin.write(frame(j).toarray(colorType=skia.kBGRA_8888_ColorType).tobytes())
    p.stdin.close(); assert p.wait() == 0; return part

if __name__ == '__main__':
    b, c, out = args[:3]
    if '--still' in args:
        start(b, c)
        for s in opt('--still', '').split(','): frame(int(float(s) * FPS)).save(f'{out}.{s}.png', skia.kPNG)
        sys.exit()
    N = round(LONG * FPS); n = 24; cut = [N * i // n for i in range(n + 1)]
    with Pool(3, start, (b, c)) as pool: parts = pool.map(piece, [(i, cut[i], cut[i + 1], out) for i in range(n)], 1)
    open(out + '.txt', 'w').write(''.join(f"file '{os.path.abspath(p)}'\n" for p in parts))
    subprocess.run(['ffmpeg', '-v', 'error', '-y', '-f', 'concat', '-safe', '0', '-i', out + '.txt', '-c', 'copy', '-movflags', '+faststart', out], check=True)
    for p in parts + [out + '.txt']: os.remove(p)
    print(f'{out}: {LONG:.0f} s, {N} pictures')
