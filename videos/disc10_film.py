# The long film of disc 10, built around its voice-over: fourteen parts, each as
# long as its words and its pictures need. Every one of the 261 hits is shown
# close up in order, from examples/planet_hit.rs run again on each row of the
# record (its masses, speed and angle), by the same rules and in more detail.
#
#   python3 videos/disc10_film.py DATA OUT.mp4 [--high 720] [--still s,s,...] [--times]
#
# DATA holds r10.bin, r10.csv, r10.pass, hits/hNNN.bin, hits/mN.bin, fine/*.bin and last.mp4.
import sys, os, csv, bisect, subprocess
import numpy as np, skia
from multiprocessing import Pool
import disc10 as D, closeup as C, disc10_look as V
from disc10 import FPS, W, H, BG, INK, DIM, HOT, COOL, text, smooth, paint, path, at

args = sys.argv[1:]; DATA, OUT = args[:2]
HIGH = int(args[args.index('--high') + 1]) if '--high' in args else 720
Z = HIGH / H
ROWS = [list(map(float, r)) for r in csv.reader(open(f'{DATA}/r10.csv'))]
HY = np.array([r[0] for r in ROWS])
TWO = [r for r in (list(map(float, r)) for r in csv.reader(open(f'{DATA}/r10.pass'))) if 1.43e7 < r[0] < 1.697e7 and r[1] > 1.1 and r[2] > .2]

# Each part: its length, and its captions. A number before a line is a silence, in seconds.
PARTS = [
 ('open', 19, ['This is two worlds hitting each other,\nat nearly ten kilometres a second.', 'Over the two and a half million years before this,\nthey passed close to each other seven times, and grazed once.', 'This time, they don’t miss.']),
 ('what', 26, ['I’m building a world from just the physical laws.', 'I’m a software engineer, not a physicist, so I set the goal\nand the rules, and AI writes the code.', 'Last time, we piled up the rocks by hand to make a planet.', 'This time I wanted to know:\nwould they gather by themselves?']),
 ('start', 33, ['So here is a star, and a hundred rocks going round it.', 'The colours aren’t real. We gave each rock its own,\nso you can follow it.', 'Each one weighs about as much as two of our Moons.\nTogether, they weigh two and a half Earths.', 'From here on, nobody steers. There is gravity,\nand there are rules for how rock breaks, heats up and melts.', 'That’s all.']),
 ('line', 23.5, ['Keep your eye on this one rock.\nIt takes less than a year to go round the star.', 'Let’s have it draw a line behind it.', 'Once round the star, and that line is its path.', 'It will follow almost the same line next time,\nand the time after that.']),
 ('lines', 35, ['Now, this took millions of years, so we have to speed it up,\nto thousands of years every second.', 'The rocks would be going round too fast to see.', 'So we’ll take the rocks away, and leave the lines.', 'One line is one rock. A thicker line is a heavier rock.', 'And where two lines cross, two rocks can meet.']),
 ('first', 41, ['And they do meet. Every time two of them hit,\nyou’ll see it up close, over here.', 1.5, 'The number at the top of each box is which collision it is.', 'The numbers at the bottom are what the two rocks weigh,\nin Earth masses.', 1.5, 'In the first two hundred thousand years there are 46 collisions,\nand most of them end with the rocks sticking together.']),
 ('ahead', 44, ['Then one rock gets ahead. It’s the blue line.', 'The heavier it gets, the harder it pulls,\nand the more it hits.', 'After a million years, it weighs seven tenths of an Earth.', 2, 'But it isn’t all building. From here on,\nfewer than half of the hits end in one rock.', 'Some just graze.', 2.5, 'Others break into pieces.']),
 ('heavy', 54, [14, 'At six point four million years,\nit weighs as much as the Earth.', 'And it has made a mess of everyone else.', 'All those neat circles are now stretched,\ntilted and crossing each other.']),
 ('misses', 94, ['Now the blue one has company. It weighs more than the Earth.\nThis red one is a fifth of that.', 'Their paths cross, and for two and a half million years\nthey keep almost meeting.', 'While we watch these two, the rest of the disc carries on.\nIf anything else hits, it’ll show up on the right.']),
 ('torn', 42, []),  # two rocks that break and pull themselves together: disc10_reform.py, with its words
 ('big', 36, ['And then, just before seventeen million years:', 3.4, 'They don’t miss.', 9.5, 'Nearly all of it melts.', 1.5, 'Where there were two worlds, there is one.']),
 ('second', 43, [3, 'Farther out, something else has been growing.', 15, 'Two rocks, about a third and a quarter of an Earth,\nend up on crossing paths.', 'They hit at nearly seven kilometres a second,', 2.5, 'and that’s our second world.']),
 ('made', 73, ['So, after thirty million years: a hundred rocks have become\ntwo worlds, and 92 small rocks that are still flying about.', 'One world is heavier than the Earth,\nand its year is 198 days.', 'The other is about half an Earth,\nand its year is 496.', 'We never told it how many planets to make.', 'This was a rehearsal for the final simulation, which will decide\nwhat our world’s solar system starts out with.', 'There’s no gas in it yet,\nand every rock is made of the same stuff.', 'But it was a great proof of concept: the engine can follow\na hundred rocks as they hit, melt and grow into worlds.', 'The next version is meant to begin from gas and dust,\nwith more than one kind of material.', 'And this disc doesn’t stop here. A longer run of it is coming\nas its own video, with no talking, just the disc.', 'Subscribe if you’d like to see it.']),
 ('end', 20, []),  # room for YouTube's own buttons
]
T = {}; t0 = 0
for n, L, _ in PARTS: T[n] = (t0, t0 + L); t0 += L
LONG = t0
SAY = []
for n, L, lines in PARTS:
    t = T[n][0] + .7
    for q in lines:
        if isinstance(q, (int, float)): t += q; continue
        d = max(1.8, len(q.split()) / 2.55 + .5); SAY.append((t, t + d, q)); t += d + .35
    if t > T[n][1] + .6: print('too long:', n, round(t - T[n][1], 1))
# In the misses, the words are laid on the pictures: each pass, and the graze among them.
M0 = next(a for a, b, q in SAY if q.startswith('While we watch')) - .3  # the panel is up as the line about it is said
FULL = {'h191': .74, 'm4': .68}  # how much of these two clips is played
VISITS = [('m0', 12), ('m1', 5), ('swing', 21), ('m2', 5), ('h191', 8.5), ('m3', 4.5), ('m4', 10), ('m5', 7), ('m6', 4.5)]
SPOTS = []; t = M0
for (n, d), w in zip(VISITS, ('A miss.', 'Another miss.', '', 'Another miss.', 'Then they graze, and both get away.', 'Miss.', 'This time it’s so close that they scrape,\nand the small one is pulled out to twice as long as it is wide.', 'Miss.', 'And miss.')):
    if n == 'swing':  # how the miss just seen changed both paths, drawn by disc10_swing.py
        SPOTS.append((t, t + d, n, None, '')); SAY += [(t + z * d / 24, t + q * d / 24, l) for z, q, l in ((.5, 5.8, 'They never touch,'), (6.2, 12.4, 'but gravity swings each of them round as they pass.'), (13, 17.8, 'So both come out on new paths.'), (18.2, 23.7, 'The small one’s year drops from about 249 days to 180.'))]; t += d; continue
    row = ROWS[191] if n == 'h191' else TWO[int(n[1])]
    SPOTS.append((t, t + d, n, row, '')); SAY.append((t + (.9 if n != 'm0' else 9.6), t + d - .4, w)); t += d
assert abs(t - T['misses'][1]) < 2, t - T['misses'][1]
import disc10_reform as RE
SPOTS.append((*T['torn'], 'torn', None, '')); SAY += [(T['torn'][0] + a, T['torn'][0] + b, q) for a, b, q in RE.SAY]
SPOTS += [(T['open'][0], T['open'][1], 'h203', None, ''), (T['big'][0] + 4.2, T['big'][1], 'h203', ROWS[203], ''), (T['second'][1] - 13, T['second'][1], 'h255', ROWS[255], '')]
SHOW = [(T['ahead'][0] + 26, T['ahead'][0] + 30.4, 64, 'a graze'), (T['ahead'][0] + 30.6, T['ahead'][0] + 37, 81, 'in pieces')]  # held up larger

# The clock. Within a part the years are dealt half evenly and half by the hits in them, so that each can be seen.
def deal(a, b, y0, y1, share=.6):
    hs = np.unique(HY[(HY > y0) & (HY < y1)]); k = np.concatenate([[y0], hs, [y1]]); n = len(k)
    even = (k - y0) / (y1 - y0); by = (np.arange(n)) / (n - 1); return a + (b - a) * ((1 - share) * even + share * by), k
CT, CY = [0.], [0.]
def leg(a, b, y0, y1, share=.6):
    t, y = deal(a, b, y0, y1, share); CT.extend(t[0 if t[0] > CT[-1] else 1:]); CY.extend(y[len(y) - len(t[0 if t[0] > CT[-1] else 1:]):])
S0 = T['start'][0]; CT = [0., S0]; CY = [0., 0.]
CT.append(T['lines'][1] - 2); CY.append(7.4); CT.append(T['first'][0]); CY.append(7.5)
leg(T['first'][0], T['first'][1] - 1, 7.5, 2e5, .5); leg(T['first'][1] - 1, T['ahead'][0] + 15, 2e5, 1e6, .7)
said = lambda l: next(a for a, b, q in SAY if q.startswith(l))
EARTH1, TANGLE = said('At six point four'), said('All those neat')
leg(T['ahead'][0] + 15, EARTH1, 1e6, 6.4e6, .9); leg(EARTH1, TANGLE, 6.4e6, 7.1e6, .9)
CT.append(TANGLE + 8); CY.append(7.13e6)  # slow, so as to look at the tangle
leg(TANGLE + 8, T['misses'][0] + 1, 7.13e6, 1.42e7, .9)
t = T['misses'][0] + 1; y = 1.42e7
for a, b, n, r, _ in SPOTS[:9]:
    if n == 'swing': CT.append(b); CY.append(y); t = b; continue
    c = a + .45 * (b - a); leg(t, c, y, r[0] - 1, .85); CT.append(b - .5); CY.append(r[0] + 1); t, y = b - .5, r[0] + 1
CT.append(T['big'][0]); CY.append(y); leg(T['big'][0], T['big'][0] + 3.5, y, ROWS[203][0] - 100, .5)
CT += [T['big'][1] - .5]; CY += [ROWS[203][0] + 1]
leg(CT[-1], T['second'][1] - 13.5, CY[-1], ROWS[255][0] - 1, .7); CT += [T['second'][1] - 1]; CY += [ROWS[255][0] + 1]
leg(CT[-1], T['made'][0] + 9, CY[-1], 3e7, .6); CT += [LONG]; CY += [3e7]
CT, CY = np.array(CT), np.array(CY); CT = np.maximum.accumulate(CT + np.arange(len(CT)) * 1e-7)
def year(t): return float(np.interp(t, CT, CY))
D.year = year
def pace(t): return (year(t + 1.5) - year(t - 1.5)) / 3
WHEN = np.interp(HY + np.arange(len(HY)) * 1e-4, CY + np.arange(len(CY)) * 1e-6, CT)
# Which place each hit is shown in, and for how long: the next place is the one free longest.
PLACES = 6; TILE = 284; STAY = 3.0
free = [-9.] * PLACES; SEAT = []
for i, w in enumerate(WHEN):
    # Only the bottom two are clear while an example is held up, and the right-hand three while a miss fills the screen.
    can = [4, 5] if any(a - 1.3 <= w < b for a, b, *_ in SHOW) else [1, 3, 5] if T['misses'][0] - 1 < w < T['big'][0] + 4.2 else range(6)
    p = min(can, key=lambda q: free[q]); SEAT.append((p, w)); free[p] = w
NEXT = [min([b for q, b in SEAT[i + 1:] if q == p] + [1e9]) for i, (p, a) in enumerate(SEAT)]
HERE = said('And they do meet') + 3.4  # 'over here'
if '--times' in args:
    print('\n'.join(f'{n}: {a:.0f}-{b:.0f}, years {year(a):.0f} to {year(b):.0f}, hits {((WHEN>=a)&(WHEN<b)).sum()}' for n, (a, b) in T.items()))
    gone = np.array([n - a for (_, a), n in zip(SEAT, NEXT)]); print('shortest shown', np.sort(gone)[:8].round(2), 'under 1.5 s:', (gone < 1.5).sum(), LONG); sys.exit()

CLIPS = {}
def clip(n):
    if n not in CLIPS:
        if len(CLIPS) > 9: CLIPS.pop(next(iter(CLIPS)))
        f = f'{DATA}/fine/{n}.bin'; f = f if os.path.exists(f) else f'{DATA}/hits/{n}.bin'
        if not os.path.exists(f): CLIPS[n] = None; return None
        F = C.read(f); w = F[0, :, 7]; a = w == w[0]; a = a if F[0, a, 3].sum() * 1 >= F[0, ~a, 3].sum() else ~a
        r = lambda s: float(np.ptp(F[0, s, 0]) / 2) if s.sum() > 3 else float(F[0, s, 3].max())
        d = np.linalg.norm(np.median(F[:, a, :3], 1) - np.median(F[:, ~a, :3], 1), axis=1)
        far = d <= (r(a) + r(~a)) * 1.03; c = int(np.argmax(far)) if far.any() else int(np.argmin(d))
        CLIPS[n] = F, a, r(a), r(~a), c
    return CLIPS[n]
def closeup(n, u, w, h, wide, lean=.35):
    """Clip n at u of the way through what is shown of it, w by h. Nought is before they touch, a quarter is contact."""
    q = clip(n)
    if q is None: return None
    F, a, ra, rb, c = q; rate = len(F) / (6 if len(F) == 216 else 1 if len(F) == 18 else 8)  # saves an hour
    size = (ra + rb); hours = .55 * u / .25 if u < .25 else .55 + 3.4 * ((u - .25) / .75) ** 1.25
    b = C.moment(F, c + (hours - .55) * rate).copy()
    A, B = np.median(b[a, :3], 0), np.median(b[~a, :3], 0); k = smooth((u - .3) / .4); share = .5 * (1 - k)
    sep = np.linalg.norm(A - B); share = share if sep < 2.5 * size else share * 2.5 * size / sep
    b[:, :3] -= A * (1 - share) + B * share
    V.STEP = 3600 / rate; V.MASS[n] = sum((ROWS[int(n[1:])] if n[0] == 'h' else TWO[int(n[1:])])[1:3]); T, col, light = V.view(n, F, a)
    b[:, :3] = b[:, :3] @ T.T
    return C.draw(b, w, size * wide * w / h, 0, high=h, rock=col, light=light)
def put(cv, a, x, y, w, h):
    a = (np.dstack([a, np.ones(a.shape[:2])]) * 255).astype('u1').copy()
    cv.drawImageRect(skia.Image.fromarray(a, colorType=skia.kRGBA_8888_ColorType), skia.Rect.MakeXYWH(x, y, w, h), skia.SamplingOptions(skia.FilterMode.kLinear))

def start():
    global LAST, SW; import disc10_swing as SW
    D.start(f'{DATA}/r10.bin', f'{DATA}/r10.csv'); SW.start(); LAST = None; V.start(DATA); RE.HI = HIGH; RE.start(sys.modules[__name__])
def last(i):
    """The planet short, as it was posted."""
    global LAST
    if LAST is None:
        b = subprocess.run(['ffmpeg', '-v', 'error', '-ss', '14', '-t', '7', '-i', f'{DATA}/last.mp4', '-vf', 'fps=30,scale=-2:900', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-'], stdout=subprocess.PIPE).stdout
        w = 506; LAST = np.frombuffer(b, 'u1').reshape(-1, 900, w, 3)
    return LAST[min(i, len(LAST) - 1)]

def words(cv, t, mid, y=972):
    for a, b, q in SAY:
        if a <= t <= b:
            al = smooth((t - a) / .3) * smooth((b - t) / .3); row = q.split('\n')
            for z, w in enumerate(row): text(cv, w, mid, y + 50 * z - (0 if len(row) > 1 else -22), 38, 'sb', INK, mid=True, edge=10, alpha=al)
def years(y): return f'{y:,.1f}' if y < 100 else f'{int(y // 1000) * 1000:,}' if y >= 1000 else f'{int(y):,}'
D.CX, D.CY = 610, 490
TILT = lambda t: (np.radians(52), np.radians(-20 + .18 * (t - S0)), 430 - 145 * smooth((t - T['first'][0]) / 60))
D.eye = TILT

def crossing():
    """Two paths of the first save that really do come close, and where."""
    k = D.kept(0); P = at(k, np.broadcast_to(np.linspace(0, 2 * np.pi, 361), (len(k['m']), 361))); best = None
    for i in range(0, 100, 3):
        for j in range(i + 1, 100):
            d = np.linalg.norm(P[i, ::4, None] - P[j, None, ::4], axis=-1); q = np.unravel_index(d.argmin(), d.shape)
            turn = np.linalg.norm(np.cross(P[i, (q[0] * 4 + 2) % 360] - P[i, q[0] * 4], P[j, (q[1] * 4 + 2) % 360] - P[j, q[1] * 4])) * 1e3
            s = turn
            if d.min() < .006 and (best is None or s > best[0]): best = s, i, j, P[i, q[0] * 4]
    return best[1:]
CROSS = None

LENS = []; PAIR, SAND = 0xffe2714a, 0xffe9c27c  # rocks 39 and 3, as disc10_look.py has them
def lens(cv, t, k, pair, on):
    """Where the two lines cross, a good deal nearer."""
    X, Y, R, big = 1560, 560, 250, 9; c = D.flat(pair[2][None], t)[0]
    cv.save(); g = skia.Path(); g.addCircle(X, Y, R); cv.clipPath(g, True); cv.drawCircle(X, Y, R, paint(0xff15171d))
    for q in range(len(k['m'])):
        xy = (D.flat(at({z: k[z][q:q + 1] for z in ('A', 'e', 'P', 'Q', 'b')}, np.linspace(0, 2 * np.pi, 721)[None]), t)[0] - c) * big + (X, Y); two = q in pair[:2]
        p = paint(INK if two else k['col'][q], Style=skia.Paint.kStroke_Style, StrokeWidth=6 if two else 2); p.setAlphaf(float(on * (1 if two else .16))); h = skia.Path(); h.addPoly([skia.Point(float(u), float(v)) for u, v in xy], False); cv.drawPath(h, p)
    cv.restore(); p = paint(0xffffb44a, Style=skia.Paint.kStroke_Style, StrokeWidth=3.5); p.setAlphaf(float(on)); cv.drawCircle(X, Y, R, p)
    text(cv, 'the same place, closer', X, 270, 24, 's', DIM, mid=True, alpha=on); text(cv, 'two rocks can meet here', X, 870, 28, 's', INK, mid=True, alpha=on)

def disc(cv, t, y):
    """The disc: real rocks for the first years, whole paths after."""
    global CROSS
    F, Y = D.F, D.Y; i = max(0, min(len(F) - 1, bisect.bisect_right(Y, y) - 1)); n = min(i + 1, len(F) - 1); k = D.kept(i)
    f = (y - Y[i]) / (Y[n] - Y[i]) if n > i else 0
    cv.save(); cv.clipRect(skia.Rect.MakeLTRB(0, 84, 1216, 905))
    a, b = T['line'], T['lines']; ONE = 7
    alone = smooth((t - a[0]) / 1.5) * (1 - smooth((t - b[0] - 1) / 2))       # only one rock
    drawn = smooth((t - b[0] - 2) / 6) if t > b[0] else 0                       # the others' lines
    rocks = 1 - smooth((t - said('So we’ll take') - .5) / 1.6)
    if t < T['first'][0] + .2:
        M = k['M'] + k['n'] * (y - Y[i]) * D.YEAR; E = M.copy()
        for _ in range(12): E = E - (E - k['e'] * np.sin(E) - M) / (1 - k['e'] * np.cos(E))
        order = np.argsort(k['A']); one = order[ONE * 7]
        g0 = a[0] + 7.2; back = k['n'] * (y - year(g0)) * D.YEAR if t > g0 else 0 * k['n']
        pair = None
        if t > b[0] + 22:
            if CROSS is None: CROSS = crossing()
            pair = CROSS; on = smooth((t - b[0] - 22) / 1.5)
        for q in range(len(E)):
            long = min(2 * np.pi, back[q]) if q == one else 2 * np.pi * drawn
            if long <= 0: continue
            e = np.linspace(E[q] - long, E[q], max(3, int(97 * long / 6.28) + 1)); xy = D.flat(at({z: k[z][q:q + 1] for z in ('A', 'e', 'P', 'Q', 'b')}, e[None]), t)[0]
            p = paint(INK if q == one and alone > .1 or pair and q in pair[:2] else k['col'][q], Style=skia.Paint.kStroke_Style, StrokeWidth=2.6 if q == one and alone > .1 or pair and q in pair[:2] else 1.7)
            p.setAlphaf(float(1 if q == one and alone > .1 else .62 if not pair else 1 if q in pair[:2] else .62 - .5 * on)); g = skia.Path(); g.addPoly([skia.Point(float(u), float(v)) for u, v in xy], False); cv.drawPath(g, p)
        xy = D.flat(at(k, E[:, None]), t)[:, 0]
        for q in range(len(E)):
            p = paint(INK if q == one and alone > .1 else k['col'][q]); p.setAlphaf(float(rocks * (1 if q == one else 1 - .86 * alone))); cv.drawCircle(float(xy[q, 0]), float(xy[q, 1]), 9 if q == one and alone > .1 else 6.7, p)
        if pair:
            c = D.flat(pair[2][None], t)[0]; p = paint(0xffffb44a, Style=skia.Paint.kStroke_Style, StrokeWidth=3.5); p.setAlphaf(float(on)); cv.drawCircle(float(c[0]), float(c[1]), 24 + 3 * np.sin(t * 4), p)
            LENS.append((pair, on))
    elif pace(t) < 1.2e5:
        u = smooth((f - .5) * 1.6 + .5); D.ovals(cv, k, t, 1 - u); D.ovals(cv, D.kept(n), t, u)
    else:
        back = sorted({max(0, bisect.bisect_right(Y, year(t - z / FPS)) - 1) for z in range(10)})
        for z, q in enumerate(back): D.ovals(cv, D.kept(q), t, .12 + .3 * (z + 1) / len(back))
    glow = skia.Paint(AntiAlias=True, Shader=skia.GradientShader.MakeRadial((D.CX, D.CY), 46, [0xffffffff, 0xffffe3a8, 0x66ffb44a, 0x00ff9020], [0, .16, .34, 1]))
    if T['misses'][0] <= t < M0:  # the two that the story now follows
        i = int(np.argmin(np.abs(k['m'] - TWO[0][2]))); xy = D.flat(at({z: k[z][i:i + 1] for z in ('A', 'e', 'P', 'Q', 'b')}, D.RING[None]), t)[0]
        p = paint(PAIR, Style=skia.Paint.kStroke_Style, StrokeWidth=4); p.setAlphaf(float(smooth((t - T['misses'][0]) / 1.5))); g = skia.Path(); g.addPoly([skia.Point(float(u), float(v)) for u, v in xy[:-1]], True); cv.drawPath(g, p)
    cv.drawCircle(D.CX, D.CY, 46, glow); cv.restore(); return k

def part_of(t): return next(n for n, (a, b) in T.items() if a <= t < b)
def weigh(m): return f'{m:.2f}' if m >= .01 else f'{m:.4f}' if m >= .001 else f'{m:.5f}'
SIDE = 1516  # where the panel of the other hits begins, while a miss fills the rest
def tiles(cv, t, seen, big=None, gone=0):
    """The hits, close up, as they come."""
    X = 1265
    for i in range(max(0, seen - 14), seen):
        if f'h{i:03d}' in ('h191', 'h201', 'h203', 'h255') and t > M0: continue  # these have the whole screen
        p, a = SEAT[i]
        if t >= min(NEXT[i], a + 6) or big and p < 4 or gone > 0: continue
        px, py = X + p % 2 * (TILE + 14), 196 + p // 2 * (TILE + 8); u = min(1, (t - a) / STAY); r = ROWS[i]; n = round(TILE * Z)
        im = closeup(f'h{i:03d}', .1 + .9 * u, n, n, 2.9)
        if im is not None: put(cv, im, px, py, TILE, TILE)
        al = min(1, (a + 6 - t) / .8)
        text(cv, f'collision {i + 1}', px + 10, py + 28, 21, 'mb', edge=5); text(cv, f'{weigh(r[1])} + {weigh(r[2])} Earths', px + 10, py + TILE - 12, 18, 'm', DIM, edge=5)
        p = paint(0xffffffff); p.setAlphaf(max(0., .5 - 2.5 * (t - a))); cv.drawRect(skia.Rect.MakeXYWH(px, py, TILE, TILE), p)
        if al < 1: p = paint(0xff191b22 if part_of(t) == 'misses' and t >= M0 else BG); p.setAlphaf(1 - al); cv.drawRect(skia.Rect.MakeXYWH(px, py, TILE, TILE), p)

def frame(j):
    t = j / FPS; y = year(t); s = skia.Surface(round(W * Z), HIGH); cv = s.getCanvas(); cv.clear(BG); cv.scale(Z, Z)
    part = next(n for n, (a, b) in T.items() if a <= t < b); w, h = round(W * Z), HIGH
    spot = next((q for q in SPOTS if q[0] <= t < q[1]), None)
    if spot and spot[2] == 'swing':
        a, b = spot[:2]; SW.draw(cv, (t - a) / (b - a) * 24, False); v = smooth((t - a) / .5) * smooth((b - t) / .5)
        if v < 1: p = paint(BG); p.setAlphaf(1 - v); cv.drawRect(skia.Rect.MakeWH(W, H), p)
        words(cv, t, W / 2)
    elif spot and spot[2] == 'torn': RE.draw(cv, t - spot[0], False); words(cv, t, W / 2)
    elif spot:
        a, b, n, row, _ = spot; u = (t - a) / (b - a)
        if part == 'open': u = .02 + .1975 * u / .93 if u < .93 else .2175 + .012 * (u - .93) / .07  # they touch, and it fades
        elif n[0] == 'm' and n != 'm4': u *= .55
        elif n in FULL: u *= FULL[n]
        side = part == 'misses'; wide = SIDE if side else W
        im = closeup(n, u, round(wide * Z), h, 2.9 if n[0] == 'h' and n != 'h191' else 5.2)
        cv.clear(0xff000000)
        if im is not None: put(cv, im, 0, -60, wide, H)
        if row:
            left = 880 if side else 60  # clear of the small one, which comes in at the left
            text(cv, 'year ' + years(row[0]), left, 82, 46, 'mb', edge=8)
            text(cv, (f'collision {int(n[1:]) + 1}: ' if n[0] == 'h' else 'a miss: ') + f'{row[1]:.2f} and {row[2]:.2f} Earths, {row[3] / 1000:.1f} km/s', left, 118, 21, 'm', DIM, edge=6)
            text(cv, 'run again in more detail, false colours', left, 148, 21, 'm', DIM, edge=6)
        v = smooth((t - a) / .35) * smooth((b - t) / (1.2 if part == 'open' else .35))
        if v < 1: p = paint(BG); p.setAlphaf(1 - v); cv.drawRect(skia.Rect.MakeWH(wide, H), p)
        if side:  # a panel of its own, so that these are not taken for part of the scene
            cv.drawRect(skia.Rect.MakeLTRB(SIDE, 0, W, H), paint(0xff191b22)); cv.drawLine(SIDE, 0, SIDE, H, paint(DIM, StrokeWidth=2))
            text(cv, 'Meanwhile, elsewhere', 1563, 76, 27, 'sb'); text(cv, 'other collisions still', 1563, 114, 24, 's', DIM); text(cv, 'happening in the disc', 1563, 144, 24, 's', DIM)
            n = int((WHEN <= t).sum()); tiles(cv, t, n)
            if not any(t < min(NEXT[i], SEAT[i][1] + 6) for i in range(n - 8, n) if i != 191): text(cv, 'none just now', 1563, 226, 22, 's', DIM)
        words(cv, t, wide / 2)
    elif part == 'end':
        q = t - T['end'][0]; im = closeup('h203', .1 + .9 * q / 20, w, h, 2.9); cv.clear(0xff000000); put(cv, im, 0, 0, W, H)
        p = paint(BG); p.setAlphaf(.5); cv.drawRect(skia.Rect.MakeWH(W, H), p); line = paint(DIM, Style=skia.Paint.kStroke_Style, StrokeWidth=2)
        text(cv, 'Re: Creation', W / 2, 170, 96, 'sb', mid=True, edge=10); text(cv, 'directed by me, coded by AI', W / 2, 226, 28, 'm', DIM, mid=True, edge=6)
        cv.drawCircle(330, 560, 130, line); text(cv, 'Subscribe', 330, 760, 34, 'sb', mid=True, edge=8)
        cv.drawRect(skia.Rect.MakeXYWH(1230, 402, 560, 315), line); text(cv, 'Watch next', 1510, 760, 34, 'sb', mid=True, edge=8)
        v = smooth(q / 1) * smooth((20 - q) / 1.5)
        if v < 1: p = paint(BG); p.setAlphaf(1 - v); cv.drawRect(skia.Rect.MakeWH(W, H), p)
    elif part == 'what':
        q = t - T['what'][0]
        g = next(a for a, b, l in SAY if l.startswith('Last time')) - T['what'][0]
        if g < q < g + 6:
            put(cv, last(int((q - g) * 30)) / 255., W / 2 - 253, 30, 506, 900)
        elif q >= g + 6: text(cv, 'Re: Creation', W / 2, 520, 110, 'sb', mid=True, alpha=smooth((q - g - 6.2) / .8))
        else:
            text(cv, 'Re: Creation', W / 2, 500, 110, 'sb', mid=True, alpha=smooth(q / .6)); text(cv, 'directed by me, coded by AI', W / 2, 560, 30, 'm', DIM, mid=True, alpha=smooth((q - 3) / .6))
        words(cv, t, W / 2, 985)
    else:
        k = disc(cv, t, y)
        if LENS: lens(cv, t, k, *LENS.pop())
        if t >= T['first'][0]: text(cv, 'close-ups: each hit run again in more detail, seen from the star', 60, 116, 18, 's', DIM)
        bar = D.eye(t)[2]; cv.drawLine(60, 868, 60 + bar, 868, paint(DIM, StrokeWidth=2)); text(cv, 'the Earth’s distance from the Sun', 60, 892, 19, 's', DIM)
        text(cv, 'Re: Creation · real engine output', 60, 60, 21, 'm', DIM); text(cv, 'false colours', 60, 88, 21, 'm', DIM); X = 1265
        text(cv, 'year ' + years(y), X, 82, 46, 'mb'); q = pace(t)
        text(cv, 'stopped' if q < .01 else 'slowed down' if q < 1 else f'about {float(f"{q:.1g}"):,.0f} years a second', X, 116, 21, 'm', DIM)
        seen = int((WHEN <= t).sum())
        if t >= T['first'][0]: text(cv, f'{len(k["m"])} rocks · collision {seen} of 261', X, 146, 21, 'm', DIM)
        else: text(cv, f'{len(k["m"])} rocks', X, 146, 21, 'm', DIM)
        if t > T['ahead'][0]: text(cv, f'the biggest: {k["m"].max():.2f} Earths', X, 176, 21, 'm', HOT)
        big = next((q for q in SHOW if q[0] <= t < q[1]), None); gone = smooth((t - T['made'][0] - 12) / 2)
        tiles(cv, t, seen, big, gone); v = smooth((t - HERE) / .5) * (1 - smooth((t - HERE - 3) / .8))
        if v > .01: p = paint(INK, Style=skia.Paint.kStroke_Style, StrokeWidth=4); p.setAlphaf(float(v)); cv.drawRoundRect(skia.Rect.MakeLTRB(X - 18, 180, X + 2 * TILE + 32, 1074), 14, 14, p)
        if big:
            a, b, i, what = big; n = round(582 * Z); im = closeup(f'h{i:03d}', .08 + .92 * (t - a) / (b - a), n, n, 3.2); put(cv, im, X, 196, 582, 582)
            text(cv, f'collision {i + 1}', X + 14, 234, 28, 'mb', edge=6); text(cv, what, X + 14, 760, 26, 's', edge=6)
        if gone > 0:
            for z, (q, c, l1, l2) in enumerate(((1.43, 0xff3987e5, '1.43 Earths', 'its year: 198 days'), (.557, SAND, '0.56 Earths', 'its year: 496 days'))):
                r = 92 * np.cbrt(q); p = paint(c); p.setAlphaf(gone); cv.drawCircle(1400, 400 + 290 * z, float(r), p)
                text(cv, l1, 1540, 395 + 290 * z, 36, 'sb', alpha=gone); text(cv, l2, 1540, 438 + 290 * z, 28, 's', DIM, alpha=gone)
            text(cv, 'sizes true to each other', X, 880, 19, 's', DIM, alpha=gone)
        elif T['misses'][0] + 1 < t < M0:
            on = smooth((t - T['misses'][0] - 1) / 1.2)
            for z, (q, c, l) in enumerate(((TWO[0][1], HOT, f'{TWO[0][1]:.2f} Earths'), (TWO[0][2], PAIR, f'{TWO[0][2]:.2f} Earths'))):
                p = paint(c); p.setAlphaf(on); cv.drawCircle(1400, 400 + 270 * z, float(92 * np.cbrt(q)), p); text(cv, l, 1400, 412 + 270 * z + 118, 30, 'sb', mid=True, alpha=on)
        words(cv, t, 610)
    return s.makeImageSnapshot()

def piece(a):
    n, lo, hi = a; part = f'{OUT}.{n}.mp4'
    if os.path.exists(part): return part  # a run that was stopped goes on from its finished pieces
    p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgra', '-s', f'{round(W * Z)}x{HIGH}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-threads', '1', '-preset', 'veryfast', '-crf', '22', '-pix_fmt', 'yuv420p', part + '.part.mp4'], stdin=subprocess.PIPE)
    for j in range(lo, hi): p.stdin.write(frame(j).toarray(colorType=skia.kBGRA_8888_ColorType).tobytes())
    p.stdin.close(); assert p.wait() == 0; os.rename(part + '.part.mp4', part); return part

if __name__ == '__main__':
    if '--still' in args:
        start()
        for s in args[args.index('--still') + 1].split(','): frame(int(float(s) * FPS)).save(f'{OUT}.{s}.png', skia.kPNG)
        sys.exit()
    N = round(LONG * FPS); n = 60; cut = [N * i // n for i in range(n + 1)]
    with Pool(3, start) as pool: parts = pool.map(piece, [(i, cut[i], cut[i + 1]) for i in range(n)], 1)
    open(OUT + '.txt', 'w').write(''.join(f"file '{os.path.abspath(p)}'\n" for p in parts))
    subprocess.run(['ffmpeg', '-v', 'error', '-y', '-f', 'concat', '-safe', '0', '-i', OUT + '.txt', '-c', 'copy', '-movflags', '+faststart', OUT], check=True)
    for p in parts + [OUT + '.txt']: os.remove(p)
    print(f'{OUT}: {LONG:.0f} s, {N} pictures')
