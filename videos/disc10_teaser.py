# The short that goes out ahead of the disc 10 film, tall, from the same record
# and the same close-ups. It fades as the two worlds touch, and does not say
# what comes of it.
#   python3 videos/disc10_teaser.py DATA OUT.mp4 [--high 1920] [--still s,s,...] [--sound OUT.wav]
import sys, os, bisect, subprocess
import numpy as np, skia
from multiprocessing import Pool
args = sys.argv[1:]; DATA, OUT = args[:2]
opt = lambda k, d: args[args.index(k) + 1] if k in args else d
HIGH = int(opt('--high', '1920')); W, H, FPS = 1080, 1920, 30; Z = HIGH / H
sys.argv = [sys.argv[0], DATA, 'x']
import disc10 as D, disc10_film as F
from disc10 import BG, INK, DIM, COOL, text, smooth, paint, at

MISS, DOTS, PATHS, RACE, KEEP, LAST, TOUCH, END, LONG = 0, 5.4, 10.6, 15.2, 27, 37.8, 45.6, 48, 53
SAY = [(-1, 4.8, 'This is a near miss.'), (6, 10.2, 'It began with a hundred rocks\ngoing round a star.'), (11, 14.7, 'Each line is the path of one rock.'),
       (15.9, 20.7, 'Nobody steers. Just gravity, and rules\nfor how rock breaks and melts.'), (21.5, 26.3, 'In thirty million years,\nthey hit 261 times.'),
       (27.5, 30.3, 'These two worlds\nkept missing each other.'), (31.1, 33.9, 'Once, they grazed.'), (34.7, 37.4, 'And missed again.'), (40.2, 44.6, 'Until they didn’t.')]
CUTS = [(27, 30.6, 'm0', .08, .46), (30.6, 34.2, 'h191', .16, .56), (34.2, 37.8, 'm5', .08, .46)]
def year(t): return float(np.interp(t, [DOTS, RACE], [0, 7.4])) if t < RACE else float(np.interp(t, np.linspace(RACE, KEEP - .7, len(CY)), CY))
# The race: dealt out by the hits, so that they come evenly, and every save between is passed.
CY = np.concatenate([[7.4], np.maximum.accumulate(F.HY), [3e7]]); CY = .75 * CY + .25 * np.linspace(7.4, 3e7, len(CY)) * np.linspace(0, 1, len(CY)) ** 2; CY[0] = 7.4
D.year = year
D.eye = lambda t: (np.radians(50), np.radians(-20 + 1.6 * (t - DOTS)), 455 - 120 * smooth((t - RACE + .4) / 1.2) - 95 * smooth((t - RACE) / 8))
TILE, STAY = 318, 2.1
def seats():
    """Which hits are looked at in the race: three places, each taken by whichever has just come."""
    out = []; when = np.interp(F.HY, CY, np.linspace(RACE, KEEP - .7, len(CY)))
    for p in range(3):
        t = RACE + .25 + p * STAY / 3
        while t < KEEP - .9: out.append((t, p, int(np.argmin(np.abs(when - t))))); t += STAY
    return out
SEATS = seats()

def words(cv, t):
    for a, b, q in SAY:
        if a <= t <= b:
            al = smooth((t - a) / .2) * smooth((b - t) / .2); row = q.split('\n')
            for z, w in enumerate(row): text(cv, w, W / 2, 1345 + 68 * z, 52, 'sb', INK, mid=True, edge=14, alpha=al)
def head(cv, *lines):
    for z, l in enumerate(lines): text(cv, l, W / 2, 214 + (0 if z == 0 else 12) + 40 * z, 52 if z == 0 and l.startswith('year') else 27, 'mb' if z == 0 and l.startswith('year') else 'm', INK if z == 0 and l.startswith('year') else DIM, mid=True, edge=8)

def frame(j):
    t = j / FPS; s = skia.Surface(round(W * Z), HIGH); cv = s.getCanvas(); cv.clear(BG); cv.scale(Z, Z); w = round(W * Z)
    shot = next((c for c in [(MISS, DOTS, 'm4', .15, .56), *CUTS, (LAST, END, 'h203', 0, 0)] if c[0] <= t < c[1]), None)
    if shot:
        a, b, n, u0, u1 = shot; cv.clear(0xff000000)
        # The last one comes in slowly, drawing nearer, and goes on slower still once they touch.
        u = float(np.interp(t, [LAST, TOUCH, END], [.055, .2175, .268])) if n == 'h203' else u0 + (u1 - u0) * (t - a) / (b - a)
        im = F.closeup(n, u, w, HIGH, 6.0 - 1.3 * smooth((t - LAST) / (END - LAST)) if n == 'h203' else 7.6); F.put(cv, im, 0, -130, W, H)
        r = F.ROWS[int(n[1:])] if n[0] == 'h' else F.TWO[int(n[1])]
        head(cv, 'year ' + F.years(r[0]), f'{r[1]:.2f} and {r[2]:.2f} Earths, {r[3] / 1000:.1f} km/s', 'this moment, run again in more detail')
        v = (smooth((t - a) / .45) if a else 1) * (smooth((b - .2 - t) / (b - .6 - TOUCH)) if n == 'h203' else smooth((b - t) / .35))
        if v < 1: p = paint(0xff000000); p.setAlphaf(1 - v); cv.drawRect(skia.Rect.MakeWH(W, H), p)
    elif t < KEEP:
        y = year(t); up = smooth((t - RACE) / .8); D.CX, D.CY = 540, 800 - 190 * up
        Y = D.Y; i = max(0, min(len(Y) - 1, bisect.bisect_right(Y, y) - 1)); k = D.kept(i)
        cv.save(); cv.clipRect(skia.Rect.MakeLTRB(0, 335, W, 1230 - 265 * up))
        if t < RACE:
            drawn = smooth((t - PATHS) / 2.2); rocks = 1 - smooth((t - PATHS - 2) / 1.5)
            M = k['M'] + k['n'] * (y - Y[i]) * D.YEAR; E = M.copy()
            for _ in range(12): E = E - (E - k['e'] * np.sin(E) - M) / (1 - k['e'] * np.cos(E))
            if drawn:
                e = E[:, None] - np.linspace(2 * np.pi * drawn, 0, 120)[None]; P = D.flat(at(k, e), t)
                for xy, c in zip(P, k['col']):
                    p = paint(c, Style=skia.Paint.kStroke_Style, StrokeWidth=1.8); p.setAlphaf(.5); g = skia.Path(); g.addPoly([skia.Point(float(u), float(v)) for u, v in xy], False); cv.drawPath(g, p)
            for (u, v), c in zip(D.flat(at(k, E[:, None]), t)[:, 0], k['col']): p = paint(c); p.setAlphaf(rocks); cv.drawCircle(float(u), float(v), 8.5, p)
        else:
            back = sorted({max(0, bisect.bisect_right(Y, year(t - z / FPS)) - 1) for z in range(10)})
            for z, q in enumerate(back): D.ovals(cv, D.kept(q), t, 1 if len(back) == 1 else .12 + .3 * (z + 1) / len(back))
        glow = skia.Paint(AntiAlias=True, Shader=skia.GradientShader.MakeRadial((D.CX, D.CY), 50, [0xffffffff, 0xffffe3a8, 0x66ffb44a, 0x00ff9020], [0, .16, .34, 1])); cv.drawCircle(D.CX, D.CY, 50, glow); cv.restore()
        if t < RACE: head(cv, 'year ' + F.years(y), 'Re: Creation · real engine output')
        else: head(cv, 'year ' + F.years(y), f'{int((F.HY <= y).sum())} hits so far', 'real engine output; hits run again in more detail')
        for a, p, i in SEATS:
            if a <= t < a + STAY:
                x0, y0 = 51 + p * (TILE + 12), 965; n = round(TILE * Z); u = (t - a) / STAY
                im = F.closeup(f'h{i:03d}', .16 + .5 * u, n, n, 2.9); F.put(cv, im, x0, y0, TILE, TILE); text(cv, f'hit {i + 1}', x0 + 12, y0 + 32, 25, 'mb', edge=6)
    else:
        q = t - END; text(cv, 'Re: Creation', W / 2, 820, 128, 'sb', mid=True, alpha=smooth(q / 1.2))
        text(cv, 'The full story is coming soon.', W / 2, 920, 48, 's', mid=True, alpha=smooth((q - 1.3) / .9)); text(cv, 'directed by me, coded by AI', W / 2, 1000, 31, 'm', DIM, mid=True, alpha=smooth((q - 2) / .9))
    edge = smooth((t - DOTS) / .45) * smooth((KEEP - t) / .35) if DOTS <= t < KEEP else smooth((t - END) / 1.2) if t >= END else 1
    if edge < 1: p = paint(0xff000000); p.setAlphaf(1 - edge); cv.drawRect(skia.Rect.MakeWH(W, H), p)
    words(cv, t); return s.makeImageSnapshot()

def piece(a):
    n, lo, hi = a; part = f'{OUT}.{n}.mp4'
    p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgra', '-s', f'{round(W * Z)}x{HIGH}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-threads', '1', '-preset', 'fast', '-crf', '16', '-pix_fmt', 'yuv420p', part], stdin=subprocess.PIPE)
    for j in range(lo, hi): p.stdin.write(frame(j).toarray(colorType=skia.kBGRA_8888_ColorType).tobytes())
    p.stdin.close(); assert p.wait() == 0; return part

def sound(out):
    """Made up: a chord under each part, a knock for each hit looked at, and nothing at all as they touch, then one great one."""
    from sound import Sound, RATE
    s = Sound(LONG, 11); mix = np.zeros((2, s.n))
    # Each falls where the first bits of rock start to glow: .185, .195 and .2175 of the way through those three clips.
    def knock(t, size, loud):
        i = int(t * RATE); L = min(int((.5 + 2.6 * size) * RATE), s.n - i); u = np.arange(L) / RATE; hz = 105 - 66 * size
        x = np.sin(2 * np.pi * (hz * u + 9 * (1 - np.exp(-u * 14)) / 14)) * np.exp(-u * (9 - 7.4 * size)) * np.clip(u / .006, 0, 1)
        d = s.band(s.rng.normal(size=L), 40, 500 - 250 * size) * np.exp(-u * (7 - 5.6 * size)) * np.clip(u / .01, 0, 1); mix[:, i:i + L] += (x + .8 * d / np.abs(d).max()) * loud
    for notes, a, b, up, down, loud in (([38, 45, 50], -1, 7, 1, 2, .5), ([45, 52, 57, 60], 4.5, 12, 2, 2.5, .4), ([41, 48, 53, 57], 9.8, 17, 2.5, 2.5, .42), ([43, 50, 55, 59], 14.5, 22.5, 2.5, 2.5, .5), ([45, 52, 57, 60, 64], 20.5, 28.2, 2.5, 2, .6),
                                        ([41, 48, 53, 56], 26.5, 38.8, 2, 2, .5), ([38, 41, 45, 50], 37, TOUCH + 1.1, 6.5, 1.3, .85), ([38, 45, 50, 57], TOUCH + 1.6, LONG + 1.5, 2.5, 2.5, .5)):
        mix += s.chord(notes, a, b, up, down, loud, .42)
    for a, p, i in SEATS: knock(a + .2, .1, .16)
    knock(MISS + .46, .5, .5); knock(CUTS[1][0] + .32, .6, .6); knock(TOUCH, 1, 1.8)
    s.write(mix, out)

if __name__ == '__main__':
    if '--sound' in args: sound(opt('--sound', '')); sys.exit()
    if '--still' in args:
        F.start()
        for q in opt('--still', '').split(','): frame(int(float(q) * FPS)).save(f'{OUT}.{q}.png', skia.kPNG)
        sys.exit()
    N = LONG * FPS; n = 30; cut = [N * i // n for i in range(n + 1)]
    with Pool(3, F.start) as pool: parts = pool.map(piece, [(i, cut[i], cut[i + 1]) for i in range(n)], 1)
    open(OUT + '.txt', 'w').write(''.join(f"file '{os.path.abspath(p)}'\n" for p in parts))
    subprocess.run(['ffmpeg', '-v', 'error', '-y', '-f', 'concat', '-safe', '0', '-i', OUT + '.txt', '-c', 'copy', OUT], check=True)
    for p in parts + [OUT + '.txt']: os.remove(p)
