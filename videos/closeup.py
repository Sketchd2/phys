# A collision close up: the bits of rock of one run of examples/planet_hit.rs,
# drawn as lit balls that run into one another, glowing by how hot they are.
# Colours are a picture's, not a law's: grey-brown rock lit from one side by the
# star, then red, orange and near white by the bits' own temperatures.
import numpy as np

def read(p):
    """(frames, bits, 8): x y z radius (m), temperature (K), melted, cracked, whose"""
    b = np.fromfile(p, '<u4'); n = int(b[1]); row = 2 + 8 * n  # each save: when, how many, then the bits
    return b[:len(b) // row * row].reshape(-1, row)[:, 2:].view('<f4').reshape(-1, n, 8)

GLOW = np.array([[300, 0, 0, 0], [800, .02, 0, 0], [1100, .30, .03, .0], [1500, .85, .20, .03], [2000, 1.05, .48, .10], [2600, 1.15, .78, .34], [3200, 1.2, 1.0, .72]])
ROCK = np.array([[.50, .47, .43], [.44, .47, .52]])  # the two rocks a little apart, so as to see whose is whose
LIGHT = np.array([-.62, .48, .62]); LIGHT /= np.linalg.norm(LIGHT)
STAMP = {}
def ball(r):
    r = max(1, int(round(r)))
    if r not in STAMP:
        y, x = np.mgrid[-r:r + 1, -r:r + 1] / (r + .5); z2 = 1 - x * x - y * y
        STAMP[r] = (r, z2 > 0, np.sqrt(np.maximum(z2, 0)), np.stack([x, -y, np.sqrt(np.maximum(z2, 0))], -1))
    return STAMP[r]

def draw(b, size, wide, lean=.45, fat=1.45, high=None, rock=None, light=None):
    """One moment, `wide` metres across, as high x size x 3 in 0..1."""
    high = high or size
    c, s = np.cos(lean), np.sin(lean); p = b[:, :3]; L = LIGHT if light is None else light
    x, y, z = p[:, 0], p[:, 1] * c - p[:, 2] * s, p[:, 1] * s + p[:, 2] * c
    k = size / wide; X, Y = size / 2 + x * k, high / 2 - y * k; R = b[:, 3] * k * fat
    deep = np.full((high, size), -1e30, 'f4'); nor = np.zeros((high, size, 3), 'f4'); own = np.full((high, size), -1, 'i4')
    for i in range(len(b)):
        r, on, h, n = ball(R[i]); u, v = int(round(X[i])), int(round(Y[i]))
        x0, x1, y0, y1 = max(0, u - r), min(size, u + r + 1), max(0, v - r), min(high, v + r + 1)
        if x0 >= x1 or y0 >= y1: continue
        a, d = slice(y0, y1), slice(x0, x1); q = (slice(y0 - v + r, y1 - v + r), slice(x0 - u + r, x1 - u + r))
        g = z[i] * k + h[q] * R[i]; w = on[q] & (g > deep[a, d])
        deep[a, d][w] = g[w]; nor[a, d][w] = n[q][w]; own[a, d][w] = i
    out = np.zeros((high, size, 3)); w = own >= 0; i = own[w]
    # Slopes are taken a little over their neighbours, so that bits read as one surface.
    m = nor.copy()
    for _ in range(3):
        f = np.zeros_like(m); t = np.zeros((high, size, 1))
        for dy, dx in ((0, 0), (2, 0), (-2, 0), (0, 2), (0, -2)):
            o = np.roll(w, (dy, dx), (0, 1)); near = o & (np.abs(np.roll(deep, (dy, dx), (0, 1)) - deep) < 9 * size / 480)
            f += np.roll(m, (dy, dx), (0, 1)) * near[..., None]; t += near[..., None]
        m = f / np.maximum(t, 1)
    lit = np.clip((m[w] / np.maximum(np.linalg.norm(m[w], axis=1, keepdims=True), 1e-6)) @ L, 0, 1)
    hot = b[i, 4]; glow = np.stack([np.interp(hot, GLOW[:, 0], GLOW[:, q]) for q in (1, 2, 3)], -1)
    whose = (b[i, 7] > b[:, 7].min()).astype(int)
    out[w] = (ROCK[whose] if rock is None else rock[i]) * (.05 + 1.05 * lit[:, None]) * (1 - .6 * b[i, 5:6]) + glow * (.55 + .45 * nor[w][:, 2:3])
    return np.clip(out, 0, 1)

def moment(F, u):
    """Between two saves each bit is carried straight from one to the next."""
    u = min(max(u, 0), len(F) - 1.001); i = int(u); f = u - i
    return F[i] * (1 - f) + F[i + 1] * f
