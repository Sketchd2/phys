# The backing track of the disc 10 film: slow chords that change with its parts,
# and a low knock for each hit as it is shown, heavier for heavier rocks. Made
# up, like all the videos' sound: space is silent. Kept low, to go under a voice.
#   python3 videos/sound_disc10.py DATA OUT.wav
import sys, numpy as np
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
import disc10_film as F
from sound import Sound, RATE
s = Sound(F.LONG, 10); T = F.T; mix = np.zeros((2, s.n))
def knock(t, size, loud):
    """size: 0 a pebble, 1 a world"""
    i = int(t * RATE); L = int((.5 + 2.6 * size) * RATE); L = min(L, s.n - i)
    if L < 100: return
    u = np.arange(L) / RATE; hz = 105 - 66 * size
    x = np.sin(2 * np.pi * (hz * u + 9 * (1 - np.exp(-u * 14)) / 14)) * np.exp(-u * (9 - 7.4 * size)) * np.clip(u / .006, 0, 1)
    d = s.band(s.rng.normal(size=L), 40, 500 - 250 * size) * np.exp(-u * (7 - 5.6 * size)) * np.clip(u / .01, 0, 1)
    side = s.rng.uniform(.35, .65); mix[:, i:i + L] += np.array([1 - side, side])[:, None] * 2 * (x + .8 * d / np.abs(d).max()) * loud
def lay(notes, a, b, loud):
    a = max(0, a); i = int(a * RATE); q = Sound(min(b, F.LONG) - a, int(a * 10) + 1); mix[:, i:i + q.n] += q.chord(notes, 0, q.end, 4, 5, loud, .42)[:, :s.n - i]
for (a, b), notes, loud in zip([T[n] for n in T], ([38, 45, 50], [45, 52, 57, 60], [41, 48, 53, 57], [43, 50, 55, 59], [45, 52, 57, 60], [41, 48, 55, 57], [38, 45, 53, 57], [36, 43, 52, 55], [38, 45, 50, 53], [41, 48, 55, 60], [34, 41, 50, 53], [41, 48, 53, 57], [36, 43, 52, 55, 60], [38, 45, 50, 57]),
                               (.5, .4, .45, .45, .5, .55, .6, .6, .6, .55, .7, .6, .6, .6)):
    # a second colour half way through each part, so that no chord sits still for long
    m = (a + b) / 2; up = [n + (2 if k == len(notes) - 1 else 0) for k, n in enumerate(notes)]
    lay(notes, a - 2, m + 3, loud * .5); lay(up, m - 2, b + 3, loud * .5)
for w, r in zip(F.WHEN, F.ROWS):
    if not any(a <= w < b for a, b, *_ in F.SPOTS): knock(w + .15, min(1, r[2] ** .5), .10 + .5 * r[2] ** .5)
TOUCH = {'h203': .2175, 'h255': .2175, 'h191': .195, 'm4': .185}  # how far through each of these clips the first rock starts to glow
for a, b, n, r, _ in F.SPOTS:
    if a < 1: continue
    full = F.FULL.get(n, 1); at = a + TOUCH.get(n, .25) * (b - a) / full
    if n == 'swing': continue
    if n == 'torn': knock(a + 9.9, .8, 1.0)
    elif n in ('h203', 'h255'): knock(at, 1, 1.5); knock(at + .5, 1, .8)
    elif n == 'h191': knock(at, .7, .8)
    elif n == 'm4': knock(at, .5, .45)
i = int(T['open'][1] * RATE); mix[:, :i] *= np.clip((T['open'][1] - s.t[:i]) / 1.2, 0, 1)  # the opening fades as they touch
knock(.93 * T['open'][1], 1, 1.1); knock(T['end'][0] + 20 * (.2175 - .1) / .9, 1, .5)
i = int(T['end'][0] * RATE); mix[:, i:] *= np.clip((F.LONG - s.t[i:s.n]) / 5, 0, 1)
s.write(mix, sys.argv[2])
