"""Sound for the tree short: python3 sound_tree.py PICTURES OUT.wav

None of it is the engine's; the film's description says so. When things sound is read from `said.json`, what the page wrote
down at each picture: a note for each layer of the tree as it folds up, the same notes backwards as it comes back, and a
crack at each bolt, and a thud as each limb comes to lie. After the bolts one of the notes is missing."""
import json
import sys

import numpy as np

from sound import RATE, Sound

D, OUT = sys.argv[1:3]
F, HOOK = 30, 3.5
said = json.load(open(f'{D}/said.json'))
S = Sound(HOOK + len(said) / F, 7)
n, t, end, rng = S.n, S.t, S.end, S.rng
share = np.array([s['share'] for s in said], float)
lying = np.array([s['lying'] for s in said])
at = lambda i: HOOK + i / F
bolts = [at(i) for i in range(len(said)) if said[i]['what'] == 'strike']
print('%.1f s, bolts at %s' % (end, np.round(bolts, 2)))

mix = S.chord([43, 55, 59, 62], 0, 5, .8, 2.5, .5, .45)                    # the struck tree
mix += S.chord([43, 50, 55, 59, 62, 69], 3.5, 17.5, 6, 3, .7, .5)          # it grows: G
mix += S.chord([48, 55, 60, 64, 67], 16.5, 25.8, 2, 1.2, .38, .4)          # the first fold, C, thin, so the notes are heard
mix += S.chord([40, 52, 55, 59, 64], 24.8, 36, .8, 3, .6, .55)           # the bolts: E minor
mix += S.chord([45, 57, 60, 64], 34, 43, 2, 2, .36, .4)                # the second fold: A minor
mix += S.chord([43, 50, 55, 59, 62, 66, 74], 41.2, end + .2, 2, 3.5, .7, .45)  # the end: G again


def pluck(when, midi, loud, side):
    i = int(when * RATE)
    m = min(int(2.2 * RATE), n - i)
    u, hz = np.arange(m) / RATE, 440 * 2 ** ((midi - 69) / 12)
    x = sum(np.sin(2 * np.pi * hz * k * u) * np.exp(-u * (2.2 + 2.4 * k)) / k ** 1.6 for k in range(1, 6)) * np.clip(u / .004, 0, 1)
    mix[:, i:i + m] += x * loud * np.array([[.5 - side], [.5 + side]])


# The tree is laid in layers, each about three times the one before it: a note as each has gone, or has come back.
NOTES = [55, 59, 62, 67, 69, 74, 79, 81]
LAYERS = [.0005, .002, .006, .02, .06, .18, .5, .97]
notes = []
for i in range(1, len(said)):
    for k, edge in enumerate(LAYERS):
        if (share[i] > edge) != (share[i - 1] > edge) and at(i) > HOOK + 11:
            broken = bolts and at(i) > bolts[-1]
            notes.append((round(at(i), 2), k))
            if not (broken and k == 5):
                pluck(at(i), NOTES[k], .34, (k - 3.5) / 12)
print(len(notes), 'notes:', notes)

for b in bolts:
    s = np.maximum(t - b, 0)
    on = t > b
    noise = rng.normal(size=(2, n))
    crack = np.array([S.band(x, 500, 5000) for x in noise]) * np.exp(-s * 16) * 1.5
    roll = np.array([S.band(x, 60, 330) for x in noise]) * np.exp(-s * 1.7) * (1 + .5 * np.sin(2 * np.pi * 2.3 * s)) * 1.6
    mix += (crack + roll) * on
for i in range(1, len(said)):
    for _ in range(min(lying[i] - lying[i - 1], 3)):
        when = max(at(i) - rng.uniform(.0, .25), 0)
        j = int(when * RATE)
        m = min(int(.5 * RATE), n - j)
        u, p = np.arange(m) / RATE, rng.uniform(.3, .7)
        thud = np.sin(2 * np.pi * rng.uniform(70, 130) * u) * np.exp(-u * 16) + S.band(rng.normal(size=m), 200, 1100) * np.exp(-u * 22) * .8
        mix[:, j:j + m] += thud * rng.uniform(.25, .6) * np.array([[p], [1 - p]])

# A far one under the first picture.
s = t
mix += np.array([S.band(x, 60, 260) for x in rng.normal(size=(2, n))]) * np.clip(s / .3, 0, 1) * np.exp(-s * 1.1) * .9
S.write(mix, OUT)
