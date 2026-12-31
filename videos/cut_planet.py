"""Video 2, a planet falling together: the third cut (docs/experiments/planet-collapse-edit.py on
claude/planet-collapse-experiment) again, wide or tall and at the size it was filmed.

    python3 videos/cut_planet.py VERSION1 VERSION2 OUT.mp4 WIDTH HEIGHT [PART]

PART is 1 or 2 for one of the two shorts it makes, the first try and the second; without it, both in one.

VERSION1 and VERSION2 are folders of pictures 1280 by 720 named by simulated second. Whole pictures only, taken one, two
or three at a time and never unevenly: an earlier cut that did otherwise shuddered.

Pebble checked the words, 31 December. How long real planets take is from the literature. How many of the rocks that
splash out fall back was never counted. No temperature goes on the picture: the run's is probably too low."""
import os, sys
from PIL import Image
from captions import NAME, Look, write

P, H, OUT = sys.argv[1:4]
W_, H_ = map(int, sys.argv[4:6])
PART = int(sys.argv[6]) if len(sys.argv) > 6 else 0
F, SWAP = 24, 4370  # the last second of version 1 before the pile is swapped for a ball
look = Look(W_, H_)
sec = lambda x: int(x.split('.')[0])
one, two = sorted(os.listdir(P)), sorted(os.listdir(H))
rock, ball = [x for x in one if sec(x) <= SWAP], [x for x in one if sec(x) > SWAP]


def smooth(x):
    x = max(0, min(1, x))
    return x * x * (3 - 2 * x)


def picture(folder, name, z):
    im = Image.open(f'{folder}/{name}').convert('RGB')
    wide = Image.new('RGB', (1880, 2720), im.getpixel((2, 2)))
    wide.paste(im, (300, 1000))
    # Tall, the picture is as wide as the middle 800 of what was filmed, and sky goes over and under it.
    w = (800 if look.tall else 1280) / z
    h, down = w * H_ / W_, (0.03 if look.tall else 0.083)
    x, y = 940, 1360 + h * down
    return wide.resize((W_, H_), Image.LANCZOS, box=(x - w / 2, y - h / 2, x + w / 2, y + h / 2))


plan = [(1, rock[0], 1.05)] * 12
r = rock[::2]
plan += [(1, x, 1.05 + 0.7 * smooth(k / len(r))) for k, x in enumerate(r)]
t1 = len(plan) / F
plan += [(1, ball[0], 1.75)] * (164 if PART == 1 else 80)
t2 = len(plan) / F
plan += [(2, two[0], 1.0)] * 24
seq = [x for x in two if sec(x) < 4500][::2] + [x for x in two if 4500 <= sec(x) < 6900] + [x for x in two if sec(x) >= 6900][::3]
at = lambda s: t2 + 1 + next(i for i, x in enumerate(seq) if sec(x) >= s) / F
plan += [(2, x, 1.0 + 0.45 * smooth((sec(x) - 600) / 4000)) for x in seq] + [(2, seq[-1], 1.45)] * 36
end = len(plan) / F
lines = [
    (0.2, 4.2, 'My engine’s first try at making a planet:\n256 rocks and gravity.'),
    (4.6, t1 - .2, 'It looks good, but the rocks\nare passing through each other.'),
    (t1, t2 - .2, 'Then it swaps the whole pile\nfor a finished ball. One step.'),
    (t2 + .3, t2 + 3.4, 'Second try: 32,768 rocks,\nalready gathered in one place.'),
    (t2 + 3.6, t2 + 7.2, 'Real planets take tens of millions\nof years to gather this much.'),
    (t2 + 7.4, at(4700), 'Now they push back when they hit.'),
    (at(4760), at(5380), 'The crash heats them\nuntil they glow.'),
    (at(5420), at(6250), 'Until here a lamp I added lit them.\nNow their own heat outshines it.'),
    (at(6300), at(7100), 'Some splash back out.\nMany fall in again.'),
    (at(7200), at(10800), 'Gravity pulls it into a ball,\nas it does with real planets.'),
    (at(11200), end - .4, 'Next: a planet that gathers\nits own rocks from a disc.'),
]
credit = at(11200)
if PART == 1:
    plan = plan[:round(t2 * F)]
    lines = lines[:2] + [(t1, t1 + 3.3, lines[2][2]), (t1 + 3.6, t2 - .4, 'Next: 32,768 rocks\nthat push back when they hit.')]
    credit = t1 + 3.6
if PART == 2:
    plan = plan[round(t2 * F):]
    lines = [(a - t2, b - t2, s) for a, b, s in lines[3:]]
    lines[0] = (*lines[0][:2], 'My engine’s second try:\n32,768 rocks, already gathered.')
    credit -= t2


def corner(n):
    v, name, _ = plan[n]
    s = sec(name)
    left = ('Version 1 · 256 rocks · ' if v == 1 else 'Version 2 (experimental) · 32,768 rocks · ') + f'{s // 3600} h {s % 3600 // 60:02d} min'
    # The viewer's lamp is never put out: the camera shuts down as the rocks brighten, and by here the lamp no longer shows.
    # Version 1's rocks do not glow; the ball put in their place does, a little, beside the lamp.
    lit = ('lit by an added lamp' + (' and its own heat' if s > SWAP else '')) if v == 1 else 'lit by an added lamp' if s < 4720 else 'lit by their own heat'
    return left, f'{NAME} · real engine output\n{lit}' + ('\ndirected by me, coded by AI' if n / F > credit else '')


write(OUT, look, F, len(plan), lambda n: picture(P if plan[n][0] == 1 else H, *plan[n][1:]), lines, corner)
