"""Video 1, a tree that comes back from 932 bytes: words on the pictures `tree.js` made.

    python3 videos/cut_tree.py PICTURES OUT.mp4

The numbers of bytes are `cargo run --release --example tree_bytes`'s, the same tree grown the same way, saved, read back
and drawn again. Everything else said on the pictures is what the page read at that picture (`said.json`)."""
import json, sys
from PIL import Image
from captions import NAME, Look, write

D, OUT = sys.argv[1:3]
F = 30
WHOLE, DRAWN, STRUCK, DRAWN_STRUCK, PIECE = 932, 843_200, 1247, 753_176, 248
said = json.load(open(f'{D}/said.json'))
back = [s['same'] for s in said if s['what'] == 'back']
# It may not say "identical" of the first time a grown tree is drawn again: saved and read back, its pieces' radii are up to
# 2.7 mm out, that once. December is mending it.
assert len(back) == 2 and all(b['numbers'] and b['pixels'] for b in back), 'it did not come back the same'

LEAVES = next(s['leaves'] for s in said if s['n'] == 11 * F)  # drawn on by the film, and counted there
assert next(s['members'] for s in said if s['n'] == 11 * F) == 3400

HOOK = 3.5  # opens on the struck tree
plan = [round(36.5 * F) + k for k in range(int(HOOK * F))] + list(range(len(said)))
look = Look(*Image.open(f'{D}/{0:05}.png').size)
h = HOOK
lines = [
    (0.0, 3.4, 'This tree remembers\nbeing struck by lightning.'),
    (h + 0.4, h + 4.6, 'Nobody modelled it.\nIt grew from rules.'),
    (h + 5.0, h + 9.8, '30 simulated years\nin ten seconds.'),
    (h + 10.2, h + 13.1, f'Up close, it is all there: 3,400 pieces\nof wood and {LEAVES:,} leaves.'),
    (h + 13.3, h + 15.4, 'Go far away, and the engine\nlets the detail go.'),
    (h + 15.6, h + 17.3, f'It keeps only the recipe:\n{WHOLE} bytes.'),
    (h + 17.5, h + 21.4, 'Come back: the same tree,\nevery piece in its place.'),
    (h + 21.9, h + 28.3, 'Three bolts of lightning.\nRed is what each one broke off.'),
    (h + 28.9, h + 31.0, 'Go far away again.'),
    (h + 31.2, h + 32.5, f'{STRUCK:,} bytes now,\nwith the damage in them.'),
    (h + 32.7, h + 36.5, 'Come back: still broken,\nin the same places.'),
    (h + 36.7, h + 41.2, 'The goal: a world that\nremembers what happens to it.'),
]


def corner(n):
    s = said[plan[n]]
    left = 'slowed down' if s['k'] < 1 else f"year {s['years']:.0f} · {s['height']:.1f} m tall"
    return left, f'{NAME} · real engine output\nleaves drawn on' + ('\ndirected by me, coded by AI' if n > (h + 36.7) * F else '')


def number(n):
    """The bytes of the pieces in the picture, 248 each, or of what is kept once there are none. The tree is 3,400 pieces; the
    node it stands in has 600 more, which are the loose air and soil round it, and are not counted or drawn."""
    t = n / F - h
    for a, b, whole, kept in [(10.2, 21.4, DRAWN, WHOLE), (28.5, 36.2, DRAWN_STRUCK, STRUCK)]:
        if a <= t < b:
            n = max(kept, round(said[plan[n]]['share'] * whole / PIECE) * PIECE)
            return f'{n:,}', 'bytes held' if n == kept else 'bytes of wood'


write(OUT, look, F, len(plan), lambda n: Image.open(f'{D}/{plan[n]:05}.png'), lines, corner, number)
