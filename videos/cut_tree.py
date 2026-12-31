"""Video 1, a tree that comes back from 957 bytes: words on the pictures `tree.js` made.

    python3 videos/cut_tree.py PICTURES OUT.mp4

Every number is what the page said of itself at that picture (`said.json`); `cargo run --release --example tree_bytes` grows the
same tree outside the page, saves it, reads it back and draws it again."""
import json, sys
from PIL import Image
from captions import NAME, Look, write

D, OUT = sys.argv[1:3]
F = 30
PIECE = 248  # bytes of one piece as the engine holds it: size_of::<Body>()
said = json.load(open(f'{D}/said.json'))
back = [s['same'] for s in said if s['what'] == 'back']
assert len(back) == 2 and all(b['numbers'] and b['pixels'] for b in back), 'it did not come back the same'
WHOLE, STRUCK = [s['kept'] for s in said if s['what'] == 'discard']
grown = said[11 * F]

HOOK = 3.5  # opens on the struck tree
plan = [round(39 * F) + k for k in range(int(HOOK * F))] + list(range(len(said)))
look = Look(*Image.open(f'{D}/{0:05}.png').size)
h = HOOK
lines = [
    (0.0, 3.4, 'This tree remembers\nbeing struck by lightning.'),
    (h + 0.4, h + 4.6, 'Nobody modelled it.\nIt grew from rules.'),
    (h + 5.0, h + 9.8, '30 simulated years\nin ten seconds.'),
    (h + 10.2, h + 13.1, f'Up close, it is all there: {grown["wood"]:,} pieces\nof wood and {grown["leaves"]:,} leaves.'),
    (h + 13.3, h + 15.4, 'Go far away, and the engine\nlets the detail go.'),
    (h + 15.6, h + 17.3, f'It keeps only the recipe:\n{WHOLE} bytes.'),
    (h + 17.5, h + 21.4, 'Come back: the same tree,\nevery piece in its place.'),
    (h + 21.9, h + 30.8, 'Three bolts of lightning.\nWhat breaks off falls, and lies there.'),
    (h + 31.4, h + 33.4, 'Go far away again.'),
    (h + 33.6, h + 35.0, f'{STRUCK:,} bytes now, with every\nscar and fallen limb in them.'),
    (h + 35.2, h + 39.0, 'Come back: still broken,\nin the same places.'),
    (h + 39.2, h + 43.7, 'The goal: a world that\nremembers what happens to it.'),
]


def corner(n):
    s = said[plan[n]]
    left = 'slowed down' if s['k'] < 1 else f"year {s['years']:.0f} · {s['height']:.1f} m tall"
    return left, f'{NAME} · real engine output' + ('\ndirected by me, coded by AI' if n > (h + 39.2) * F else '')


def number(n):
    """The bytes of the wood in the picture, 248 a piece, or of what is kept once there is none. The node the tree stands in has 600
    pieces more, which are the loose air and soil round it, and are not counted or drawn; leaves are not kept as pieces."""
    t = n / F - h
    for a, b, kept in [(10.2, 21.4, WHOLE), (31.0, 38.7, STRUCK)]:
        if a <= t < b:
            s = said[plan[n]]
            n = max(kept, round(s['share'] * s['wood']) * PIECE)
            return f'{n:,}', 'bytes held' if n == kept else 'bytes of wood'



write(OUT, look, F, len(plan), lambda n: Image.open(f'{D}/{plan[n]:05}.png'), lines, corner, number)
