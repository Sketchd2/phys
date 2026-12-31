"""Video 1, a tree that comes back from 932 bytes: words on the pictures `tree.js` made.

    python3 videos/cut_tree.py PICTURES OUT.mp4

The numbers of bytes are `cargo run --release --example tree_bytes`'s, the same tree grown the same way, saved, read back
and drawn again. Everything else said on the pictures is what the page read at that picture (`said.json`)."""
import json, sys
from PIL import Image
from captions import NAME, Look, write

D, OUT = sys.argv[1:3]
F = 30
WHOLE, DRAWN, STRUCK = 932, 992_000, 1247
said = json.load(open(f'{D}/said.json'))
back = [s['same'] for s in said if s['what'] == 'back']
# It may not say "identical" of the first time a grown tree is drawn again: saved and read back, its pieces' radii are up to
# 2.7 mm out, that once. December is mending it.
assert len(back) == 2 and all(b['numbers'] and b['pixels'] for b in back), 'it did not come back the same'

HOOK = 3.5  # opens on the struck tree
plan = [int((30 + k / F) * F) for k in range(int(HOOK * F))] + list(range(len(said)))
look = Look(*Image.open(f'{D}/{0:05}.png').size)
h = HOOK
lines = [
    (0.0, 3.4, 'This tree remembers\nbeing struck by lightning.'),
    (h + 0.4, h + 4.6, 'Nobody modelled it.\nIt grew from rules.'),
    (h + 5.0, h + 9.8, '30 simulated years\nin ten seconds.'),
    (h + 10.2, h + 13.3, f'Drawn, it is 4,000 pieces:\n{DRAWN:,} bytes.'),
    (h + 13.5, h + 15.9, f'Throw all of them away.\nKeep {WHOLE} bytes.'),
    (h + 16.1, h + 20.2, 'Those bytes are all it needs\nto come back.'),
    (h + 20.5, h + 26.9, 'Three bolts of lightning.\nRed is what each one broke off.'),
    (h + 27.5, h + 29.4, f'Throw it away again.\nKeep {STRUCK:,} bytes.'),
    (h + 29.6, h + 32.8, 'Still broken,\nin the same places.'),
    (h + 33.2, h + 37.7, 'The goal: a world that remembers\nwhat people do in it.'),
]


def corner(n):
    s = said[plan[n]]
    empty = s['what'] in ('discard', 'nothing')
    left = 'pieces held: 0' if empty else f"year {s['years']:.0f} · {s['height']:.1f} m tall"
    return left, f'{NAME} · real engine output' + ('\nmade with AI help' if n > (h + 33.2) * F else '')


write(OUT, look, F, len(plan), lambda n: Image.open(f'{D}/{plan[n]:05}.png'), lines, corner)
