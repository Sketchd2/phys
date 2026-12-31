"""The first cells a metal's law is taught by, from nothing but how much room an atom has at rest: python3 cells.py Z V0 SEED [MOST] > cells.txt
V0 is the solver's own volume an atom at rest, A^3. Every cell has square corners, which is what the solver has.
  c..  crystals: close-packed cubic and hexagonal, body-centred, simple cubic, diamond, over a range of density
  m..  the same with atoms moved at random by some share of the nearest distance, sides stretched unlike each other
  l..  eight atoms moved so far that nothing of the crystal is left: a liquid's crowding, over its densities
       (MOST atoms, if 4 is said: a heavy element's eight are more than a machine of four cores solves in two hours)
  s..  slabs with nothing on both sides: atoms with few neighbours
One in five, spread over all kinds, is kept back (named in kept.txt by whoever teaches): those whose number is 4 more than a multiple of five."""
import sys, random
B = 0.529177210903
R3 = 3 ** .5
KINDS = {  # sides over the cube root of the cell's volume are worked out from these: sides, places
    "fcc": ((1, 1, 1), [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]),
    "hcp": ((1, R3, (8 / 3) ** .5), [(0, 0, 0), (.5, .5, 0), (0, 1 / 3, .5), (.5, 5 / 6, .5)]),
    "bcc": ((2, 1, 1), [(0, 0, 0), (.25, .5, .5), (.5, 0, 0), (.75, .5, .5)]),
    "sc": ((2, 2, 1), [(0, 0, 0), (.5, 0, 0), (0, .5, 0), (.5, .5, 0)]),
    "dia": ((1, 1, 2 ** .5), [(0, 0, 0), (.5, .5, .5), (0, .5, .25), (.5, 0, .75)]),
    "fcc8": ((2, 1, 1), [(x / 2 + i / 2, y, z) for i in (0, 1) for x, y, z in [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]]),
}
def sides(shape, v):
    s = (v / (shape[0] * shape[1] * shape[2])) ** (1 / 3)
    return [x * s for x in shape]
def nearest(box, at):
    best = 1e9
    for i in range(len(at)):
        for j in range(i, len(at)):
            for t in ((a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)):
                if i == j and t == (0, 0, 0): continue
                best = min(best, sum((at[i][k] - at[j][k] + t[k] * box[k]) ** 2 for k in range(3)) ** .5)
    return best
def apart(box, at):
    # Every two nearer than LEAST are pushed out to it, as spheres would be, until none is.
    for _ in range(10000):
        met = False
        for i in range(len(at)):
            for j in range(i + 1, len(at)):
                for t in ((a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)):
                    d = [at[i][k] - at[j][k] + t[k] * box[k] - box[k] * round((at[i][k] - at[j][k]) / box[k]) for k in range(3)]
                    r = sum(x * x for x in d) ** .5
                    if r < LEAST:
                        met = True
                        for k in range(3):
                            at[i][k] += d[k] / r * (1.001 * LEAST - r) / 2; at[j][k] -= d[k] / r * (1.001 * LEAST - r) / 2
        if not met: return
    raise SystemExit("too crowded")
def made(kind, v, stretch=(1, 1, 1), move=0.0, rng=None):
    shape, places = KINDS[kind]
    box = [x * y for x, y in zip(sides(shape, v * len(places)), stretch)]
    at = [[p[k] * box[k] for k in range(3)] for p in places]
    if move:
        d = nearest(box, at)
        at = [[x + rng.gauss(0, move * d) for x in a] for a in at]
        apart(box, at)
    return box, at
def slab(v, layers, gap):
    # Layers of the close-packed cube, one square of two sides' halves a layer.
    a = (4 * v) ** (1 / 3); s = a / 2 ** .5
    return [s, s, a / 2 * layers + gap], [[0 if i % 2 == 0 else s / 2, 0 if i % 2 == 0 else s / 2, i * a / 2] for i in range(layers)]
if __name__ == "__main__":
    z, v0, rng = int(sys.argv[1]), float(sys.argv[2]), random.Random(int(sys.argv[3]))
    d0 = (v0 * 2 ** .5) ** (1 / 3)
    LEAST = 0.9 * d0 * 0.8 ** (1 / 3)
    out = []
    for kind, v in (("fcc", .8), ("fcc", .95), ("fcc", 1.1), ("fcc", 1.4), ("fcc", 2.0), ("hcp", 1.0), ("hcp", 1.25), ("bcc", .9), ("bcc", 1.1), ("sc", 1.2), ("sc", 1.6), ("dia", 1.7), ("dia", 2.4)):
        out.append(("c", made(kind, v * v0)))
    for kind, v, st, mv in (("fcc", 1.0, (1.05, 1, 1), .04), ("fcc", 1.05, (1, .95, 1.04), .07), ("hcp", 1.0, (1, 1, 1.04), .05), ("bcc", 1.0, (1, 1.05, .97), .05), ("fcc", .85, (1, 1, 1), .06), ("fcc", 1.2, (1, 1.06, 1), .1), ("bcc", 1.2, (1, 1, 1), .1), ("sc", 1.4, (1, 1, 1), .1)):
        out.append(("m", made(kind, v * v0, st, mv, rng)))
    for v in (.9, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.45, 1.7, 2.2):
        few = len(sys.argv) > 4 and sys.argv[4] == "4"
        out.append(("l", made("fcc", v * v0, (.95, 1.025, 1.025), .3, rng) if few else made("fcc8", v * v0, (.82, 1.1, 1.1), .3, rng)))
    for layers, gap in ((1, 14 * B), (2, 14 * B), (3, 14 * B), (4, 14 * B)):
        out.append(("s", slab(v0, layers, gap)))
    print(f"# made by cells.py {' '.join(sys.argv[1:])}; bohr")
    for i, (k, (box, at)) in enumerate(out):
        print("cell %s%02d %s" % (k, i, " ".join("%.8f" % (x / B) for x in box)))
        for p in at: print(z, " ".join("%.8f" % (x / B) for x in p))
