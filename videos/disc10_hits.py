# The close-ups of the disc 10 film: every hit in the record run again, closer, with
# examples/planet_hit.rs (RUSTFLAGS as in the PC's runs; cargo build --release --example planet_hit).
# From the folder that holds r10.csv and r10.pass (branch claude/planet-rehearsal-saves):
#   python3 disc10_hits.py PLANET_HIT [hits|fine|again] [--list]
# hits:  hits/hNNN.bin for all 261 and hits/mN.bin for the seven misses. About two hours, four at a time.
# fine:  fine/*.bin, the eight that are seen large, 8,000 or 60,000 pieces. About an hour.
# again: long/q1600.bin, collision 202 followed for a day, for disc10_reform.py. Two minutes.
# One that is there already is not run again. disc10_names.py makes names.pkl after this.
import sys, os, csv, subprocess
from multiprocessing.pool import ThreadPool
HIT = os.path.abspath(sys.argv[1]); WHAT = sys.argv[2] if len(sys.argv) > 2 else 'hits'
rows = lambda f: [list(map(float, r)) for r in csv.reader(open(f))]
H = rows('r10.csv'); two = [r for r in rows('r10.pass') if 1.43e7 < r[0] < 1.697e7 and r[1] > 1.1 and r[2] > .2]
J = {f'h{i:03d}': (r[1], r[2], r[3], r[5], 1, 2000 if r[2] > .04 else 1000) for i, r in enumerate(H)}
J |= {f'm{i}': (r[1], r[2], r[3], 90, r[4], 2000) for i, r in enumerate(two)}
def run(d, n, count, hours, frames, **more):
    os.makedirs(d, exist_ok=True); o = f'{d}/{n}.bin'
    if os.path.exists(o): return
    a, b, v, g, near, _ = J[n if n in J else 'h201']
    e = dict(os.environ, MASS1=str(a), MASS2=str(b), SPEED=str(v), ANGLE=str(g), NEAR=str(near), FROM='2', COUNT=str(count), HOURS=str(hours), FRAMES=str(frames), OUT=o + '.part', **more)
    with open(f'{d}/{n}_{hours}.txt' if d == 'long' else f'{d}/{n}.txt', 'w') as t: subprocess.run(['nice', HIT], env=e, stdout=t, stderr=t, check=True)
    os.rename(o + '.part', o)
if '--list' in sys.argv:
    for n, j in J.items(): print(n, *j)
    sys.exit()
if WHAT == 'hits': ThreadPool(4).map(lambda n: run('hits', n, J[n][5], 8, 144), J, 1)
if WHAT == 'fine': [run('fine', n, 8000, 6, 216) for n in ('h203', 'm4', 'h191', 'h255', 'h044', 'h201')]; [run('fine', n, 60000, 1, 18) for n in ('h181', 'h230')]
if WHAT == 'again': run('long', 'q1600', 1600, 24, 960, FLOOR='2.986e22')
