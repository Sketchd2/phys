# Experiment: a planet falling together, with rocks that collide

Not for merging as it stands. It is kept so the video can be filmed again.
Everything is switched on by environment variables; with none set, the engine
takes its usual path.

## Film it

    cargo build --release -p phys-program
    mkdir -p seqP seqH

Version 1, 256 rocks, the engine as it is but solved every frame:

    LIVE=1 COUNT=256 PACE=10 STEPS=520 NAP=90 SEQ=seqP \
      ./target/release/phys-view test accretion a_loose_ball_of_matter_in_orbit_becomes_a_planet \
      --size 1280x720 --no-words --frames 500 --shoot p.png

Version 2, 32,768 rocks that collide (over half an hour on 4 cores):

    LIVE=1 CRUSH=1 NOSWAP=1 CFL=0.15 COUNT=32768 PACE=10 STEPS=1480 NAP=20 SEQ=seqH \
      ./target/release/phys-view test accretion a_loose_ball_of_matter_in_orbit_becomes_a_planet \
      --size 1280x720 --no-words --frames 1440 --shoot h.png

Pictures are named by simulated second. With `NOSWAP` the test itself ends by
saying "the ball never became a planet": that is expected, since nothing is
swapped in. For a sharper film change `--size`; the edit assumes 1280x720.

Then the captions and cut (needs Pillow, ffmpeg and the Inter font):

    mkdir -p cut4
    SWAP=4370 python3 docs/experiments/planet-collapse-edit.py
    ffmpeg -framerate 24 -i cut4/%05d.png -c:v libx264 -crf 20 -pix_fmt yuv420p planet.mp4

## Switches

| Name | What it does |
|---|---|
| `CRUSH` | Rock pressure and collision heat act together with gravity |
| `NOSWAP` | Never replace the rocks with a finished planet |
| `LIVE` | Longest time between solves, s. The usual rule lets a rock drift a whole rock-spacing, which showed as a shudder |
| `CFL` | Solver step size. Smaller keeps energy better and takes longer |
| `COUNT`, `PACE`, `STEPS` | Rocks, simulated seconds a frame, frames |
| `NAP` | ms to wait each step so the viewer misses no frame |
| `SEQ`, `TURN` | Folder to save every picture in; radians to orbit the camera each frame |
| `SLOW`, `NOEDGE`, `TALK` | One-core solver; no surface correction; print each solve |

## Measured

- Without `CRUSH` rocks pass through each other: no collision or pressure acts
  on them at this scale.
- The parallel step matches the plain one to 2e-9 m after 400 s.
- On its own (`tests/planet_ball.rs`), 2,048 rocks settle to a solid ball about
  8,140 km in radius. 512 rocks keep total energy within about 6% at `CFL=0.1`
  over 12,000 s.

## Known problems

- With `CRUSH` and the swap left on, the swap fires while arms of rock still
  stick out, and `phys-view` then draws the planet's surface wrongly.
- Temperatures are probably about ten times too low per joule: heat capacity
  follows the ball's stated composition, which is primordial gas, not its rock.
  Nothing melts or boils.
- The rocks start at rest and already gathered. Real planets take millions of
  years to get that far.
