# Overnight on the PC, 2026-12-24

Three jobs for `examples/surface_box.rs`, in this order. Everything is PBE in
the engine's own basis cut at 0.1 with the redundant directions left out, and
**no dispersion**: which exchange partner goes with it is not decided, so the
pair numbers test the method and are not yet a gas to compare with experiment.

| job | file | solves | what it is for |
|---|---|---|---|
| 1 | `../surface/pilot/boxes.txt`, `train00` | 1, with forces | the time of one eight-water step on the PC, and the same energy on two machines: -611.138890031509 from a cloud session, which took 1,838 s and 676 s for the forces |
| 2 | `pairs.txt` | 902, energy only | the thin gas from pairs of molecules: water with water, water with carbon dioxide, carbon dioxide with itself |
| 3 | `hot-rings.txt` | 288, energy only | whether three beads are enough at 600 K, and one bead, as `../beads.md` asked at 300 K |

`hot-alone.txt` holds the lone molecules job 3 is measured against (576 solves
of about 3 s); they are for the cloud.

## The pairs

`pairs.py` draws a distance between 2 and 9 Å and an orientation at random for
each, `pairs.json` holds the distance `r` and `drawn`, the density it was drawn
with over an even one. With `u` the pair's energy less the two alone (`onew`,
`onec`), the second virial coefficient at any temperature is

    B2 = 2 pi R0^3 / 3 - 2 pi (R1 - R0) mean[ r^2 (exp(-u/kT) - 1) / drawn ]

and a tail beyond `R1`. The molecules are rigid, at the shapes the solver
itself gives. One set of energies serves every temperature, and the
water-carbon dioxide set is what a mixture needs beyond the two pure ones.

## The hot rings

`hot.py` is `../beads/rings.py`'s drawing at 600 K: eight snapshots `h00` to
`h07` of a hydrogen-bonded pair, each with its 32 beads (`q32`), contracted to
three (`q03`) and to one (`q01`).
