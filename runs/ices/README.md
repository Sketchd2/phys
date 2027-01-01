# Ices, for the disc round the young star (1 January 2027)

What holds a molecule in its ice, what a face of ice costs, and the vapour over it, from the electrons: `examples/ice.rs` says how,
`gpu/examples/ice.rs` is the same with the card's solver in it. For `docs/PLAY.md` Phase 6, items 16, 20 and 26.

**Given and not found:** water's crystal (the oxygens where ordinary ice has them, `../substances/water/crystals/ice.py`). **Found, within limits:** the
others' crystals, from four molecules in a cube, their middles where equal balls pack closest, turned by chance. I know by heart that the cold solids of
all four lie much like that, so this is no blind test; the program is told nothing of it, and a substance that lies otherwise would be missed.
The molecules' files hold rough shapes, which come to rest first.

## The jobs for the PC, in this order

Program `ice` (an example of `gpu/`), run from the repository's root. **Setting: `TOL=1e-6`.** Arguments, NAME being the substance:

    runs/ices/NAME.txt OUT partner/rev-df2 with/TURNS/faces with/OTHERS/1

| | NAME | more settings | solves | hours, a guess | answers |
|---|---|---|---|---|---|
| 1 | carbon_monoxide | | 230 | 4 | the ice that goes first as a disc warms; the shortest, so it also shows that the program runs |
| 2 | water | | 260 | 16 | water's ice: hold, face, vapour. Hold, size and faces after 6 h, its waves and vapour in the last 10 |
| 3 | carbon_dioxide | | 260 | 9 | the next most common ice |
| 4 | ammonia | | 290 | 10 | |
| 5 | methane | | 310 | 10 | |
| 6-9 | the four but water | `FROM=3 STARTS=9 WAVES=0` | 400 each | 8 to 14 each | did three starts miss a better way to lie? Only the lines `start` and `at rest` matter; compare the best with jobs 1, 3, 4, 5 |

Hours reckoned from: eight waters take 240 s a solve on the PC (`e8f/hogg/cheaper.md`), eight ammonias 361 to 431; four carbon monoxides take
180 to 270 s here on four cores, where eight waters take 840 to 1,200. **Not measured on the PC.** Memory: under that of the eight waters the PC has done many of, but for
the faces of 3 to 5 (eight molecules in a long box). Disk: under 1 GB each.

If one is stopped, the same command goes on: every solve is kept in `OUT/solved`. `OUT/said.txt` is written anew as it goes and is all that needs reading.

## What to do with each result

1. **`at rest: holds`** is the energy of a molecule in ice against one alone; the lines under it, `by df2` and so on, what the other functionals say at
   the same places. How far these lie apart is the least that the hold can be wrong by. **`a molecule leaves it at nothing kelvin for`** is that less the waves at rest: what
   the disc wants for the heat of leaving.
2. **The pressures**: where a disc's own pressure of that vapour equals the table's, its ice line lies. An error of 0.4 kcal/mol in the hold is a factor of 56 in
   the pressure at 50 K, 3.8 at 150 K and 2.1 at 273 K, and moves a line by some 3 to 5% of its temperature. Use them as `ln p` against `1/T`, whose slope is the last column.
3. **`a face left to settle`** is the J/m^2 for `Material::of`'s strength and for how well grains stick. **`the hardest pull`** is what two
   flat faces of a flawless crystal stand before they part. Neither is switched on anywhere: which of them the engine takes is the owner's to say.
4. **`n grow`** above 0: the crystal is not at rest in that direction, and its vapour is a guess. `NO SIZE FOUND`: nothing after that line counts.
5. **`hardest pull left`** above 1e-3: it did not come to rest; the hold is then somewhat low.

## What water's ice already says, without the PC

The stored networks that were taught with ice, in the electrons' place, through the same program (`networks/`, here, minutes each):

| | rev-vdW-DF2 (`R2`) | vdW-DF2 (`W3`) | measured, **for judging only** (from memory) |
|---|---|---|---|
| holds, kcal/mol | 15.61 | 14.15 | |
| leaves at 0 K for, kcal/mol | 12.79 | 11.20 | 11.3 |
| vapour at 273.15 K, Pa | 88 | 1,410 | 611 |
| at 180 K | 1.6e-4 | 1.3e-2 | some 5e-3 |
| at 150 K | 7.8e-8 | 1.5e-5 | |
| at 100 K | 1.1e-17 | 3.2e-14 | |
| a face, J/m^2, parted / settled | 0.247 / 0.230 | 0.192 / 0.185 | some 0.1 (item 26) |
| the hardest pull, GPa | 3.1 | 2.4 | |

- The two functionals lie either side of what is measured, which is the disagreement that `e8f/hogg/blind/` works on.
- A face costs 0.19 to 0.23 J/m^2 where the engine now says 2.6 and some 0.1 is measured: most of the fault of item 26 is gone once only what
  holds molecules together is counted, and a factor of two is left. Not looked into: one face, one cut, one thickness, cold, and no water of its own on it.
- `R.surface` by itself falls into a hole in this small box and is not to be used for it; `R2` and the large networks agree to 0.03 kcal/mol.
- Ammonia's network was never shown a crystal: its file there shows that the program runs, and its numbers are not ammonia's.

## Tried with the electrons (`trial/`)

Carbon monoxide, one start and no waves, on the cloud machine's four cores without a card: 105 minutes, every step to its end, no fault. A box of four
molecules took 138 to 187 s, one of eight with a gap 333 to 369 s; 16 GB were enough. It holds 2.25 kcal/mol a molecule (2.2 to 5.9 by the seven functionals
at the same places), 0.99 g/cm3, and a face costs 0.037 J/m^2 (0.037 to 0.088). One start only, so a better way to lie may exist: job 1 tries three.

## From the PC (2 January 2027)

**Water: to be used.** Nothing grows. It holds 15.63 kcal/mol; a molecule leaves at 0 K for 12.72; vapour 114 Pa at 273.15 K, 2.3e-4 at 180, 1.1e-7 at 150, 1.8e-17 at 100; a face 0.233 J/m^2 settled. The electrons so say within 1% and a third of
the pressure what network `R2` said above. Too low a pressure by five times at 273 K against the measured 611 Pa, which is this functional's fault: at the same places the seven lie from 12.4 to 17.0.

**Carbon monoxide: not yet.** It holds 2.373, a face 0.041 J/m^2, but **4 waves grow**: it stands on a ridge. That was the program's fault. A start whose molecules are turned alike keeps that on its way down and may end
on a ridge; my trial here stopped on one at 2.248 and I did not see it, for it had no waves. Since then the program pushes the crystal off along the waves that grow, both ways, lets it down and looks again, three times at most
(`ROUNDS`). Shown with ammonia's network and four molecules all turned one way: stuck at 6.51 with 4 growing (`ROUNDS=0`), 8.94 with none growing now. Ammonia from its usual starts gives what it gave.
So carbon monoxide is to be run again, and the others only with the mended program. The line to look for is still `0 grow`. Each ridge costs as many solves again as the waves, and some tens: add a half to the hours.
With `WAVES=0` (jobs 6 to 9) no ridge is seen: they rank starts that may stand on one, and are worth little now.

## What is left out

Ices mixed or without order, which is how they lie on grains; other packings; a molecule that turns freely in its crystal (methane and
carbon monoxide near melting); waves longer than the box; and what each functional is wrong by, for which stage 2 of `e8f/hogg/blind/` waits.
