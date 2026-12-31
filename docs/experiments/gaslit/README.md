What `examples/gaslit.rs` printed, 31 December 2026: a wedge from 1 to 4 AU, 0.22 radians up and down, 96 x 96 cells, a hundredth of the gas in
micrometre grains, the Sun's light. Columns are every fourth, 1.0 to 3.9 AU.

| file | gas at 1 AU, kg/m^2 | gas may move | years |
|---|---|---|---|
| moving | 17,000 | yes | 120 |
| still | 17,000 | up and down, slowly | 120 |
| thin_moving | 1,000 | yes | 114 (stopped with its machine) |
| thin_still | 1,000 | up and down, slowly | 120 |

**No shadow walks through any of them.** Of the same stretch and gas, `disc_shade` (rings that warm all through at once) goes dark behind its innermost ring in 25
years, and `disc_columns` (layers, nothing sideways) in 50. With 1,000 kg/m^2 the middle has time to answer, and does, by 40 K: what it comes to is one broad
hump near 2 AU that stands still, behind the shadow of the inner edge. Since it is so with the gas held too, what the simpler two lack is light going every way, not moving gas.

**Not to be read from these:** the inmost six columns, which lie behind what is taken to be nearer in; and, where the gas moves, the outer few, where it piles
against the wall. The stretch is short: a wave as long as the disc would not fit.

## A longer stretch, and columns always at rest

`examples/gasrest.rs` is the same light with every column always lying as its warmth holds it. All of 1,000 kg/m^2, 1 to 12 AU, 0.28 radians.

| file | what | years | took |
|---|---|---|---|
| wide_still | gas may move up and down, slowly; 160 x 112 | 100 | 4053 s |
| rest_1, rest_0.1 | at rest, steps of 1 and 0.1 yr | 100 | 31 s, 218 s |
| rest_10_long, rest_100_long | steps of 10 and 100 yr | 2,000, 20,000 | 30 s, 25 s |
| rest_100_coarse, rest_100_coarser | 80 x 112, 40 x 56, steps of 100 yr | 20,000 | 7 s, 2.4 s |

**No shadow walks here either.** Each comes to one broad hump near 2.5 AU and stays there; steps a thousand times longer and cells eight times fewer change it by 1 or 2 K.
The slow-moving one's hump is higher (126 K for 108): its near-empty cells are held up at a hundredth of their first weight, and stand in the light.

`wide_moving` (gas free to move, the same stretch) **did not finish**: at 3.5 years one held-up cell at the inner edge, high up, with next to nothing in it, ran away to 3e8 K and the steps shrank
to nothing. So over the longer stretch only gas that does not flow has been tried.

`disc::warm` works this way since. By it (`examples/disc_shade.rs`) a disc of 17,000 kg/m^2 at 1 AU, from 0.1 to 60 AU, is at rest within some 75,000 years and has not stirred by 200,000.
