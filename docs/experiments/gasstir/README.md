What `examples/gasstir.rs` printed, 31 December 2026. Names are thickness, slope, shed, cells out, cells up, turns; the rest are
all 0.05 thick, slope -1, shed 0.001:

| file | piece, thicknesses each way | cells | up and down, turns 80 to 100 | carries |
|---|---|---|---|---|
| long_170 | 4 out, 4 up | 256 x 128 | 0.0547 | 3.4e-5 |
| fine_100 | 4, 4 | 384 x 192 | 0.0535 | 2.9e-5 |
| high5_100 | 4, 5 | 256 x 160 | 0.0543 | 3.5e-5 |
| wide_100 | 8, 4 | 512 x 128 | 0.0690 | 5.4e-5 |
| out16_100 | 8 in and 16 out, 4 up | 768 x 128 | 0.0897, still rising a little | 8.1e-5, uneven |
| wide12_100 | 12, 4 | 768 x 128 | lost: too thin at its inner edge | |

**Its strength is not settled**: a wider piece stirs harder. Round the star nothing varies in any of them.
