# Verify: Short's radial values stored node-major, timing

Commit under test `bbfa6d83c97863da7554220887d6487d22245bcc` ("Box Coulomb: a short
potential's radial values stored node-major"); old is its parent
`fb1f711434af1a8e88deae70d2b20ecad72b5941`. The only file changed is
`src/electrons/linear/box_coulomb.rs`.

One machine, 4 cores, nothing else running. Each built with
`cargo build --release --example box_cost` in its own worktree and target dir.
Run alternately old, new, old, new:

```sh
CUT=0.1 box_cost 2 engine 100 build,forces
```

8 waters, edge 11.754 bohr, engine basis (1096 functions), 4 cores. No run was
killed; two full pairs completed. Logs: `shortlayout-{old1,new1,old2,new2}.log`.

## Timings (seconds)

| run  | build  | forces: one-electron | forces: grid electrostatics | one-electron + grid |
|------|-------:|---------------------:|----------------------------:|--------------------:|
| old1 | 172.98 | 300.20 | 595.13 | 895.33 |
| new1 | 168.86 | 280.45 | 545.59 | 826.04 |
| old2 | 181.23 | 286.08 | 606.56 | 892.64 |
| new2 | 140.89 | 259.62 | 535.80 | 795.42 |
| **old mean** | **177.11** | **293.14** | **600.85** | **893.99** |
| **new mean** | **154.88** | **270.04** | **540.70** | **810.73** |
| **new / old** | **0.874** | **0.921** | **0.900** | **0.907** |

## Same answer

Identical in all four runs, old and new:

- `E_J 13.781249`
- forces net `3.46e-13`, first atom `-1.515618 -0.126713 -0.909289`

## A caution on the size of the gain

The `grid:` step (`periodic::grid(100, 16, prune)`) runs before anything in
`box_coulomb.rs` and is not changed by this commit, yet it also came out faster
on the new binary:

| run  | grid (untouched) | new (BoxCoulomb set-up) |
|------|-----------------:|------------------------:|
| old1 | 79.95 | 92.99 |
| new1 | 73.19 | 88.08 |
| old2 | 78.01 | 93.49 |
| new2 | 74.39 | 81.36 |
| new / old | 0.932 | 0.917 |

So about 7% of the difference appears in code the change does not reach. That
could be the machine (new always ran second in each pair) or binary layout. Read
against that control, the grid-electrostatics gain (0.900) is only marginally
above the noise, and one-electron (0.921) and build (0.874, carried by a single
140.9 s run) are not clearly separated from it. Two pairs cannot tell these apart;
a third and fourth pair run new-first would.
