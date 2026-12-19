//! The tabulated Boys function (`electrons::boys::boys_tabulated`) against the
//! series it is built from (`boys`), across the table and for every order the
//! integrals ask for.

use phys::electrons::boys::{boys, boys_tabulated, TABLE_END, TABLE_ORDERS, TABLE_STEP};
use std::time::Instant;

/// Every order `0..=nmax` for `nmax` up to 31, at `T` from 0 to past the
/// table's end. The points include the grid points themselves, the points
/// midway between them (where the expansion reaches furthest), and a dense
/// irregular sweep. The test reports the worst relative difference from the
/// series, and the time each takes per call, over the same points.
#[test]
fn the_tabulated_boys_function_is_the_series() {
    let mut ts: Vec<f64> = Vec::new();
    let steps = (TABLE_END / TABLE_STEP).round() as usize;
    for i in 0..=steps {
        ts.push(i as f64 * TABLE_STEP);
        ts.push((i as f64 + 0.5) * TABLE_STEP);
    }
    let mut seed: u64 = 2718281828;
    for _ in 0..20000 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ts.push((seed >> 11) as f64 / (1u64 << 53) as f64 * 1.2 * TABLE_END);
    }
    ts.push(1e-15);
    ts.push(1e-10);
    let (mut a, mut b) = (vec![0.0; TABLE_ORDERS], vec![0.0; TABLE_ORDERS]);
    let mut worst: f64 = 0.0;
    let mut at = (0usize, 0usize, 0.0f64);
    for nmax in 0..TABLE_ORDERS {
        for &t in &ts {
            boys(nmax, t, &mut a);
            boys_tabulated(nmax, t, &mut b);
            for n in 0..=nmax {
                let rel = (a[n] - b[n]).abs() / a[n].abs();
                if rel > worst {
                    worst = rel;
                    at = (nmax, n, t);
                }
            }
        }
    }
    // Timing over the same points, the table already built.
    let time = |f: &dyn Fn(usize, f64, &mut [f64])| {
        let mut out = vec![0.0; TABLE_ORDERS];
        let mut sink = 0.0;
        let start = Instant::now();
        for nmax in [0usize, 2, 4, 6, 8] {
            for &t in &ts {
                f(nmax, t, &mut out);
                sink += out[0];
            }
        }
        (start.elapsed().as_secs_f64() / (5 * ts.len()) as f64, sink)
    };
    let (ts_series, s1) = time(&|n, t, o| boys(n, t, o));
    let (ts_table, s2) = time(&|n, t, o| boys_tabulated(n, t, o));
    println!(
        "  {} points, orders 0-{}: worst relative difference {worst:.2e} (nmax {}, order {}, T {:.4}); series {:.1} ns, table {:.1} ns per call ({:.1}x); sums {s1:.6} {s2:.6}",
        ts.len(),
        TABLE_ORDERS - 1,
        at.0,
        at.1,
        at.2,
        ts_series * 1e9,
        ts_table * 1e9,
        ts_series / ts_table
    );
    assert!(worst < 1e-13, "the table is {worst:.2e} from the series");
}
