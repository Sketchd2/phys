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

/// Beyond the table, the tabulated function climbs the asymptotic form
/// upward from F_0 instead of evaluating the highest order and recursing
/// down. Against [`boys`] (the same form, evaluated directly) from the table's end to T = 1e6, log-spaced, every
/// order to 31: the worst relative difference, and the time per call.
#[test]
fn beyond_the_table_the_upward_asymptotic_form_is_the_series_form() {
    let mut ts = Vec::new();
    let n = 20000;
    for i in 0..n {
        ts.push(TABLE_END * (1e6f64 / TABLE_END).powf(i as f64 / (n - 1) as f64) * (1.0 + 1e-9));
    }
    let (mut a, mut b) = (vec![0.0; TABLE_ORDERS], vec![0.0; TABLE_ORDERS]);
    let mut worst: f64 = 0.0;
    let mut at = (0usize, 0usize, 0.0f64);
    for nmax in 0..TABLE_ORDERS {
        for &t in &ts {
            boys(nmax, t, &mut a);
            boys_tabulated(nmax, t, &mut b);
            for k in 0..=nmax {
                let rel = (a[k] - b[k]).abs() / a[k].abs();
                if rel > worst {
                    worst = rel;
                    at = (nmax, k, t);
                }
            }
        }
    }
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
    let (t_old, _) = time(&|n, t, o| boys(n, t, o));
    let (t_new, _) = time(&|n, t, o| boys_tabulated(n, t, o));
    println!("  {} points, T {TABLE_END}-1e6, orders 0-{}: worst relative difference {worst:.2e} (nmax {}, order {}, T {:.4}); downward {:.1} ns, upward {:.1} ns per call ({:.1}x)", ts.len(), TABLE_ORDERS - 1, at.0, at.1, at.2, t_old * 1e9, t_new * 1e9, t_old / t_new);
    assert!(worst < 1e-13, "beyond the table the upward form is {worst:.2e} from the series form");
}

/// Both evaluations against the integral itself: values of
/// `gamma(n + 1/2, T) / (2 T^(n + 1/2))` from mpmath at 40 digits, printed to
/// 17. The points are where the asymptotic form used to be wrong (it took
/// over at T = 50, where it drops a fraction `Q(n + 1/2, T)` that is 6.3e-11
/// at order 12 and 2.1e-3 at 31, and its `T^(2n+1)` overflowed at large T and
/// high order) plus one inside the table on each side.
#[test]
fn the_boys_function_is_the_integral_at_the_hard_points() {
    let exact = [
        (0, 30.0, 1.6180215937964007e-1),
        (4, 49.0, 1.441225365128754e-7),
        (8, 52.0, 1.8202693629044616e-11),
        (12, 55.0, 1.2040932786964167e-14),
        (12, 66.0, 1.2328054809585063e-15),
        (16, 60.0, 1.1875218285644933e-17),
        (24, 90.0, 8.3246653791585856e-26),
        (31, 52.0, 6.4873843293350473e-22),
        (31, 110.0, 3.6533411796767065e-32),
        (12, 10000.0, 6.8421682732782929e-43),
        (31, 660000.0, 3.555706004171582e-151),
    ];
    let mut out = vec![0.0; 32];
    let (mut ws, mut wt): (f64, f64) = (0.0, 0.0);
    for (n, t, v) in exact {
        boys(n, t, &mut out);
        let es = (out[n] - v).abs() / v;
        boys_tabulated(n, t, &mut out);
        let et = (out[n] - v).abs() / v;
        println!("  F_{n}({t}): series {es:.1e}, table {et:.1e}");
        ws = ws.max(es);
        wt = wt.max(et);
    }
    println!("  worst: series {ws:.1e}, table {wt:.1e}");
    assert!(ws < 1e-14 && wt < 1e-14, "series {ws:.1e}, table {wt:.1e} from the integral");
}
