//! Whether a Gaussian's value at a grid point is cheaper stepped from the
//! previous point (its Taylor series there) than computed afresh. Prints, for
//! consecutive points of two waters' grid, how far apart they are in the
//! variable that matters (`a |r^2 change|`), and times both ways at the same
//! accuracy. Measurement only (`runs/e8f/perf/HOTSPOTS-2026-12-21.md`).
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::molecule::Molecule;
use std::hint::black_box;
use std::time::Instant;

fn main() {
    let positions = vec![[0.0, 0.0, 0.0], [1.804, 0.0, 0.0], [-0.452, 1.746, 0.0], [5.5, 0.0, 0.0], [6.6, 0.0, 1.43], [6.6, 0.0, -1.43]];
    let p = Molecule { z: vec![8, 1, 1, 8, 1, 1], positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let b = p.basis.without_below(0.05);
    let prims: usize = b.shells.iter().map(|s| s.exponents.len()).sum();
    println!("{} shells, {prims} exponentials", b.shells.len());
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let g = molecular_pruned(&atoms, 100, 16, true);
    let pts = &g.points;
    // As the solver visits them: every shell, points in the grid's order.
    let gauss: Vec<([f64; 3], f64)> = b.shells.iter().flat_map(|s| s.exponents.iter().map(move |e| (s.centre, *e))).collect();
    let (mut n, mut near) = (0usize, [0usize; 5]);
    let edges = [1e-12, 1e-3, 1e-2, 0.1, 1.0];
    let r2 = |c: &[f64; 3], q: &[f64; 3]| (0..3).map(|k| (q[k] - c[k]).powi(2)).sum::<f64>();
    // (a r2 at the last point, a r2 here) for a sample, kept only where the
    // solver would evaluate it.
    let mut work: Vec<(f64, f64)> = Vec::new();
    for w in pts.windows(2).step_by(7) {
        for (c, a) in &gauss {
            let (x0, x1) = (a * r2(c, &w[0]), a * r2(c, &w[1]));
            if x1 > 60.0 {
                continue;
            }
            n += 1;
            for (k, e) in edges.iter().enumerate() {
                near[k] += ((x1 - x0).abs() < *e) as usize;
            }
            work.push((x0, x1));
        }
    }
    println!("{} points, {n} evaluations sampled", pts.len());
    for (k, e) in edges.iter().enumerate() {
        println!("  step below {e:.0e}: {:.1}%", 100.0 * near[k] as f64 / n as f64);
    }
    // Terms for a relative error of 1e-15 at each step size.
    let terms = |d: f64| { let (mut t, mut k) = (1.0f64, 0usize); while t > 1e-15 && k < 200 { k += 1; t *= d.abs() / k as f64; } k };
    let mean = work.iter().map(|(a, b)| terms(b - a) as f64).sum::<f64>() / n as f64;
    println!("Taylor terms for 1e-15: {mean:.1} on average");
    let small: Vec<(f64, f64)> = work.iter().copied().filter(|(a, b)| (a - b).abs() < 0.1).collect();
    for (name, w) in [("all", &work), ("steps below 0.1 only", &small)] {
        let values: Vec<f64> = w.iter().map(|x| (-x.0).exp()).collect();
        let (mut te, mut tt) = (f64::INFINITY, f64::INFINITY);
        let mut worst = 0.0f64;
        for round in 0..7 {
            let t = Instant::now();
            let mut s = 0.0;
            for (_, x) in w.iter() {
                s += (-black_box(*x)).exp();
            }
            black_box(s);
            te = te.min(t.elapsed().as_secs_f64());
            let t = Instant::now();
            let mut s = 0.0;
            for ((x0, x1), v) in w.iter().zip(&values) {
                s += step(*v, black_box(*x0) - x1);
            }
            black_box(s);
            tt = tt.min(t.elapsed().as_secs_f64());
            if round == 0 {
                for ((x0, x1), v) in w.iter().zip(&values).filter(|((a, b), _)| (a - b).abs() < 1.0) {
                    worst = worst.max((step(*v, x0 - x1) / (-x1).exp() - 1.0).abs());
                }
            }
        }
        let xs: Vec<f64> = w.iter().map(|x| x.1).collect();
        let mut out = vec![0.0; xs.len()];
        let mut tv = f64::INFINITY;
        for _ in 0..7 {
            let t = Instant::now();
            many(black_box(&xs), &mut out);
            black_box(&out);
            tv = tv.min(t.elapsed().as_secs_f64());
        }
        let off = xs.iter().zip(&out).fold(0.0f64, |m, (x, y)| m.max((y / (-x).exp() - 1.0).abs()));
        println!("  several at once: {:.2} ns each; worst relative error {off:.1e}", tv * 1e9 / w.len() as f64);
        let k = w.len() as f64 / 1e9;
        println!("{name} ({:.1}%): exp {:.2} ns, stepped {:.2} ns each; worst relative error {worst:.1e}", 100.0 * w.len() as f64 / n as f64, te / k, tt / k);
    }
}

/// `v exp(d)`: the Taylor series below a step of 1, the exponential above it.
#[inline]
fn step(v: f64, d: f64) -> f64 {
    if d.abs() >= 1.0 {
        return v * d.exp();
    }
    let (mut t, mut s, mut k) = (1.0f64, 1.0f64, 1.0f64);
    while t.abs() > 1e-16 {
        t *= d / k;
        s += t;
        k += 1.0;
    }
    v * s
}

/// `exp(-x)` for a whole slice, by the machine's vector unit where it has one:
/// `x = k ln 2 + r`, the series in `r` (`|r| <= ln 2 / 2`), then the power of
/// two written into the exponent bits.
fn many(xs: &[f64], out: &mut [f64]) {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
        return unsafe { many_avx2(xs, out) };
    }
    many_body::<false>(xs, out)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn many_avx2(xs: &[f64], out: &mut [f64]) {
    many_body::<true>(xs, out)
}

#[inline(always)]
fn many_body<const FMA: bool>(xs: &[f64], out: &mut [f64]) {
    const LN2_HI: f64 = 6.931_471_803_691_238e-1;
    const LN2_LO: f64 = 1.908_214_929_270_587_7e-10;
    // 1.5 * 2^52: adding it rounds to a whole number held in the low bits.
    const ROUND: f64 = 6_755_399_441_055_744.0;
    let ma = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
    let mut c = [1.0f64; 14];
    for k in 1..14 {
        c[k] = c[k - 1] / k as f64;
    }
    for (x, o) in xs.iter().zip(out.iter_mut()) {
        let v = -x;
        let kr = v * std::f64::consts::LOG2_E + ROUND;
        let kf = kr - ROUND;
        let r = ma(-kf, LN2_LO, ma(-kf, LN2_HI, v));
        let mut p = c[13];
        for j in (0..13).rev() {
            p = ma(p, r, c[j]);
        }
        let two_k = f64::from_bits(kr.to_bits().wrapping_add(1023) << 52);
        *o = p * two_k;
    }
}
