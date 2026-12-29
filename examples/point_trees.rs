//! Whether an octree would group a box's grid points better than the solver's
//! bisection (`scf::Batches::new`: halved at the median along the widest side
//! until at most 128 points), and whether fetching shells from memory still
//! costs anything. Eight waters, as `box_cost`. Measurement only
//! (`runs/e8f/perf/HOTSPOTS-2026-12-21.md`).
//!
//! `cargo run --release --example point_trees -- CUT`
use phys::electrons::basis::Basis;
use phys::electrons::functional::Functional;
use phys::electrons::grid::Grid;
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, BoxBasis, Cell};
use phys::electrons::molecule::Molecule;
use phys::electrons::values::over_points;
use std::time::Instant;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A uniform random rotation matrix (Shoemake).
fn rotation(rng: &mut Rng) -> [[f64; 3]; 3] {
    let (u1, u2, u3) = (rng.next(), rng.next(), rng.next());
    let tau = 2.0 * std::f64::consts::PI;
    let (a, b) = ((1.0 - u1).sqrt(), u1.sqrt());
    let (w, x, y, z) = (a * (tau * u2).sin(), a * (tau * u2).cos(), b * (tau * u3).sin(), b * (tau * u3).cos());
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// The waters' atoms (O, H, H per water), bohr.
fn waters(side: usize, spacing: f64) -> Vec<[f64; 3]> {
    let shape = [[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]];
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut out = Vec::new();
    for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                let o = [(i as f64 + 0.5) * spacing, (j as f64 + 0.5) * spacing, (k as f64 + 0.5) * spacing];
                let r = rotation(&mut rng);
                for s in shape {
                    let mut p = o;
                    for a in 0..3 {
                        p[a] += r[a][0] * s[0] + r[a][1] * s[1] + r[a][2] * s[2];
                    }
                    out.push(p);
                }
            }
        }
    }
    out
}


type P3 = [f64; 3];

/// Cells halved on all three sides at their middles until `most` points or fewer.
fn octree(pts: Vec<P3>, lo: P3, size: f64, most: usize, out: &mut Vec<Vec<P3>>) {
    if pts.len() <= most {
        if !pts.is_empty() {
            out.push(pts);
        }
        return;
    }
    let h = 0.5 * size;
    let mut parts: [Vec<P3>; 8] = Default::default();
    for p in pts {
        let o = (0..3).map(|e| ((p[e] >= lo[e] + h) as usize) << e).sum::<usize>();
        parts[o].push(p);
    }
    for (o, part) in parts.into_iter().enumerate() {
        octree(part, [0, 1, 2].map(|e| lo[e] + if o >> e & 1 == 1 { h } else { 0.0 }), h, most, out);
    }
}

/// Halved at the median along the widest side, as the solver does.
fn bisect(mut pts: Vec<P3>, most: usize, out: &mut Vec<Vec<P3>>) {
    if pts.len() <= most {
        out.push(pts);
        return;
    }
    let wide = |e: usize| pts.iter().map(|p| p[e]).fold(f64::MIN, f64::max) - pts.iter().map(|p| p[e]).fold(f64::MAX, f64::min);
    let e = (0..3).max_by(|&a, &b| wide(a).total_cmp(&wide(b))).unwrap();
    pts.sort_by(|a, b| a[e].total_cmp(&b[e]));
    let upper = pts.split_off(pts.len() / 2);
    bisect(pts, most, out);
    bisect(upper, most, out);
}

/// Every `step`th group's functions and work, and the time to evaluate it.
fn report(name: &str, im: &BoxBasis, groups: &[Vec<P3>], total: usize) {
    let step = (groups.len() / 160).max(1);
    let (mut pts, mut shells, mut k2, mut kp, mut secs) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut phi = Vec::new();
    for g in groups.iter().step_by(step) {
        // One group of 128 or fewer comes back as one batch.
        let gr = Grid { points: g.clone(), weights: vec![1.0; g.len()], owner: vec![0; g.len()], raw: vec![1.0; g.len()] };
        let b = box_batches(im, &gr);
        let (k, np, list) = (b.batches[0].2.len() as f64, g.len() as f64, &b.batches[0].3.all());
        assert_eq!(b.batches.len(), 1);
        pts += np;
        shells += np * list.len() as f64;
        kp += np * k;
        k2 += np * k * k;
        let m: usize = list.iter().map(|&s| im.basis.shells[s].size()).sum();
        phi.resize(m * g.len(), 0.0);
        let mut best = f64::INFINITY;
        for _ in 0..3 {
            let t = Instant::now();
            over_points(&im.basis, list, None, g, &mut phi, None);
            best = best.min(t.elapsed().as_secs_f64());
        }
        secs += best;
    }
    println!("{name}: {} groups of {:.0} points; a point sees {:.0} image shells, {:.0} functions; values {:.1} us a point, density product {:.2e} multiplies a point", groups.len(), total as f64 / groups.len() as f64, shells / pts, kp / pts, secs / pts * 1e6, k2 / pts);
}

fn main() {
    let cut: f64 = std::env::args().nth(1).expect("a cut").parse().expect("a number");
    let edge = 2.0 * 203f64.cbrt();
    let pos = waters(2, 203f64.cbrt());
    let p = Molecule { z: (0..8).flat_map(|_| [8u32, 1, 1]).collect(), positions: pos.clone(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let b = p.basis.without_below(cut);
    let cell = Cell::cubic(edge);
    let atoms: Vec<(P3, f64)> = pos.iter().zip(&p.sizes).map(|(p, s)| (*p, *s)).collect();
    let g = grid(&cell, &atoms, 100, 16, true);
    let (lo, hi) = extent(&g);
    let im = box_basis(&b, &cell, lo, hi);
    let size = (0..3).map(|e| hi[e] - lo[e]).fold(0.0, f64::max) * (1.0 + 1e-9);
    println!("{} points, {} image shells, cut {cut}", g.points.len(), im.basis.shells.len());
    let mut now = Vec::new();
    bisect(g.points.clone(), 128, &mut now);
    // 128 twice: the first pass runs before the memory it writes is warm.
    for most in [128, 64, 128] {
        let (mut a, mut o) = (Vec::new(), Vec::new());
        bisect(g.points.clone(), most, &mut a);
        octree(g.points.clone(), lo, size, most, &mut o);
        report(&format!("bisection, at most {most}"), &im, &a, g.points.len());
        report(&format!("octree, at most {most}"), &im, &o, g.points.len());
    }
    // Memory: each group's shells as they lie among all the images', against
    // copies laid end to end in the order they are read.
    let (mut far, mut near, mut n) = (0.0, 0.0, 0);
    for grp in now.iter().step_by(now.len() / 100) {
        let gr = Grid { points: grp.clone(), weights: vec![1.0; grp.len()], owner: vec![0; grp.len()], raw: vec![1.0; grp.len()] };
        let list = box_batches(&im, &gr).batches[0].3.all();
        let own = Basis::new(list.iter().map(|&s| im.basis.shells[s].clone()).collect());
        let all: Vec<usize> = (0..list.len()).collect();
        let mut phi = vec![0.0; own.size * grp.len()];
        let mut time = |b: &Basis, l: &[usize]| {
            let t = Instant::now();
            over_points(b, l, None, grp, &mut phi, None);
            t.elapsed().as_secs_f64()
        };
        let (mut x, mut y) = (f64::INFINITY, f64::INFINITY);
        for _ in 0..4 {
            x = x.min(time(&im.basis, &list));
            y = y.min(time(&own, &all));
        }
        far += x;
        near += y;
        n += grp.len();
    }
    println!("shells where they lie {:.2} us a point, laid end to end {:.2}", far / n as f64 * 1e6, near / n as f64 * 1e6);
}
