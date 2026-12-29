//! What scalar relativity is worth in and between light molecules, and which
//! of its short cuts survives a second atom. `heavy_molecules <hcl|cl2|water|pair>`
//!
//! The reference is the exact two-component operator of the whole molecule, in
//! the potential of its nuclei and its free atoms' electrons (the field of
//! their two-component densities taken away again, for the molecule's own
//! repulsion to replace). Beside it, on the same matrices:
//!
//! * `by atom`: `X` and `R` made for each atom alone, on its own functions, and
//!   the molecule's operator transformed by those;
//! * `own blocks`: each atom's correction between its own functions, nothing else;
//! * `bare`: the molecule's operator decoupled in its bare nuclei (X2C-1e);
//! * `projected`: each atom's correction acting on everything through overlaps.
//!
//! All as expectations on the molecule's non-relativistic density: first
//! order, good to about 6% of itself at oxygen, but the same for each. `p V p`
//! is exact here with no new integral: a shell's gradient is shells one up and
//! one down, and the nuclear attraction between those is what the engine has.
use phys::electrons::{basis::{component_scale, components, Basis, Shell}, functional::{evaluate, Functional}, grid::molecular, integrals::one_electron, linalg::{congruence, Matrix}, molecule::Molecule, relativity::*, scf::solve as solve_molecule};

/// A free atom's radial points and its electrons' field: the one to decouple
/// in, and the one to take away.
fn field(z: u32) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let xc = |a: f64, b: f64, x: f64, y: f64, w: f64| evaluate(Functional::Lda, a, b, x, y, w);
    let zf = z as f64;
    let o: Occupation = match z {
        1 => vec![vec![[0.5; 2]]],
        8 => vec![vec![[1.0; 2]; 2], vec![[2.0; 2]]],
        _ => vec![vec![[1.0; 2]; 3], vec![[3.0; 2], [2.5; 2]]],
    };
    let b: Vec<Vec<f64>> = (0..o.len()).map(|l| even_tempered(0.02, [1e6, 1e5][l] * zf * zf, 1.8)).collect();
    let q = |treatment, frozen| Problem { z: zf, nucleus: Nucleus::Point, light: LIGHT, treatment, exponents: &b, electrons: &o, xc: Some(&xc), frozen, replaced: None, contracted: None, points: 300 };
    let atom = solve(&q(Treatment::SpinFree, None));
    let own = decoupled_field(&q(Treatment::TwoComponentInAtom, Some(&atom.field)));
    (radii(300), atom.field.v, own.v)
}

fn at(r: &[f64], v: &[f64], x: f64) -> f64 {
    // Falling r; linear in ln r between points 1% apart.
    let k = r.partition_point(|y| *y > x).clamp(1, r.len() - 1);
    let f = (x / r[k]).ln() / (r[k - 1] / r[k]).ln();
    v[k] + f.clamp(0.0, 1.0) * (v[k - 1] - v[k])
}

/// Values and gradients of a basis of primitives.
fn values(b: &Basis, q: [f64; 3]) -> (Vec<f64>, [Vec<f64>; 3]) {
    let mut v = Vec::with_capacity(b.size);
    let mut g = [Vec::with_capacity(b.size), Vec::with_capacity(b.size), Vec::with_capacity(b.size)];
    for sh in &b.shells {
        let d = [q[0] - sh.centre[0], q[1] - sh.centre[1], q[2] - sh.centre[2]];
        let a = sh.exponents[0];
        let e = sh.coefficients[0] * (-a * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2])).exp();
        for c in components(sh.l) {
            let s = e * component_scale(sh.l, c);
            let m = |k: usize, n: usize| d[k].powi(n as i32);
            v.push(s * m(0, c[0]) * m(1, c[1]) * m(2, c[2]));
            for k in 0..3 {
                let own = if c[k] > 0 { c[k] as f64 * m(k, c[k] - 1) } else { 0.0 } - 2.0 * a * m(k, c[k] + 1);
                g[k].push(s * own * m((k + 1) % 3, c[(k + 1) % 3]) * m((k + 2) % 3, c[(k + 2) % 3]));
            }
        }
    }
    (v, g)
}

/// `sum_k <d_k i| M |d_k j>` where `M` is the kinetic-free one-electron matrix
/// `pick` chooses, from shells one up and one down.
fn between_gradients(b: &Basis, nuclei: &[(f64, [f64; 3])]) -> Matrix {
    let mut shells = Vec::new();
    let mut at = Vec::new();
    for sh in &b.shells {
        let raw = |l| Shell { centre: sh.centre, l, exponents: sh.exponents.clone(), coefficients: vec![1.0] };
        at.push(shells.len());
        shells.push(raw(sh.l + 1));
        if sh.l > 0 {
            shells.push(raw(sh.l - 1));
        }
    }
    let big = Basis::new(shells);
    let (_, _, v) = one_electron(&big, nuclei);
    let place = |l: usize, c: [usize; 3]| components(l).iter().position(|x| *x == c).unwrap();
    // Each gradient as a short list of (function of `big`, coefficient).
    let mut parts: [Vec<Vec<(usize, f64)>>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (i, sh) in b.shells.iter().enumerate() {
        for c in components(sh.l) {
            let s = sh.coefficients[0] * component_scale(sh.l, c);
            for k in 0..3 {
                let mut up = c;
                up[k] += 1;
                let mut row = vec![(big.offsets[at[i]] + place(sh.l + 1, up), -2.0 * sh.exponents[0] * s / component_scale(sh.l + 1, up))];
                if c[k] > 0 {
                    let mut down = c;
                    down[k] -= 1;
                    row.push((big.offsets[at[i] + 1] + place(sh.l - 1, down), c[k] as f64 * s / component_scale(sh.l - 1, down)));
                }
                parts[k].push(row);
            }
        }
    }
    let mut w = Matrix::zeros(b.size);
    for part in &parts {
        for i in 0..b.size {
            for j in 0..b.size {
                w.add(i, j, part[i].iter().map(|(a, x)| part[j].iter().map(|(b, y)| x * y * v.get(*a, *b)).sum::<f64>()).sum());
            }
        }
    }
    w
}

const WAYS: [&str; 5] = ["whole", "by atom", "own blocks", "bare", "projected"];

/// The energy, and relativity's first-order part of it each way, hartree.
fn energy(z: &[u32], positions: &[[f64; 3]], unpaired: u32) -> [f64; 6] {
    let m = Molecule { z: z.to_vec(), positions: positions.to_vec(), charge: 0, unpaired };
    let p = m.problem(Functional::Pbe);
    let sol = solve_molecule(&p, 100, 1e-8);
    assert!(sol.converged);
    // Its density over the primitives, atom after atom.
    let mut shells: Vec<Shell> = Vec::new();
    let mut spans = Vec::new();
    for c in positions {
        let first = shells.len();
        for sh in p.basis.shells.iter().filter(|s| s.centre == *c) {
            for &e in &sh.exponents {
                if !shells[first..].iter().any(|x| x.l == sh.l && x.exponents[0] == e) {
                    shells.push(Shell::primitive(*c, sh.l, e));
                }
            }
        }
        spans.push((first, shells.len()));
    }
    let b = Basis::new(shells);
    let (n, few) = (b.size, p.basis.size);
    let range = |a: usize| (b.offsets[spans[a].0], b.offsets.get(spans[a].1).copied().unwrap_or(n));
    let mut to = vec![0.0; n * few];
    for (i, sh) in p.basis.shells.iter().enumerate() {
        for (e, c) in sh.exponents.iter().zip(&sh.coefficients) {
            let j = b.shells.iter().position(|x| x.centre == sh.centre && x.l == sh.l && x.exponents[0] == *e).unwrap();
            for k in 0..sh.size() {
                to[(b.offsets[j] + k) * few + p.basis.offsets[i] + k] += c / b.shells[j].coefficients[0];
            }
        }
    }
    let mut density = Matrix::zeros(n);
    for i in 0..n {
        let row: Vec<f64> = (0..few).map(|l| (0..few).map(|k| to[i * few + k] * (sol.density_alpha.get(k, l) + sol.density_beta.get(k, l))).sum()).collect();
        for j in 0..n {
            density.set(i, j, (0..few).map(|l| row[l] * to[j * few + l]).sum());
        }
    }
    // The atoms' electrons on the grid: v, W of the field decoupled in, and v
    // of the one taken away, for each atom.
    let atoms: Vec<([f64; 3], f64)> = positions.iter().cloned().zip(p.sizes.iter().cloned()).collect();
    let grid = molecular(&atoms, 60, 14);
    let fields: Vec<_> = z.iter().map(|&z| field(z)).collect();
    let points = grid.points.len();
    let teams: Vec<Vec<[Matrix; 3]>> = std::thread::scope(|scope| {
        let work: Vec<_> = (0..4).map(|t| {
            let (b, grid, fields) = (&b, &grid, &fields);
            scope.spawn(move || {
                let mut out: Vec<[Matrix; 3]> = z.iter().map(|_| [Matrix::zeros(n), Matrix::zeros(n), Matrix::zeros(n)]).collect();
                for q in (t..points).step_by(4) {
                    let x = grid.points[q];
                    let (f, g) = values(b, x);
                    let live: Vec<usize> = (0..n).filter(|&i| f[i].abs() + g[0][i].abs() + g[1][i].abs() + g[2][i].abs() > 1e-10).collect();
                    for (a, (r, v, own)) in fields.iter().enumerate() {
                        let c = positions[a];
                        let d = ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2)).sqrt();
                        let (v, own) = (grid.weights[q] * at(r, v, d), grid.weights[q] * at(r, own, d));
                        for &i in &live {
                            for &j in live.iter().take_while(|&&j| j <= i) {
                                let k = i * n + j;
                                out[a][0].a[k] += v * f[i] * f[j];
                                out[a][1].a[k] += v * (g[0][i] * g[0][j] + g[1][i] * g[1][j] + g[2][i] * g[2][j]);
                                out[a][2].a[k] += own * f[i] * f[j];
                            }
                        }
                    }
                }
                out
            })
        }).collect();
        work.into_iter().map(|w| w.join().unwrap()).collect()
    });
    let mut soft: Vec<[Matrix; 3]> = z.iter().map(|_| [Matrix::zeros(n), Matrix::zeros(n), Matrix::zeros(n)]).collect();
    for team in &teams {
        for (s, t) in soft.iter_mut().zip(team) {
            for k in 0..3 {
                for i in 0..n {
                    for j in 0..=i {
                        s[k].add(i, j, t[k].get(i, j));
                        if i != j { s[k].add(j, i, t[k].get(i, j)); }
                    }
                }
            }
        }
    }
    let sum = |a: &Matrix, b: &Matrix, f: f64| Matrix { n: a.n, a: a.a.iter().zip(&b.a).map(|(x, y)| x + f * y).collect() };
    let nuclei: Vec<(f64, [f64; 3])> = z.iter().map(|&z| z as f64).zip(positions.iter().cloned()).collect();
    let (s, t, v_bare) = one_electron(&b, &nuclei);
    let w_bare = between_gradients(&b, &nuclei);
    let (mut v, mut w, mut own) = (v_bare.clone(), w_bare.clone(), Matrix::zeros(n));
    for q in &soft {
        v = sum(&v, &q[0], 1.0);
        w = sum(&w, &q[1], 1.0);
        own = sum(&own, &q[2], 1.0);
    }
    // `h - own - T - V`, on the density.
    let plain = sum(&sum(&t, &v_bare, 1.0), &own, 1.0);
    let worth = |h: &Matrix| density.dot(h) - density.dot(&plain);
    let (x, r) = decouple(&s, &t, &v, &w, LIGHT);
    let whole = worth(&transformed(&t, &v, &w, LIGHT, &x, &r));
    let (x, r) = decouple(&s, &t, &v_bare, &w_bare, LIGHT);
    let bare = density.dot(&transformed(&t, &v_bare, &w_bare, LIGHT, &x, &r)) - density.dot(&sum(&t, &v_bare, 1.0));
    let (mut xs, mut rs) = (Matrix::zeros(n), Matrix::zeros(n));
    let (mut blocks, mut projected) = (0.0, 0.0);
    for a in 0..z.len() {
        let (lo, hi) = range(a);
        let k = hi - lo;
        let cut = |q: &Matrix| -> Matrix { let mut o = Matrix::zeros(k); for i in 0..k { for j in 0..k { o.set(i, j, q.get(lo + i, lo + j)); } } o };
        let alone = Basis::new(b.shells[spans[a].0..spans[a].1].to_vec());
        let (sa, ta, va) = one_electron(&alone, &nuclei[a..a + 1]);
        let wa = between_gradients(&alone, &nuclei[a..a + 1]);
        let (vf, wf) = (sum(&va, &cut(&soft[a][0]), 1.0), sum(&wa, &cut(&soft[a][1]), 1.0));
        let (x, r) = decouple(&sa, &ta, &vf, &wf, LIGHT);
        for i in 0..k {
            for j in 0..k {
                xs.set(lo + i, lo + j, x.get(i, j));
                rs.set(lo + i, lo + j, r.get(i, j));
            }
        }
        let h = transformed(&ta, &vf, &wf, LIGHT, &x, &r);
        let d = sum(&sum(&h, &cut(&soft[a][2]), -1.0), &sum(&ta, &va, 1.0), -1.0);
        blocks += cut(&density).dot(&d);
        // S^-1 d S^-1 between overlaps with everything.
        let (o, kept) = phys::electrons::linalg::orthogonaliser(&sa, 1e-10);
        let dk = congruence(&o, kept, &d);
        // rows: o^T <a| all>
        let mut half = vec![0.0; kept * n];
        for i in 0..k { for q in 0..kept { let f = o[i * kept + q]; for j in 0..n { half[q * n + j] += f * s.get(lo + i, j); } } }
        let hp: Vec<f64> = (0..kept * n).map(|q| { let (q, j) = (q / n, q % n); (0..n).map(|i| half[q * n + i] * density.get(i, j)).sum() }).collect();
        for q in 0..kept { for u in 0..kept { projected += dk.get(q, u) * (0..n).map(|j| hp[q * n + j] * half[u * n + j]).sum::<f64>(); } }
    }
    let by_atom = worth(&transformed(&t, &v, &w, LIGHT, &xs, &rs));
    [sol.energy, whole, by_atom, blocks, bare, projected]
}

fn main() {
    let kcal = 627.5095;
    let show = |name: &str, parts: &[(f64, [f64; 6])]| {
        let of = |k: usize| parts.iter().map(|(c, x)| c * x[k]).sum::<f64>() * kcal;
        let ways: Vec<String> = WAYS.iter().enumerate().map(|(k, w)| format!("{w} {:+.4}", of(k + 1))).collect();
        println!("{name}: {:.4} kcal/mol; relativity: {}", of(0), ways.join(", "));
    };
    let a = 1.8897261;
    let water = |shift: [f64; 3], flip: bool| -> Vec<[f64; 3]> {
        // O, then H: the donor points one hydrogen along x, the acceptor's face away.
        let h = if flip { [[0.5857, 0.7572, 0.0], [0.5857, -0.7572, 0.0]] } else { [[0.9572, 0.0, 0.0], [-0.2400, 0.9266, 0.0]] };
        let o = [0.0; 3];
        [o, h[0], h[1]].iter().map(|p| [(p[0] + shift[0]) * a, (p[2] + shift[1]) * a, (p[1] + shift[2]) * a]).collect()
    };
    match std::env::args().nth(1).as_deref() {
        Some("water") => {
            let one = energy(&[8, 1, 1], &water([0.0; 3], false), 0);
            show("water bent from 104.5 to 110 degrees", &[(1.0, {
                let half = 55f64.to_radians();
                energy(&[8, 1, 1], &[[0.0; 3], [0.9572 * a * half.cos(), 0.9572 * a * half.sin(), 0.0], [0.9572 * a * half.cos(), -0.9572 * a * half.sin(), 0.0]], 0)
            }), (-1.0, one)]);
            show("water taken to three atoms, spherical", &[(1.0, energy(&[8], &[[0.0; 3]], 2)), (2.0, energy(&[1], &[[0.0; 3]], 1)), (-1.0, one)]);
        }
        Some("pair") => {
            let one = energy(&[8, 1, 1], &water([0.0; 3], false), 0);
            let other = energy(&[8, 1, 1], &water([0.0; 3], true), 0);
            for r in [2.7, 2.9] {
                let mut p = water([0.0; 3], false);
                p.extend(water([r, 0.0, 0.0], true));
                show(&format!("water pair at {r} A, less two waters"), &[(1.0, energy(&[8, 1, 1, 8, 1, 1], &p, 0)), (-1.0, one), (-1.0, other)]);
            }
        }
        Some("cl2") => {
            let at = |r: f64| energy(&[17, 17], &[[0.0; 3], [r * a, 0.0, 0.0]], 0);
            let cl2 = at(1.988);
            show("Cl2 stretched from 1.988 to 2.10 A", &[(1.0, at(2.10)), (-1.0, cl2)]);
            show("Cl2 taken apart", &[(2.0, energy(&[17], &[[0.0; 3]], 1)), (-1.0, cl2)]);
        }
        _ => {
            let at = |r: f64| energy(&[17, 1], &[[0.0; 3], [r * a, 0.0, 0.0]], 0);
            let hcl = at(1.2746);
            show("HCl stretched from 1.2746 to 1.40 A", &[(1.0, at(1.40)), (-1.0, hcl)]);
            show("HCl taken apart", &[(1.0, energy(&[17], &[[0.0; 3]], 1)), (1.0, energy(&[1], &[[0.0; 3]], 1)), (-1.0, hcl)]);
        }
    }
}
