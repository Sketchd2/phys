//! The Coulomb matrix with work and memory that grow with the system rather
//! than its square: stage 2a of the linear-scaling solver (Hogg Method 1,
//! owner's request of 2026-12-04).
//!
//! The dense solver fits the electron density with every auxiliary function in
//! the system (`scf::Fitted`): its three-centre table is every significant pair
//! of basis functions against every auxiliary function, which grows as about
//! N^2.5 and on a 15.7 GB machine stops fitting at four waters, where Coulomb
//! became 55% of a solve (`runs/e8f/hogg/timing.md`).
//!
//! Here two approximations make it local, each measured against the full fit
//! rather than assumed small:
//!
//! - **Local fitting domains.** The product of a function on atom A and one
//!   on atom B is fitted with the auxiliary functions on every atom within a
//!   radius `domain` of A or B, in the Coulomb metric over those alone. The
//!   table is then each significant atom pair's functions against a
//!   neighbourhood's auxiliaries, which is linear in the system, and as the
//!   radius grows the fit becomes the full one. At `domain` zero it is the
//!   pair-atomic fit (Merlot et al. 2013; FHI-aims's RI-LVL), which on this
//!   engine's water basis is not enough: a product of two of hydrogen's d
//!   functions reaches angular momentum 4, hydrogen's own auxiliaries do not,
//!   the unfitted part of the density then feels no repulsion, and the
//!   self-consistent field ran away to 8.7e7 hartree on one molecule. The full
//!   fit had been borrowing oxygen's auxiliaries for it.
//! - **Multipoles for distant atoms.** The fitted density's potential is exact
//!   (two-centre integrals) between atoms whose most diffuse auxiliary
//!   functions still overlap, and from atomic multipoles up to quadrupoles,
//!   acting on each auxiliary function's own moments up to second order,
//!   beyond. Gaussians that do not overlap interact exactly as their
//!   multipoles do, so the error is the truncation at quadrupoles.
//!
//! The fit coefficients are never formed. Each atom pair keeps its integrals
//! `(ab|P)` and the factorised local metric; per iteration its share of the
//! fitted density is `V^-1 sum_ab D_ab (ab|P)` and its Coulomb matrix block is
//! `(ab|P) V^-1 v`, two small solves rather than one per function pair.
//!
//! The energy is `1/2 d^T V d` for the fitted density `d` (evaluated in the
//! robust form `J.D - 1/2 d.V.d`, which is the same number without the
//! round-off), and `J = dE/dD` exactly, so the solve is variational in this model; it is not the robust
//! (first-order) fit, which is a refinement to make only if the measured error
//! asks for it. Forces in this mode are not built.
//!
//! Distant atoms are visited in pairs, so that part is `O(N^2)` with a cost of
//! a few hundred operations a pair; a fast multipole method would make it
//! linear and is left until it is measured to matter.

use super::super::basis::{component_scale, components, double_factorial_odd, Basis, Shell};
use super::super::integrals::eri_block;
use super::super::linalg::{cholesky_solve, pivoted_cholesky, Matrix};
use super::super::scf::{pair_cutoff, parallel_interleaved, METRIC_CUTOFF};

/// One significant atom pair's share of the fit.
struct PairFit {
    /// Basis functions on the first atom and on the second (the same list
    /// when the pair is one atom with itself).
    fa: Vec<usize>,
    fb: Vec<usize>,
    same: bool,
    /// The auxiliary functions the pivoted factorisation kept, global indices.
    aux: Vec<usize>,
    /// The Cholesky factor of the local metric over `aux`.
    factor: Vec<f64>,
    /// `(ab|P)` over `fa x fb x aux`.
    eri: Vec<f64>,
}

/// The local Coulomb operator for one geometry and basis.
pub struct LocalCoulomb {
    n: usize,
    naux: usize,
    atoms: Vec<[f64; 3]>,
    aux_by_atom: Vec<Vec<usize>>,
    /// Each auxiliary function's moments about its own atom: `m0`, `m1[3]`,
    /// `m2[3][3]` (raw, not traceless).
    moments: Vec<[f64; 13]>,
    pairs: Vec<PairFit>,
    /// Atom pairs `(A, C)`, `A <= C`, treated exactly, with the metric block
    /// over their auxiliary functions.
    near: Vec<(usize, usize, Vec<f64>)>,
    /// Atom pairs treated by multipoles.
    far: Vec<(usize, usize)>,
}

/// How much of the system each part covers, for reports.
#[derive(Debug, Clone, Copy)]
pub struct Extent {
    pub atom_pairs_fitted: usize,
    pub stored_doubles: usize,
    pub near_pairs: usize,
    pub far_pairs: usize,
}

fn atom_of(centre: [f64; 3], atoms: &[[f64; 3]]) -> usize {
    atoms
        .iter()
        .position(|a| (0..3).all(|k| (a[k] - centre[k]).abs() < 1e-10))
        .expect("every shell sits on a nucleus (a ghost counts)")
}

/// `int x^n exp(-a x^2) dx` over the line.
fn line_moment(n: usize, a: f64) -> f64 {
    if n % 2 == 1 {
        return 0.0;
    }
    double_factorial_odd(n / 2) / (2.0 * a).powi((n / 2) as i32) * (std::f64::consts::PI / a).sqrt()
}

/// Each component's moments up to second order about the shell's centre.
fn shell_moments(s: &Shell) -> Vec<[f64; 13]> {
    components(s.l)
        .iter()
        .map(|c| {
            let scale = component_scale(s.l, *c);
            let mut m = [0.0f64; 13];
            for (a, coef) in s.exponents.iter().zip(&s.coefficients) {
                let w = coef * scale;
                let g = |extra: [usize; 3]| -> f64 { (0..3).map(|d| line_moment(c[d] + extra[d], *a)).product() };
                m[0] += w * g([0, 0, 0]);
                for d in 0..3 {
                    let mut e = [0; 3];
                    e[d] = 1;
                    m[1 + d] += w * g(e);
                }
                for d in 0..3 {
                    for f in 0..3 {
                        let mut e = [0; 3];
                        e[d] += 1;
                        e[f] += 1;
                        m[4 + 3 * d + f] += w * g(e);
                    }
                }
            }
            m
        })
        .collect()
}

/// The two-centre metric block over two lists of auxiliary shells.
fn metric_block(shells_a: &[&Shell], shells_c: &[&Shell]) -> (usize, usize, Vec<f64>) {
    let unit = Shell::unit();
    let na: usize = shells_a.iter().map(|s| s.size()).sum();
    let nc: usize = shells_c.iter().map(|s| s.size()).sum();
    let mut v = vec![0.0; na * nc];
    let mut oa = 0;
    for p in shells_a {
        let mut oc = 0;
        for q in shells_c {
            let block = eri_block(p, &unit, q, &unit);
            for i in 0..p.size() {
                for j in 0..q.size() {
                    v[(oa + i) * nc + oc + j] = block[i * q.size() + j];
                }
            }
            oc += q.size();
        }
        oa += p.size();
    }
    (na, nc, v)
}

fn significant(sa: &Shell, sb: &Shell) -> bool {
    let r2: f64 = (0..3).map(|d| (sa.centre[d] - sb.centre[d]).powi(2)).sum();
    sa.exponents.iter().any(|x| sb.exponents.iter().any(|y| (-(x * y) / (x + y) * r2).exp() > pair_cutoff()))
}

impl LocalCoulomb {
    /// Builds the fits for `basis` and `aux` on the nuclei at `atoms`.
    /// `overlap` is how small the overlap of two atoms' most diffuse auxiliary
    /// functions must be, `erfc(sqrt(a c / (a + c)) R)`, for the pair to be
    /// treated by multipoles; zero or less treats every pair exactly.
    /// `domain` (bohr) is how far from either atom of a pair the auxiliary
    /// functions that fit it may sit.
    pub fn new(basis: &Basis, aux: &Basis, atoms: &[[f64; 3]], overlap: f64, domain: f64) -> LocalCoulomb {
        let na = atoms.len();
        let mut shells_by_atom: Vec<Vec<usize>> = vec![Vec::new(); na];
        for (i, s) in basis.shells.iter().enumerate() {
            shells_by_atom[atom_of(s.centre, atoms)].push(i);
        }
        let mut aux_shells_by_atom: Vec<Vec<usize>> = vec![Vec::new(); na];
        let mut aux_by_atom: Vec<Vec<usize>> = vec![Vec::new(); na];
        let mut moments = vec![[0.0f64; 13]; aux.size];
        for (i, s) in aux.shells.iter().enumerate() {
            let a = atom_of(s.centre, atoms);
            aux_shells_by_atom[a].push(i);
            for (k, m) in shell_moments(s).into_iter().enumerate() {
                aux_by_atom[a].push(aux.offsets[i] + k);
                moments[aux.offsets[i] + k] = m;
            }
        }
        let funcs_of = |shells: &[usize]| -> Vec<usize> { shells.iter().flat_map(|&s| (basis.offsets[s]..basis.offsets[s] + basis.shells[s].size()).collect::<Vec<_>>()).collect() };
        // Significant atom pairs.
        let mut atom_pairs: Vec<(usize, usize)> = Vec::new();
        for a in 0..na {
            for b in 0..=a {
                if shells_by_atom[a].iter().any(|&i| shells_by_atom[b].iter().any(|&j| significant(&basis.shells[i], &basis.shells[j]))) {
                    atom_pairs.push((a, b));
                }
            }
        }
        let built = parallel_interleaved(atom_pairs.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let unit = Shell::unit();
            let mut out = Vec::new();
            for k in it {
                let (a, b) = atom_pairs[k];
                let same = a == b;
                let dist = |x: usize, y: usize| (0..3).map(|d| (atoms[x][d] - atoms[y][d]).powi(2)).sum::<f64>().sqrt();
                let local_shells: Vec<usize> = (0..na).filter(|&c| c == a || c == b || dist(c, a) <= domain || dist(c, b) <= domain).flat_map(|c| aux_shells_by_atom[c].clone()).collect();
                let _ = same;
                let refs: Vec<&Shell> = local_shells.iter().map(|&i| &aux.shells[i]).collect();
                let (m, _, v) = metric_block(&refs, &refs);
                let (kept, factor) = pivoted_cholesky(&Matrix { n: m, a: v }, METRIC_CUTOFF);
                // Global indices of the local auxiliary functions, in local order.
                let local_funcs: Vec<usize> = local_shells.iter().flat_map(|&i| (aux.offsets[i]..aux.offsets[i] + aux.shells[i].size()).collect::<Vec<_>>()).collect();
                let fa = funcs_of(&shells_by_atom[a]);
                let fb = funcs_of(&shells_by_atom[b]);
                let nk = kept.len();
                let (nfa, nfb) = (fa.len(), fb.len());
                let mut eri = vec![0.0; nfa * nfb * nk];
                // Where each local auxiliary function sits among the kept ones.
                let mut slot = vec![usize::MAX; m];
                for (r, &q) in kept.iter().enumerate() {
                    slot[q] = r;
                }
                let mut oa = 0;
                for &sa in &shells_by_atom[a] {
                    let mut ob = 0;
                    for &sb in &shells_by_atom[b] {
                        let (sha, shb) = (&basis.shells[sa], &basis.shells[sb]);
                        if significant(sha, shb) {
                            let mut op = 0;
                            for &sp in &local_shells {
                                let shp = &aux.shells[sp];
                                let block = eri_block(sha, shb, shp, &unit);
                                for i in 0..sha.size() {
                                    for j in 0..shb.size() {
                                        for p in 0..shp.size() {
                                            let r = slot[op + p];
                                            if r != usize::MAX {
                                                eri[((oa + i) * nfb + ob + j) * nk + r] = block[(i * shb.size() + j) * shp.size() + p];
                                            }
                                        }
                                    }
                                }
                                op += shp.size();
                            }
                        }
                        ob += shb.size();
                    }
                    oa += basis.shells[sa].size();
                }
                out.push((k, PairFit { fa, fb, same, aux: kept.iter().map(|&q| local_funcs[q]).collect(), factor, eri }));
            }
            out
        });
        let mut slots: Vec<Option<PairFit>> = (0..atom_pairs.len()).map(|_| None).collect();
        for part in built {
            for (k, p) in part {
                slots[k] = Some(p);
            }
        }
        let pairs: Vec<PairFit> = slots.into_iter().map(|p| p.expect("every pair built")).collect();
        // Near and far atom pairs for the potential.
        let diffuse: Vec<f64> = aux_shells_by_atom.iter().map(|ss| ss.iter().flat_map(|&s| aux.shells[s].exponents.iter().cloned()).fold(f64::INFINITY, f64::min)).collect();
        let mut near_list: Vec<(usize, usize)> = Vec::new();
        let mut far = Vec::new();
        for a in 0..na {
            for c in a..na {
                if aux_by_atom[a].is_empty() || aux_by_atom[c].is_empty() {
                    continue;
                }
                let r: f64 = (0..3).map(|d| (atoms[a][d] - atoms[c][d]).powi(2)).sum::<f64>().sqrt();
                let (x, y) = (diffuse[a], diffuse[c]);
                let reach = (x * y / (x + y)).sqrt() * r;
                // `overlap <= 0` treats every pair exactly: erf rounds to 1.0 for
                // distant atoms, so `erf < 1 - 0` alone would still send them to
                // multipoles (the test of the multipoles caught it).
                if a == c || overlap <= 0.0 || super::super::super::induction::erf(reach) < 1.0 - overlap {
                    near_list.push((a, c));
                } else {
                    far.push((a, c));
                }
            }
        }
        let near_built = parallel_interleaved(near_list.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for k in it {
                let (a, c) = near_list[k];
                let ra: Vec<&Shell> = aux_shells_by_atom[a].iter().map(|&i| &aux.shells[i]).collect();
                let rc: Vec<&Shell> = aux_shells_by_atom[c].iter().map(|&i| &aux.shells[i]).collect();
                out.push((k, metric_block(&ra, &rc).2));
            }
            out
        });
        let mut near_slots: Vec<Option<Vec<f64>>> = vec![None; near_list.len()];
        for part in near_built {
            for (k, v) in part {
                near_slots[k] = Some(v);
            }
        }
        let near = near_list.iter().zip(near_slots).map(|(&(a, c), v)| (a, c, v.expect("built"))).collect();
        LocalCoulomb { n: basis.size, naux: aux.size, atoms: atoms.to_vec(), aux_by_atom, moments, pairs, near, far }
    }

    pub fn extent(&self) -> Extent {
        Extent {
            atom_pairs_fitted: self.pairs.len(),
            stored_doubles: self.pairs.iter().map(|p| p.eri.len() + p.factor.len()).sum::<usize>() + self.near.iter().map(|(_, _, v)| v.len()).sum::<usize>(),
            near_pairs: self.near.len(),
            far_pairs: self.far.len(),
        }
    }

    /// For each fitted atom pair: its basis functions on each atom and the
    /// auxiliary functions its fit kept. The stored integrals of a pair are
    /// the product of the three.
    pub fn pair_sizes(&self) -> Vec<(usize, usize, usize)> {
        self.pairs.iter().map(|p| (p.fa.len(), p.fb.len(), p.aux.len())).collect()
    }

    /// The fitted density's coefficients for the total density `d`.
    fn fitted(&self, d: &Matrix) -> Vec<f64> {
        let parts = parallel_interleaved(self.pairs.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for k in it {
                let p = &self.pairs[k];
                let nk = p.aux.len();
                let w = if p.same { 1.0 } else { 2.0 };
                let mut g = vec![0.0; nk];
                for (i, &a) in p.fa.iter().enumerate() {
                    for (j, &b) in p.fb.iter().enumerate() {
                        let dab = w * d.a[a * self.n + b];
                        if dab == 0.0 {
                            continue;
                        }
                        let row = &p.eri[(i * p.fb.len() + j) * nk..(i * p.fb.len() + j + 1) * nk];
                        for (gq, e) in g.iter_mut().zip(row) {
                            *gq += dab * e;
                        }
                    }
                }
                out.push((k, cholesky_solve(&p.factor, nk, &g)));
            }
            out
        });
        let mut by_pair: Vec<Vec<f64>> = vec![Vec::new(); self.pairs.len()];
        for part in parts {
            for (k, x) in part {
                by_pair[k] = x;
            }
        }
        let mut coef = vec![0.0; self.naux];
        for (p, x) in self.pairs.iter().zip(&by_pair) {
            for (q, v) in p.aux.iter().zip(x) {
                coef[*q] += v;
            }
        }
        coef
    }

    /// `v = V d`: exact between near atoms, multipoles between far ones.
    fn potential(&self, coef: &[f64]) -> Vec<f64> {
        let mut v = vec![0.0; self.naux];
        for (a, c, block) in &self.near {
            let (fa, fc) = (&self.aux_by_atom[*a], &self.aux_by_atom[*c]);
            let nc = fc.len();
            for (i, &p) in fa.iter().enumerate() {
                let row = &block[i * nc..(i + 1) * nc];
                v[p] += row.iter().zip(fc).map(|(x, &q)| x * coef[q]).sum::<f64>();
            }
            if a != c {
                for (j, &q) in fc.iter().enumerate() {
                    v[q] += fa.iter().enumerate().map(|(i, &p)| block[i * nc + j] * coef[p]).sum::<f64>();
                }
            }
        }
        if self.far.is_empty() {
            return v;
        }
        // Atomic multipoles of the fitted density, about each atom.
        let na = self.atoms.len();
        let mut mult = vec![[0.0f64; 13]; na];
        for (a, fs) in self.aux_by_atom.iter().enumerate() {
            for &p in fs {
                for k in 0..13 {
                    mult[a][k] += coef[p] * self.moments[p][k];
                }
            }
        }
        // The potential, its gradient and its Hessian at each atom from the
        // far atoms' multipoles.
        let mut field = vec![[0.0f64; 13]; na];
        for &(a, c) in &self.far {
            let r = [self.atoms[a][0] - self.atoms[c][0], self.atoms[a][1] - self.atoms[c][1], self.atoms[a][2] - self.atoms[c][2]];
            let t = tensors(r);
            add_field(&mut field[a], &mult[c], &t, 1.0);
            let t2 = tensors([-r[0], -r[1], -r[2]]);
            add_field(&mut field[c], &mult[a], &t2, 1.0);
        }
        for (a, fs) in self.aux_by_atom.iter().enumerate() {
            let f = &field[a];
            for &p in fs {
                let m = &self.moments[p];
                let mut s = m[0] * f[0];
                for d in 0..3 {
                    s += m[1 + d] * f[1 + d];
                }
                for k in 0..9 {
                    s += 0.5 * m[4 + k] * f[4 + k];
                }
                v[p] += s;
            }
        }
        v
    }

    /// The Coulomb matrix and energy for the total density `d`.
    pub fn build(&self, d: &Matrix) -> (Matrix, f64) {
        let coef = self.fitted(d);
        let v = self.potential(&coef);
        // The robust form, `J.D - 1/2 c.V.c`, as `Fitted::coulomb_and_energy`
        // uses: equal to `1/2 c.V.c` in exact arithmetic, but that form carries
        // round-off amplified through the nearly dependent metric (2.2e-7
        // hartree of scatter on one water, recorded there), and here it put one
        // water 4.0e-7 from the full fit with the Coulomb matrices 2e-10 apart.
        let cvc = coef.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>();
        let parts = parallel_interleaved(self.pairs.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for k in it {
                let p = &self.pairs[k];
                let nk = p.aux.len();
                let local: Vec<f64> = p.aux.iter().map(|&q| v[q]).collect();
                let u = cholesky_solve(&p.factor, nk, &local);
                let mut block = vec![0.0; p.fa.len() * p.fb.len()];
                for (ab, out_v) in block.iter_mut().enumerate() {
                    let row = &p.eri[ab * nk..(ab + 1) * nk];
                    *out_v = row.iter().zip(&u).map(|(x, y)| x * y).sum();
                }
                out.push((k, block));
            }
            out
        });
        let mut j = Matrix::zeros(self.n);
        for part in parts {
            for (k, block) in part {
                let p = &self.pairs[k];
                for (i, &a) in p.fa.iter().enumerate() {
                    for (jj, &b) in p.fb.iter().enumerate() {
                        let x = block[i * p.fb.len() + jj];
                        j.a[a * self.n + b] = x;
                        j.a[b * self.n + a] = x;
                    }
                }
            }
        }
        let energy = j.dot(d) - 0.5 * cvc;
        (j, energy)
    }
}

/// The derivatives of `1/|R|` to fourth order: `[T0, T1, T2, T3, T4]` flattened.
struct Tensors {
    t0: f64,
    t1: [f64; 3],
    t2: [[f64; 3]; 3],
    t3: [[[f64; 3]; 3]; 3],
    t4: [[[[f64; 3]; 3]; 3]; 3],
}

fn tensors(r: [f64; 3]) -> Tensors {
    let r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    let rr = r2.sqrt();
    let (i1, i3, i5, i7, i9) = (1.0 / rr, 1.0 / (rr * r2), 1.0 / (rr * r2 * r2), 1.0 / (rr * r2 * r2 * r2), 1.0 / (rr * r2 * r2 * r2 * r2));
    let dl = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
    let mut t = Tensors { t0: i1, t1: [0.0; 3], t2: [[0.0; 3]; 3], t3: [[[0.0; 3]; 3]; 3], t4: [[[[0.0; 3]; 3]; 3]; 3] };
    for i in 0..3 {
        t.t1[i] = -r[i] * i3;
        for j in 0..3 {
            t.t2[i][j] = 3.0 * r[i] * r[j] * i5 - r2 * dl(i, j) * i5;
            for k in 0..3 {
                t.t3[i][j][k] = -15.0 * r[i] * r[j] * r[k] * i7 + 3.0 * (r[i] * dl(j, k) + r[j] * dl(i, k) + r[k] * dl(i, j)) * i5;
                for l in 0..3 {
                    t.t4[i][j][k][l] = 105.0 * r[i] * r[j] * r[k] * r[l] * i9
                        - 15.0 * (r[i] * r[j] * dl(k, l) + r[i] * r[k] * dl(j, l) + r[i] * r[l] * dl(j, k) + r[j] * r[k] * dl(i, l) + r[j] * r[l] * dl(i, k) + r[k] * r[l] * dl(i, j)) * i7
                        + 3.0 * (dl(i, j) * dl(k, l) + dl(i, k) * dl(j, l) + dl(i, l) * dl(j, k)) * i5;
                }
            }
        }
    }
    t
}

/// Adds to `f` (potential, gradient, Hessian at the target) the field of the
/// raw moments `m` (charge, dipole, second moment) of a source at offset `R`
/// from it: `Phi_n = sum_m (-1)^m / m! M^(m) . T^(n+m)`.
fn add_field(f: &mut [f64; 13], m: &[f64; 13], t: &Tensors, w: f64) {
    let q = m[0];
    let mu = [m[1], m[2], m[3]];
    let s = |k: usize, l: usize| m[4 + 3 * k + l];
    let mut p0 = q * t.t0;
    for k in 0..3 {
        p0 -= mu[k] * t.t1[k];
        for l in 0..3 {
            p0 += 0.5 * s(k, l) * t.t2[k][l];
        }
    }
    f[0] += w * p0;
    for i in 0..3 {
        let mut p1 = q * t.t1[i];
        for k in 0..3 {
            p1 -= mu[k] * t.t2[i][k];
            for l in 0..3 {
                p1 += 0.5 * s(k, l) * t.t3[i][k][l];
            }
        }
        f[1 + i] += w * p1;
        for j in 0..3 {
            let mut p2 = q * t.t2[i][j];
            for k in 0..3 {
                p2 -= mu[k] * t.t3[i][j][k];
                for l in 0..3 {
                    p2 += 0.5 * s(k, l) * t.t4[i][j][k][l];
                }
            }
            f[4 + 3 * i + j] += w * p2;
        }
    }
}
