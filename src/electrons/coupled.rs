//! Coupled clusters with singles, doubles and perturbative triples, CCSD(T), for a closed shell: the rung above
//! [`super::hf::mp2`] of the ladder that approaches the exact answer by itself (`runs/e8f/hogg/blind-match.md`).
//!
//! **Why this is here.** MP2 says what a pair of molecules holds without a functional and without a constant, and
//! cannot say how far off it is. The next rungs can: what they change is what MP2 left out. Nothing uses this unless
//! it calls it.
//!
//! **What it is.** The spin-adapted closed-shell equations (Hirata et al., J. Chem. Phys. 120, 2581 (2004), in the
//! intermediates usual for them), every integral out of the density-fitted table that Hartree-Fock and MP2 use, the triples
//! by Rendell and Lee's sum. It starts from MP2's own amplitudes, so its first energy is MP2's.
//!
//! **What it owes.** It was written from memory of the published equations with no other source open; how the terms are
//! grouped, and in places the order of their indices, is close to the closed-shell coupled clusters of PySCF
//! (`pyscf/cc/rccsd.py` and `rintermediates.py`, copyright The PySCF Developers, Apache License 2.0), and may have come from there.
//!
//! **What it costs.** With `o` pairs of electrons and `v` empty orbitals, `o^2 v^4` an iteration and `o^3 v^4` once for the
//! triples; the store is `o v^3` numbers and the empty pairs' table. The integrals between four empty orbitals are made
//! as they are used. A pair of small molecules, not a box.

use super::hf::{product_cpu, HartreeFock};
use super::integrals::one_electron;
use super::linalg::{eigh, product_nt, Matrix};
use super::scf::{diis_weights, parallel_in_turn, Fitted, Problem};

/// Numbers by several indices, the last running fastest.
#[derive(Debug, Clone)]
struct Tensor {
    dims: Vec<usize>,
    a: Vec<f64>,
}

impl Tensor {
    fn zeros(dims: &[usize]) -> Tensor {
        Tensor { dims: dims.to_vec(), a: vec![0.0; dims.iter().product()] }
    }

    /// Its indices in another order: `order[k]` is which of the old ones is the new `k`-th.
    fn turned(&self, order: &[usize]) -> Tensor {
        if order.iter().enumerate().all(|(i, o)| i == *o) {
            return self.clone();
        }
        let n = self.dims.len();
        let mut stride = vec![1; n];
        for k in (0..n.saturating_sub(1)).rev() {
            stride[k] = stride[k + 1] * self.dims[k + 1];
        }
        let dims: Vec<usize> = order.iter().map(|o| self.dims[*o]).collect();
        let by: Vec<usize> = order.iter().map(|o| stride[*o]).collect();
        let last = *dims.last().expect("an index");
        let mut out = Vec::with_capacity(self.a.len());
        let mut at = vec![0; n];
        for _ in 0..self.a.len() / last {
            let from: usize = at.iter().zip(&by).map(|(a, b)| a * b).sum();
            out.extend((0..last).map(|l| self.a[from + l * by[n - 1]]));
            for k in (0..n - 1).rev() {
                at[k] += 1;
                if at[k] < dims[k] {
                    break;
                }
                at[k] = 0;
            }
        }
        Tensor { dims, a: out }
    }

    fn add(&mut self, by: f64, other: &Tensor) {
        assert_eq!(self.dims, other.dims);
        self.a.iter_mut().zip(&other.a).for_each(|(x, y)| *x += by * y);
    }

    /// Itself and itself with both pairs exchanged, `ijab + jiba`.
    fn both_ways(&self) -> Tensor {
        let mut t = self.turned(&[1, 0, 3, 2]);
        t.add(1.0, self);
        t
    }
}

/// `what` as `kcld,ilcd->ki`: indices in both and not in the answer are summed over. At least one must be.
fn contract(what: &str, x: &Tensor, y: &Tensor) -> Tensor {
    let (from, to) = what.split_once("->").expect("an arrow");
    let (p, q) = from.split_once(',').expect("two factors");
    let (p, q, to): (Vec<char>, Vec<char>, Vec<char>) = (p.chars().collect(), q.chars().collect(), to.chars().collect());
    let summed: Vec<char> = p.iter().copied().filter(|c| q.contains(c)).collect();
    assert!(!summed.is_empty() && summed.iter().all(|c| !to.contains(c)));
    let place = |s: &[char], c: &char| s.iter().position(|d| d == c).expect("an index");
    let (left, right): (Vec<char>, Vec<char>) = (p.iter().copied().filter(|c| !summed.contains(c)).collect(), q.iter().copied().filter(|c| !summed.contains(c)).collect());
    let laid = |t: &Tensor, s: &[char], free: &[char]| t.turned(&free.iter().chain(&summed).map(|c| place(s, c)).collect::<Vec<_>>());
    let (a, b) = (laid(x, &p, &left), laid(y, &q, &right));
    let k: usize = summed.iter().map(|c| x.dims[place(&p, c)]).product();
    let (m, n) = (a.a.len() / k, b.a.len() / k);
    let mut out = Tensor { dims: a.dims[..left.len()].iter().chain(&b.dims[..right.len()]).copied().collect(), a: vec![0.0; m * n] };
    product_cpu(&a.a, &b.a, m, n, k, &mut out.a);
    let made: Vec<char> = left.into_iter().chain(right).collect();
    out.turned(&to.iter().map(|c| place(&made, c)).collect::<Vec<_>>())
}

/// Correlation energies, hartree.
#[derive(Debug, Clone, Copy)]
pub struct Coupled {
    /// Second order, from the same integrals: what the iterations start from.
    pub mp2: f64,
    /// Singles and doubles.
    pub ccsd: f64,
    /// The perturbative triples, to be added to it.
    pub triples: f64,
    pub converged: bool,
    pub iterations: usize,
}

/// The same solution with only those empty orbitals that MP2's own electrons are found in by more than `least` of an electron
/// (the natural orbitals of its empty part, turned so that the Fock matrix is diagonal among those kept). What [`coupled`]
/// says on it *less its own `mp2`* is what coupled clusters change, at a small part of the cost: `v` falls to a half or a
/// third and the work by its fourth power. The rest of MP2 is to be had from the whole set. `least` of nothing keeps them all.
pub fn trimmed(problem: &Problem, hf: &HartreeFock, frozen: usize, least: f64) -> HartreeFock {
    let n = problem.basis.size;
    let (m, occupied) = (hf.m, hf.occupied);
    let (o, v) = (occupied - frozen, m - occupied);
    let (s, _, _) = one_electron(&problem.basis, &problem.nuclei);
    let fit = Fitted::new(&problem.basis, problem.auxiliary.as_ref().expect("an auxiliary basis"), &s);
    let (y, nk) = fit.whitened_half(&hf.c, m, frozen, o);
    drop(fit);
    let empty = Tensor { dims: vec![v, n], a: (occupied..m).flat_map(|q| (0..n).map(move |i| hf.c[i * m + q])).collect() };
    let lov = contract("imk,am->iak", &Tensor { dims: vec![o, n, nk], a: y }, &empty);
    let mut t = contract("iax,jbx->iajb", &lov, &lov).turned(&[0, 2, 1, 3]);
    let e = &hf.levels;
    t.a.iter_mut().enumerate().for_each(|(x, t)| *t /= e[frozen + x / (v * v * o)] + e[frozen + x / (v * v) % o] - e[occupied + x / v % v] - e[occupied + x % v]);
    let mut twice = t.turned(&[0, 1, 3, 2]);
    twice.a.iter_mut().zip(&t.a).for_each(|(x, y)| *x = 2.0 * (2.0 * y - *x));
    let held = contract("ijac,ijbc->ab", &t, &twice);
    let mut density = Matrix::zeros(v);
    for a in 0..v {
        for b in 0..v {
            density.a[a * v + b] = 0.5 * (held.a[a * v + b] + held.a[b * v + a]);
        }
    }
    let (found, turn) = eigh(&density);
    let kept: Vec<usize> = (0..v).filter(|k| found[*k] > least).collect();
    let w = kept.len();
    let mut fock = Matrix::zeros(w);
    for (i, p) in kept.iter().enumerate() {
        for (j, q) in kept.iter().enumerate() {
            fock.a[i * w + j] = (0..v).map(|a| turn.get(a, *p) * e[occupied + a] * turn.get(a, *q)).sum();
        }
    }
    let (levels, again) = eigh(&fock);
    let total = occupied + w;
    let mut c = vec![0.0; n * total];
    for i in 0..n {
        c[i * total..i * total + occupied].copy_from_slice(&hf.c[i * m..i * m + occupied]);
        let natural: Vec<f64> = kept.iter().map(|p| (0..v).map(|a| hf.c[i * m + occupied + a] * turn.get(a, *p)).sum()).collect();
        for k in 0..w {
            c[i * total + occupied + k] = natural.iter().enumerate().map(|(j, x)| x * again.get(j, k)).sum();
        }
    }
    HartreeFock { energy: hf.energy, converged: hf.converged, iterations: hf.iterations, c, m: total, levels: e[..occupied].iter().copied().chain(levels).collect(), occupied }
}

/// CCSD(T) on a Hartree-Fock solution, the first `frozen` orbitals left out. `tolerance` is on the energy, hartree.
pub fn coupled(problem: &Problem, hf: &HartreeFock, frozen: usize, tolerance: f64) -> Coupled {
    let (clock, profile) = (std::time::Instant::now(), std::env::var_os("PHYS_PROFILE").is_some());
    let n = problem.basis.size;
    let (s, _, _) = one_electron(&problem.basis, &problem.nuclei);
    let fit = Fitted::new(&problem.basis, problem.auxiliary.as_ref().expect("an auxiliary basis"), &s);
    let (m, occupied) = (hf.m, hf.occupied);
    let (o, v) = (occupied - frozen, m - occupied);
    // The fitted table between molecular orbitals, `[p][q][k]`.
    let table = |first: usize, count: usize, with: std::ops::Range<usize>| {
        let (y, nk) = fit.whitened_half(&hf.c, m, first, count);
        let half = Tensor { dims: vec![count, n, nk], a: y };
        let c = Tensor { dims: vec![with.len(), n], a: with.flat_map(|q| (0..n).map(move |i| hf.c[i * m + q])).collect() };
        contract("pmk,qm->pqk", &half, &c)
    };
    let whole = (table(frozen, o, frozen..occupied), table(frozen, o, occupied..m), table(occupied, v, occupied..m));
    drop(fit);
    let (loo, lov, lvv) = fewer(whole, FAINT);
    let nk = lvv.dims[2];
    let oooo = contract("ijx,klx->ijkl", &loo, &loo);
    let ovoo = contract("iax,jkx->iajk", &lov, &loo);
    let oovv = contract("ijx,abx->ijab", &loo, &lvv);
    let ovov = contract("iax,jbx->iajb", &lov, &lov);
    let ovvv = contract("iax,bcx->iabc", &lov, &lvv);
    let (eo, ev) = (&hf.levels[frozen..occupied], &hf.levels[occupied..m]);
    let over = |t: &mut Tensor| {
        if t.dims.len() == 2 {
            t.a.iter_mut().enumerate().for_each(|(x, t)| *t /= eo[x / v] - ev[x % v]);
        } else {
            t.a.iter_mut().enumerate().for_each(|(x, t)| *t /= eo[x / (v * v * o)] + eo[x / (v * v) % o] - ev[x / v % v] - ev[x % v]);
        }
    };
    let ijab = ovov.turned(&[0, 2, 1, 3]);
    // `2 (kc|ld) - (kd|lc)`.
    let mut two = ovov.turned(&[0, 3, 2, 1]);
    two.a.iter_mut().zip(&ovov.a).for_each(|(x, y)| *x = 2.0 * y - *x);
    let mut t1 = Tensor::zeros(&[o, v]);
    let mut t2 = ijab.clone();
    over(&mut t2);
    let with_singles = |t1: &Tensor, t2: &Tensor| {
        let mut tau = t2.clone();
        tau.a.iter_mut().enumerate().for_each(|(x, t)| *t += t1.a[x / (v * v * o) * v + x / v % v] * t1.a[x / (v * v) % o * v + x % v]);
        tau
    };
    let energy = |t1: &Tensor, t2: &Tensor| {
        let tau = with_singles(t1, t2).turned(&[0, 2, 1, 3]);
        two.a.iter().zip(&tau.a).map(|(a, b)| a * b).sum::<f64>()
    };
    let mp2 = energy(&t1, &t2);
    let mut e = mp2;
    let (mut converged, mut iterations) = (false, 0);
    // `2 (kd|ac) - (kc|ad)`, and the same of three occupied: `2 (lc|ki) - (kc|li)`.
    let mut two_v = ovvv.turned(&[0, 3, 2, 1]);
    two_v.a.iter_mut().zip(&ovvv.a).for_each(|(x, y)| *x = 2.0 * y - *x);
    let mut two_o = ovoo.turned(&[2, 1, 0, 3]);
    two_o.a.iter_mut().zip(&ovoo.a).for_each(|(x, y)| *x = 2.0 * y - *x);
    let mut kept: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    while iterations < 60 && !converged {
        iterations += 1;
        let tau = with_singles(&t1, &t2);
        let foo = contract("kcld,ilcd->ki", &two, &tau);
        let mut fvv = contract("kcld,klad->ac", &two, &tau);
        fvv.a.iter_mut().for_each(|x| *x = -*x);
        let fov = contract("kcld,ld->kc", &two, &t1);
        let mut lo = foo.clone();
        lo.add(1.0, &contract("lcki,lc->ki", &two_o, &t1));
        let mut lv = fvv.clone();
        lv.add(1.0, &contract("kdac,kd->ac", &two_v, &t1));

        // Singles.
        let mut n1 = contract("ac,ic->ia", &fvv, &t1);
        n1.add(-1.0, &contract("ki,ka->ia", &foo, &t1));
        let mut twice = t2.turned(&[0, 1, 3, 2]);
        twice.a.iter_mut().zip(&t2.a).for_each(|(x, y)| *x = 2.0 * y - *x);
        n1.add(1.0, &contract("kc,kica->ia", &fov, &twice));
        n1.add(1.0, &contract("ki,ka->ia", &contract("kc,ic->ki", &fov, &t1), &t1));
        n1.add(2.0, &contract("kcia,kc->ia", &ovov, &t1));
        n1.add(-1.0, &contract("kiac,kc->ia", &oovv, &t1));
        n1.add(1.0, &contract("kdac,ikcd->ia", &two_v, &tau));
        n1.add(-1.0, &contract("lcki,klac->ia", &two_o, &tau));
        over(&mut n1);

        // Doubles.
        let mut w = contract("kibc,ka->abic", &oovv, &t1);
        w.a.iter_mut().for_each(|x| *x = -*x);
        w.add(1.0, &ovvv.turned(&[1, 3, 0, 2]));
        let mut n2 = contract("abic,jc->ijab", &w, &t1).both_ways();
        let mut w = contract("kcia,jc->akij", &ovov, &t1);
        w.add(1.0, &ovoo.turned(&[1, 3, 0, 2]));
        n2.add(-1.0, &contract("akij,kb->ijab", &w, &t1).both_ways());
        n2.add(1.0, &ijab);
        // `(kc|lj) t_ic` and `(lc|ki) t_jc`.
        let mut wo = contract("kclj,ic->klij", &ovoo, &t1).both_ways();
        wo.add(1.0, &contract("kcld,ijcd->klij", &ovov, &tau));
        wo.add(1.0, &oooo.turned(&[0, 2, 1, 3]));
        n2.add(1.0, &contract("klij,klab->ijab", &wo, &tau));
        n2.add(1.0, &ladder(&lvv, &lov, &t1, &tau, nk));
        // What the ladder's dressed table has of the singles twice is in `wo` already.
        let twice_over = contract("kcld,ijcd->klij", &ovov, &tau);
        n2.add(-1.0, &contract("ijla,lb->ijab", &contract("klij,ka->ijla", &twice_over, &t1), &t1));
        n2.add(1.0, &contract("ac,ijcb->ijab", &lv, &t2).both_ways());
        n2.add(-1.0, &contract("ki,kjab->ijab", &lo, &t2).both_ways());
        // `t_ilda / 2 + t_id t_la`.
        let mut half = t2.clone();
        half.a.iter_mut().enumerate().for_each(|(x, t)| *t = 0.5 * *t + t1.a[x / (v * v * o) * v + x / v % v] * t1.a[x / (v * v) % o * v + x % v]);
        let mut w1 = contract("kcad,id->akic", &ovvv, &t1);
        w1.add(-1.0, &contract("kcli,la->akic", &ovoo, &t1));
        w1.add(1.0, &ovov.turned(&[3, 0, 2, 1]));
        w1.add(-1.0, &contract("ldkc,ilda->akic", &ovov, &half));
        w1.add(0.5, &contract("ldkc,ilad->akic", &two, &t2));
        let mut w2 = contract("kdac,id->akci", &ovvv, &t1);
        w2.add(-1.0, &contract("lcki,la->akci", &ovoo, &t1));
        w2.add(1.0, &oovv.turned(&[2, 0, 3, 1]));
        w2.add(-1.0, &contract("lckd,ilda->akci", &ovov, &half));
        let mut ring = contract("akic,kjcb->ijab", &w1, &twice);
        ring.add(-1.0, &contract("akci,kjcb->ijab", &w2, &t2));
        ring.add(-1.0, &contract("bkci,kjac->ijab", &w2, &t2));
        n2.add(1.0, &ring.both_ways());
        over(&mut n2);

        let new: Vec<f64> = n1.a.iter().chain(&n2.a).copied().collect();
        let moved: Vec<f64> = new.iter().zip(t1.a.iter().chain(&t2.a)).map(|(a, b)| a - b).collect();
        let step = moved.iter().map(|x| x * x).sum::<f64>().sqrt();
        kept.push((new, moved));
        if kept.len() > 6 {
            kept.remove(0);
        }
        let c = diis_weights(&kept.iter().map(|k| &k.1[..]).collect::<Vec<_>>()).unwrap_or_else(|| (1..=kept.len()).map(|k| if k == kept.len() { 1.0 } else { 0.0 }).collect());
        let mut next = vec![0.0; o * v + o * o * v * v];
        for (c, (made, _)) in c.iter().zip(&kept) {
            next.iter_mut().zip(made).for_each(|(x, y)| *x += c * y);
        }
        t1.a.copy_from_slice(&next[..o * v]);
        t2.a.copy_from_slice(&next[o * v..]);
        let now = energy(&t1, &t2);
        converged = (now - e).abs() < tolerance && step < tolerance.sqrt();
        e = now;
    }
    if profile {
        eprintln!("  coupled: {o} and {v} orbitals, {nk} directions; {iterations} iterations by {:.1} s", clock.elapsed().as_secs_f64());
    }
    let triples = triples(&t1, &t2, &ijab, &ovvv, &ovoo, eo, ev);
    if profile {
        eprintln!("  coupled: triples by {:.1} s", clock.elapsed().as_secs_f64());
    }
    Coupled { mp2, ccsd: e, triples, converged, iterations }
}

/// Directions of the fitted table that hold less than this, hartree summed over every pair of orbitals, are left out. The
/// fitting set is made for the cores' sharp densities as well, and most of it says nothing of the outer electrons: on a
/// water, 1e-6 moves the energies by 2e-9.
const FAINT: f64 = 1e-6;

/// The three tables on as few directions as hold all but `faint` of them.
fn fewer(t: (Tensor, Tensor, Tensor), faint: f64) -> (Tensor, Tensor, Tensor) {
    let nk = t.0.dims[2];
    let mut held = Matrix::zeros(nk);
    for (t, by) in [(&t.0, 1.0), (&t.1, 2.0), (&t.2, 1.0)] {
        let turned = Tensor { dims: vec![t.a.len() / nk, nk], a: t.a.clone() }.turned(&[1, 0]);
        let mut part = vec![0.0; nk * nk];
        product_cpu(&turned.a, &turned.a, nk, nk, t.a.len() / nk, &mut part);
        held.a.iter_mut().zip(&part).for_each(|(x, y)| *x += by * y);
    }
    let (values, vectors) = eigh(&held);
    let kept: Vec<usize> = (0..nk).filter(|k| values[*k] > faint).collect();
    let onto = Tensor { dims: vec![kept.len(), nk], a: kept.iter().flat_map(|k| (0..nk).map(|i| vectors.get(i, *k)).collect::<Vec<_>>()).collect() };
    let on = |t: Tensor| contract("pqk,xk->pqx", &t, &onto);
    (on(t.0), on(t.1), on(t.2))
}

/// `sum_cd (ac|bd) tau_ijcd` with each `(ac|` dressed by the singles, `L_ac - sum_k t_ka L_kc`: the integrals between four
/// empty orbitals, made for one `a` and all `b` up to it and let go.
fn ladder(lvv: &Tensor, lov: &Tensor, t1: &Tensor, tau: &Tensor, nk: usize) -> Tensor {
    let (o, v) = (t1.dims[0], t1.dims[1]);
    let mut dressed = contract("ka,kcx->acx", t1, lov);
    dressed.a.iter_mut().zip(&lvv.a).for_each(|(x, y)| *x = y - *x);
    let parts = parallel_in_turn(v, &|turns: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        let mut held = vec![0.0; v * v];
        for a in turns {
            let left = &dressed.a[a * v * nk..(a + 1) * v * nk];
            let mut rows = vec![0.0; (a + 1) * o * o];
            for b in 0..=a {
                product_nt(left, &dressed.a[b * v * nk..(b + 1) * v * nk], v, v, nk, &mut held);
                for (ij, r) in rows[b * o * o..(b + 1) * o * o].iter_mut().enumerate() {
                    *r = held.iter().zip(&tau.a[ij * v * v..(ij + 1) * v * v]).map(|(x, y)| x * y).sum();
                }
            }
            out.push((a, rows));
        }
        out
    });
    let mut out = Tensor::zeros(&[o, o, v, v]);
    for (a, rows) in parts.into_iter().flatten() {
        for b in 0..=a {
            for i in 0..o {
                for j in 0..o {
                    let x = rows[(b * o + i) * o + j];
                    out.a[((i * o + j) * v + a) * v + b] = x;
                    out.a[((j * o + i) * v + b) * v + a] = x;
                }
            }
        }
    }
    out
}

/// The perturbative triples, over `i >= j >= k`.
fn triples(t1: &Tensor, t2: &Tensor, ijab: &Tensor, ovvv: &Tensor, ovoo: &Tensor, eo: &[f64], ev: &[f64]) -> f64 {
    let (o, v) = (eo.len(), ev.len());
    let all: Vec<(usize, usize, usize)> = (0..o).flat_map(|i| (0..=i).flat_map(move |j| (0..=j).map(move |k| (i, j, k)))).filter(|(i, _, k)| i != k).collect();
    // `(ia|bd)` as it is stored, `[i][a b][d]`; `t_kj^cd` as `[kj][c][d]`; `(ia|jl)` as `[i][j][a][l]`; `t_lk^bc` as `[k][b c][l]`.
    let last = ovoo.turned(&[0, 2, 1, 3]);
    let by_l = t2.turned(&[1, 2, 3, 0]);
    let v3 = v * v * v;
    let sums = parallel_in_turn(all.len(), &|turns: &mut dyn Iterator<Item = usize>| {
        let mut sum = 0.0;
        let (mut w, mut part, mut hole) = (vec![0.0; v3], vec![0.0; v3], vec![0.0; v3]);
        for x in turns {
            let (i, j, k) = all[x];
            w.iter_mut().for_each(|x| *x = 0.0);
            // Each of the six orders of (i a), (j b), (k c); `at` says where p's, q's and r's empty orbitals stand in `abc`.
            for (p, q, r, at) in [(i, j, k, [0, 1, 2]), (i, k, j, [0, 2, 1]), (j, i, k, [1, 0, 2]), (j, k, i, [1, 2, 0]), (k, i, j, [2, 0, 1]), (k, j, i, [2, 1, 0])] {
                // `sum_d (p a|b d) t_rq^cd - sum_l (p a|q l) t_lr^bc`.
                product_nt(&ovvv.a[p * v3..(p + 1) * v3], &t2.a[(r * o + q) * v * v..(r * o + q + 1) * v * v], v * v, v, v, &mut part);
                product_nt(&last.a[(p * o + q) * v * o..(p * o + q + 1) * v * o], &by_l.a[r * v * v * o..(r + 1) * v * v * o], v, v * v, o, &mut hole);
                let by = [v * v, v, 1];
                let (sa, sb, sc) = (by[at[0]], by[at[1]], by[at[2]]);
                for a in 0..v {
                    for b in 0..v {
                        for c in 0..v {
                            let y = (a * v + b) * v + c;
                            w[a * sa + b * sb + c * sc] += part[y] - hole[y];
                        }
                    }
                }
            }
            // Rendell and Lee's sum is a third of all orders of i, j and k, in each of which the first and the third are
            // exchanged: over the orders that is every exchange of two in turn.
            let weight = if i == j || j == k { 1.0 } else { 2.0 } / 3.0;
            let two = |p: usize, q: usize, a: usize, b: usize| ijab.a[((p * o + q) * v + a) * v + b];
            let one = |p: usize, a: usize| t1.a[p * v + a];
            let full = |a: usize, b: usize, c: usize| w[(a * v + b) * v + c] + one(i, a) * two(j, k, b, c) + one(j, b) * two(i, k, a, c) + one(k, c) * two(i, j, a, b);
            let held = |a: usize, b: usize, c: usize| w[(a * v + b) * v + c];
            for a in 0..v {
                for b in 0..v {
                    for c in 0..v {
                        let d = eo[i] + eo[j] + eo[k] - ev[a] - ev[b] - ev[c];
                        sum += weight * (4.0 * held(a, b, c) + held(b, c, a) + held(c, a, b)) * (3.0 * full(a, b, c) - full(c, b, a) - full(b, a, c) - full(a, c, b)) / d;
                    }
                }
            }
        }
        sum
    });
    sums.into_iter().sum::<f64>()
}
