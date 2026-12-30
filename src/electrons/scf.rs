//! Kohn-Sham density-functional theory, solved self-consistently.
//!
//! The electrons of a fixed set of nuclei, as two spin densities, each the
//! occupied orbitals of an effective one-electron Hamiltonian that depends on
//! the densities themselves: kinetic energy, the nuclei, the electrons'
//! Coulomb field, and the exchange-correlation potential of
//! [`super::functional`]. Iterated until the densities reproduce themselves,
//! with Pulay's DIIS to get there.
//!
//! **Occupation is fractional across degenerate levels.** An atom with a
//! partly filled `p` shell has three equal `p` levels and fewer electrons than
//! places; putting them in whole would break the atom's spherical symmetry by
//! choice of axis. Shared equally, the density stays spherical — the
//! convention every published table of atomic energies uses, and the only one
//! that does not depend on which way the axes point.

use super::basis::Basis;
use super::functional::{evaluate, Functional};
use super::grid::Grid;
use super::integrals::{eri_block, one_electron};
use super::linalg::{generalised, orthogonaliser, Matrix};

/// What to solve.
#[derive(Debug, Clone)]
pub struct Problem {
    pub basis: Basis,
    /// `(charge, position)`, atomic units.
    pub nuclei: Vec<(f64, [f64; 3])>,
    /// Size of each nucleus's grid region, bohr: the radial map's scale.
    pub sizes: Vec<f64>,
    pub alpha: f64,
    pub beta: f64,
    pub functional: Functional,
    pub radial: usize,
    pub theta: usize,
    /// An auxiliary basis for fitting the Coulomb potential, or `None` for the
    /// exact four-index repulsion.
    pub auxiliary: Option<Basis>,
    /// Prune the grid's angular order near nuclei and far out.
    pub prune: bool,
    /// A starting density per spin, or `None` for the bare nuclei's.
    pub guess: Option<(Matrix, Matrix)>,
    /// Non-local correlation solved self-consistently with the rest, or
    /// `None`. Its semilocal partner is `functional`.
    pub nonlocal: Option<super::vdw::NonlocalSpec>,
    /// Relativity in the one-electron operator ([`super::dressed`]). Its basis has to be one derived with it.
    pub relativistic: bool,
}

impl Problem {
    /// The same problem with every atom not in `keep` made a ghost: its basis
    /// functions (and auxiliary functions, and grid) stay, its nucleus's
    /// charge goes to zero, the electron count becomes `electrons`, and its
    /// share of the starting guess is removed — which is what a counterpoise
    /// correction solves each partner of a complex in. Keeping the ghosts'
    /// free-atom density in the guess started the field with the wrong number
    /// of electrons and cost a water monomer 24 iterations against the
    /// dimer's 11.
    pub fn with_ghosts(&self, keep: &[usize], electrons: f64) -> Problem {
        let mut q = self.clone();
        let ghost: Vec<bool> = (0..q.nuclei.len()).map(|i| !keep.contains(&i)).collect();
        for (n, g) in q.nuclei.iter_mut().zip(&ghost) {
            if *g {
                n.0 = 0.0;
            }
        }
        let spin = q.alpha - q.beta;
        q.alpha = 0.5 * (electrons + spin);
        q.beta = 0.5 * (electrons - spin);
        if let Some((da, db)) = &mut q.guess {
            let nb = q.basis.size;
            for (is, sh) in q.basis.shells.iter().enumerate() {
                let on = self.nuclei.iter().position(|(_, c)| (0..3).all(|k| (c[k] - sh.centre[k]).abs() < 1e-12));
                if on.is_some_and(|a| ghost[a]) {
                    for f in q.basis.offsets[is]..q.basis.offsets[is] + sh.size() {
                        for m in [&mut *da, &mut *db] {
                            for k in 0..nb {
                                m.a[f * nb + k] = 0.0;
                                m.a[k * nb + f] = 0.0;
                            }
                        }
                    }
                }
            }
        }
        q
    }
}

/// What came out.
#[derive(Debug, Clone)]
pub struct Solution {
    pub energy: f64,
    pub converged: bool,
    pub iterations: usize,
    pub levels_alpha: Vec<f64>,
    pub levels_beta: Vec<f64>,
    pub density_alpha: Matrix,
    pub density_beta: Matrix,
    /// Energy-weighted densities `sum_i n_i e_i c_i c_i^T`, per spin: what the
    /// gradient's overlap (Pulay) term needs, because the basis moves with the
    /// atoms.
    pub weighted_alpha: Matrix,
    pub weighted_beta: Matrix,
    /// The parts of the energy, hartree.
    pub kinetic_and_nuclear: f64,
    pub coulomb: f64,
    pub exchange_correlation: f64,
    pub nuclear_repulsion: f64,
    /// The non-local correlation energy, included in `energy`; zero without
    /// one.
    pub nonlocal: f64,
    /// Seconds spent: one-electron and repulsion integrals, building the grid,
    /// Coulomb builds, exchange-correlation builds, diagonalisation.
    pub timing: [f64; 5],
    /// Each iteration's energy and largest commutator error, for diagnosing
    /// convergence.
    pub history: Vec<(f64, f64)>,
    /// Basis functions kept by the orthogonaliser, and the overlap's smallest
    /// eigenvalue.
    pub kept: usize,
    pub smallest_overlap: f64,
    /// The fitted density's coefficients over the auxiliary set, for the
    /// final density; empty when Coulomb was exact. The gradient reads them
    /// rather than building the three-centre integrals a second time.
    pub fitted: Vec<f64>,
}

/// Electron repulsion, packed by its eightfold symmetry: `(ij|kl)` with
/// `i >= j`, `k >= l`, `ij >= kl`.
pub struct Repulsion {
    n: usize,
    values: Vec<f64>,
}

#[inline]
fn pair(i: usize, j: usize) -> usize {
    if i >= j {
        i * (i + 1) / 2 + j
    } else {
        j * (j + 1) / 2 + i
    }
}

impl Repulsion {
    pub fn new(basis: &Basis) -> Repulsion {
        let n = basis.size;
        let np = n * (n + 1) / 2;
        let mut values = vec![0.0; np * (np + 1) / 2];
        let sh = &basis.shells;
        let off = &basis.offsets;
        for a in 0..sh.len() {
            for b in 0..=a {
                for c in 0..sh.len() {
                    for d in 0..=c {
                        // shell-pair ordering: (a,b) >= (c,d)
                        if (c, d) > (a, b) {
                            continue;
                        }
                        let block = eri_block(&sh[a], &sh[b], &sh[c], &sh[d]);
                        let (na, nb, nc, nd) = (sh[a].size(), sh[b].size(), sh[c].size(), sh[d].size());
                        let mut o = 0;
                        for i in 0..na {
                            for j in 0..nb {
                                for k in 0..nc {
                                    for l in 0..nd {
                                        let v = block[o];
                                        o += 1;
                                        let (fi, fj, fk, fl) = (off[a] + i, off[b] + j, off[c] + k, off[d] + l);
                                        let (p, q) = (pair(fi, fj), pair(fk, fl));
                                        values[pair(p, q)] = v;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Repulsion { n, values }
    }

    /// One integral `(ij|kl)` of the packed tensor.
    pub fn get(&self, i: usize, j: usize, k: usize, l: usize) -> f64 {
        self.values[pair(pair(i, j), pair(k, l))]
    }

    /// `J[D]_ij = sum_kl (ij|kl) D_kl`.
    pub fn coulomb(&self, d: &Matrix) -> Matrix {
        let n = self.n;
        let np = n * (n + 1) / 2;
        // Packed density with off-diagonal pairs doubled.
        let mut dp = vec![0.0; np];
        let mut idx = vec![(0usize, 0usize); np];
        for i in 0..n {
            for j in 0..=i {
                let p = pair(i, j);
                dp[p] = if i == j { d.get(i, i) } else { d.get(i, j) + d.get(j, i) };
                idx[p] = (i, j);
            }
        }
        let mut jp = vec![0.0; np];
        let mut k = 0;
        for p in 0..np {
            for q in 0..=p {
                let v = self.values[k];
                k += 1;
                jp[p] += v * dp[q];
                if p != q {
                    jp[q] += v * dp[p];
                }
            }
        }
        let mut j = Matrix::zeros(n);
        for (p, &(a, b)) in idx.iter().enumerate() {
            j.set(a, b, jp[p]);
            j.set(b, a, jp[p]);
        }
        j
    }
}

/// The Coulomb potential by density fitting.
///
/// The electron density is fitted, in the Coulomb metric, by auxiliary
/// functions `P`: `d_P = sum (P|ls) D_ls`, `V c = d` with `V_PQ = (P|Q)`, and
/// `J_mn = sum_P (mn|P) c_P`. Three-centre integrals in place of four: for a
/// contracted basis this is what makes the cost per pair linear in the
/// auxiliary functions rather than in the square of the primitives. In the
/// Coulomb metric the fitted energy is a strict lower bound of the exact one,
/// and the gap is quadratic in the fitting error.
/// What a fit is built from and holds, shared by every [`Fitted`] made of the
/// same basis: a counterpoise calculation solves a complex and each partner in
/// the complex's basis, and all three have the same three-centre table and the
/// same fitting metric.
#[doc(hidden)]
pub struct Table {
    n: usize,
    /// What the three-centre integrals `(mn|P)` are built from, kept so that
    /// any block not stored can be built again when it is needed.
    basis: Basis,
    aux: Basis,
    kets: Vec<Vec<super::integrals::Pair>>,
    /// Shell pairs whose product is not negligible.
    pairs: Vec<(usize, usize)>,
    /// The order the blocks are always visited in: worker by worker, each
    /// worker's pairs in turn, which is the order the table was first laid out
    /// in when it was all stored, so that every sum over it adds in that order.
    order: Vec<usize>,
    /// The blocks of the first `stored.len()` positions of `order`, as
    /// `(m, n, values over P)` for each pair of functions `m >= n`; the rest
    /// are on disk or built when visited (see [`Fitted::new`]).
    stored: std::sync::Mutex<Vec<Vec<(usize, usize, Vec<f64>)>>>,
    /// The blocks after those, written to disk in visiting order as exact
    /// 64-bit values, if there was room for them there.
    spill: std::sync::Mutex<Option<Spill>>,
    /// The auxiliary functions the fit uses, and the Cholesky factor of the
    /// metric over them (see [`Fitted::new`]).
    kept: Vec<usize>,
    factor: Vec<f64>,
    /// `V` itself, which the robust energy needs (see [`Fitted::coulomb_and_energy`]).
    metric: Matrix,
    dropped: usize,
}

/// A file of a table's blocks, deleted when the table is dropped.
struct Spill {
    path: std::path::PathBuf,
}

impl Drop for Spill {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// Where a table may be spilled, and how much of the disk it may take.
#[derive(Debug, Clone)]
pub struct SpillTo {
    pub dir: std::path::PathBuf,
    pub cap_bytes: u64,
}

impl SpillTo {
    /// From `PHYS_SPILL_DIR` (where) and `PHYS_SPILL_MAX_GB` (how much, 40 by
    /// default): nothing is spilled unless the first is set.
    pub fn from_environment() -> Option<SpillTo> {
        let dir = std::env::var_os("PHYS_SPILL_DIR")?;
        let gb: f64 = std::env::var("PHYS_SPILL_MAX_GB").ok().and_then(|v| v.parse().ok()).unwrap_or(40.0);
        Some(SpillTo { dir: dir.into(), cap_bytes: (gb * 1e9) as u64 })
    }
}

/// The fit most recently built, which the next fit of the same basis reuses.
pub struct FitCache {
    slot: std::sync::Mutex<Option<std::sync::Arc<Table>>>,
}

impl FitCache {
    pub const fn new() -> FitCache {
        FitCache { slot: std::sync::Mutex::new(None) }
    }
}

impl Default for FitCache {
    fn default() -> FitCache {
        FitCache::new()
    }
}

static GLOBAL_FIT_CACHE: FitCache = FitCache::new();

pub struct Fitted {
    t: std::sync::Arc<Table>,
    /// The working space a slice of the blocks not stored may take.
    slice_bytes: usize,
}

impl std::ops::Deref for Fitted {
    type Target = Table;
    fn deref(&self) -> &Table {
        &self.t
    }
}

impl Fitted {
    /// The fit, storing as much of its three-centre table as half the
    /// physical memory free right now allows (all of it where that cannot be
    /// asked, as under wasm32), spilling what does not fit to the disk
    /// `PHYS_SPILL_DIR` names if it is set, and rebuilding any remainder. An
    /// 808-function water dimer's table is 29 GB, and stored whole on the
    /// owner's 16 GB machine it ran from the page file at a fifth of its
    /// speed.
    ///
    /// A fit of the same basis as the last one built is that fit again: the
    /// three solves of a counterpoise correction share one table and one
    /// factorised metric, and the values are the same bits.
    pub fn new(basis: &Basis, aux: &Basis, s: &Matrix) -> Fitted {
        Fitted::new_cached(&GLOBAL_FIT_CACHE, basis, aux, s)
    }

    /// As [`Fitted::new`], remembering in `cache` rather than the process's.
    pub fn new_cached(cache: &FitCache, basis: &Basis, aux: &Basis, s: &Matrix) -> Fitted {
        if let Some(t) = cache.slot.lock().expect("the fit cache").as_ref() {
            if t.basis.shells == basis.shells && t.aux.shells == aux.shells {
                return Fitted { t: t.clone(), slice_bytes: SLICE_BYTES };
            }
        }
        let budget = table_budget(free_physical_memory(), std::env::var("PHYS_TABLE_RAM_FRACTION").ok().as_deref());
        let fitted = Fitted::new_within_spill(basis, aux, s, budget, SpillTo::from_environment().as_ref());
        *cache.slot.lock().expect("the fit cache") = Some(fitted.t.clone());
        fitted
    }

    /// Whether `other` is this fit's own table, not a second one of the same
    /// values.
    pub fn shares_table_with(&self, other: &Fitted) -> bool {
        std::sync::Arc::ptr_eq(&self.t, &other.t)
    }

    /// The fit, storing at most `budget_bytes` of its three-centre table in
    /// memory and rebuilding the rest on every visit.
    pub fn new_within(basis: &Basis, aux: &Basis, s: &Matrix, budget_bytes: usize) -> Fitted {
        Fitted::new_within_spill(basis, aux, s, budget_bytes, None)
    }

    /// The fit, storing at most `budget_bytes` of its table in memory, then
    /// as much as the cap allows on disk, and rebuilding the rest on every
    /// visit. Always a table of its own.
    pub fn new_within_spill(basis: &Basis, aux: &Basis, s: &Matrix, budget_bytes: usize, spill: Option<&SpillTo>) -> Fitted {
        use super::basis::Shell;
        let unit = Shell::unit();
        let na = aux.size;
        let mut v = Matrix::zeros(na);
        for (ip, p) in aux.shells.iter().enumerate() {
            for (iq, q) in aux.shells.iter().enumerate().take(ip + 1) {
                let block = eri_block(p, &unit, q, &unit);
                for a in 0..p.size() {
                    for b in 0..q.size() {
                        let val = block[a * q.size() + b];
                        v.set(aux.offsets[ip] + a, aux.offsets[iq] + b, val);
                        v.set(aux.offsets[iq] + b, aux.offsets[ip] + a, val);
                    }
                }
            }
        }
        // The metric of a dense even-tempered set is nearly singular: of
        // water's 937 auxiliary functions, the others represent 230 to within
        // round-off. Factorised with pivoting, the factorisation takes the
        // most independent function left at each step and stops where what is
        // left is already represented, so the fit works in a well-conditioned
        // subset instead of inverting through the dependence. It replaced an
        // eigenvalue pseudo-inverse, which cost 3.1 s of a 4.8 s setup on
        // water against 0.3 s for this, and whose energy depended on where its
        // cut fell until the energy was put in the robust form
        // (`coulomb_and_energy`).
        let (kept, factor) = super::linalg::pivoted_cholesky(&v, METRIC_CUTOFF);
        let dropped = na - kept.len();
        // Three-centre integrals over shell pairs whose product is not
        // negligible anywhere. Not by overlap: an s and a p function on the
        // same atom overlap by exactly zero, and their product is a dipole
        // whose field is not — screening on the overlap dropped those and left
        // the Coulomb matrix 4% wrong whatever the auxiliary set. The product
        // of two Gaussians carries `exp(-a b / (a + b) R^2)`, which is what
        // decides it.
        let n = basis.size;
        let _ = s;
        let shells = &basis.shells;
        let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (0..=a).map(move |b| (a, b))).filter(|&(a, b)| {
            let (sa, sb) = (&shells[a], &shells[b]);
            let r2: f64 = (0..3).map(|d| (sa.centre[d] - sb.centre[d]).powi(2)).sum();
            sa.exponents.iter().any(|x| sb.exponents.iter().any(|y| (-(x * y) / (x + y) * r2).exp() > pair_cutoff()))
        }).collect();
        // Each auxiliary shell's pair with the unit function, built once.
        let kets: Vec<Vec<super::integrals::Pair>> = aux.shells.iter().map(|p| super::integrals::pairs(p, &unit, 0)).collect();
        let workers = worker_count(pairs.len());
        let order: Vec<usize> = (0..workers).flat_map(|w| (w..pairs.len()).step_by(workers)).collect();
        let table = Table { n, basis: basis.clone(), aux: aux.clone(), kets, pairs, order, stored: std::sync::Mutex::new(Vec::new()), spill: std::sync::Mutex::new(None), kept, factor, metric: v, dropped };
        let mut fitted = Fitted { t: std::sync::Arc::new(table), slice_bytes: SLICE_BYTES };
        // As much of the table as fits in the budget is stored, in visiting
        // order; the rest is built again each time it is visited. Built again
        // from the same integrals in the same order, the values and every sum
        // over them are bit-identical however much is stored — so the result
        // does not depend on how much memory the machine had free.
        let mut bytes = 0usize;
        let mut count = 0;
        for &pi in &fitted.order {
            let size = fitted.block_bytes(pi);
            if bytes + size > budget_bytes {
                break;
            }
            bytes += size;
            count += 1;
        }
        let positions: Vec<usize> = (0..count).collect();
        let stored = fitted.blocks(&positions);
        // What is left goes to disk if there is a disk for it and the cap
        // allows, written once in visiting order and read back in the same
        // order: exact 64-bit values, so every sum is unchanged. A write that
        // fails — a full disk — leaves the table as if there were no disk, and
        // says so.
        let remaining = fitted.order.len() - count;
        let mut spilled = None;
        if let (Some(to), true) = (spill, remaining > 0) {
            let need: u64 = (count..fitted.order.len()).map(|k| (fitted.entries_of(fitted.order[k]).len() * na * 8) as u64).sum();
            if need <= to.cap_bytes {
                match fitted.write_spill(to, count) {
                    Ok(sp) => spilled = Some(sp),
                    Err(e) => eprintln!("could not spill a {:.1} GB table to {}: {e}; rebuilding it instead", need as f64 / 1e9, to.dir.display()),
                }
            } else {
                eprintln!("a {:.1} GB table is over the {:.1} GB spill cap; rebuilding it instead", need as f64 / 1e9, to.cap_bytes as f64 / 1e9);
            }
        }
        let t = std::sync::Arc::get_mut(&mut fitted.t).expect("the table is not yet shared");
        *t.stored.get_mut().expect("the stored blocks") = stored;
        *t.spill.get_mut().expect("the spill") = spilled;
        fitted
    }

    /// The pairs of functions `(m, n)`, `m >= n`, that shell pair `pi` holds,
    /// in the order its block stores them.
    fn entries_of(&self, pi: usize) -> Vec<(usize, usize)> {
        let (a, b) = self.pairs[pi];
        let (sa, sb) = (&self.basis.shells[a], &self.basis.shells[b]);
        let mut out = Vec::new();
        for i in 0..sa.size() {
            for j in 0..sb.size() {
                let (m, nn) = (self.basis.offsets[a] + i, self.basis.offsets[b] + j);
                if m >= nn {
                    out.push((m, nn));
                }
            }
        }
        out
    }

    /// Bytes the block of shell pair `pi` holds in memory.
    fn block_bytes(&self, pi: usize) -> usize {
        self.entries_of(pi).len() * (self.aux.size * 8 + 48)
    }

    /// Slices of the visiting order from position `from`, each as many blocks
    /// as fit in `slice_bytes` (always at least one).
    fn slices_from(&self, from: usize) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        let mut pos = from;
        while pos < self.order.len() {
            let mut end = pos;
            let mut bytes = 0;
            while end < self.order.len() && (end == pos || bytes + self.block_bytes(self.order[end]) <= self.slice_bytes) {
                bytes += self.block_bytes(self.order[end]);
                end += 1;
            }
            out.push((pos, end));
            pos = end;
        }
        out
    }

    /// Write the blocks from position `from` on, built a slice at a time, to
    /// a file of their own.
    fn write_spill(&self, to: &SpillTo, from: usize) -> std::io::Result<Spill> {
        use std::io::Write;
        static COUNTER: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        std::fs::create_dir_all(&to.dir)?;
        let path = to.dir.join(format!("phys-fit-{}-{}.bin", std::process::id(), COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed)));
        let sp = Spill { path };
        let mut out = std::io::BufWriter::with_capacity(1 << 25, std::fs::File::create(&sp.path)?);
        for (pos, end) in self.slices_from(from) {
            let positions: Vec<usize> = (pos..end).collect();
            for block in self.blocks(&positions) {
                for (_, _, vals) in &block {
                    for v in vals {
                        out.write_all(&v.to_le_bytes())?;
                    }
                }
            }
        }
        out.flush()?;
        Ok(sp)
    }

    /// The blocks at the given positions of the visiting order, built across
    /// threads and returned in the order asked for.
    fn blocks(&self, positions: &[usize]) -> Vec<Vec<(usize, usize, Vec<f64>)>> {
        let na = self.aux.size;
        let shells = &self.basis.shells;
        let job = |indices: &mut dyn Iterator<Item = usize>| {
            let mut out: Vec<(usize, Vec<(usize, usize, Vec<f64>)>)> = Vec::new();
            // One worker's working space, kept across its calls: allocating
            // it per call made the threads queue on the allocator.
            let mut scratch = super::integrals::ThreeScratch::new();
            let mut block = Vec::new();
            for k in indices {
                let (a, b) = self.pairs[self.order[positions[k]]];
                let (sa, sb) = (&shells[a], &shells[b]);
                let bra = super::integrals::pairs(sa, sb, 0);
                let mut vals = vec![vec![0.0; na]; sa.size() * sb.size()];
                for (ip, p) in self.aux.shells.iter().enumerate() {
                    super::integrals::eri_three_into(&bra, &self.kets[ip], sa.l, sb.l, p.l, &mut scratch, &mut block);
                    for i in 0..sa.size() {
                        for j in 0..sb.size() {
                            for kk in 0..p.size() {
                                vals[i * sb.size() + j][self.aux.offsets[ip] + kk] = block[(i * sb.size() + j) * p.size() + kk];
                            }
                        }
                    }
                }
                let mut entries = Vec::new();
                for i in 0..sa.size() {
                    for j in 0..sb.size() {
                        let (m, nn) = (self.basis.offsets[a] + i, self.basis.offsets[b] + j);
                        if m >= nn {
                            entries.push((m, nn, std::mem::take(&mut vals[i * sb.size() + j])));
                        }
                    }
                }
                out.push((k, entries));
            }
            out
        };
        let mut result: Vec<Vec<(usize, usize, Vec<f64>)>> = vec![Vec::new(); positions.len()];
        for part in parallel_interleaved(positions.len(), &job) {
            for (k, entries) in part {
                result[k] = entries;
            }
        }
        result
    }

    /// Every `(m, n, (mn|P))` of the table, in the visiting order: the stored
    /// blocks, then those on disk read back a slice at a time, then any
    /// remainder built a slice at a time — each slice across threads into a
    /// bounded working space, then handed over in order.
    fn visit(&self, f: &mut dyn FnMut(usize, usize, &[f64])) {
        use std::io::Read;
        let stored = self.stored.lock().expect("the stored blocks");
        let spill = self.spill.lock().expect("the spill");
        for block in stored.iter() {
            for (m, nn, vals) in block {
                f(*m, *nn, vals);
            }
        }
        let mut pos = stored.len();
        if let Some(sp) = spill.as_ref() {
            let na = self.aux.size;
            let mut file = std::io::BufReader::with_capacity(1 << 26, std::fs::File::open(&sp.path).unwrap_or_else(|e| panic!("the spilled table {} cannot be read: {e}", sp.path.display())));
            let mut bytes = Vec::new();
            for (start, end) in self.slices_from(pos) {
                let entries: Vec<(usize, usize)> = (start..end).flat_map(|k| self.entries_of(self.order[k])).collect();
                bytes.resize(entries.len() * na * 8, 0);
                file.read_exact(&mut bytes).unwrap_or_else(|e| panic!("the spilled table {} is short: {e}", sp.path.display()));
                let vals: Vec<f64> = bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().expect("eight bytes"))).collect();
                for (k, (m, nn)) in entries.iter().enumerate() {
                    f(*m, *nn, &vals[k * na..(k + 1) * na]);
                }
                pos = end;
            }
        }
        for (start, end) in self.slices_from(pos) {
            let positions: Vec<usize> = (start..end).collect();
            for block in self.blocks(&positions) {
                for (m, nn, vals) in &block {
                    f(*m, *nn, vals);
                }
            }
        }
    }

    /// Build what is not stored in slices of at most `bytes` — for checking
    /// that slicing changes nothing.
    pub fn set_slice_bytes(&mut self, bytes: usize) {
        self.slice_bytes = bytes;
    }

    /// How much of the table is stored in memory, as a fraction of its blocks.
    pub fn stored_fraction(&self) -> f64 {
        self.stored.lock().expect("the stored blocks").len() as f64 / self.order.len().max(1) as f64
    }

    /// Let go of the stored blocks and the spill file: for an engine that has
    /// made the whitened integrals its own (`hf::FockEngine::load`), after
    /// which nothing visits the raw table again and it would only hold
    /// memory and disk the whitened copy needs. A later visit rebuilds the
    /// blocks it no longer has, in the same order and to the same bits.
    pub fn release_raw(&self) {
        self.stored.lock().expect("the stored blocks").clear();
        self.stored.lock().expect("the stored blocks").shrink_to_fit();
        *self.spill.lock().expect("the spill") = None;
    }

    /// Whether the rest of the table is on disk.
    pub fn is_spilled(&self) -> bool {
        self.spill.lock().expect("the spill").is_some()
    }

    /// Auxiliary directions the metric's cutoff dropped.
    pub fn dropped(&self) -> usize {
        self.dropped
    }

    /// The fit's coefficients `c = V^-1 d` for density `d`.
    pub fn coefficients(&self, d: &Matrix) -> Vec<f64> {
        let na = self.metric.n;
        let mut dp = vec![0.0; na];
        self.visit(&mut |m, nn, vals| {
            let w = if m == nn { d.get(m, m) } else { d.get(m, nn) + d.get(nn, m) };
            if w == 0.0 {
                return;
            }
            for (x, v) in dp.iter_mut().zip(vals) {
                *x += w * v;
            }
        });
        let b: Vec<f64> = self.kept.iter().map(|&i| dp[i]).collect();
        let ck = super::linalg::cholesky_solve(&self.factor, self.kept.len(), &b);
        let mut c = vec![0.0; na];
        for (&i, x) in self.kept.iter().zip(ck) {
            c[i] = x;
        }
        c
    }

    /// The Coulomb matrix and the fitted Coulomb energy together.
    ///
    /// The energy is Dunlap's *robust* form, `b.c - 1/2 c.V.c` with
    /// `b = (mn|P) D`, rather than `1/2 b.c`: the two agree when `c` solves
    /// `V c = b` exactly, but the robust one is stationary in `c`, so an error
    /// in the coefficients enters only at second order and weighted by `V`.
    /// That matters because `V` is nearly singular — the coefficients along its
    /// smallest kept eigenvalues carry round-off amplified by `1/lambda`.
    /// Measured on a water molecule at a fixed density along a 2.4e-2 bohr
    /// path, `1/2 b.c` scattered by 2.2e-7 Ha about a smooth curve and the
    /// robust form by 1.1e-12, at the same distance from exact Coulomb; and
    /// the robust form no longer depends on where the metric is cut. The
    /// analytic gradient, `c.d(mn|P) D - 1/2 c.dV c`, was always the derivative
    /// of the robust form, and the Coulomb matrix is the same for both, since
    /// the extra term is stationary.
    pub fn coulomb_and_energy(&self, d: &Matrix) -> (Matrix, f64) {
        let c = self.coefficients(d);
        let j = self.coulomb_from(&c);
        let na = self.metric.n;
        let mut cvc = 0.0;
        for i in 0..na {
            let row = &self.metric.a[i * na..i * na + na];
            cvc += c[i] * row.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>();
        }
        let e = j.dot(d) - 0.5 * cvc;
        (j, e)
    }

    /// The fitted Coulomb energy for density `d`, in the robust form.
    pub fn energy(&self, d: &Matrix) -> f64 {
        self.coulomb_and_energy(d).1
    }

    pub fn coulomb(&self, d: &Matrix) -> Matrix {
        self.coulomb_from(&self.coefficients(d))
    }

    /// The three-centre integrals taken over `count` orbitals and fitted, in the
    /// form every correlated method wants them:
    /// `B[i][m][k] = sum_P L^-1[k][P] sum_n (mn|P) C[n][first + i]`, with
    /// `V = L L^T` the Cholesky factor of the Coulomb metric over the auxiliary
    /// directions it kept. Then `(mn|ls)` is, to the fit, `sum_k B[mn][k] B[ls][k]`:
    /// the same fit the Coulomb matrix uses, so a Fock matrix built from it and
    /// one built from [`Fitted::coulomb`] agree on what an integral is.
    ///
    /// `c` holds the orbitals as `c[ao * stride + orbital]`, as the solver
    /// returns them. The result is `count` blocks of `n x nk` (`n` functions, `nk`
    /// kept directions), and `nk`. One pass over the table, whether it is in
    /// memory, on disk or built as it is read.
    pub fn whitened_half(&self, c: &[f64], stride: usize, first: usize, count: usize) -> (Vec<f64>, usize) {
        let n = self.n;
        let na = self.metric.n;
        let nk = self.kept.len();
        let threads = super::linalg::workers().min(count.max(1));
        // X[i][m][P], gathered a batch of table entries at a time, each thread
        // owning a block of orbitals so that nothing is written twice.
        let clock = std::time::Instant::now();
        let mut x = vec![0.0f64; count * n * na];
        let per_thread = count.div_ceil(threads);
        // Entries gathered before the threads are started: enough that starting
        // them is a small part of the work (a pass over the table is hundreds of
        // thousands of entries, and with other jobs on the machine every start
        // waits for a time slice), as much as a quarter of a gigabyte holds.
        let batch_len = ((1usize << 28) / (na * 8)).clamp(128, 8192);
        let mut batch: Vec<(usize, usize, Vec<f64>)> = Vec::with_capacity(batch_len);
        let flush = |x: &mut Vec<f64>, batch: &mut Vec<(usize, usize, Vec<f64>)>| {
            if batch.is_empty() {
                return;
            }
            let batch_ref: &Vec<(usize, usize, Vec<f64>)> = batch;
            std::thread::scope(|sc| {
                for (t, block) in x.chunks_mut(per_thread * n * na).enumerate() {
                    sc.spawn(move || {
                        for (k, xi) in block.chunks_mut(n * na).enumerate() {
                            let i = t * per_thread + k;
                            for (m, nn, vals) in batch_ref.iter() {
                                let cn = c[nn * stride + first + i];
                                if cn != 0.0 {
                                    for (o, v) in xi[m * na..(m + 1) * na].iter_mut().zip(vals) {
                                        *o += cn * v;
                                    }
                                }
                                if m != nn {
                                    let cm = c[m * stride + first + i];
                                    if cm != 0.0 {
                                        for (o, v) in xi[nn * na..(nn + 1) * na].iter_mut().zip(vals) {
                                            *o += cm * v;
                                        }
                                    }
                                }
                            }
                        }
                    });
                }
            });
            batch.clear();
        };
        self.visit(&mut |m, nn, vals| {
            batch.push((m, nn, vals.to_vec()));
            if batch.len() == batch_len {
                flush(&mut x, &mut batch);
            }
        });
        flush(&mut x, &mut batch);
        let t_gather = clock.elapsed().as_secs_f64();
        // Whiten: forward-substitute every row against L over the kept directions.
        let mut y = vec![0.0f64; count * n * nk];
        let rows = count * n;
        let per_row_thread = rows.div_ceil(super::linalg::workers());
        let (x_ref, kept, factor) = (&x, &self.kept, &self.factor);
        std::thread::scope(|sc| {
            for (t, block) in y.chunks_mut(per_row_thread * nk).enumerate() {
                sc.spawn(move || {
                    let mut rhs = vec![0.0f64; nk];
                    for (k, out) in block.chunks_mut(nk).enumerate() {
                        let r = t * per_row_thread + k;
                        let src = &x_ref[r * na..(r + 1) * na];
                        for (q, &i) in kept.iter().enumerate() {
                            rhs[q] = src[i];
                        }
                        for i in 0..nk {
                            let row = &factor[i * nk..i * nk + i];
                            let sum: f64 = row.iter().zip(out.iter()).map(|(a, b)| a * b).sum();
                            out[i] = (rhs[i] - sum) / factor[i * nk + i];
                        }
                    }
                });
            }
        });
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  whitened_half: {t_gather:.2} s gathering from the table, {:.2} s whitening ({count} orbitals, {n} functions, {nk} directions)", clock.elapsed().as_secs_f64() - t_gather);
        }
        (y, nk)
    }

    /// Identity of the table this fit shares (the allocation), for a cache that
    /// holds something made from it.
    pub fn table_key(&self) -> usize {
        std::sync::Arc::as_ptr(&self.t) as usize
    }

    /// Functions in the basis, and the auxiliary directions the fit kept.
    pub fn dimensions(&self) -> (usize, usize) {
        (self.n, self.kept.len())
    }

    /// Every entry `(m, n)`, `m >= n`, of the table once, in the order it is
    /// stored, with the fitted integral already whitened:
    /// `B[mn][k] = sum_P L^-1[k][P] (mn|P)`, so that `(mn|ls)` is, to the fit,
    /// `sum_k B[mn][k] B[ls][k]`. The whitening is the same forward
    /// substitution [`Fitted::whitened_half`] does, done once per entry and
    /// across threads a batch at a time, for an engine that keeps the whole
    /// of `B` resident and needs no table pass after this one.
    pub fn visit_whitened(&self, f: &mut dyn FnMut(usize, usize, &[f64])) {
        let na = self.metric.n;
        let nk = self.kept.len();
        let batch_len = ((1usize << 26) / (nk * 8)).clamp(16, 4096);
        let threads = super::linalg::workers();
        let mut pending: Vec<(usize, usize, Vec<f64>)> = Vec::with_capacity(batch_len);
        let (kept, factor) = (&self.kept, &self.factor);
        let flush = |pending: &mut Vec<(usize, usize, Vec<f64>)>, f: &mut dyn FnMut(usize, usize, &[f64])| {
            if pending.is_empty() {
                return;
            }
            let mut out = vec![0.0f64; pending.len() * nk];
            let per = pending.len().div_ceil(threads);
            let src = &*pending;
            std::thread::scope(|sc| {
                for (t, block) in out.chunks_mut(per * nk).enumerate() {
                    sc.spawn(move || {
                        let mut rhs = vec![0.0f64; nk];
                        for (j, row) in block.chunks_mut(nk).enumerate() {
                            let v = &src[t * per + j].2;
                            for (q, &i) in kept.iter().enumerate() {
                                rhs[q] = v[i];
                            }
                            for i in 0..nk {
                                let lrow = &factor[i * nk..i * nk + i];
                                let sum: f64 = lrow.iter().zip(row.iter()).map(|(a, b)| a * b).sum();
                                row[i] = (rhs[i] - sum) / factor[i * nk + i];
                            }
                        }
                    });
                }
            });
            for (j, (m, nn, _)) in pending.iter().enumerate() {
                f(*m, *nn, &out[j * nk..(j + 1) * nk]);
            }
            pending.clear();
        };
        let _ = na;
        self.visit(&mut |m, nn, vals| {
            pending.push((m, nn, vals.to_vec()));
            if pending.len() == batch_len {
                flush(&mut pending, f);
            }
        });
        flush(&mut pending, f);
    }

    fn coulomb_from(&self, c: &[f64]) -> Matrix {
        let n = self.n;
        let mut j = Matrix::zeros(n);
        self.visit(&mut |m, nn, vals| {
            let x: f64 = vals.iter().zip(c).map(|(a, b)| a * b).sum();
            j.set(m, nn, x);
            j.set(nn, m, x);
        });
        j
    }
}

/// The working space one slice of a table not stored may take while it is
/// built again: a quarter of a gigabyte.
const SLICE_BYTES: usize = 1 << 28;

/// How many workers [`parallel_interleaved`] uses for `len` items — what the
/// order a table is laid out in depends on.
fn worker_count(len: usize) -> usize {
    #[cfg(not(target_arch = "wasm32"))]
    let workers = super::linalg::workers().min(len.max(1));
    #[cfg(target_arch = "wasm32")]
    let workers = {
        let _ = len;
        1
    };
    workers.max(1)
}

/// How much of the three-centre table may stay in memory, given the memory
/// free (`None` where the system does not say: no limit) and the setting of
/// Below this a shell pair's product is left out of the three-centre table
/// altogether: 1e-14 unless `PHYS_PAIR_CUTOFF` names another (E8f measures how
/// far it can be raised before a pair's interaction energy moves).
pub fn pair_cutoff() -> f64 {
    static CUT: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *CUT.get_or_init(|| std::env::var("PHYS_PAIR_CUTOFF").ok().and_then(|v| v.parse::<f64>().ok()).filter(|v| *v > 0.0 && *v < 1.0).unwrap_or(1e-14))
}

/// `PHYS_TABLE_RAM_FRACTION`: half of what is free unless that names a
/// fraction from 0.05 to 0.9. The rest of the table goes to the spill disk or
/// is rebuilt when visited; every one of those is the same bits, so this moves
/// speed and nothing else. The table is not the only thing a solve holds (the
/// grid's basis values, the densities, the non-local kernel), and a fraction
/// near the top leaves them little: raise it only on a machine that has the
/// room, which for the six-molecule cluster is one with about 48 GB free.
pub fn table_budget(free: Option<u64>, setting: Option<&str>) -> usize {
    let fraction = match setting {
        None => 0.5,
        Some(s) => match s.trim().parse::<f64>() {
            Ok(f) if (0.05..=0.9).contains(&f) => f,
            _ => {
                eprintln!("PHYS_TABLE_RAM_FRACTION={s:?} is not a fraction from 0.05 to 0.9; using 0.5");
                0.5
            }
        },
    };
    match free {
        None => usize::MAX,
        Some(b) if fraction == 0.5 => (b / 2) as usize,
        Some(b) => (b as f64 * fraction) as usize,
    }
}

/// Physical memory free now, in bytes, where the system says: Windows'
/// `GlobalMemoryStatusEx`, Linux's `/proc/meminfo`; `None` elsewhere.
pub fn free_physical_memory() -> Option<u64> {
    memory().map(|m| m[1])
}

/// How much memory the machine has, bytes, whoever holds it; `None` where [`free_physical_memory`] is.
pub fn physical_memory() -> Option<u64> {
    memory().map(|m| m[0])
}

/// All of it and what is free.
fn memory() -> Option<[u64; 2]> {
    #[cfg(windows)]
    {
        #[repr(C)]
        struct MemoryStatusEx {
            length: u32,
            memory_load: u32,
            total_phys: u64,
            avail_phys: u64,
            total_page_file: u64,
            avail_page_file: u64,
            total_virtual: u64,
            avail_virtual: u64,
            avail_extended_virtual: u64,
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn GlobalMemoryStatusEx(buffer: *mut MemoryStatusEx) -> i32;
        }
        let mut status = MemoryStatusEx { length: std::mem::size_of::<MemoryStatusEx>() as u32, memory_load: 0, total_phys: 0, avail_phys: 0, total_page_file: 0, avail_page_file: 0, total_virtual: 0, avail_virtual: 0, avail_extended_virtual: 0 };
        // SAFETY: the struct is laid out as MEMORYSTATUSEX and its length set,
        // which is all the call requires.
        let ok = unsafe { GlobalMemoryStatusEx(&mut status) };
        if ok != 0 {
            return Some([status.total_phys, status.avail_phys]);
        }
        None
    }
    #[cfg(target_os = "linux")]
    {
        let text = std::fs::read_to_string("/proc/meminfo").ok()?;
        let of = |what: &str| Some(text.lines().find_map(|l| l.strip_prefix(what))?.split_whitespace().next()?.parse::<u64>().ok()? * 1024);
        Some([of("MemTotal:")?, of("MemAvailable:")?])
    }
    #[cfg(not(any(windows, target_os = "linux")))]
    {
        None
    }
}

/// A commutator `FDS - SDF` smaller than this is a converged density.
pub const COMMUTATOR_CONVERGED: f64 = 1e-7;

/// The pivoted factorisation of the fitting metric stops when the largest
/// diagonal left falls below this fraction of the largest there was. See
/// [`Fitted::new`]. Measured on water (937 auxiliary functions), the energy
/// at 1e-9 / 1e-11 / 1e-13 / nothing dropped: -76.387918596 / ...537 / ...535
/// / ...535 with 126 / 50 / 17 / 0 dropped — a fit in the Coulomb metric can
/// only rise towards the exact energy as functions are added, and 1e-11 is
/// 2e-9 from where it stops rising while still leaving out the fifty most
/// dependent.
pub const METRIC_CUTOFF: f64 = 1e-11;

enum Coulomb {
    Exact(Repulsion),
    Fitted(Fitted),
}

impl Coulomb {
    /// The Coulomb matrix and the Coulomb energy.
    fn build(&self, d: &Matrix) -> (Matrix, f64) {
        match self {
            Coulomb::Exact(r) => {
                let j = r.coulomb(d);
                let e = 0.5 * j.dot(d);
                (j, e)
            }
            Coulomb::Fitted(f) => f.coulomb_and_energy(d),
        }
    }
}

/// Occupation numbers for `count` electrons over ascending `levels`, shared
/// equally inside a degenerate group that is not completely filled.
pub fn occupy(levels: &[f64], count: f64) -> Vec<f64> {
    let mut occ = vec![0.0; levels.len()];
    let mut left = count;
    let mut i = 0;
    while i < levels.len() && left > 1e-12 {
        let tol = 1e-5 * levels[i].abs().max(1.0);
        let mut j = i + 1;
        while j < levels.len() && (levels[j] - levels[i]).abs() < tol {
            j += 1;
        }
        let group = (j - i) as f64;
        let each = (left / group).min(1.0);
        for o in &mut occ[i..j] {
            *o = each;
        }
        left -= each * group;
        i = j;
    }
    occ
}

fn weighted(c: &[f64], m: usize, n: usize, occ: &[f64], levels: &[f64]) -> Matrix {
    let w: Vec<f64> = occ.iter().zip(levels).map(|(o, e)| o * e).collect();
    density(c, m, n, &w)
}

fn density(c: &[f64], m: usize, n: usize, occ: &[f64]) -> Matrix {
    let mut d = Matrix::zeros(n);
    for (k, &o) in occ.iter().enumerate() {
        if o == 0.0 {
            continue;
        }
        for i in 0..n {
            let ci = c[i * m + k] * o;
            if ci == 0.0 {
                continue;
            }
            for j in 0..n {
                d.a[i * n + j] += ci * c[j * m + k];
            }
        }
    }
    d
}

impl Problem {
    /// This problem in its basis without primitives below exponent `cut`
    /// (`Basis::without_below`), the starting guess carried over: each kept
    /// function's rows and columns move to its new place, and a dropped
    /// shell's go. The free-atom guess sits on the contracted shells, which a
    /// cut renormalises but never drops, so it survives whole; the electron
    /// count it holds is unchanged, each function being normalised. For
    /// measuring a cut basis (`runs/e8f/hogg/basis-cut.md`); nothing in the
    /// engine calls it.
    pub fn without_primitives_below(&mut self, cut: f64) {
        let old = &self.basis;
        let new = old.without_below(cut);
        // New index of each old function, by shell: a shell is kept or dropped whole.
        let mut map = vec![None; old.size];
        let mut next = 0usize;
        for (is, sh) in old.shells.iter().enumerate() {
            if sh.exponents.iter().any(|a| *a >= cut) {
                for k in 0..sh.size() {
                    map[old.offsets[is] + k] = Some(next + k);
                }
                next += sh.size();
            }
        }
        assert_eq!(next, new.size, "the map covers the cut basis");
        self.guess = self.guess.take().map(|(a, b)| {
            let carry = |m: &Matrix| {
                let mut out = Matrix::zeros(new.size);
                for i in 0..old.size {
                    for j in 0..old.size {
                        if let (Some(x), Some(y)) = (map[i], map[j]) {
                            out.a[x * new.size + y] = m.a[i * old.size + j];
                        }
                    }
                }
                out
            };
            (carry(&a), carry(&b))
        });
        self.basis = new;
    }
}

/// Shells by their numbers, held short: a box's batches name thousands of images each, and those lists were most of what
/// a grid of 64 waters held.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Names(Box<[u32]>);

impl Names {
    pub fn all(&self) -> Vec<usize> {
        self.0.iter().map(|s| *s as usize).collect()
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// Points grouped by where they are, and the basis functions that matter there.
#[derive(Clone)]
pub struct Batches {
    /// `(points, weights, functions that are not negligible over them, and
    /// the shells those functions belong to)`.
    pub batches: Vec<(Vec<[f64; 3]>, Vec<f64>, Vec<usize>, Names)>,
    /// For each batch, its points' indices in the grid it was built from.
    pub(crate) indices: Vec<Vec<usize>>,
    /// `Some` for a periodic box's batches (`linear::periodic::box_batches`):
    /// for each batch and each of its shells, the slot in the batch's
    /// functions its first component adds into. A box's shells are images,
    /// and at the Gamma point a cell function is the sum of itself and its
    /// images, so each batch's functions are the distinct cell functions its
    /// images stand for and the evaluation adds the images into them.
    pub(crate) folds: Option<Vec<Vec<u32>>>,
}

thread_local! {
    /// The images' own values before they are folded, reused between calls.
    static UNFOLDED: std::cell::RefCell<(Vec<f64>, Vec<f64>, Vec<f64>)> = const { std::cell::RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
}

/// Below this a function's (or its gradient's) magnitude is taken as zero.
pub(crate) const NEGLIGIBLE: f64 = 1e-12;

/// The largest `|r^l exp(-a r^2)|`, times `(1 + 2 a r)` for the gradient, can be
/// anywhere at distance `>= d` from its centre.
pub(crate) fn shell_bound(l: usize, a: f64, coef: f64, d: f64) -> f64 {
    let peak = if l == 0 { 0.0 } else { (l as f64 / (2.0 * a)).sqrt() };
    let r = d.max(peak);
    coef.abs() * r.powi(l as i32) * (-a * r * r).exp() * (1.0 + 2.0 * a * r + l as f64 / r.max(1e-12))
}

impl Batches {
    /// Batch `bi` and its points a few at a time. The batches are large for the
    /// matrices' sake ([`Batches::most_points`]); what works by the point is better
    /// off with arrays that stay in the cache.
    pub(super) fn pieces(&self, bi: usize) -> impl Iterator<Item = (usize, std::ops::Range<usize>)> {
        let n = self.batches[bi].0.len();
        (0..n).step_by(Self::MAX_POINTS).map(move |from| (bi, from..(from + Self::MAX_POINTS).min(n)))
    }

    /// Batch `bi`'s points, by their place in the grid.
    pub fn points_of(&self, bi: usize) -> &[usize] {
        &self.indices[bi]
    }

    /// Where each of batch `bi`'s shells puts its first component among the
    /// batch's functions; `None` where they follow one another.
    pub fn slots_of(&self, bi: usize) -> Option<&[u32]> {
        self.folds.as_ref().map(|f| &f[bi][..])
    }

    /// Most points in one batch.
    const MAX_POINTS: usize = 128;

    /// Most points in one batch for a matrix of `n` functions. A batch's block
    /// has as many numbers as its functions squared, whatever its points; for a
    /// large matrix, adding it on took longer than making it (27 waters, 3,699
    /// functions: 38% of the matrix builds against 46% in the products), so the
    /// batches are larger there. At 1,096 functions their size made no
    /// difference from 256 to 1,024.
    pub fn most_points(n: usize) -> usize {
        if n < 2000 { Self::MAX_POINTS } else { 4 * Self::MAX_POINTS }
    }

    /// Points split by recursive bisection — each group halved at its median
    /// along its widest extent until it holds at most `MAX_POINTS` — and each
    /// batch given the shells that are not negligible anywhere in its box.
    ///
    /// Bisection rather than a fixed lattice of boxes: water's 72,986 points
    /// in 1.5-bohr boxes made 17,136 batches of 4.3 points on average, since
    /// a radial grid thins out away from its nucleus, and gathering and
    /// scattering a batch's 174 x 174 slice of the density for four points
    /// cost far more than the arithmetic on them.
    pub fn new(basis: &Basis, grid: &Grid) -> Batches {
        Batches::of_at_most(Self::MAX_POINTS, basis, grid)
    }

    /// [`Batches::new`] with at most `points` to a batch.
    pub fn of_at_most(points: usize, basis: &Basis, grid: &Grid) -> Batches {
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut stack: Vec<Vec<usize>> = vec![(0..grid.points.len()).collect()];
        while let Some(mut idx) = stack.pop() {
            if idx.len() <= points {
                if !idx.is_empty() {
                    groups.push(idx);
                }
                continue;
            }
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &i in &idx {
                for d in 0..3 {
                    lo[d] = lo[d].min(grid.points[i][d]);
                    hi[d] = hi[d].max(grid.points[i][d]);
                }
            }
            let axis = (0..3).max_by(|&a, &b| (hi[a] - lo[a]).total_cmp(&(hi[b] - lo[b]))).unwrap_or(0);
            idx.sort_by(|&a, &b| grid.points[a][axis].total_cmp(&grid.points[b][axis]).then(a.cmp(&b)));
            let upper = idx.split_off(idx.len() / 2);
            stack.push(upper);
            stack.push(idx);
        }
        // How far each shell counts: where its bound falls to `NEGLIGIBLE`,
        // which it does once, going out.
        let reach: Vec<f64> = basis.shells.iter().map(|sh| {
            let bound = |d: f64| sh.exponents.iter().zip(&sh.coefficients).map(|(a, c)| shell_bound(sh.l, *a, *c, d)).sum::<f64>();
            let mut out = 1.0;
            while bound(out) > NEGLIGIBLE {
                out *= 2.0;
            }
            let mut within = 0.0;
            if bound(within) <= NEGLIGIBLE {
                return -1.0;
            }
            while out - within > 1e-12 * out {
                let mid = 0.5 * (within + out);
                if bound(mid) > NEGLIGIBLE { within = mid } else { out = mid }
            }
            within
        }).collect();
        let done = parallel_interleaved(groups.len(), &|it: &mut dyn Iterator<Item = usize>| {
            it.map(|g| {
                let group = &groups[g];
                let pts: Vec<[f64; 3]> = group.iter().map(|&i| grid.points[i]).collect();
                let ws: Vec<f64> = group.iter().map(|&i| grid.weights[i]).collect();
                // Bounding box of the batch.
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for p in &pts {
                    for d in 0..3 {
                        lo[d] = lo[d].min(p[d]);
                        hi[d] = hi[d].max(p[d]);
                    }
                }
                let mut funcs = Vec::new();
                let mut shell_list = Vec::new();
                for (is, sh) in basis.shells.iter().enumerate() {
                    let mut d2 = 0.0;
                    for d in 0..3 {
                        let x = sh.centre[d];
                        let gap = if x < lo[d] { lo[d] - x } else if x > hi[d] { x - hi[d] } else { 0.0 };
                        d2 += gap * gap;
                    }
                    if d2.sqrt() <= reach[is] {
                        shell_list.push(is as u32);
                        for k in 0..sh.size() {
                            funcs.push(basis.offsets[is] + k);
                        }
                    }
                }
                funcs.shrink_to_fit();
                (g, (pts, ws, funcs, Names(shell_list.into())))
            }).collect::<Vec<_>>()
        });
        let mut done: Vec<_> = done.into_iter().flatten().collect();
        done.sort_by_key(|x| x.0);
        let batches = done.into_iter().map(|x| x.1).collect();
        let indices = groups;
        Batches { batches, indices, folds: None }
    }

    /// The values of batch `bi`'s functions at all its points, by point
    /// (`phi[p * k + f]`), and their derivatives if `grad` (`values::by_point`).
    /// A box's images are added into the cell functions they stand for.
    pub fn by_point(&self, basis: &Basis, bi: usize, grad: bool) -> (Vec<f64>, [Vec<f64>; 3]) {
        let (pts, _, funcs, shells) = &self.batches[bi];
        let shells = &shells.all();
        super::values::by_point(basis, shells, self.folds.as_ref().map(|f| &f[bi][..]), funcs.len(), pts, grad)
    }

    /// The same values by function: `phi[f * np + p]`.
    pub fn by_function(&self, basis: &Basis, bi: usize) -> Vec<f64> {
        let (pts, _, funcs, shells) = &self.batches[bi];
        let shells = &shells.all();
        let mut phi = vec![0.0; funcs.len() * pts.len()];
        super::values::over_points(basis, shells, self.folds.as_ref().map(|f| &f[bi][..]), pts, &mut phi, None);
        phi
    }

    /// The values, gradients and second derivatives of batch `bi`'s functions
    /// at one point (`values::at_shells_hessian`), images folded as above.
    pub fn values_hessian(&self, basis: &Basis, bi: usize, p: [f64; 3], val: &mut [f64], grad: &mut [f64], hess: &mut [f64]) {
        let shells = &self.batches[bi].3.all();
        let folds = match &self.folds {
            None => return super::values::at_shells_hessian(basis, shells, p, val, grad, hess),
            Some(f) => &f[bi],
        };
        UNFOLDED.with(|cell| {
            let (v, g, h) = &mut *cell.borrow_mut();
            let m: usize = shells.iter().map(|&s| basis.shells[s].size()).sum();
            v.resize(m, 0.0);
            g.resize(3 * m, 0.0);
            h.resize(6 * m, 0.0);
            super::values::at_shells_hessian(basis, shells, p, v, g, h);
            val.iter_mut().for_each(|x| *x = 0.0);
            grad.iter_mut().for_each(|x| *x = 0.0);
            hess.iter_mut().for_each(|x| *x = 0.0);
            let mut o = 0;
            for (&s, &slot) in shells.iter().zip(folds) {
                let slot = slot as usize;
                for c in 0..basis.shells[s].size() {
                    val[slot + c] += v[o + c];
                    for e in 0..3 {
                        grad[3 * (slot + c) + e] += g[3 * (o + c) + e];
                    }
                    for e in 0..6 {
                        hess[6 * (slot + c) + e] += h[6 * (o + c) + e];
                    }
                }
                o += basis.shells[s].size();
            }
        });
    }

    /// Mean number of functions a point sees, against the basis size.
    pub fn mean_functions(&self) -> f64 {
        let (mut n, mut w) = (0.0, 0.0);
        for (p, _, f, _) in &self.batches {
            n += (p.len() * f.len()) as f64;
            w += p.len() as f64;
        }
        n / w.max(1.0)
    }
}

/// One batch's contribution: exchange-correlation energy, and the two
/// potential matrices restricted to the batch's functions.
///
/// Organised as dense products over the whole batch — basis values `Phi`
/// (`points x k`), `X = Phi D`, then `V += Phi^T A + A^T Phi` — rather than
/// point by point. The arithmetic is the same; done as matrix-matrix work the
/// inner loops are contiguous and vectorise.
fn xc_batch(basis: &Basis, f: Functional, da: &Matrix, db: &Matrix, same: bool, pts: &[[f64; 3]], ws: &[f64], funcs: &[usize], shells: &[usize]) -> (f64, Vec<f64>, Vec<f64>) {
    use super::linalg::{product_nt, transpose};
    let n = basis.size;
    let k = funcs.len();
    let b = pts.len();
    let grad = f.needs_gradient();
    let spins = if same { 1 } else { 2 };
    let mut sub = [vec![0.0; k * k], vec![0.0; k * k]];
    for (s, dm) in [da, db].iter().enumerate().take(spins) {
        for (i, &fi) in funcs.iter().enumerate() {
            for (j, &fj) in funcs.iter().enumerate() {
                sub[s][i * k + j] = dm.a[fi * n + fj];
            }
        }
    }
    // Basis values and gradients over the batch.
    let (phi, [gx, gy, gz]) = super::values::by_point(basis, shells, None, k, pts, grad);
    // X = Phi D, one per spin (the density is symmetric, so its rows serve).
    let mut x = [vec![0.0; b * k], vec![0.0; b * k]];
    for s in 0..spins {
        product_nt(&phi, &sub[s], b, k, k, &mut x[s]);
    }
    let dotk = |u: &[f64], v: &[f64]| u.iter().zip(v).map(|(a, b)| a * b).sum::<f64>();
    let mut exc = 0.0;
    let mut weights = [vec![0.0; b * k], vec![0.0; b * k]];
    for p in 0..b {
        let r = p * k..p * k + k;
        let ra = dotk(&phi[r.clone()], &x[0][r.clone()]);
        let rb = if same { ra } else { dotk(&phi[r.clone()], &x[1][r.clone()]) };
        if ra + rb < 1e-14 {
            continue;
        }
        let (mut ga, mut gb) = ([0.0; 3], [0.0; 3]);
        if grad {
            for (d, g) in [&gx, &gy, &gz].iter().enumerate() {
                ga[d] = 2.0 * dotk(&g[r.clone()], &x[0][r.clone()]);
                gb[d] = if same { ga[d] } else { 2.0 * dotk(&g[r.clone()], &x[1][r.clone()]) };
            }
        }
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let (e, de) = evaluate(f, ra, rb, dot(ga, ga), dot(ga, gb), dot(gb, gb));
        let w = ws[p];
        exc += w * e;
        let wa = [2.0 * de[2] * ga[0] + de[3] * gb[0], 2.0 * de[2] * ga[1] + de[3] * gb[1], 2.0 * de[2] * ga[2] + de[3] * gb[2]];
        let wb = [2.0 * de[4] * gb[0] + de[3] * ga[0], 2.0 * de[4] * gb[1] + de[3] * ga[1], 2.0 * de[4] * gb[2] + de[3] * ga[2]];
        for (s, (vr, wv)) in [(de[0], wa), (de[1], wb)].iter().enumerate().take(spins) {
            for i in 0..k {
                let q = p * k + i;
                let mut a = 0.5 * vr * phi[q];
                if grad {
                    a += wv[0] * gx[q] + wv[1] * gy[q] + wv[2] * gz[q];
                }
                weights[s][q] = w * a;
            }
        }
    }
    // V = Phi^T A + A^T Phi, as M + M^T with M = Phi^T A.
    let mut phit = vec![0.0; k * b];
    transpose(&phi, b, k, &mut phit);
    let mut at = vec![0.0; k * b];
    let mut m = vec![0.0; k * k];
    let mut v = [vec![0.0; k * k], Vec::new()];
    for s in 0..spins {
        transpose(&weights[s], b, k, &mut at);
        product_nt(&phit, &at, k, k, b, &mut m);
        let mut out = vec![0.0; k * k];
        for i in 0..k {
            for j in 0..k {
                out[i * k + j] = m[i * k + j] + m[j * k + i];
            }
        }
        v[s] = out;
    }
    let [va, vb] = v;
    let vb = if same { va.clone() } else { vb };
    (exc, va, vb)
}


/// Exchange-correlation energy and the two spin potentials' matrices: the
/// build in `linear::xc` with nothing screened, which gives the same bits as
/// [`exchange_correlation_reference`] a third faster (see that module).
pub fn exchange_correlation(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix) -> (f64, Matrix, Matrix) {
    let (e, a, b, _) = super::linear::xc::exchange_correlation_screened(basis, batches, f, da, db, 0.0);
    (e, a, b)
}

/// The previous build of [`exchange_correlation`], kept as the reference the
/// current one is tested against to the last bit (`tests/linear.rs`).
///
/// Batched by place and screened: a point only evaluates the functions that
/// are not negligible over its batch's box (oxygen's tightest `s` function is
/// zero a hundredth of a bohr from the nucleus and used to be computed at every
/// one of a hundred thousand points). Batches are spread over threads where
/// there are threads; on wasm32 they run in turn. When the two spins' densities
/// are the same to the last bit — a closed shell, which the solve keeps exactly
/// so — one spin's work is done once and serves both.
pub fn exchange_correlation_reference(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix) -> (f64, Matrix, Matrix) {
    let n = basis.size;
    let work = &batches.batches;
    let same = da.a == db.a;
    let run = |indices: &mut dyn Iterator<Item = usize>| {
        let mut va = Matrix::zeros(n);
        let mut vb = Matrix::zeros(n);
        let mut exc = 0.0;
        for bi in indices {
            let (pts, ws, funcs, shells) = &work[bi];
            let shells = &shells.all();
            if funcs.is_empty() {
                continue;
            }
            let (e, a, b) = xc_batch(basis, f, da, db, same, pts, ws, funcs, shells);
            exc += e;
            let k = funcs.len();
            for (i, &fi) in funcs.iter().enumerate() {
                let (row_a, row_b) = (&a[i * k..i * k + k], &b[i * k..i * k + k]);
                for (j, &fj) in funcs.iter().enumerate() {
                    va.a[fi * n + fj] += row_a[j];
                    vb.a[fi * n + fj] += row_b[j];
                }
            }
        }
        (exc, va, vb)
    };
    let parts = parallel_interleaved(work.len(), &run);
    let mut va = Matrix::zeros(n);
    let mut vb = Matrix::zeros(n);
    let mut exc = 0.0;
    // Summed in a fixed order, so the result does not depend on scheduling.
    for (e, a, b) in parts {
        exc += e;
        for q in 0..n * n {
            va.a[q] += a.a[q];
            vb.a[q] += b.a[q];
        }
    }
    (exc, va, vb)
}

/// Run `job` on one share of `0..len` per worker, returning the results in
/// worker order. Each worker takes every `workers`-th item rather than a
/// contiguous block. Batches of grid points are sorted by place, so a block
/// holds the dense, expensive ones near a nucleus or the sparse cheap ones far
/// out, and contiguous blocks left three workers idle while the fourth
/// finished: 35 thread-seconds of work took 20 s on four threads. Which
/// worker takes which item depends only on the worker count, so the result is
/// the same however the threads are scheduled.
pub fn parallel_interleaved<T: Send>(len: usize, job: &(dyn Fn(&mut dyn Iterator<Item = usize>) -> T + Sync)) -> Vec<T> {
    #[cfg(not(target_arch = "wasm32"))]
    let workers = super::linalg::workers().min(len.max(1));
    #[cfg(target_arch = "wasm32")]
    let workers = 1;
    if workers <= 1 {
        return vec![job(&mut (0..len))];
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..workers).map(|w| scope.spawn(move || job(&mut (w..len).step_by(workers)))).collect();
            handles.into_iter().map(|h| h.join().expect("a worker panicked")).collect()
        })
    }
    #[cfg(target_arch = "wasm32")]
    {
        vec![job(&mut (0..len))]
    }
}

/// [`parallel_interleaved`], each worker taking the next item when it is free for one:
/// a worker whose processor is slow, or busy with something else, holds up nobody. Which
/// worker has which item is then chance, so this is only for a `job` that gives
/// something for each item, to be put together in the items' order.
pub fn parallel_in_turn<T: Send>(len: usize, job: &(dyn Fn(&mut dyn Iterator<Item = usize>) -> T + Sync)) -> Vec<T> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    parallel_interleaved(len, &|_: &mut dyn Iterator<Item = usize>| job(&mut std::iter::from_fn(|| Some(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)).filter(|i| *i < len))))
}

/// Solve.
pub fn solve(problem: &Problem, max_iterations: usize, tolerance: f64) -> Solution {
    let basis = &problem.basis;
    let n = basis.size;
    let mut timing = [0.0f64; 5];
    let clock = std::time::Instant::now();
    let (s, t, v) = one_electron(basis, &problem.nuclei);
    let mut h = t.clone();
    for k in 0..n * n {
        h.a[k] += v.a[k];
    }
    super::dressed::add_to(&mut h, problem);
    let (x, m) = orthogonaliser(&s, 1e-8);
    let smallest_overlap = super::linalg::eigh(&s).0.first().cloned().unwrap_or(0.0);
    let mut history = Vec::new();
    let eri = match &problem.auxiliary {
        None => Coulomb::Exact(Repulsion::new(basis)),
        Some(aux) => Coulomb::Fitted(Fitted::new(basis, aux, &s)),
    };
    timing[0] = clock.elapsed().as_secs_f64();
    let clock = std::time::Instant::now();
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let grid = super::grid::molecular_pruned(&atoms, problem.radial, problem.theta, problem.prune);
    let batches = Batches::new(basis, &grid);
    // The non-local term's own grid, built once like the semilocal one.
    let nonlocal = problem.nonlocal.map(|spec| {
        let g = super::grid::molecular_pruned(&atoms, spec.radial, spec.theta, false);
        let b = Batches::new(basis, &g);
        (spec, g, b)
    });
    timing[1] = clock.elapsed().as_secs_f64();
    let mut e_nn = 0.0;
    for (i, (zi, pi)) in problem.nuclei.iter().enumerate() {
        for (zj, pj) in problem.nuclei.iter().take(i) {
            let r = ((pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2)).sqrt();
            e_nn += zi * zj / r;
        }
    }
    // Start from the bare-nucleus Hamiltonian.
    let (ea0, c0) = generalised(&h, &x, m);
    let (mut da, mut db) = match &problem.guess {
        Some((a, b)) => (a.clone(), b.clone()),
        None => (density(&c0, m, n, &occupy(&ea0, problem.alpha)), density(&c0, m, n, &occupy(&ea0, problem.beta))),
    };
    let mut wa = weighted(&c0, m, n, &occupy(&ea0, problem.alpha), &ea0);
    let mut wb = weighted(&c0, m, n, &occupy(&ea0, problem.beta), &ea0);
    let mut levels_a = ea0.clone();
    let mut levels_b = ea0;
    // DIIS history: Fock pair and error vector.
    let mut hist: Vec<(Matrix, Matrix, Vec<f64>)> = Vec::new();
    let mut energy = 0.0;
    let mut last = f64::INFINITY;
    let mut converged = false;
    let mut iterations = 0;
    let mut parts = (0.0, 0.0, 0.0);
    let mut last_nonlocal = 0.0;
    for it in 0..max_iterations {
        iterations = it + 1;
        let mut dt = da.clone();
        for k in 0..n * n {
            dt.a[k] += db.a[k];
        }
        let clock = std::time::Instant::now();
        let (j, ej) = eri.build(&dt);
        timing[2] += clock.elapsed().as_secs_f64();
        let clock = std::time::Instant::now();
        let (exc, mut vxa, mut vxb) = exchange_correlation(basis, &batches, problem.functional, &da, &db);
        let mut enl = 0.0;
        if let Some((spec, g, b)) = &nonlocal {
            let dens = super::vdw::density_and_gradient_on(basis, b, &dt, g.points.len());
            let nl = super::vdw::nonlocal_of(g, &dens, spec, false).nl;
            let v = super::vdw::nonlocal_matrix(basis, b, &dens, &nl);
            for k in 0..n * n {
                vxa.a[k] += v.a[k];
                vxb.a[k] += v.a[k];
            }
            enl = nl.energy;
        }
        timing[3] += clock.elapsed().as_secs_f64();
        let clock = std::time::Instant::now();
        let mut fa = h.clone();
        let mut fb = h.clone();
        for k in 0..n * n {
            fa.a[k] += j.a[k] + vxa.a[k];
            fb.a[k] += j.a[k] + vxb.a[k];
        }
        let e1 = h.dot(&dt);
        energy = e1 + ej + exc + enl + e_nn;
        last_nonlocal = enl;
        parts = (e1, ej, exc);
        // Error FDS - SDF for each spin, together.
        let err = |f: &Matrix, d: &Matrix| {
            let fds = f.mul(d).mul(&s);
            let sdf = s.mul(d).mul(f);
            (0..n * n).map(|k| fds.a[k] - sdf.a[k]).collect::<Vec<f64>>()
        };
        let mut e = err(&fa, &da);
        e.extend(err(&fb, &db));
        let emax = e.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        history.push((energy, emax));
        // Converged when the energy has stopped moving with the commutator
        // small, or when the commutator alone is negligible: the energy has a
        // numerical floor near 1e-7 hartree on a finite grid, and water once
        // spent 68 iterations after converging chasing it below 1e-9.
        if ((energy - last).abs() < tolerance && emax < tolerance.sqrt()) || emax < COMMUTATOR_CONVERGED {
            converged = true;
            break;
        }
        last = energy;
        hist.push((fa.clone(), fb.clone(), e));
        if hist.len() > 10 {
            hist.remove(0);
        }
        let (fa_x, fb_x) = if hist.len() >= 2 {
            diis(&hist).unwrap_or((fa, fb))
        } else {
            (fa, fb)
        };
        let (ea, ca) = generalised(&fa_x, &x, m);
        let (eb, cb) = generalised(&fb_x, &x, m);
        let (oa, ob) = (occupy(&ea, problem.alpha), occupy(&eb, problem.beta));
        da = density(&ca, m, n, &oa);
        db = density(&cb, m, n, &ob);
        wa = weighted(&ca, m, n, &oa, &ea);
        wb = weighted(&cb, m, n, &ob, &eb);
        timing[4] += clock.elapsed().as_secs_f64();
        levels_a = ea;
        levels_b = eb;
    }
    let fitted = match &eri {
        Coulomb::Fitted(f) => {
            let mut dt = da.clone();
            for k in 0..n * n {
                dt.a[k] += db.a[k];
            }
            f.coefficients(&dt)
        }
        Coulomb::Exact(_) => Vec::new(),
    };
    Solution {
        energy,
        converged,
        iterations,
        levels_alpha: levels_a,
        levels_beta: levels_b,
        weighted_alpha: wa,
        weighted_beta: wb,
        density_alpha: da,
        density_beta: db,
        kinetic_and_nuclear: parts.0,
        coulomb: parts.1,
        exchange_correlation: parts.2,
        nuclear_repulsion: e_nn,
        nonlocal: last_nonlocal,
        timing,
        history,
        kept: m,
        smallest_overlap,
        fitted,
    }
}

/// Pulay extrapolation of the Fock matrices.
pub(super) fn diis(hist: &[(Matrix, Matrix, Vec<f64>)]) -> Option<(Matrix, Matrix)> {
    let c = diis_weights(&hist.iter().map(|h| &h.2[..]).collect::<Vec<_>>())?;
    Some((mixed(&c, &hist.iter().map(|h| &h.0).collect::<Vec<_>>()), mixed(&c, &hist.iter().map(|h| &h.1).collect::<Vec<_>>())))
}

/// The weights, adding up to one, that make the errors' combination smallest.
pub(super) fn diis_weights(errors: &[&[f64]]) -> Option<Vec<f64>> {
    let k = errors.len();
    let dim = k + 1;
    let mut b = vec![0.0; dim * dim];
    for i in 0..k {
        for j in 0..=i {
            b[i * dim + j] = errors[i].iter().zip(errors[j]).map(|(a, c)| a * c).sum();
            b[j * dim + i] = b[i * dim + j];
        }
        b[i * dim + k] = -1.0;
        b[k * dim + i] = -1.0;
    }
    let mut rhs = vec![0.0; dim];
    rhs[k] = -1.0;
    let mut c = solve_linear(&mut b, &mut rhs, dim)?;
    c.truncate(k);
    Some(c)
}

/// The matrices' combination with the weights `c`.
pub(super) fn mixed(c: &[f64], of: &[&Matrix]) -> Matrix {
    let mut m = Matrix::zeros(of[0].n);
    for (c, from) in c.iter().zip(of) {
        for (x, y) in m.a.iter_mut().zip(&from.a) {
            *x += c * y;
        }
    }
    m
}

/// Gaussian elimination with partial pivoting.
fn solve_linear(a: &mut [f64], b: &mut [f64], n: usize) -> Option<Vec<f64>> {
    for col in 0..n {
        let piv = (col..n).max_by(|&x, &y| a[x * n + col].abs().total_cmp(&a[y * n + col].abs()))?;
        if a[piv * n + col].abs() < 1e-300 {
            return None;
        }
        if piv != col {
            for k in 0..n {
                a.swap(piv * n + k, col * n + k);
            }
            b.swap(piv, col);
        }
        for r in (col + 1)..n {
            let f = a[r * n + col] / a[col * n + col];
            for k in col..n {
                a[r * n + k] -= f * a[col * n + k];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for k in (r + 1)..n {
            s -= a[r * n + k] * x[k];
        }
        x[r] = s / a[r * n + r];
    }
    Some(x)
}
