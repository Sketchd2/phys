//! The levels and vectors of a large symmetric matrix, by blocks.
//!
//! The textbook's way (`linalg`'s Householder reduction and implicit QL, which small
//! matrices keep) does a third of its work a matrix times a vector at a time
//! and the rest a rotation or a reflection at a time: every number is fetched from
//! memory for one or two sums, and the threads are started anew for each of the
//! `n` steps. Here the same three stages are arranged so that nearly all of
//! it is products (`linalg::product_nt`), which stay in the cache:
//!
//! - **To tridiagonal form** by Householder's reflections, [`BLOCK`] of them
//!   gathered before the matrix is brought up to date in one product (Dongarra,
//!   Sorensen and Hammarling, 1989). A matrix times a vector is still needed for
//!   each, half the arithmetic of the stage; one team of threads does them all.
//! - **The tridiagonal's levels** by dividing it in two, solving the halves the same
//!   way, and joining them (Cuppen, 1981): what couples the halves is one
//!   number, so the joined levels are the roots of one equation in which the
//!   halves' levels are the poles. The vectors are made from a coupling
//!   recomputed so that the roots found are exactly its own (Gu and Eisenstat, 1994),
//!   which is what keeps them orthogonal however close the levels are.
//! - **Back** through the reflections, a block of them as one.
//!
//! Every sum is cut the same way on every machine: the answer does not
//! depend on the number of threads.

use super::linalg::{product_nt_shared, small_tridiagonal, subtract_product, subtract_symmetric, transpose, Matrix};
use super::scf::parallel_interleaved;

/// Reflections gathered before the matrix is brought up to date, and applied
/// as one on the way back.
const BLOCK: usize = 48;

/// The order at which a tridiagonal matrix is no longer divided.
const LEAF: usize = 32;

/// Eigenvalues ascending, and eigenvectors as columns, as `linalg::eigh` gives them.
pub(super) fn eigh(m: &Matrix) -> (Vec<f64>, Matrix) {
    let n = m.n;
    let mut a = m.a.clone();
    let (mut d, mut e, mut tau) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    reduce(&mut a, n, &mut d, &mut e, &mut tau);
    let mut q = vec![0.0; n * n];
    divide(&mut q, n, 0, n, &mut d, &mut e);
    // By vector from here on, for the reflections run along each.
    let mut by_vector = vec![0.0; n * n];
    transpose(&q, n, n, &mut by_vector);
    back(&a, n, &tau, &mut by_vector);
    transpose(&by_vector, n, n, &mut q);
    (d, Matrix { n, a: q })
}

/// Threads that wait for one short job after another. A step of the reduction is
/// some tens of microseconds, about what starting the threads for it costs, and on
/// Windows less.
struct Team<'a> {
    job: &'a (dyn Fn(usize) + Sync),
    /// Jobs given, and workers done with the last one.
    given: std::sync::atomic::AtomicUsize,
    done: std::sync::atomic::AtomicUsize,
    others: usize,
}

/// `given` when there is nothing more to come.
const OVER: usize = usize::MAX;

impl Team<'_> {
    /// Until `there`: awake for the time another short job takes, and then
    /// letting others have the processor.
    fn wait(there: impl Fn() -> bool) {
        let mut tries = 0u32;
        while !there() {
            tries += 1;
            if tries < 20_000 {
                std::hint::spin_loop();
            } else {
                std::thread::yield_now();
            }
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn follow(&self, worker: usize) {
        use std::sync::atomic::Ordering::{Acquire, Release};
        let mut seen = 0;
        loop {
            Team::wait(|| self.given.load(Acquire) != seen);
            seen = self.given.load(Acquire);
            if seen == OVER {
                return;
            }
            (self.job)(worker);
            self.done.fetch_add(1, Release);
        }
    }

    /// The job by every worker, this thread among them.
    fn run(&self) {
        use std::sync::atomic::Ordering::{Acquire, Release};
        self.done.store(0, Release);
        self.given.fetch_add(1, Release);
        (self.job)(0);
        Team::wait(|| self.done.load(Acquire) == self.others);
    }
}

/// Tells the team it is over, however the work ends: a panic that left it
/// waiting would never be heard of.
struct Dismiss<'a>(&'a std::sync::atomic::AtomicUsize);

impl Drop for Dismiss<'_> {
    fn drop(&mut self) {
        self.0.store(OVER, std::sync::atomic::Ordering::Release);
    }
}

/// The rows `from..n` of the upper triangle in pieces of about equal area, as many
/// whatever the machine.
fn pieces(from: usize, n: usize) -> [usize; PIECES + 1] {
    let rows = (n - from) as f64;
    std::array::from_fn(|p| if p == PIECES { n } else { from + (rows * (1.0 - (1.0 - p as f64 / PIECES as f64).sqrt())) as usize })
}

const PIECES: usize = 12;

/// What a step of the reduction shares with the team.
struct Step {
    from: usize,
    v: Vec<f64>,
}

/// The symmetric `a`, its upper triangle, to tridiagonal form: diagonal `d`, `e[j]`
/// between `j` and `j + 1`. Reflection `j` is `1 - tau[j] v v^T`, `v` left in
/// row `j` right of the diagonal.
fn reduce(a: &mut [f64], n: usize, d: &mut [f64], e: &mut [f64], tau: &mut [f64]) {
    use std::sync::{Mutex, RwLock};
    #[cfg(not(target_arch = "wasm32"))]
    let others = std::thread::available_parallelism().map_or(1, |w| w.get()).min(PIECES) - 1;
    #[cfg(target_arch = "wasm32")]
    let others = 0;
    // The matrix is the team's to read during a product and this thread's to
    // change between two, which the lock says; it is never waited for.
    let shared = RwLock::new((a, Step { from: 0, v: vec![0.0; n] }));
    let own: Vec<Mutex<Vec<f64>>> = (0..PIECES).map(|_| Mutex::new(vec![0.0; n])).collect();
    let next = std::sync::atomic::AtomicUsize::new(PIECES);
    // y = A v over the rows and columns from `from`, each piece's rows giving
    // their own sums and adding into those below, in the piece's own copy.
    let job = |_: usize| {
        let now = shared.read().expect("the matrix");
        let (a, Step { from, v }) = (&*now.0, &now.1);
        let edges = pieces(*from, n);
        loop {
            let p = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if p >= PIECES {
                return;
            }
            let mut y = own[p].lock().expect("a piece");
            y[*from..].fill(0.0);
            for i in edges[p]..edges[p + 1] {
                let row = &a[i * n + i..(i + 1) * n];
                let (yi, below) = y[i..].split_first_mut().expect("a row");
                *yi += row[0] * v[i] + super::linalg::add_and_dot(below, v[i], &row[1..], &v[i + 1..]);
            }
        }
    };
    let team = Team { job: &job, given: Default::default(), done: Default::default(), others };
    let mut work = || {
        let _over = Dismiss(&team.given);
        // The block's reflections and what brings the matrix up to date, by row.
        let (mut vs, mut ws) = (vec![0.0; BLOCK * n], vec![0.0; BLOCK * n]);
        for first in (0..n).step_by(BLOCK) {
            let end = (first + BLOCK).min(n);
            for j in first..end {
                let k = j - first;
                {
                    let mut now = shared.write().expect("the matrix");
                    let (a, step) = &mut *now;
                    let row = &mut a[j * n + j..(j + 1) * n];
                    for (v, w) in vs.chunks_exact(n).zip(ws.chunks_exact(n)).take(k) {
                        super::linalg::add_two(row, -v[j], &w[j..], -w[j], &v[j..]);
                    }
                    d[j] = row[0];
                    if j + 1 == n {
                        break;
                    }
                    let x = &mut row[1..];
                    let largest = x.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                    let rest = x[1..].iter().fold(0.0f64, |m, x| m.max(x.abs()));
                    if rest == 0.0 {
                        // Nothing to turn.
                        (e[j], tau[j]) = (x[0], 0.0);
                        x.fill(0.0);
                        vs[k * n..(k + 1) * n].fill(0.0);
                        ws[k * n..(k + 1) * n].fill(0.0);
                        continue;
                    }
                    x.iter_mut().for_each(|x| *x /= largest);
                    let long = super::linalg::dot(x, x).sqrt();
                    let to = if x[0] > 0.0 { -long } else { long };
                    x[0] -= to;
                    e[j] = to * largest;
                    tau[j] = 2.0 / super::linalg::dot(x, x);
                    step.from = j + 1;
                    step.v[j + 1..].copy_from_slice(x);
                    vs[k * n..k * n + j + 1].fill(0.0);
                    vs[k * n + j + 1..(k + 1) * n].copy_from_slice(x);
                }
                next.store(0, std::sync::atomic::Ordering::Relaxed);
                team.run();
                let v = &vs[k * n + j + 1..(k + 1) * n];
                let (done, w) = ws.split_at_mut(k * n);
                let w = &mut w[..n];
                w.fill(0.0);
                let w = &mut w[j + 1..];
                for y in &own {
                    super::linalg::add_one(w, 1.0, &y.lock().expect("a piece")[j + 1..]);
                }
                for (vk, wk) in vs.chunks_exact(n).zip(done.chunks_exact(n)) {
                    let (vk, wk) = (&vk[j + 1..], &wk[j + 1..]);
                    let (by_w, by_v) = (super::linalg::dot(wk, v), super::linalg::dot(vk, v));
                    super::linalg::add_two(w, -by_w, vk, -by_v, wk);
                }
                w.iter_mut().for_each(|w| *w *= tau[j]);
                let half = -0.5 * tau[j] * super::linalg::dot(w, v);
                super::linalg::add_one(w, half, v);
            }
            if end < n {
                // V^T W + W^T V off what is left.
                let (rows, k) = (n - end, end - first);
                let (mut left, mut right) = (vec![0.0; rows * 2 * k], vec![0.0; rows * 2 * k]);
                for (i, (left, right)) in left.chunks_exact_mut(2 * k).zip(right.chunks_exact_mut(2 * k)).enumerate() {
                    for q in 0..k {
                        let (v, w) = (vs[q * n + end + i], ws[q * n + end + i]);
                        (left[q], left[k + q]) = (v, w);
                        (right[q], right[k + q]) = (w, v);
                    }
                }
                let mut now = shared.write().expect("the matrix");
                subtract_symmetric(&mut left, &right, rows, 2 * k, &mut now.0[end * n + end..], n);
            }
        }
    };
    #[cfg(not(target_arch = "wasm32"))]
    std::thread::scope(|scope| {
        for worker in 1..=others {
            let team = &team;
            scope.spawn(move || team.follow(worker));
        }
        work();
    });
    #[cfg(target_arch = "wasm32")]
    work();
}

/// The reflections in `a`'s rows applied to the vectors, the last block first:
/// a block of them is `1 - V^T T V`, `T` upper triangular.
fn back(a: &[f64], n: usize, tau: &[f64], vectors: &mut [f64]) {
    for first in (0..n - 1).step_by(BLOCK).rev() {
        let k = (first + BLOCK).min(n - 1) - first;
        // They reach from the function after the first of them on.
        let from = first + 1;
        let wide = n - from;
        let mut v = vec![0.0; k * wide];
        for (q, row) in v.chunks_exact_mut(wide).enumerate() {
            row[q..].copy_from_slice(&a[(first + q) * n + from + q..(first + q + 1) * n]);
        }
        let mut t = vec![0.0; k * k];
        for q in 0..k {
            let with: Vec<f64> = (0..q).map(|p| super::linalg::dot(&v[p * wide..(p + 1) * wide], &v[q * wide..(q + 1) * wide])).collect();
            for p in 0..q {
                t[p * k + q] = -tau[first + q] * (p..q).map(|l| t[p * k + l] * with[l]).sum::<f64>();
            }
            t[q * k + q] = tau[first + q];
        }
        // (X V^T) T^T for the vectors X by row, and that times V off them.
        let mut x = vec![0.0; n * wide];
        for (to, row) in x.chunks_exact_mut(wide).zip(vectors.chunks_exact(n)) {
            to.copy_from_slice(&row[from..]);
        }
        let (mut along, mut by) = (vec![0.0; n * k], vec![0.0; n * k]);
        product_nt_shared(&x, &v, n, k, wide, &mut along);
        product_nt_shared(&along, &t, n, k, k, &mut by);
        let mut on_side = vec![0.0; wide * k];
        transpose(&v, k, wide, &mut on_side);
        subtract_product(&mut by, &on_side, n, wide, k, &mut vectors[from..], n);
    }
}

/// The tridiagonal matrix over `lo..hi`: its levels into `d`, ascending, and its
/// vectors into the same square of `q`, a row for each place. `e` is used up.
fn divide(q: &mut [f64], n: usize, lo: usize, hi: usize, d: &mut [f64], e: &mut [f64]) {
    if hi - lo <= LEAF {
        let (values, vectors) = small_tridiagonal(&d[lo..hi], &e[lo..hi - 1]);
        d[lo..hi].copy_from_slice(&values);
        for (i, row) in vectors.a.chunks_exact(hi - lo).enumerate() {
            q[(lo + i) * n + lo..(lo + i) * n + hi].copy_from_slice(row);
        }
        return;
    }
    let mid = (lo + hi) / 2;
    let between = e[mid - 1];
    d[mid - 1] -= between.abs();
    d[mid] -= between.abs();
    divide(q, n, lo, mid, d, e);
    divide(q, n, mid, hi, d, e);
    join(q, n, lo, mid, hi, d, between);
}

/// Where a vector of the halves has anything.
#[derive(Clone, Copy, PartialEq)]
enum Lies {
    Above,
    Below,
    Both,
}

/// Joins the halves `lo..mid` and `mid..hi`, solved, which `between` couples: the
/// whole is `D + |between| u u^T` in their vectors, `u` the last of the upper half
/// and the first of the lower.
fn join(q: &mut [f64], n: usize, lo: usize, mid: usize, hi: usize, d: &mut [f64], between: f64) {
    let size = hi - lo;
    let at = |i: usize, j: usize| (lo + i) * n + lo + j;
    let upper = mid - lo;
    // `u`, of length one, in the halves' vectors.
    let part = std::f64::consts::FRAC_1_SQRT_2;
    let mut z: Vec<f64> = (0..size).map(|j| if j < upper { part * q[at(upper - 1, j)] } else { part.copysign(between) * q[at(upper, j)] }).collect();
    let rho = 2.0 * between.abs();
    let mut values = d[lo..hi].to_vec();
    let mut lies: Vec<Lies> = (0..size).map(|j| if j < upper { Lies::Above } else { Lies::Below }).collect();
    let mut order: Vec<usize> = (0..size).collect();
    order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
    let largest = |v: &[f64]| v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let small = 8.0 * f64::EPSILON * largest(&values).max(largest(&z));
    // What the coupling does not reach, or reaches only through its double, stays.
    let (mut kept, mut stays): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
    let mut held: Option<usize> = None;
    for &j in &order {
        if rho * z[j].abs() <= small {
            stays.push(j);
            continue;
        }
        if let Some(p) = held {
            let long = z[j].hypot(z[p]);
            let (c, s) = (z[j] / long, -z[p] / long);
            if ((values[j] - values[p]) * c * s).abs() <= small {
                // As good as one level: turned so that one of the two has all of it.
                (z[j], z[p]) = (long, 0.0);
                for i in 0..size {
                    let (x, y) = (q[at(i, p)], q[at(i, j)]);
                    q[at(i, p)] = c * x + s * y;
                    q[at(i, j)] = c * y - s * x;
                }
                if lies[p] != lies[j] {
                    lies[j] = Lies::Both;
                }
                let (x, y) = (values[p], values[j]);
                values[p] = x * c * c + y * s * s;
                values[j] = x * s * s + y * c * c;
                stays.push(p);
            } else {
                kept.push(p);
            }
        }
        held = Some(j);
    }
    kept.extend(held);
    let k = kept.len();
    let poles: Vec<f64> = kept.iter().map(|&j| values[j]).collect();
    let of: Vec<f64> = kept.iter().map(|&j| z[j]).collect();
    // For each root its value and its distance from every pole.
    let mut roots = vec![0.0; k];
    let mut turn = vec![0.0; k * k];
    let single = k * k < 20_000;
    let found = parallel_interleaved(if single { 1 } else { k }, &|it: &mut dyn Iterator<Item = usize>| {
        it.flat_map(|j| if single { 0..k } else { j..j + 1 }).map(|j| {
            let mut from = vec![0.0; k];
            (j, root(&poles, &of, rho, j, &mut from), from)
        }).collect::<Vec<_>>()
    });
    for (j, value, from) in found.into_iter().flatten() {
        roots[j] = value;
        turn[j * k..(j + 1) * k].copy_from_slice(&from);
    }
    // The coupling these roots are exactly right for.
    let mut exact: Vec<f64> = (0..k).map(|i| turn[i * k + i]).collect();
    for (j, from) in turn.chunks_exact(k.max(1)).enumerate() {
        for i in (0..k).filter(|&i| i != j) {
            exact[i] *= from[i] / (poles[i] - poles[j]);
        }
    }
    for (x, z) in exact.iter_mut().zip(&of) {
        *x = x.abs().sqrt().copysign(*z);
    }
    for row in turn.chunks_exact_mut(k.max(1)) {
        row.iter_mut().zip(&exact).for_each(|(x, z)| *x = z / *x);
        let long = super::linalg::dot(row, row).sqrt();
        row.iter_mut().for_each(|x| *x /= long);
    }
    // The vectors, each half's places from the vectors that have anything there.
    let mut made = vec![0.0; size * k];
    for (rows, not) in [(0..upper, Lies::Below), (upper..size, Lies::Above)] {
        let with: Vec<usize> = (0..k).filter(|&c| lies[kept[c]] != not).collect();
        if with.is_empty() || k == 0 {
            continue;
        }
        let here: Vec<f64> = rows.clone().flat_map(|i| with.iter().map(move |&c| (i, c))).map(|(i, c)| q[at(i, kept[c])]).collect();
        let by: Vec<f64> = turn.chunks_exact(k).flat_map(|row| with.iter().map(|&c| row[c])).collect();
        product_nt_shared(&here, &by, rows.len(), k, with.len(), &mut made[rows.start * k..rows.end * k]);
    }
    // All of them in order.
    let mut all: Vec<(f64, bool, usize)> = roots.iter().enumerate().map(|(j, v)| (*v, true, j)).chain(stays.iter().map(|&j| (values[j], false, j))).collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut row = vec![0.0; size];
    for i in 0..size {
        for (to, &(_, new, j)) in row.iter_mut().zip(&all) {
            *to = if new { made[i * k + j] } else { q[at(i, j)] };
        }
        q[at(i, 0)..at(i, size)].copy_from_slice(&row);
    }
    for (to, from) in d[lo..hi].iter_mut().zip(&all) {
        *to = from.0;
    }
}

/// Root `j` of `1 + rho sum_i z_i^2 / (d_i - x)`, which lies between pole `j` and the
/// next (past the last, for the last), and `d_i - x` for every pole.
///
/// The unknown is the distance from the nearer pole, so that the difference from
/// it has all its digits. Each step replaces the poles on either side by one,
/// where the nearest is, with the sums' own value and slope, and solves that
/// (Li's "middle way", 1993); a step that leaves the bracket is a bisection.
fn root(d: &[f64], z: &[f64], rho: f64, j: usize, from: &mut [f64]) -> f64 {
    let k = d.len();
    let last = j + 1 == k;
    let sums = |from: &[f64]| {
        let (mut below, mut above, mut below_slope, mut above_slope) = (0.0, 0.0, 0.0, 0.0);
        for (i, (z, f)) in z.iter().zip(from).enumerate() {
            let t = z / f;
            let (value, slope) = (rho * z * t, rho * t * t);
            if i <= j {
                below += value;
                below_slope += slope;
            } else {
                above += value;
                above_slope += slope;
            }
        }
        (below, above, below_slope, above_slope)
    };
    let gap = if last { rho * z.iter().map(|z| z * z).sum::<f64>() } else { d[j + 1] - d[j] };
    // Which pole is the nearer: the function rises from one to the next.
    let mut at = 0.5 * gap;
    let mut origin = j;
    from.iter_mut().zip(d).for_each(|(f, d_i)| *f = (d_i - d[j]) - at);
    let first = sums(from);
    let (mut low, mut high) = (0.0, gap);
    if last {
        high *= 1.0 + 4.0 * f64::EPSILON;
        if 1.0 + first.0 < 0.0 {
            low = at;
        }
    } else if 1.0 + first.0 + first.1 < 0.0 {
        origin = j + 1;
        (low, high) = (-0.5 * gap, 0.0);
        at = low;
    } else {
        high = at;
    }
    for _ in 0..200 {
        from.iter_mut().zip(d).for_each(|(f, d_i)| *f = (d_i - d[origin]) - at);
        let (below, above, below_slope, above_slope) = sums(from);
        let f = 1.0 + below + above;
        if f.abs() <= 4.0 * f64::EPSILON * (1.0 + above - below) {
            break;
        }
        if f < 0.0 {
            low = at;
        } else {
            high = at;
        }
        let near = from[j];
        let step = if last {
            // One pole: c + s / (near - step) = 0.
            let c = f - near * below_slope;
            near + near * near * below_slope / c
        } else {
            let far = from[j + 1];
            let c = f - near * below_slope - far * above_slope;
            let a = c * (near + far) + near * near * below_slope + far * far * above_slope;
            let b = near * far * f;
            let under = (a * a - 4.0 * b * c).max(0.0).sqrt();
            if a <= 0.0 { (a - under) / (2.0 * c) } else { 2.0 * b / (a + under) }
        };
        let mut to = at + step;
        if !(to > low && to < high) {
            to = 0.5 * (low + high);
        }
        if to == at || !(to > low && to < high) {
            break;
        }
        at = to;
    }
    from.iter_mut().zip(d).for_each(|(f, d_i)| *f = (d_i - d[origin]) - at);
    d[origin] + at
}

#[cfg(test)]
mod tests {
    use super::*;

    /// How far `M V = V d`, `V^T V = 1` and the order of `d` are from true, of the
    /// matrix's largest level.
    fn off(m: &Matrix, d: &[f64], v: &Matrix) -> (f64, f64) {
        let n = m.n;
        let top = d.iter().fold(f64::MIN_POSITIVE, |a, x| a.max(x.abs()));
        assert!(d.windows(2).all(|w| w[0] <= w[1]), "not in order");
        let mut on_side = vec![0.0; n * n];
        transpose(&v.a, n, n, &mut on_side);
        let (mut mv, mut vv) = (vec![0.0; n * n], vec![0.0; n * n]);
        product_nt_shared(&m.a, &on_side, n, n, n, &mut mv);
        product_nt_shared(&on_side, &on_side, n, n, n, &mut vv);
        let mut worst = (0.0f64, 0.0f64);
        for i in 0..n {
            for j in 0..n {
                worst.0 = worst.0.max((mv[i * n + j] - v.a[i * n + j] * d[j]).abs() / top);
                worst.1 = worst.1.max((vv[i * n + j] - if i == j { 1.0 } else { 0.0 }).abs());
            }
        }
        worst
    }

    fn mixed(i: usize, j: usize) -> f64 {
        let (i, j) = (i.max(j), i.min(j));
        ((i * 7919 + j * 104_729) as f64 * 0.37).sin()
    }

    /// Levels of every kind that makes dividing hard: all apart, all alike, in
    /// bunches, over twenty orders of magnitude, and halves that do not know
    /// of each other.
    #[test]
    fn the_levels_and_vectors_of_large_matrices_are_theirs() {
        type Kind = (&'static str, fn(usize, usize) -> f64);
        let kinds: [Kind; 8] = [
            ("mixed", mixed),
            ("nothing", |_, _| 0.0),
            ("the identity", |i, j| if i == j { 1.0 } else { 0.0 }),
            ("of rank one", |i, j| ((i + 1) as f64).sqrt() * ((j + 1) as f64).sqrt()),
            ("blocks", |i, j| if i / 7 == j / 7 { mixed(i % 7, j % 7) } else { 0.0 }),
            ("tridiagonal, in pairs", |i, j| match i.abs_diff(j) { 0 => (i as f64 % 21.0 - 10.0).abs(), 1 => if i.max(j) % 21 == 0 { 1e-14 } else { 1.0 }, _ => 0.0 }),
            ("graded", |i, j| mixed(i, j) * 10f64.powf(-0.04 * (i + j) as f64)),
            ("an overlap", |i, j| (-0.002 * (i as f64 - j as f64).powi(2)).exp()),
        ];
        for (name, of) in kinds {
            for n in [2usize, 33, 97, 260, 401] {
                let m = Matrix { n, a: (0..n * n).map(|k| of(k / n, k % n)).collect() };
                let (d, v) = eigh(&m);
                let (level, apart) = off(&m, &d, &v);
                println!("  {name}, {n}: {level:.1e}, {apart:.1e}");
                assert!(level < 1e-14 * (n as f64).sqrt() && apart < 1e-14 * (n as f64).sqrt(), "{name}, {n}: {level:.1e}, {apart:.1e}");
                let trace: f64 = (0..n).map(|i| m.a[i * n + i]).sum();
                assert!((trace - d.iter().sum::<f64>()).abs() < 1e-12 * trace.abs().max(n as f64));
            }
        }
    }
}
