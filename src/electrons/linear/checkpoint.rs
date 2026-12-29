//! Breakpoints for the linear-scaling solve (the owner's rule of 2026-11-28,
//! `runs/e8f/fleet/ORCHESTRATOR.md`: a long computation saves its progress and
//! resumes from the last save, and a resumed run gives the same result as an
//! uninterrupted one).
//!
//! What is saved is everything the next iteration reads: the iteration count,
//! the last energy, both spins' densities and the whole DIIS history (Fock
//! matrices and error vectors). The iteration is a pure function of those, so
//! a run resumed from any save takes exactly the steps the uninterrupted run
//! took, bit for bit. Values are stored as their exact bit patterns.
//!
//! The file opens with a key: a hash of every input that decides the answer
//! (basis, nuclei, electron counts, functional, grids, fitting basis,
//! non-local settings, filter, starting guess). A file whose key does not
//! match is not read, so a save can never leak into a different problem. It is
//! written to a temporary name and renamed, so a run cut off mid-write leaves
//! the previous save whole.
//!
//! Sizes: the densities and history are held densely here because the
//! Coulomb and exchange-correlation builds this stage reuses are dense; a
//! save is about `(2 + 4 h) n^2` doubles for `h` history entries. That
//! shrinks to the stored blocks once those builds are sparse.

use super::super::linalg::Matrix;
use super::super::scf::Problem;
use std::io::{Read, Write};
use std::path::Path;

const MAGIC: &str = "phys linear-scf breakpoint v1";

/// The state between two iterations.
#[derive(Debug, Clone, PartialEq)]
pub struct State {
    pub iterations: usize,
    pub last: f64,
    pub da: Matrix,
    pub db: Matrix,
    pub history: Vec<(Matrix, Matrix, Vec<f64>)>,
}

struct Fnv(u64);

impl Fnv {
    fn new() -> Fnv {
        Fnv(0xcbf29ce484222325)
    }
    fn bytes(&mut self, b: &[u8]) {
        for x in b {
            self.0 ^= *x as u64;
            self.0 = self.0.wrapping_mul(0x100000001b3);
        }
    }
    fn f(&mut self, x: f64) {
        self.bytes(&x.to_bits().to_le_bytes());
    }
    fn u(&mut self, x: usize) {
        self.bytes(&(x as u64).to_le_bytes());
    }
}

fn hash_basis(h: &mut Fnv, b: &super::super::basis::Basis) {
    h.u(b.shells.len());
    for s in &b.shells {
        for c in s.centre {
            h.f(c);
        }
        h.u(s.l);
        h.u(s.exponents.len());
        for (e, c) in s.exponents.iter().zip(&s.coefficients) {
            h.f(*e);
            h.f(*c);
        }
    }
}

/// The key a save must carry to be resumed into `problem` with `filter`.
pub fn key(problem: &Problem, filter: f64) -> String {
    let mut h = Fnv::new();
    hash_basis(&mut h, &problem.basis);
    for (z, p) in &problem.nuclei {
        h.f(*z);
        for c in p {
            h.f(*c);
        }
    }
    for r in &problem.sizes {
        h.f(*r);
    }
    h.f(problem.alpha);
    h.f(problem.beta);
    h.bytes(format!("{:?}", problem.functional).as_bytes());
    h.u(problem.radial);
    h.u(problem.theta);
    h.u(problem.prune as usize);
    match &problem.auxiliary {
        Some(a) => {
            h.u(1);
            hash_basis(&mut h, a);
        }
        None => h.u(0),
    }
    h.bytes(format!("{:?}", problem.nonlocal).as_bytes());
    match &problem.guess {
        Some((a, b)) => {
            h.u(1);
            for x in a.a.iter().chain(&b.a) {
                h.f(*x);
            }
        }
        None => h.u(0),
    }
    h.f(filter);
    // Only where it is on, so that the saves there are stay good.
    if problem.relativistic {
        h.bytes(b"relativistic");
    }
    format!("{MAGIC} {:016x} n={}", h.0, problem.basis.size)
}

fn put_matrix(out: &mut Vec<u8>, m: &Matrix) {
    out.extend((m.n as u64).to_le_bytes());
    for x in &m.a {
        out.extend(x.to_bits().to_le_bytes());
    }
}

fn put_vec(out: &mut Vec<u8>, v: &[f64]) {
    out.extend((v.len() as u64).to_le_bytes());
    for x in v {
        out.extend(x.to_bits().to_le_bytes());
    }
}

/// Writes `state` under `key` to `path`, atomically.
pub fn save(path: &Path, key: &str, state: &State) -> std::io::Result<()> {
    let mut out = Vec::new();
    out.extend(key.as_bytes());
    out.push(b'\n');
    out.extend((state.iterations as u64).to_le_bytes());
    out.extend(state.last.to_bits().to_le_bytes());
    put_matrix(&mut out, &state.da);
    put_matrix(&mut out, &state.db);
    out.extend((state.history.len() as u64).to_le_bytes());
    for (fa, fb, e) in &state.history {
        put_matrix(&mut out, fa);
        put_matrix(&mut out, fb);
        put_vec(&mut out, e);
    }
    let tmp = path.with_extension("partial");
    {
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(&out)?;
        f.sync_all()?;
    }
    std::fs::rename(&tmp, path)
}

struct Reader<'a> {
    b: &'a [u8],
    at: usize,
}

impl Reader<'_> {
    fn u(&mut self) -> Option<u64> {
        let v = u64::from_le_bytes(self.b.get(self.at..self.at + 8)?.try_into().ok()?);
        self.at += 8;
        Some(v)
    }
    fn f(&mut self) -> Option<f64> {
        self.u().map(f64::from_bits)
    }
    fn vec(&mut self) -> Option<Vec<f64>> {
        let len = self.u()? as usize;
        if self.b.len() < self.at + 8 * len {
            return None;
        }
        (0..len).map(|_| self.f()).collect()
    }
    fn matrix(&mut self) -> Option<Matrix> {
        let n = self.u()? as usize;
        if self.b.len() < self.at + 8 * n * n {
            return None;
        }
        let a = (0..n * n).map(|_| self.f()).collect::<Option<Vec<f64>>>()?;
        Some(Matrix { n, a })
    }
}

/// The state saved at `path` under exactly `key`, or `None` (no file, another
/// problem's file, or a file that does not read whole).
pub fn load(path: &Path, key: &str) -> Option<State> {
    let mut bytes = Vec::new();
    std::fs::File::open(path).ok()?.read_to_end(&mut bytes).ok()?;
    let nl = bytes.iter().position(|b| *b == b'\n')?;
    if &bytes[..nl] != key.as_bytes() {
        return None;
    }
    let mut r = Reader { b: &bytes, at: nl + 1 };
    let iterations = r.u()? as usize;
    let last = r.f()?;
    let da = r.matrix()?;
    let db = r.matrix()?;
    let count = r.u()? as usize;
    let mut history = Vec::with_capacity(count);
    for _ in 0..count {
        history.push((r.matrix()?, r.matrix()?, r.vec()?));
    }
    if r.at != bytes.len() {
        return None;
    }
    Some(State { iterations, last, da, db, history })
}
