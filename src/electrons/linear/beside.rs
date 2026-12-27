//! The electrostatic forces' functions on the grids made by an engine, in a thread of
//! its own beside the processor's share of the work, and where the time goes
//! (`PHYS_PROFILE`).
//!
//! Two grids, the Poisson one and the one the matrix is made on, want two things each:
//! the density at the points, and, once the processor has made a weight of it at each,
//! the functions moving with their atoms. They depend on each other in one order only,
//! which leaves room to overlap:
//!
//! ```text
//! engine      density, Poisson | density, matrix | moving, matrix | moving, Poisson
//! processor        (waits)     |  the potential, then the matrix grid's points,
//!                                 then the chain and the Poisson grid's points
//! ```
//!
//! An engine may decline any of it, or be gone; the processor then does that part.

use super::super::basis::Basis;
use super::super::gradient::{ForceEngine, Moving};
use super::super::scf::Batches;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::time::Instant;

pub(super) const POISSON: usize = 0;
pub(super) const MATRIX: usize = 1;

/// The processor's end.
pub(super) struct Beside {
    pub density: [Receiver<Option<Vec<f64>>>; 2],
    weights: [Sender<Vec<f64>>; 2],
    pub moved: [Receiver<Option<Moving>>; 2],
}

/// The engine's end.
pub(super) struct Served {
    density: [Sender<Option<Vec<f64>>>; 2],
    weights: [Receiver<Vec<f64>>; 2],
    moved: [Sender<Option<Moving>>; 2],
}

impl Beside {
    #[cfg_attr(target_arch = "wasm32", allow(dead_code))]
    pub(super) fn new() -> (Beside, Served) {
        let ((d0, da), (d1, db)) = (channel(), channel());
        let ((w0, wa), (w1, wb)) = (channel(), channel());
        let ((m0, ma), (m1, mb)) = (channel(), channel());
        (Beside { density: [da, db], weights: [w0, w1], moved: [ma, mb] }, Served { density: [d0, d1], weights: [wa, wb], moved: [m0, m1] })
    }

    /// A grid's weights, for its functions to move by. An engine that is gone is
    /// found out when its answer is asked for.
    pub(super) fn send(&self, grid: usize, weights: &[f64]) {
        let _ = self.weights[grid].send(weights.to_vec());
    }
}

impl Served {
    /// Everything asked of `engine`, for the density that is the sum of `l l^T` over the
    /// `parts`, each between functions of its own (a box's ways of turning), `l` a row of
    /// `r` for each of `n`; `grids` as [`POISSON`] and [`MATRIX`], with their points.
    #[cfg_attr(target_arch = "wasm32", allow(dead_code))]
    pub(super) fn serve(self, engine: &dyn ForceEngine, n: usize, parts: &[(&Basis, Vec<f64>, usize)], grids: [(&Batches, usize); 2]) {
        let mut laps = Laps::new();
        let ready = |grid: usize| parts.iter().map(|(basis, _, _)| engine.prepare_alone(basis, grids[grid].0, n)).collect::<Option<Vec<_>>>();
        // Both grids' lists are made at once, beside the first density.
        std::thread::scope(|scope| {
            let matrix = scope.spawn(|| ready(MATRIX));
            let mut on = [ready(POISSON), None];
            laps.lap("engine: the Poisson grid sent", true);
            let mut matrix = Some(matrix);
            for grid in [POISSON, MATRIX] {
                if grid == MATRIX {
                    on[MATRIX] = matrix.take().expect("once").join().expect("the matrix grid's lists");
                    laps.lap("engine: the matrix grid sent, waited for", true);
                }
                let rho = on[grid].as_mut().and_then(|on| {
                    on.iter_mut().zip(parts).map(|(on, (_, l, r))| on.density_alone(l, *r, grids[grid].1)).reduce(|all, more| {
                        let (mut all, more) = (all?, more?);
                        all.iter_mut().zip(&more).for_each(|(x, y)| *x += y);
                        Some(all)
                    })?
                });
                laps.lap("engine: its density", true);
                if rho.is_none() {
                    on[grid] = None;
                }
                // Nobody waiting is somebody who has failed, and says so himself.
                let _ = self.density[grid].send(rho);
            }
            for grid in [MATRIX, POISSON] {
                let Some(mut on) = on[grid].take() else { continue };
                let Ok(weights) = self.weights[grid].recv() else { return };
                laps.lap("engine: waiting", true);
                let moved = on.iter_mut().zip(parts).map(|(on, (_, l, r))| on.moving_by_density(l, *r, &weights)).reduce(|all, more| {
                    let (mut all, more) = (all?, more?);
                    all.0.iter_mut().zip(&more.0).for_each(|(x, y)| (0..3).for_each(|e| x[e] += y[e]));
                    all.1.iter_mut().zip(&more.1).for_each(|(x, y)| x.iter_mut().zip(y).for_each(|(x, y)| *x += y));
                    Some(all)
                });
                let _ = self.moved[grid].send(moved.flatten());
                laps.lap(["engine: the Poisson grid's functions moving", "engine: the matrix grid's functions moving"][grid], true);
            }
        });
    }
}

/// Prints the seconds since it was last asked, where `PHYS_PROFILE` is set.
pub(super) struct Laps(Option<Instant>);

impl Laps {
    pub(super) fn new() -> Laps {
        Laps(std::env::var_os("PHYS_PROFILE").is_some().then(Instant::now))
    }

    /// Prints only what was `done`.
    pub(super) fn lap(&mut self, what: &str, done: bool) {
        if let Some(clock) = &mut self.0 {
            if done {
                eprintln!("    electrostatic forces, {what}: {:.2} s", clock.elapsed().as_secs_f64());
            }
            *clock = Instant::now();
        }
    }
}

/// What a pass over a grid's points is made of.
#[derive(Clone, Copy)]
pub(super) enum Part {
    Fields,
    Images,
    Reciprocal,
    Pull,
}

/// One thread's seconds on each part, or nothing where `PHYS_PROFILE` is not set.
pub(super) struct Spent {
    clock: Option<Instant>,
    seconds: [f64; 4],
}

impl Spent {
    pub(super) fn new() -> Spent {
        Spent { clock: std::env::var_os("PHYS_PROFILE").is_some().then(Instant::now), seconds: [0.0; 4] }
    }

    /// The next part begins here.
    pub(super) fn from(&mut self) {
        if let Some(clock) = &mut self.clock {
            *clock = Instant::now();
        }
    }

    /// The time since went on `part`.
    #[inline]
    pub(super) fn on(&mut self, part: Part) {
        if let Some(clock) = &mut self.clock {
            let now = Instant::now();
            self.seconds[part as usize] += (now - *clock).as_secs_f64();
            *clock = now;
        }
    }

    pub(super) fn add(&mut self, other: &Spent) {
        self.seconds.iter_mut().zip(&other.seconds).for_each(|(a, b)| *a += b);
    }

    pub(super) fn say(&self, grid: &str) {
        if self.clock.is_some() {
            let [fields, images, reciprocal, pull] = self.seconds;
            eprintln!("    {grid}, thread-seconds: functions and density {fields:.1}, images {images:.1}, reciprocal sums {reciprocal:.1}, functions moving {pull:.1}");
        }
    }
}
