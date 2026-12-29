//! Electrons shared between levels that meet at the edge of what is filled.
//!
//! [`super::atom`] fills levels from the bottom. Where the 3d and 4s levels of
//! an iron atom lie close, that has no answer: with an electron in 4s the 3d
//! level is the lower and takes it, and once there it pushes 3d back above 4s.
//! The filling swings between the two for ever, at whatever damping, because
//! **the functional's minimum is not at a whole number**. An electron's level
//! is the energy's slope in its occupation (Janak), so at the minimum the two
//! levels are equal and both are part-filled: iron's in LDA has 1.6 electrons
//! in 4s. Nothing here says which levels, how many, or in which element.
//!
//! So once a filling has been seen to swing, the electrons in each angular
//! momentum are held, the field settles for them, and electrons are moved from
//! the highest level that has any to the lowest that has room, until the two
//! are level or one of them runs out; then the next pair, until no move is
//! downhill. Each move lowers the energy, so it ends.
//!
//! **No smearing and no temperature.** Those would put a width into the answer
//! that somebody had to choose; the only numbers here are how nearly equal two
//! levels must be, and how often a filling may change its mind.
//!
//! The spin is not shared: an atom's number of unpaired electrons stays whole,
//! and `element::derive` tries each.

/// Two levels nearer than this, hartree, are equal. The energy left on the
/// table is of second order in it, some `1e-12`.
const LEVEL: f64 = 1e-6;

/// How many changes of the filling say that it swings rather than settles.
/// **An atom that settles changes it a few times at the start** and is left
/// alone, which is what keeps its answer the same to the last bit.
pub(super) const SWINGS: usize = 20;

/// Electrons in each angular momentum of each spin: `[spin][l]`.
pub(super) type Counts = [Vec<f64>; 2];

/// One pair of levels of one spin, `(l, k)` each, being brought level.
struct Move {
    spin: usize,
    from: (usize, usize),
    to: (usize, usize),
    /// Electrons in the two angular momenta before the move.
    before: (f64, f64),
    /// The most that can move, and what has.
    most: f64,
    moved: f64,
    /// The largest amount known to be too little and the least known to be too
    /// much, each with the levels' difference there.
    little: (f64, f64),
    much: Option<(f64, f64)>,
}

pub(super) struct Sharing {
    pub(super) counts: Counts,
    now: Option<Move>,
}

/// What level `k` of angular momentum `l` holds when `n` electrons fill that
/// angular momentum from the bottom.
pub(super) fn held(n: f64, l: usize, k: usize) -> f64 {
    let whole = (2 * l + 1) as f64;
    (n - k as f64 * whole).clamp(0.0, whole)
}

impl Sharing {
    pub(super) fn new(counts: Counts) -> Sharing {
        Sharing { counts, now: None }
    }

    /// The field has settled for `counts` and gives `levels[spin][l]`, rising.
    /// Whether that is the end; if not, `counts` has moved.
    pub(super) fn settled(&mut self, levels: &[Vec<Vec<f64>>; 2]) -> bool {
        if let Some(m) = &mut self.now {
            let gap = levels[m.spin][m.from.0][m.from.1] - levels[m.spin][m.to.0][m.to.1];
            let next = if gap.abs() < LEVEL || (gap > 0.0 && m.moved >= m.most) {
                None
            } else if gap > 0.0 {
                let last = m.little;
                m.little = (m.moved, gap);
                Some(match &mut m.much {
                    // Too little twice running: halve the far end's weight, or
                    // it never moves (the Illinois rule).
                    Some(far) => { far.1 *= 0.5; between(m.little, *far) }
                    // Not enclosed yet: as far as the last two say, and at
                    // least twice as far as before.
                    None => {
                        let slope = (last.1 - gap) / (m.moved - last.0);
                        let ahead = if slope > 0.0 { gap / slope } else { 0.0 };
                        (m.moved + ahead).max(2.0 * m.moved).min(m.most)
                    }
                })
            } else {
                m.much = Some((m.moved, gap));
                m.little.1 *= 0.5;
                Some(between(m.little, (m.moved, gap)))
            };
            match next {
                Some(x) if (x - m.moved).abs() > 1e-12 => {
                    m.moved = x;
                    self.counts[m.spin][m.from.0] = m.before.0 - x;
                    self.counts[m.spin][m.to.0] = m.before.1 + x;
                    return false;
                }
                _ => self.now = None,
            }
        }
        // The next pair: of each spin, the highest level with electrons over
        // the lowest with room.
        let mut best: Option<(f64, Move)> = None;
        for spin in 0..2 {
            let n = &self.counts[spin];
            for from in 0..n.len() {
                let whole = (2 * from + 1) as f64;
                if n[from] < 1e-12 {
                    continue;
                }
                let kf = ((n[from] / whole - 1e-12).ceil() as usize).max(1) - 1;
                for to in (0..n.len()).filter(|&to| to != from) {
                    let deg = (2 * to + 1) as f64;
                    let kt = (n[to] / deg + 1e-12).floor() as usize;
                    if kf >= levels[spin][from].len() || kt >= levels[spin][to].len() {
                        continue;
                    }
                    let gap = levels[spin][from][kf] - levels[spin][to][kt];
                    if gap > LEVEL && best.as_ref().map_or(true, |b| gap > b.0) {
                        let most = held(n[from], from, kf).min(deg - held(n[to], to, kt));
                        // The first step: one electron per hartree, which is
                        // about how fast a level rises as it fills.
                        let moved = gap.min(most);
                        best = Some((gap, Move { spin, from: (from, kf), to: (to, kt), before: (n[from], n[to]), most, moved, little: (0.0, gap), much: None }));
                    }
                }
            }
        }
        let Some((_, m)) = best else { return true };
        self.counts[m.spin][m.from.0] = m.before.0 - m.moved;
        self.counts[m.spin][m.to.0] = m.before.1 + m.moved;
        self.now = Some(m);
        false
    }
}

/// The next density to try, from the last few tried and what each gave.
///
/// Plain damping is what `atom` starts with, and with its electrons held a
/// field can still slosh under it for ever: nickel with half an electron too
/// many went round a cycle 0.9 hartree wide. Anderson's rule takes the
/// combination of the last tries whose misses cancel best, and damps that.
pub(super) struct Extrapolation {
    /// `(tried, given - tried)`, oldest first.
    past: Vec<(Vec<f64>, Vec<f64>)>,
}

/// Tries remembered.
const MEMORY: usize = 6;

impl Extrapolation {
    pub(super) fn new() -> Extrapolation {
        Extrapolation { past: Vec::new() }
    }

    /// `weight` is what one entry's miss counts for, squared.
    pub(super) fn next(&mut self, tried: &[f64], given: &[f64], weight: &[f64], mix: f64) -> Vec<f64> {
        let miss: Vec<f64> = given.iter().zip(tried).map(|(g, t)| g - t).collect();
        if self.past.len() == MEMORY {
            self.past.remove(0);
        }
        // Steps back from here, one per remembered try, and the least-squares
        // amounts of them that cancel this miss.
        let steps: Vec<Vec<f64>> = self.past.iter().map(|p| p.1.iter().zip(&miss).map(|(a, b)| b - a).collect()).collect();
        let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).zip(weight).map(|((x, y), w)| x * y * w).sum() };
        let amounts = least_squares(&steps, &miss, dot);
        let mut out: Vec<f64> = tried.iter().zip(&miss).map(|(t, m)| t + mix * m).collect();
        for ((past, step), c) in self.past.iter().zip(&steps).zip(&amounts) {
            for i in 0..out.len() {
                out[i] -= c * (tried[i] - past.0[i] + mix * step[i]);
            }
        }
        self.past.push((tried.to_vec(), miss));
        out
    }
}

/// The amounts of `steps` nearest to `target`, taken newest first by
/// Gram-Schmidt; a step that adds no new direction gets none.
fn least_squares(steps: &[Vec<f64>], target: &[f64], dot: impl Fn(&[f64], &[f64]) -> f64) -> Vec<f64> {
    let k = steps.len();
    // Each direction with what it is made of.
    let mut directions: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut out = vec![0.0; k];
    for i in (0..k).rev() {
        let mut v = steps[i].clone();
        let mut made = vec![0.0; k];
        made[i] = 1.0;
        let size = dot(&v, &v);
        for (d, m) in &directions {
            let c = dot(d, &v);
            v.iter_mut().zip(d).for_each(|(x, y)| *x -= c * y);
            made.iter_mut().zip(m).for_each(|(x, y)| *x -= c * y);
        }
        let left = dot(&v, &v);
        if !(left > 1e-10 * size) {
            continue;
        }
        let r = 1.0 / left.sqrt();
        v.iter_mut().for_each(|x| *x *= r);
        made.iter_mut().for_each(|x| *x *= r);
        let c = dot(&v, target);
        out.iter_mut().zip(&made).for_each(|(o, m)| *o += c * m);
        directions.push((v, made));
    }
    out
}

/// Where the straight line through two points crosses zero.
fn between(a: (f64, f64), b: (f64, f64)) -> f64 {
    a.0 + (b.0 - a.0) * a.1 / (a.1 - b.1)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A field that throws the density back three times as far as it was out
    /// diverges under the damping `atom` uses (0.4 of 4 is more than one whole
    /// step); extrapolated, it lands.
    #[test]
    fn extrapolation_settles_what_damping_cannot() {
        let push = [-3.0, -7.0, 0.5];
        let given = |x: &[f64]| -> Vec<f64> { x.iter().zip(&push).map(|(x, a)| 1.0 + a * (x - 1.0)).collect() };
        let (mut plain, mut x) = (vec![0.0; 3], vec![0.0; 3]);
        let mut e = Extrapolation::new();
        for _ in 0..12 {
            plain = plain.iter().zip(given(&plain)).map(|(x, g)| x + 0.4 * (g - x)).collect();
            x = e.next(&x, &given(&x), &[1.0; 3], 0.4);
        }
        assert!(x.iter().all(|x| (x - 1.0).abs() < 1e-9), "{x:?}");
        assert!(plain.iter().any(|x| (x - 1.0).abs() > 1.0), "{plain:?}");
    }

    /// Levels that rise as they fill, with a minimum that can be written down:
    /// `e_s = -1 + n_s / 2`, `e_d = -0.6 + n_d / 10` and three electrons are
    /// level at `n_s = 7/6`, but s holds one, so it fills and d has the other
    /// two; with `e_s = -0.6 + n_s / 2` they meet at `n_s = 1/2`.
    #[test]
    fn electrons_move_until_the_levels_meet_or_one_is_full() {
        for (bottom, expected) in [(-1.0, 1.0), (-0.6, 0.5)] {
            let mut s = Sharing::new([vec![0.0, 0.0, 3.0], vec![0.0; 3]]);
            let mut steps = 0;
            loop {
                let of = |n: &Vec<f64>| vec![vec![bottom + n[0] / 2.0, 5.0], vec![5.0], vec![-0.6 + n[2] / 10.0, 5.0]];
                let levels = [of(&s.counts[0]), of(&s.counts[1])];
                if s.settled(&levels) {
                    break;
                }
                steps += 1;
                assert!(steps < 50);
            }
            assert!((s.counts[0][0] - expected).abs() < 1e-5, "{:?}", s.counts[0]);
            assert!((s.counts[0].iter().sum::<f64>() - 3.0).abs() < 1e-12);
        }
    }
}
