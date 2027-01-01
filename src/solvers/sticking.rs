//! Many things of many weights that meet, and make one or break: how many there are of each, later.
//!
//! Smoluchowski's (1916) sum over pairs, on weights that need not be evenly spaced. What two make falls between two of the weights and is
//! shared between them so that neither what they weigh nor how many they are is changed by it (Kovetz and Olund 1969).

/// What comes of two that meet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Meet {
    /// How often one of each, both there once, do, a second.
    pub often: f64,
    /// What the heaviest piece afterwards weighs: both together, if they stick.
    pub whole: f64,
    /// Which of the ways to lie in pieces the rest of them takes, if there is any.
    pub rest: usize,
}

/// What a [`grow`] did.
#[derive(Debug, Clone, Default)]
pub struct Grown {
    /// Of what each weight had, the part that is still what it was.
    pub kept: Vec<f64>,
    /// `(from, from, to, how much)`: what each pair gave each weight.
    pub gave: Vec<(u32, u32, u32, f64)>,
    pub steps: usize,
}

/// `much[k]` in things that weigh `each[k]` apiece (rising), after `dt`. `meets(i, j)` says what two that meet come to. `pieces[r][k]`: of what breaks
/// off in the way `r`, the part in things of weight `k`; each adds up to one. What would be heavier than the last stays as it was: there should be room.
///
/// No step is too long to be stable; they are cut so that nothing that matters changes by more than about a
/// quarter in one. What they weigh together is kept to rounding.
pub fn grow(each: &[f64], much: &mut [f64], dt: f64, pieces: &[Vec<f64>], meets: impl Fn(usize, usize) -> Meet) -> Grown {
    let n = each.len();
    let mut done = Grown { kept: vec![1.0; n], ..Grown::default() };
    // Every pair: how fast, over what each weighs, and where what they make goes.
    let mut pairs: Vec<Pair> = Vec::new();
    for i in 0..n { for j in 0..=i {
        let (made, met) = (each[i] + each[j], meets(i, j));
        let whole = met.whole.min(made);
        let often = met.often * if i == j { 0.5 } else { 1.0 } / (each[i] * each[j]);
        if whole > each[n - 1] || !(often > 0.0) { continue; }
        let k = each.partition_point(|&m| m <= whole).clamp(1, n.max(2) - 1) - 1;
        // Of its weight, the part that goes to the lower.
        let low = if whole <= each[k] { 1.0 } else { ((each[k + 1] - whole) / (each[k + 1] - each[k]) * each[k] / whole).max(0.0) };
        let lost = if met.rest < pieces.len() { made - whole } else { 0.0 };
        pairs.push(Pair { i, j, often, k, goes: [low * (made - lost), (1.0 - low) * (made - lost)], lost, rest: met.rest });
    } }
    if pairs.is_empty() || !(dt > 0.0) { return done; }
    let mut gave = vec![0.0f64; pairs.len()];
    let all: f64 = much.iter().sum();
    let (mut left, mut h) = (dt, dt);
    while left > 0.0 && all > 0.0 {
        h = h.min(left);
        let was = much.to_vec();
        // Two parts, each stepped to its end: Alexander's (1977), right to the second order and with nothing left ringing.
        let first = along(&pairs, each, pieces, &was, &was, PART * h);
        let last = first.as_ref().and_then(|f| {
            let mut from = was.clone();
            gain(&pairs, each, pieces, f, (1.0 - PART) * h, &mut from);
            along(&pairs, each, pieces, &from, f, PART * h)
        });
        let (first, now, good) = match (first, last) { (Some(f), Some(l)) => (f, l, true), _ => (was.clone(), was.clone(), false) };
        let moved = (0..n).map(|k| (now[k] - was[k]).abs() / (was[k].max(now[k]) + 0.01 * all)).fold(0.0, f64::max);
        if !good || now.iter().any(|&x| x < -1e-12 * all) || moved > 0.4 {
            h *= 0.5;
            if h < 1e-14 * dt { break; }
            continue;
        }
        // What moved is what the pairs say, so that it is kept to rounding.
        let mut lost = vec![0.0; n];
        let mut to = was.clone();
        let mut broke = vec![0.0; pieces.len()];
        for (p, g) in pairs.iter().zip(&mut gave) {
            let met = h * p.often * ((1.0 - PART) * first[p.i].max(0.0) * first[p.j].max(0.0) + PART * now[p.i].max(0.0) * now[p.j].max(0.0));
            lost[p.i] += each[p.i] * met;
            lost[p.j] += each[p.j] * met;
            to[p.k] += p.goes[0] * met;
            to[p.k + 1] += p.goes[1] * met;
            if p.lost > 0.0 { broke[p.rest] += p.lost * met; }
            *g += met;
        }
        for (way, m) in pieces.iter().zip(&broke) {
            for k in 0..n { to[k] += way[k] * m; }
        }
        for k in 0..n {
            // What came in this step may have gone on in it.
            let stays = if to[k] > 0.0 { (1.0 - lost[k] / to[k]).clamp(0.0, 1.0) } else { 1.0 };
            done.kept[k] *= stays;
            much[k] = (to[k] - lost[k]).max(0.0);
        }
        // Where things break and stick many times over in a step, as much goes round as would be rounded off by more than the last place: put back evenly.
        let off = all / much.iter().sum::<f64>();
        much.iter_mut().for_each(|m| *m *= off);
        done.steps += 1;
        left -= h;
        if moved < 0.2 { h *= 1.6; }
    }
    for (p, met) in pairs.iter().zip(gave).filter(|g| g.1 > 0.0) {
        let mut give = |to: usize, m: f64| if m > 0.0 { done.gave.push((p.i as u32, p.j as u32, to as u32, m * met)); };
        give(p.k, p.goes[0]);
        give(p.k + 1, p.goes[1]);
        if p.lost > 0.0 { for (k, part) in pieces[p.rest].iter().enumerate() { give(k, part * p.lost); } }
    }
    done
}

/// Two weights; how often they meet, over what each weighs; the lower of the two weights the heaviest piece lies between, and what goes to each; and
/// what breaks off, and how.
struct Pair {
    i: usize,
    j: usize,
    often: f64,
    k: usize,
    goes: [f64; 2],
    lost: f64,
    rest: usize,
}

const PART: f64 = 1.0 - std::f64::consts::FRAC_1_SQRT_2;

/// Adds to `to` what `h` seconds of meeting among `now` bring.
fn gain(pairs: &[Pair], each: &[f64], pieces: &[Vec<f64>], now: &[f64], h: f64, to: &mut [f64]) {
    let mut broke = vec![0.0; pieces.len()];
    for p in pairs {
        let met = h * p.often * now[p.i] * now[p.j];
        to[p.i] -= each[p.i] * met;
        to[p.j] -= each[p.j] * met;
        to[p.k] += p.goes[0] * met;
        to[p.k + 1] += p.goes[1] * met;
        if p.lost > 0.0 { broke[p.rest] += p.lost * met; }
    }
    for (way, m) in pieces.iter().zip(&broke) {
        for (t, part) in to.iter_mut().zip(way) { *t += part * m; }
    }
}

/// What has `from` behind it and `h` seconds of its own meeting; Newton's, begun at `guess`.
fn along(pairs: &[Pair], each: &[f64], pieces: &[Vec<f64>], from: &[f64], guess: &[f64], h: f64) -> Option<Vec<f64>> {
    let n = each.len();
    let all: f64 = from.iter().sum();
    let mut now = guess.to_vec();
    let (mut m, mut broke) = (vec![0.0; n * n], vec![0.0; n * pieces.len()]);
    for _ in 0..12 {
        m.fill(0.0);
        broke.fill(0.0);
        for k in 0..n { m[k * n + k] = 1.0; }
        let mut b = from.to_vec();
        gain(pairs, each, pieces, &now, h, &mut b);
        for k in 0..n { b[k] -= now[k]; }
        for p in pairs {
            let (by_i, by_j) = (h * p.often * now[p.j], h * p.often * now[p.i]);
            for (to, part) in [(p.i, -each[p.i]), (p.j, -each[p.j]), (p.k, p.goes[0]), (p.k + 1, p.goes[1])] {
                m[to * n + p.i] -= part * by_i;
                m[to * n + p.j] -= part * by_j;
            }
            if p.lost > 0.0 {
                broke[p.rest * n + p.i] += p.lost * by_i;
                broke[p.rest * n + p.j] += p.lost * by_j;
            }
        }
        for (way, d) in pieces.iter().zip(broke.chunks(n)).filter(|(_, d)| d.iter().any(|&x| x != 0.0)) {
            for (row, &part) in m.chunks_mut(n).zip(way).filter(|(_, &part)| part != 0.0) {
                for (x, d) in row.iter_mut().zip(d) { *x -= part * d; }
            }
        }
        if !solve(&mut m, &mut b, n) { return None; }
        let mut most = 0.0f64;
        for k in 0..n { now[k] += b[k]; most = most.max(b[k].abs()); }
        if !most.is_finite() { return None; }
        if most < 1e-13 * all { return Some(now); }
    }
    None
}

/// Gauss's, the largest first in each column.
fn solve(m: &mut [f64], b: &mut [f64], n: usize) -> bool {
    for c in 0..n {
        let p = (c..n).max_by(|&x, &y| m[x * n + c].abs().total_cmp(&m[y * n + c].abs())).unwrap_or(c);
        if !(m[p * n + c].abs() > 0.0) { return false; }
        if p != c { for k in c..n { m.swap(p * n + k, c * n + k); } b.swap(p, c); }
        let (top, rest) = m.split_at_mut((c + 1) * n);
        let row = &top[c * n..];
        for r in 0..n - c - 1 {
            let f = rest[r * n + c] / row[c];
            if f == 0.0 { continue; }
            for k in c..n { rest[r * n + k] -= f * row[k]; }
            b[c + 1 + r] -= f * b[c];
        }
    }
    for c in (0..n).rev() {
        let s: f64 = (c + 1..n).map(|k| m[c * n + k] * b[k]).sum();
        b[c] = (b[c] - s) / m[c * n + c];
    }
    true
}
