//! Many things of many weights that meet and make one: how many there are of each, later.
//!
//! Smoluchowski's (1916) sum over pairs, on weights that need not be evenly spaced. What two make falls between two of the weights and is
//! shared between them so that neither what they weigh nor how many they are is changed by it (Kovetz and Olund 1969).

/// What a [`grow`] did.
#[derive(Debug, Clone, Default)]
pub struct Grown {
    /// Of what each weight had, the part that is still what it was.
    pub kept: Vec<f64>,
    /// `(from, from, to, how much)`: what each pair gave each weight.
    pub gave: Vec<(u32, u32, u32, f64)>,
    pub steps: usize,
}

/// `much[k]` in things that weigh `each[k]` apiece (rising), after `dt`. `meets(i, j)`: how often one of each, both there once, come together and
/// stay, a second. What would be heavier than the last stays as it was: there should be room.
///
/// No step is too long to be stable; they are cut so that nothing that matters changes by more than about a
/// quarter in one. What they weigh together is kept to rounding.
pub fn grow(each: &[f64], much: &mut [f64], dt: f64, meets: impl Fn(usize, usize) -> f64) -> Grown {
    let n = each.len();
    let mut done = Grown { kept: vec![1.0; n], ..Grown::default() };
    // Every pair: how fast, over what each weighs, and where what they make goes.
    let mut pairs: Vec<Pair> = Vec::new();
    for i in 0..n { for j in 0..=i {
        let made = each[i] + each[j];
        if made > each[n - 1] { continue; }
        let rate = meets(i, j) * if i == j { 0.5 } else { 1.0 } / (each[i] * each[j]);
        if !(rate > 0.0) { continue; }
        let k = (each.partition_point(|&m| m <= made) - 1).min(n.max(2) - 2);
        // Of its weight, the part that goes to the lower.
        let low = (each[k + 1] - made) / (each[k + 1] - each[k]) * each[k] / made;
        pairs.push((i, j, rate, k, low));
    } }
    if pairs.is_empty() || !(dt > 0.0) { return done; }
    let mut gave = vec![[0.0f64; 2]; pairs.len()];
    let all: f64 = much.iter().sum();
    let (mut left, mut h) = (dt, dt);
    while left > 0.0 && all > 0.0 {
        h = h.min(left);
        let was = much.to_vec();
        // Two parts, each stepped to its end: Alexander's (1977), right to the second order and with nothing left ringing.
        let first = along(&pairs, each, &was, &was, PART * h);
        let last = first.as_ref().and_then(|f| {
            let mut from = was.clone();
            gain(&pairs, each, f, (1.0 - PART) * h, &mut from);
            along(&pairs, each, &from, f, PART * h)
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
        for (p, g) in pairs.iter().zip(&mut gave) {
            let &(i, j, rate, k, low) = p;
            let met = h * rate * ((1.0 - PART) * first[i].max(0.0) * first[j].max(0.0) + PART * now[i].max(0.0) * now[j].max(0.0));
            let made = each[i] + each[j];
            lost[i] += each[i] * met;
            lost[j] += each[j] * met;
            let (a, b) = (low * made * met, (1.0 - low) * made * met);
            (to[k], to[k + 1]) = (to[k] + a, to[k + 1] + b);
            (g[0], g[1]) = (g[0] + a, g[1] + b);
        }
        for k in 0..n {
            // What came in this step may have gone on in it.
            let stays = if to[k] > 0.0 { (1.0 - lost[k] / to[k]).clamp(0.0, 1.0) } else { 1.0 };
            done.kept[k] *= stays;
            much[k] = (to[k] - lost[k]).max(0.0);
        }
        done.steps += 1;
        left -= h;
        if moved < 0.2 { h *= 1.6; }
    }
    for (p, g) in pairs.iter().zip(gave) {
        for (to, g) in [p.3, p.3 + 1].into_iter().zip(g) {
            if g > 0.0 { done.gave.push((p.0 as u32, p.1 as u32, to as u32, g)); }
        }
    }
    done
}

/// Two weights, how fast they meet over what each weighs, the lower of the two weights what they make lies between, and its share.
type Pair = (usize, usize, f64, usize, f64);

const PART: f64 = 1.0 - std::f64::consts::FRAC_1_SQRT_2;

/// Adds to `to` what `h` seconds of meeting among `now` bring.
fn gain(pairs: &[Pair], each: &[f64], now: &[f64], h: f64, to: &mut [f64]) {
    for &(i, j, rate, k, low) in pairs {
        let met = h * rate * now[i] * now[j];
        let made = (each[i] + each[j]) * met;
        to[i] -= each[i] * met;
        to[j] -= each[j] * met;
        to[k] += low * made;
        to[k + 1] += (1.0 - low) * made;
    }
}

/// What has `from` behind it and `h` seconds of its own meeting; Newton's, begun at `guess`.
fn along(pairs: &[Pair], each: &[f64], from: &[f64], guess: &[f64], h: f64) -> Option<Vec<f64>> {
    let n = each.len();
    let all: f64 = from.iter().sum();
    let mut now = guess.to_vec();
    let mut m = vec![0.0; n * n];
    for _ in 0..12 {
        m.fill(0.0);
        for k in 0..n { m[k * n + k] = 1.0; }
        let mut b = from.to_vec();
        gain(pairs, each, &now, h, &mut b);
        for k in 0..n { b[k] -= now[k]; }
        for &(i, j, rate, k, low) in pairs {
            let (r, made) = (h * rate, each[i] + each[j]);
            for (to, part) in [(i, -each[i]), (j, -each[j]), (k, low * made), (k + 1, (1.0 - low) * made)] {
                m[to * n + i] -= part * r * now[j];
                m[to * n + j] -= part * r * now[i];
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
