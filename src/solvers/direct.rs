//! Every pull between a few bodies, one pair at a time, four pairs at once.
//!
//! [`super::gravity::Octree`] is for many bodies: it leaves pairs out. Up to a
//! few thousand it costs more than it saves, and where nothing may be left out
//! (a pass whose whole effect is a part in a thousand; an orbit followed for
//! 10^9 steps) it cannot be used at all. Each pair is worked out once and given
//! to both, so momentum is kept to rounding.
//!
//! The same loop has every distance in hand, so it also says who is near whom.

use crate::math::{v3, Vec3};
use crate::units::G;

pub const LANES: usize = 4;

/// Four numbers done with at once.
#[derive(Clone, Copy)]
#[repr(align(32))]
struct Four([f64; LANES]);
macro_rules! lanewise { ($($t:ident $f:ident $o:tt),*) => { $(impl std::ops::$t for Four {
    type Output = Four;
    #[inline(always)]
    fn $f(self, b: Four) -> Four { Four([self.0[0] $o b.0[0], self.0[1] $o b.0[1], self.0[2] $o b.0[2], self.0[3] $o b.0[3]]) }
})* } }
lanewise!(Add add +, Sub sub -, Mul mul *, Div div /);
impl Four {
    #[inline(always)]
    fn all(x: f64) -> Four { Four([x; LANES]) }
    #[inline(always)]
    fn sqrt(self) -> Four { Four([self.0[0].sqrt(), self.0[1].sqrt(), self.0[2].sqrt(), self.0[3].sqrt()]) }
    /// One where less, nought where not.
    #[inline(always)]
    fn less(self, b: Four) -> Four { let m = |k: usize| if self.0[k] < b.0[k] { 1.0 } else { 0.0 }; Four([m(0), m(1), m(2), m(3)]) }
    #[inline(always)]
    fn sum(self) -> f64 { (self.0[0] + self.0[1]) + (self.0[2] + self.0[3]) }
}

/// Runs a loop written in lanes on the widest unit the machine has. The lanes
/// are fixed, and no multiply-add is fused, so the bits are the same on any.
macro_rules! wide {
    ($(#[$m:meta])* fn $name:ident($($a:ident: $t:ty),*) $(-> $r:ty)? $body:block) => {
        $(#[$m])*
        fn $name($($a: $t),*) $(-> $r)? {
            #[inline(always)]
            fn go($($a: $t),*) $(-> $r)? $body
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2")]
                unsafe fn fast($($a: $t),*) $(-> $r)? { go($($a),*) }
                if std::is_x86_feature_detected!("avx2") {
                    // Safety: just asked for.
                    return unsafe { fast($($a),*) };
                }
            }
            go($($a),*)
        }
    };
}
pub(crate) use wide;

/// Four bodies: places, mass, and how far each looks.
#[derive(Clone, Copy)]
struct Block { x: Four, y: Four, z: Four, mass: Four, look: Four }

/// The pull on each of `n` bodies, m/s^2, and each pair nearer than what the
/// two look added together (`i < j`, in order). `of` gives a body's place, mass
/// and look; `soft` is a Plummer length, as [`super::gravity::GravityParams`]'s.
pub fn pulls(n: usize, soft: f64, of: impl Fn(usize) -> (Vec3, f64, f64)) -> (Vec<Vec3>, Vec<(u32, u32)>) {
    pulls_of(n, 0..n, soft, of)
}

/// The same for some of the pairs: those whose first is in `lines`.
pub fn pulls_of(n: usize, lines: std::ops::Range<usize>, soft: f64, of: impl Fn(usize) -> (Vec3, f64, f64)) -> (Vec<Vec3>, Vec<(u32, u32)>) {
    // Filled out to whole fours with bodies of no mass, far off.
    let (far, no) = (Four::all(1e30), Four::all(0.0));
    let mut c = vec![Block { x: far, y: far, z: far, mass: no, look: no }; n.div_ceil(LANES)];
    for i in 0..n {
        let (k, l) = (i / LANES, i % LANES);
        let (p, m, r) = of(i);
        c[k].x.0[l] = p.x;
        c[k].y.0[l] = p.y;
        c[k].z.0[l] = p.z;
        c[k].mass.0[l] = m;
        c[k].look.0[l] = r;
    }
    let mut a = vec![[no; 3]; c.len()];
    let mut near = Vec::new();
    rows(n, lines, soft * soft, &c, &mut a, &mut near);
    let on = (0..n).map(|i| { let (a, l) = (&a[i / LANES], i % LANES); v3(a[0].0[l], a[1].0[l], a[2].0[l]).scale(G) }).collect();
    (on, near)
}

wide! {
/// One over distance cubed, each pair once, and which pairs to look at.
fn rows(n: usize, lines: std::ops::Range<usize>, soft2: f64, c: &[Block], a: &mut [[Four; 3]], near: &mut Vec<(u32, u32)>) {
    let nought = Four::all(0.0);
    let one = Four::all(1.0);
    // So small a length that two in one place pull with nothing, not nought
    // over nought.
    let soft2 = Four::all(soft2 + 1e-60);
    for i in lines {
        let (g, l) = (i / LANES, i % LANES);
        let me = &c[g];
        let (xi, yi, zi) = (Four::all(me.x.0[l]), Four::all(me.y.0[l]), Four::all(me.z.0[l]));
        let (wi, hi) = (Four::all(me.mass.0[l]), Four::all(me.look.0[l]));
        let mut s = [nought; 3];
        // In its own four, those up to `i` count for nothing.
        let mut on = nought;
        for k in l + 1..LANES { on.0[k] = 1.0; }
        for (k, (q, a)) in c[g..].iter().zip(&mut a[g..]).enumerate() {
            let (dx, dy, dz) = (q.x - xi, q.y - yi, q.z - zi);
            // One is added where it counts for nothing, so nothing is over nought.
            let r2 = dx * dx + dy * dy + dz * dz + (one - on);
            let s2 = r2 + soft2;
            let f = on / (s2 * s2.sqrt());
            let (fx, fy, fz) = (dx * f, dy * f, dz * f);
            s = [s[0] + fx * q.mass, s[1] + fy * q.mass, s[2] + fz * q.mass];
            *a = [a[0] - fx * wi, a[1] - fy * wi, a[2] - fz * wi];
            let far = hi + q.look;
            let hit = r2.less(far * far) * on;
            if hit.sum() > 0.0 {
                for m in 0..LANES {
                    let j = (g + k) * LANES + m;
                    if hit.0[m] > 0.0 && j < n { near.push((i as u32, j as u32)); }
                }
            }
            on = one;
        }
        for k in 0..3 { a[g][k].0[l] += s[k].sum(); }
    }
}
}
