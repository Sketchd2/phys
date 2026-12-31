//! The disc round a young star, made ready to be drawn: every ring and sector of it
//! gathered into one, since a ray goes in and out of a ring on either side of all
//! those within it.
//!
//! What is drawn between the middles of two rings is between what the two are. The
//! gas lies as the world says; the grains of all sizes in a piece are drawn as one
//! layer, as thick as makes their spread the same, weighed by how much light each
//! size stops. The light of the star reaches a place along a straight line from the
//! middle, through what of the disc is in the way, the mean all round.

use phys::chem::Phase;
use phys::math::Vec3;
use phys::view::DiscView;

use crate::optics::{Medium, Optics, Rgb, Stuff};

/// Rows of the first table a ring has: grains sending light on, and how thick they
/// lie; grains taking it; gas sending it on, and how thick it lies; what shines.
pub const ROWS: usize = 4;
/// How many slopes, height over distance, the star's light is followed at.
pub const SLOPES: usize = 64;
/// The steepest, and how the others come down to none: as the square.
pub const STEEPEST: f64 = 1.0;
/// Distances in the tables the card has.
pub const FINE: usize = 512;
/// The finest a turn is cut.
const ROUND: usize = 512;

/// One disc, for the card. Rings are counted from the middle, by where each one's own
/// middle is.
#[derive(Debug, Clone, Default)]
pub struct Disc {
    /// The middle, from the camera, and the disc's own axes, in the camera's; the last
    /// is up out of it.
    pub at: [f32; 3],
    pub axes: [[f32; 3]; 3],
    pub inner: f32,
    pub outer: f32,
    /// The thinnest and the thickest anything in it lies, over its distance.
    pub thin: f32,
    pub thick: f32,
    /// The star's light on it, over what the eye is used to, at one metre: to be divided
    /// by a distance squared. Set when what shines is known.
    pub light: [f32; 3],
    /// Middles of the rings, m.
    pub rings: Vec<f32>,
    pub around: usize,
    /// `rings * ROWS` rows of `around`.
    pub table: Vec<[f32; 4]>,
    /// How much is in the way of the star's light: a row for every ring's middle, by slope.
    pub shade: Vec<[f32; 4]>,
}

/// A piece as it is: the view of it, the angle in the whole disc it begins at, and
/// what it is made of.
pub struct Piece<'a> {
    pub view: &'a DiscView,
    pub from: f64,
    pub gas: Stuff<'a>,
    pub grains: Vec<Stuff<'a>>,
    /// What a black body as warm shines, over what the eye is used to.
    pub glow: Rgb,
}

/// What stands over a square metre of a piece.
#[derive(Clone, Copy, Default)]
struct Column {
    /// Optical depths straight through.
    sends: Rgb,
    takes: Rgb,
    settled: f64,
    gas: Rgb,
    high: f64,
    glow: Rgb,
}

impl Column {
    fn of(p: &Piece, optics: &dyn Optics) -> Column {
        let v = p.view;
        let (mut sends, mut takes, mut spread, mut all) = ([0.0; 3], [0.0; 3], 0.0, 0.0);
        for (g, stuff) in v.grains.iter().zip(&p.grains) {
            let m = optics.grains(stuff, g.size);
            let mut stops = 0.0;
            for k in 0..3 {
                sends[k] += m.scatters[k] * g.mass;
                takes[k] += m.absorbs[k] * g.mass;
                stops += (m.scatters[k] + m.absorbs[k]) * g.mass / 3.0;
            }
            spread += stops * g.settled * g.settled;
            all += stops;
        }
        // The gas in it is thin enough that a metre of it says what a kilogram does.
        let Medium { scatters, .. } = optics.medium(&p.gas);
        let gas = scatters.map(|x| x / p.gas.density.max(1e-300) * v.gas);
        let settled = if all > 0.0 { (spread / all).sqrt() } else { v.thickness };
        Column { sends, takes, settled, gas, high: v.thickness, glow: p.glow }
    }

    /// Stopped by a metre at height `z`.
    fn stops(&self, z: f64) -> Rgb {
        let layer = |h: f64| if h > 0.0 { (-0.5 * (z / h).powi(2)).exp() / (h * (std::f64::consts::TAU).sqrt()) } else { 0.0 };
        let (g, a) = (layer(self.settled), layer(self.high));
        std::array::from_fn(|k| (self.sends[k] + self.takes[k]) * g + self.gas[k] * a)
    }

    fn mean(of: &[Column]) -> Column {
        let n = of.len().max(1) as f64;
        let mut out = Column::default();
        let (mut s, mut h) = (0.0, 0.0);
        for c in of {
            for k in 0..3 {
                out.sends[k] += c.sends[k] / n;
                out.takes[k] += c.takes[k] / n;
                out.gas[k] += c.gas[k] / n;
            }
            s += c.settled * c.settled / n;
            h += c.high * c.high / n;
        }
        (out.settled, out.high) = (s.sqrt(), h.sqrt());
        out
    }
}

/// The slope of a column of the shade, and the column of a slope.
fn slope(j: usize) -> f64 {
    STEEPEST * (j as f64 / (SLOPES - 1) as f64).powi(2)
}

impl Disc {
    /// All of it out of its pieces, which are of one disc. The card's axes are given it
    /// after.
    pub fn of(pieces: &[Piece], optics: &dyn Optics) -> Option<Disc> {
        let mut pieces: Vec<&Piece> = pieces.iter().filter(|p| p.view.outer > p.view.inner && p.view.inner >= 0.0 && p.view.span > 0.0).collect();
        pieces.sort_by(|a, b| a.view.inner.total_cmp(&b.view.inner));
        // Those that begin at one distance, near enough, are of one ring.
        let mut rings: Vec<Vec<&Piece>> = Vec::new();
        for p in pieces {
            match rings.last_mut().filter(|r| p.view.inner - r[0].view.inner < 1e-6 * p.view.outer) {
                Some(r) => r.push(p),
                None => rings.push(vec![p]),
            }
        }
        let first = rings.first()?;
        let turn = std::f64::consts::TAU;
        let finest = rings.iter().flatten().map(|p| p.view.span).fold(turn, f64::min);
        let around = if finest >= turn * (1.0 - 1e-9) { 1 } else { ((2.0 * turn / finest).ceil() as usize).clamp(8, ROUND) };
        let mut out = Disc {
            inner: first[0].view.inner as f32,
            outer: rings.iter().flatten().map(|p| p.view.outer).fold(0.0, f64::max) as f32,
            thin: f32::INFINITY,
            around,
            ..Default::default()
        };
        let mut means: Vec<(f64, f64, f64, Column)> = Vec::new();
        for r in &rings {
            let (inner, outer) = (r[0].view.inner, r.iter().map(|p| p.view.outer).fold(0.0, f64::max));
            let middle = 0.5 * (inner + outer);
            let columns: Vec<Column> = r.iter().map(|p| Column::of(p, optics)).collect();
            let row: Vec<Column> = (0..around)
                .map(|k| {
                    let angle = (k as f64 + 0.5) / around as f64 * turn;
                    let within = |p: &&Piece| (angle - p.from).rem_euclid(turn) <= p.view.span;
                    r.iter().position(within).map(|i| columns[i]).unwrap_or_default()
                })
                .collect();
            for c in &columns {
                for h in [c.settled, c.high] {
                    if h > 0.0 {
                        out.thin = out.thin.min((h / middle) as f32);
                        out.thick = out.thick.max((h / middle) as f32);
                    }
                }
            }
            let four = |c: Rgb, w: f64| [c[0] as f32, c[1] as f32, c[2] as f32, w as f32];
            out.table.extend(row.iter().map(|c| four(c.sends, c.settled)));
            out.table.extend(row.iter().map(|c| four(c.takes, 0.0)));
            out.table.extend(row.iter().map(|c| four(c.gas, c.high)));
            out.table.extend(row.iter().map(|c| four(c.glow, 0.0)));
            out.rings.push(middle as f32);
            means.push((inner, middle, outer, Column::mean(&row)));
        }
        if !(out.thick > 0.0) {
            return None;
        }
        // Out from the star, ring by ring, at each slope.
        for (i, m) in means.iter().enumerate() {
            for j in 0..SLOPES {
                let s = slope(j);
                let mut way = [0.0; 3];
                let mut through = |c: &Column, a: f64, b: f64| {
                    // The layer thins as the ray climbs through it, across even one ring.
                    const N: usize = 4;
                    for n in 0..N {
                        let r = a + (b - a) * (n as f64 + 0.5) / N as f64;
                        let x = c.stops(s * r);
                        for k in 0..3 {
                            way[k] += x[k] * (b - a) / N as f64 * (1.0 + s * s).sqrt();
                        }
                    }
                };
                for (a, _, b, c) in &means[..i] {
                    through(c, *a, *b);
                }
                through(&m.3, m.0, m.1);
                out.shade.push([way[0] as f32, way[1] as f32, way[2] as f32, 0.0]);
            }
        }
        Some(out)
    }

    /// The two tables as the card has them: at [`FINE`] distances, each the same share
    /// further than the one before, so that where a place is in them is a logarithm and
    /// not a search. The first is `FINE * ROWS` rows of `around`, the second `FINE` of
    /// [`SLOPES`].
    pub fn laid(&self) -> (Vec<[f32; 4]>, Vec<[f32; 4]>) {
        let (mut table, mut shade) = (vec![[0.0; 4]; FINE * ROWS * self.around], Vec::with_capacity(FINE * SLOPES));
        let mix = |a: [f32; 4], b: [f32; 4], f: f32| -> [f32; 4] {
            let mut out: [f32; 4] = std::array::from_fn(|k| a[k] * (1.0 - f) + b[k] * f);
            // Nothing has no thickness: what is beside it does.
            if a[3] == 0.0 || b[3] == 0.0 {
                out[3] = a[3].max(b[3]);
            }
            out
        };
        for n in 0..FINE {
            let r = self.near() * (self.outer / self.near()).powf((n as f32 + 0.5) / FINE as f32);
            let up = self.rings.partition_point(|x| *x <= r);
            let (a, b) = (up.saturating_sub(1), up.min(self.rings.len() - 1));
            let f = if b > a { (r - self.rings[a]) / (self.rings[b] - self.rings[a]) } else { 0.0 };
            for row in 0..ROWS {
                for k in 0..self.around {
                    let of = |ring: usize| self.table[(ring * ROWS + row) * self.around + k];
                    table[(n * ROWS + row) * self.around + k] = mix(of(a), of(b), f);
                }
            }
            shade.extend((0..SLOPES).map(|j| mix(self.shade[a * SLOPES + j], self.shade[b * SLOPES + j], f)));
        }
        (table, shade)
    }

    /// Where the tables begin: the inner edge, or near enough the middle.
    pub fn near(&self) -> f32 {
        self.inner.max(1e-4 * self.outer)
    }

    /// How much is in the way of the star's light at this ring's middle, at a slope.
    pub fn shaded(&self, ring: usize, height_over_distance: f64) -> [f32; 3] {
        let x = (height_over_distance.abs() / STEEPEST).min(1.0).sqrt() * (SLOPES - 1) as f64;
        let (j, f) = ((x as usize).min(SLOPES - 2), 0.0f32.max((x - (x as usize).min(SLOPES - 2) as f64) as f32));
        std::array::from_fn(|k| self.shade[ring * SLOPES + j][k] * (1.0 - f) + self.shade[ring * SLOPES + j + 1][k] * f)
    }
}

/// The angle, in a disc whose axes are `x` and `y`, that `v` lies at.
pub fn angle_of(v: Vec3, x: Vec3, y: Vec3) -> f64 {
    v.dot(y).atan2(v.dot(x))
}

/// What grains are of, where nobody has said: what of the node could be solid.
pub fn grains_of<'a>(node: &Stuff<'a>) -> Stuff<'a> {
    let pools: Vec<_> = node.pools.iter().filter(|p| p.1 != Phase::Gas).cloned().collect();
    let mut elements = node.elements;
    elements[phys::units::CoarseElement::Hydrogen as usize] = 0.0;
    elements[phys::units::CoarseElement::Helium as usize] = 0.0;
    Stuff { elements, pools, density: 0.0, temperature: node.temperature }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optics::Surface;
    use phys::math::v3;
    use phys::view::GrainsView;

    /// A square metre a kilogram of grains, half of it sent on; gas that does nothing.
    struct Plain;
    impl Optics for Plain {
        fn says(&self) -> &'static str { "" }
        fn surface(&self, _: &Stuff) -> Surface { Surface { albedo: [0.5; 3], rough: 1.0, metal: 0.0 } }
        fn medium(&self, _: &Stuff) -> Medium { Medium { absorbs: [0.0; 3], scatters: [0.0; 3], index: 1.0 } }
        fn grains(&self, _: &Stuff, _: f64) -> Medium { Medium { absorbs: [0.5; 3], scatters: [0.5; 3], index: 1.0 } }
    }

    fn ring(inner: f64, outer: f64, from: f64, span: f64, mass: f64) -> DiscView {
        DiscView {
            middle: Vec3::ZERO, up: v3(0.0, 0.0, 1.0), start: v3(1.0, 0.0, 0.0), inner, outer, from, span, gas: 100.0 * mass, thickness: 0.05 * outer,
            grains: vec![GrainsView { size: 1e-6, mass, settled: 0.05 * 0.5 * (inner + outer), of: vec![] }],
        }
    }

    fn made(views: &[DiscView]) -> Disc {
        let pieces: Vec<Piece> = views.iter().map(|v| Piece { view: v, from: v.from, gas: Stuff { density: 1.0, ..Default::default() }, grains: vec![Stuff::default()], glow: [0.0; 3] }).collect();
        Disc::of(&pieces, &Plain).expect("it is a disc")
    }

    /// `2 h^2`-wide layers of a height that goes with the distance: what is in the way
    /// at a slope `s` is `mass * ln(b / a) / (h sqrt(2 pi)) * exp(-s^2 / 2 h^2)`, `h` over the distance.
    #[test]
    fn the_stars_light_is_stopped_as_the_sum_says() {
        let n = 200;
        let edge = |k: usize| 1.0 * 10f64.powf(k as f64 / n as f64);
        let d = made(&(0..n).map(|k| ring(edge(k), edge(k + 1), 0.0, std::f64::consts::TAU, 0.2)).collect::<Vec<_>>());
        assert_eq!((d.rings.len(), d.around), (n, 1));
        for s in [0.0f64, 0.03, 0.08, 0.15] {
            let want = 0.2 * 10f64.ln() / (0.05 * std::f64::consts::TAU.sqrt()) * (-0.5 * (s / 0.05f64).powi(2)).exp() * (1.0 + s * s).sqrt();
            let got = d.shaded(n - 1, s)[0] as f64;
            println!("  slope {s}: {got:.4} in the way, and {want:.4}");
            assert!((got - want).abs() < 0.02 * want.max(0.3), "{got} for {want}");
        }
    }

    /// A sector is where it is said to be, over the turn's end too, and leaves the rest.
    #[test]
    fn a_sector_is_where_it_lies() {
        let q = 0.25 * std::f64::consts::TAU;
        let d = made(&[ring(1.0, 2.0, 3.5 * q, q, 1.0), ring(1.0, 2.0, 0.5 * q, 3.0 * q, 7.0)]);
        assert_eq!(d.rings.len(), 1);
        for k in 0..d.around {
            let a = (k as f64 + 0.5) / d.around as f64 * 4.0;
            let want = if !(0.5..=3.5).contains(&a) { 0.5 } else { 3.5 };
            assert!((d.table[k][0] - want).abs() < 1e-6, "at {a} quarters it is {}", d.table[k][0]);
        }
    }
}
