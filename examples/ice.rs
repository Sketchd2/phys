//! What holds an ice of one kind of molecule together, how a molecule leaves it, and what a face of it costs: from the electrons alone,
//! with no crystal given (`runs/ices/README.md`; `docs/PLAY.md` Phase 6, items 16, 20 and 26).
//!
//! ```sh
//! cargo run --release --example ice -- MOLECULE.txt OUT SOLVER [ARGUMENT..]
//! cd gpu && cargo run --release --example ice -- MOLECULE.txt OUT partner/rev-df2 with/TURNS/faces   # the card's solver in it
//! ```
//! `SOLVER BOXES.txt DIRECTORY [ARGUMENT..] NAME..` answers for the electrons, as for `phys-substance`. `MOLECULE.txt` holds `molecule NAME ATOMS`
//! and a line `Z x y z` an atom, bohr, near enough to come to rest; or `box NAME A,B,C ATOMS`, a crystal to begin with, and then the molecule.
//!
//! 1. **The molecule by itself** comes to rest; its waves.
//! 2. **How it lies.** Four molecules a box, their middles where equal balls pack closest, turned as it falls: `STARTS` (3) such starts.
//!    Each is pushed together till its energy rises, comes to rest, and is pushed on as it settles. The lowest is kept, and how far the others are above it is said.
//!    What does not fit is not found: other packings, more molecules than four, a box that is no cube.
//! 3. **How much room it takes**: it rests at boxes 3% apart till the lowest is between two others: the hold, the room, the stiffness.
//!    There each atom is moved both ways for the crystal's waves (most of the time; `WAVES=0` for none). Where one grows, the crystal stands on a
//!    ridge: it is pushed off both ways, let down, and this is done again, `ROUNDS` (3) times at most.
//! 4. **A face**: the same, repeated, with a gap in it, at five gaps: the cost of a face (J/m^2), and the pull with which two faces part.
//! 5. **The vapour over it**, from its waves, with the gas
//!    an ideal one of turning, swinging molecules. The box is small, and the three waves that move it whole are given the middling
//!    strength of the nine softest others. No molecule turns freely in it, which a methane or a carbon monoxide near melting does.
//!
//! Every solve is kept in `OUT/solved` and asked for once, so the same command goes on where it was. What is found goes to `OUT/said.txt`.

use phys::chem::elements::Element;
use phys::electrons::linalg::{eigh, Matrix};
use phys::liquid::{AMU, K_B};
use phys::rng::{Purpose, Stream};
use std::fmt::Write;

type V = [f64; 3];
const KCAL: f64 = 627.509474;
const BOHR: f64 = 0.529177210903e-10;
const HARTREE: f64 = 4.3597447222e-18;
/// How stiffly a molecule is taken to sit among others before anything is known, hartree a square bohr: only the first steps hang on it.
const SEAT: f64 = 0.005;
/// A wave that grows faster than this, kelvin, says that the crystal stands on a ridge and not in a valley.
const GROWS: f64 = 20.0;
/// How far an atom is moved to feel its pull, bohr.
const NUDGE: f64 = 0.05;

fn off(a: V, b: V) -> V {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: V, b: V) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn far(a: V, b: V) -> f64 {
    dot(off(a, b), off(a, b)).sqrt()
}

/// What the electrons said of an arrangement: energy, its slopes, and the other functionals' energies.
#[derive(Clone)]
struct Said {
    energy: f64,
    slope: Vec<V>,
    others: Vec<(String, f64)>,
}

struct Electrons {
    out: String,
    solver: Vec<String>,
    z: Vec<usize>,
}

impl Electrons {
    /// Solves what of these is not solved yet; `sides` of nothing is a molecule by itself. None is one that did not settle.
    fn ask(&self, list: &[(String, V, Vec<V>)]) -> Vec<Option<Said>> {
        let solved = format!("{}/solved", self.out);
        let left: Vec<_> = list.iter().filter(|(name, ..)| !std::path::Path::new(&format!("{solved}/{name}.txt")).exists()).collect();
        if !left.is_empty() {
            let mut text = String::new();
            for (name, s, at) in &left {
                let edge = if s[0] == 0.0 { "0".into() } else { format!("{:.10},{:.10},{:.10}", s[0], s[1], s[2]) };
                writeln!(text, "box {name} {edge} {}", at.len()).expect("text");
                at.iter().enumerate().for_each(|(i, x)| writeln!(text, "{} {:.10} {:.10} {:.10}", self.z[i % self.z.len()], x[0], x[1], x[2]).expect("text"));
            }
            let file = format!("{}/asked.txt", self.out);
            std::fs::write(&file, &text).expect("what is asked");
            let end = std::process::Command::new(&self.solver[0]).arg(&file).arg(&solved).args(&self.solver[1..]).args(left.iter().map(|l| &l.0)).status().expect("the solver can be run");
            assert!(end.success(), "the solver ended badly; run the same again");
        }
        list.iter()
            .map(|(name, _, at)| {
                let text = std::fs::read_to_string(format!("{solved}/{name}.txt")).unwrap_or_else(|e| panic!("{name}: {e}"));
                let number = |w: &str| w.parse::<f64>().expect("a number");
                let mut said = Said { energy: f64::NAN, slope: Vec::new(), others: Vec::new() };
                let mut settled = false;
                for l in text.lines() {
                    match &l.split_whitespace().collect::<Vec<_>>()[..] {
                        ["energy", e] => said.energy = number(e),
                        ["converged", yes, ..] => settled = *yes == "true",
                        ["gradient", x, y, z] => said.slope.push([number(x), number(y), number(z)]),
                        ["other", name, e] => said.others.push((name.to_string(), number(e))),
                        _ => {}
                    }
                }
                (settled && said.slope.len() == at.len()).then_some(said)
            })
            .collect()
    }

    /// An arrangement's nearest rest, its box held: by what `stiff` says and what the slopes teach of it.
    fn rest(&self, name: &str, sides: V, from: &[V], mut stiff: Matrix, most: usize, gentle: f64) -> Option<(Vec<V>, Said, Matrix)> {
        let n = 3 * from.len();
        let mut best = (from.to_vec(), self.ask(&[(format!("{name}-00z"), sides, from.to_vec())]).remove(0)?);
        let hardest = |s: &Said| s.slope.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        let mut short = 1.0;
        for k in 1..=most {
            if hardest(&best.1) < gentle {
                break;
            }
            let (values, by) = eigh(&stiff);
            let g: Vec<f64> = best.1.slope.iter().flatten().copied().collect();
            let mut step = vec![0.0; n];
            for (q, v) in values.iter().enumerate() {
                let along: f64 = (0..n).map(|i| by.a[i * n + q] * g[i]).sum();
                (0..n).for_each(|i| step[i] -= by.a[i * n + q] * along / v.abs().max(0.25 * SEAT));
            }
            let long = step.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            let by = short * (0.5 / long).min(1.0);
            step.iter_mut().for_each(|s| *s *= by);
            let to = carried(&best.0, &step, self.z.len());
            // What was done and not what was meant: a turn is no straight line.
            let step: Vec<f64> = to.iter().zip(&best.0).flat_map(|(a, b)| off(*a, *b)).collect();
            let Some(said) = self.ask(&[(format!("{name}-{k:02}z"), sides, to.clone())]).remove(0) else {
                short *= 0.5;
                continue;
            };
            // What the change of the slopes says of the stiffness (Broyden, Fletcher, Goldfarb and Shanno).
            let y: Vec<f64> = said.slope.iter().flatten().zip(&g).map(|(a, b)| a - b).collect();
            let sy: f64 = step.iter().zip(&y).map(|(a, b)| a * b).sum();
            if sy > 1e-9 {
                let bs: Vec<f64> = (0..n).map(|i| (0..n).map(|j| stiff.a[i * n + j] * step[j]).sum()).collect();
                let sbs: f64 = step.iter().zip(&bs).map(|(a, b)| a * b).sum();
                (0..n).for_each(|i| (0..n).for_each(|j| stiff.a[i * n + j] += y[i] * y[j] / sy - bs[i] * bs[j] / sbs));
            }
            if said.energy < best.1.energy + 2e-6 {
                (best, short) = ((to, said), 1.0);
            } else {
                short *= 0.4;
            }
        }
        Some((best.0, best.1, stiff))
    }

    /// The slopes' answer to each atom's moving, both ways where both were solved.
    fn stiffness(&self, name: &str, sides: V, at: &[V], rest: &Said, batch: usize) -> Matrix {
        let n = 3 * at.len();
        let moved = |sign: f64| {
            let list: Vec<_> = (0..n).map(|q| {
                let mut x = at.to_vec();
                x[q / 3][q % 3] += sign * NUDGE;
                (format!("{name}{}{q:03}z", if sign > 0.0 { "p" } else { "m" }), sides, x)
            }).collect();
            list.chunks(batch).flat_map(|l| self.ask(l)).collect::<Vec<_>>()
        };
        let (up, down) = (moved(1.0), moved(-1.0));
        let mut h = Matrix::zeros(n);
        for q in 0..n {
            let (a, b, by) = match (&up[q], &down[q]) {
                (Some(a), Some(b)) => (a, b, 2.0),
                (Some(a), None) => (a, rest, 1.0),
                (None, Some(b)) => (rest, b, 1.0),
                _ => panic!("{name}: neither way of {q} settled"),
            };
            for i in 0..n {
                let k = (a.slope[i / 3][i % 3] - b.slope[i / 3][i % 3]) / (by * NUDGE);
                h.a[q * n + i] += 0.5 * k;
                h.a[i * n + q] += 0.5 * k;
            }
        }
        h
    }
}

/// Each molecule moved as `step` says, its turning done as a turn: along a straight line it would be stretched.
fn carried(at: &[V], step: &[f64], atoms: usize) -> Vec<V> {
    let mut out = Vec::with_capacity(at.len());
    for (m, x) in at.chunks_exact(atoms).enumerate() {
        let s = |i: usize| -> V { std::array::from_fn(|k| step[3 * (atoms * m + i) + k]) };
        let mean = |f: &dyn Fn(usize) -> V| -> V { std::array::from_fn(|k| (0..atoms).map(|i| f(i)[k]).sum::<f64>() / atoms as f64) };
        let (middle, shift) = (mean(&|i| x[i]), mean(&s));
        let r: Vec<V> = x.iter().map(|x| off(*x, middle)).collect();
        // The turn nearest to it: `sum r x s` over the spread about each axis.
        let mut spread = Matrix::zeros(3);
        r.iter().for_each(|r| (0..9).for_each(|q| spread.a[q] += if q / 3 == q % 3 { dot(*r, *r) } else { 0.0 } - r[q / 3] * r[q % 3]));
        let push: V = (0..atoms).map(|i| cross(r[i], off(s(i), shift))).fold([0.0; 3], |a, b| std::array::from_fn(|k| a[k] + b[k]));
        let (values, by) = eigh(&spread);
        let mut w = [0.0; 3];
        for q in (0..3).filter(|q| values[*q] > 1e-3) {
            let along: f64 = (0..3).map(|k| by.a[k * 3 + q] * push[k]).sum();
            (0..3).for_each(|k| w[k] += by.a[k * 3 + q] * along / values[q]);
        }
        let angle = dot(w, w).sqrt().max(1e-12);
        let axis = w.map(|x| x / angle);
        for i in 0..atoms {
            let bent = off(off(s(i), shift), cross(w, r[i]));
            let v: V = std::array::from_fn(|k| r[i][k] + bent[k]);
            let (c, side) = (dot(axis, v) * (1.0 - angle.cos()), cross(axis, v));
            out.push(std::array::from_fn(|k| middle[k] + shift[k] + v[k] * angle.cos() + side[k] * angle.sin() + axis[k] * c));
        }
    }
    out
}

/// The waves of a stiffness, kelvin, softest (by size) first; below nothing for one that grows.
fn waves(h: &Matrix, mass: &[f64]) -> Vec<f64> {
    shapes(h, mass).0
}

/// The same, and of those that grow the sum of how they move the atoms, the farthest by one; nothing where none does.
fn shapes(h: &Matrix, mass: &[f64]) -> (Vec<f64>, Option<Vec<f64>>) {
    let (n, m) = (h.n, |i: usize| mass[i / 3 % mass.len()].sqrt());
    let w = Matrix { n, a: (0..n * n).map(|x| h.a[x] / (m(x / n) * m(x % n))).collect() };
    let (values, by) = eigh(&w);
    let mut w: Vec<f64> = values.iter().map(|x| x.signum() * x.abs().sqrt() / K_B).collect();
    let mut along = vec![0.0; n];
    // Below this a wave is the three that move all, or too near to nothing to go by.
    for q in (0..n).filter(|q| w[*q] < -GROWS) {
        (0..n).for_each(|i| along[i] += by.a[i * n + q] / m(i));
    }
    let long = along.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    along.iter_mut().for_each(|x| *x /= long);
    w.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    (w, (long > 0.0).then_some(along))
}

/// A wave's free energy, kelvin.
fn swing(w: f64, t: f64) -> f64 {
    let w = w.abs().max(1.0);
    0.5 * w + t * (-(-w / t).exp()).ln_1p()
}

/// In how many ways a molecule can be turned onto itself.
fn alike(z: &[usize], at: &[V]) -> usize {
    let n = z.len();
    let hand = |p: &[usize]| {
        let o = |k: usize| off(at[p[k]], at[p[0]]);
        dot(o(1), cross(o(2), o(3)))
    };
    let mut corner = None;
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                for d in c + 1..n {
                    if hand(&[a, b, c, d]).abs() > 0.3 {
                        corner = Some([a, b, c, d]);
                    }
                }
            }
        }
    }
    fn go(k: usize, to: &mut Vec<usize>, z: &[usize], at: &[V], done: &mut dyn FnMut(&[usize])) {
        if k == z.len() {
            return done(to);
        }
        for j in 0..z.len() {
            if z[j] == z[k] && !to.contains(&j) && (0..k).all(|i| (far(at[i], at[k]) - far(at[to[i]], at[j])).abs() < 0.05) {
                to.push(j);
                go(k + 1, to, z, at, done);
                to.pop();
            }
        }
    }
    let mut ways = 0;
    go(0, &mut Vec::new(), z, at, &mut |to| {
        if corner.is_none_or(|c| hand(&c) * hand(&c.map(|i| to[i])) > 0.0) {
            ways += 1;
        }
    });
    ways
}

/// A turn drawn with no way favoured: its three rows.
fn turn(s: &mut Stream) -> [V; 3] {
    let mut q: [f64; 4] = std::array::from_fn(|_| s.normal());
    let n = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    q.iter_mut().for_each(|x| *x /= n);
    let [w, x, y, z] = q;
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// A crystal's box: every molecule is carried whole when its sides change.
#[derive(Clone)]
struct Ice {
    sides: V,
    at: Vec<V>,
    atoms: usize,
}

impl Ice {
    fn room(&self) -> f64 {
        self.sides.iter().product()
    }
    fn molecules(&self) -> usize {
        self.at.len() / self.atoms
    }
    fn sized(&self, by: f64) -> Ice {
        let at = self.at.chunks_exact(self.atoms).flat_map(|m| {
            let middle: V = std::array::from_fn(|k| m.iter().map(|x| x[k]).sum::<f64>() / m.len() as f64);
            m.iter().map(move |x| std::array::from_fn(|k| x[k] + (by - 1.0) * middle[k])).collect::<Vec<V>>()
        }).collect();
        Ice { sides: self.sides.map(|s| s * by), at, atoms: self.atoms }
    }
    /// How near two molecules' atoms come.
    fn nearest(&self) -> f64 {
        let mut least = f64::INFINITY;
        for (i, a) in self.at.iter().enumerate() {
            for (j, b) in self.at.iter().enumerate() {
                for c in 0..27 {
                    let step = [c / 9, c / 3 % 3, c % 3].map(|k| k as f64 - 1.0);
                    if i / self.atoms != j / self.atoms || step != [0.0; 3] {
                        least = least.min(far(*a, std::array::from_fn(|k| b[k] + step[k] * self.sides[k])));
                    }
                }
            }
        }
        least
    }
}

pub fn run(args: Vec<String>) {
    let [given, out, solver @ ..] = &args[..] else { panic!("ice MOLECULE.txt OUT SOLVER [ARGUMENT..]") };
    std::fs::create_dir_all(format!("{out}/solved")).expect("a directory");
    // `FROM=3 STARTS=9` are nine starts after the first three.
    let setting = |name: &str, or: usize| std::env::var(name).map_or(or, |v| v.parse().expect("a count"));
    let text = std::fs::read_to_string(given).unwrap_or_else(|e| panic!("{given}: {e}"));
    let (mut molecule, mut begun) = (None, None);
    let mut lines = text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        let n: usize = h[h.len() - 1].parse().expect("a count");
        let rows: Vec<Vec<f64>> = lines.by_ref().take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
        let at: Vec<V> = rows.iter().map(|r| [r[1], r[2], r[3]]).collect();
        match h[0] {
            "molecule" => molecule = Some((h[1].to_string(), rows.iter().map(|r| r[0] as usize).collect::<Vec<_>>(), at)),
            _ => begun = Some((h[2].split(',').map(|x| x.parse().expect("a side")).collect::<Vec<f64>>(), at)),
        }
    }
    let (name, z, at) = molecule.expect("a molecule");
    let atoms = z.len();
    let mass: Vec<f64> = z.iter().map(|z| Element(*z as u8).weight().expect("a mass") * AMU).collect();
    let electrons = Electrons { out: out.clone(), solver: solver.to_vec(), z: z.clone() };
    let mut said = String::new();
    let mut say = |line: String| {
        println!("{line}");
        said += &line;
        said += "\n";
        std::fs::write(format!("{out}/said.txt"), &said).expect("what was found");
    };

    // 1. By itself.
    let open = [0.0; 3];
    let mut stiff = Matrix::identity(3 * atoms);
    stiff.a.iter_mut().for_each(|x| *x *= 0.7);
    let (own, alone, _) = electrons.rest("lone", open, &at, stiff, 30, 1e-4).expect("a molecule by itself");
    let middle: V = std::array::from_fn(|k| own.iter().zip(&mass).map(|(x, m)| x[k] * m).sum::<f64>() / mass.iter().sum::<f64>());
    let own: Vec<V> = own.iter().map(|x| off(*x, middle)).collect();
    let held = electrons.stiffness("lonew", open, &own, &alone, 6 * atoms);
    let mut inertia = Matrix::zeros(3);
    for (x, m) in own.iter().zip(&mass) {
        (0..9).for_each(|q| inertia.a[q] += m * (if q / 3 == q % 3 { dot(*x, *x) } else { 0.0 } - x[q / 3] * x[q % 3]));
    }
    let turns: Vec<f64> = eigh(&inertia).0.into_iter().filter(|i| *i > 1.0 * AMU * 1e-2).collect();
    let free = 3 + turns.len();
    let (ways, lone) = (alike(&z, &own), waves(&held, &mass));
    say(format!("{name}: by itself {:.10} hartree, waves {} K, turned onto itself in {ways} ways", alone.energy, lone[free..].iter().map(|w| format!("{w:.0}")).collect::<Vec<_>>().join(" ")));

    // What the molecules' own bonds are stiff by, each turned as its molecule is, and the seat.
    let first = |ice: &Ice| {
        let n = 3 * ice.at.len();
        let mut h = Matrix::zeros(n);
        (0..n).for_each(|i| h.a[i * n + i] = SEAT);
        for (m, x) in ice.at.chunks_exact(atoms).enumerate() {
            let r = onto(&own, x);
            for i in 0..3 * atoms {
                for j in 0..3 * atoms {
                    let of: f64 = (0..9).map(|q| r[i % 3][q / 3] * held.a[(i / 3 * 3 + q / 3) * 3 * atoms + j / 3 * 3 + q % 3] * r[j % 3][q % 3]).sum();
                    h.a[(3 * atoms * m + i) * n + 3 * atoms * m + j] += of;
                }
            }
        }
        h
    };
    let hold = |s: &Said, ice: &Ice| (alone.energy - s.energy / ice.molecules() as f64) * KCAL;

    // 2. How it lies.
    let given = begun.is_some();
    let (mut ice, mut now, mut learned) = if let Some((sides, at)) = begun {
        let sides = [sides[0], sides[1 % sides.len()], sides[2 % sides.len()]];
        let at = at.chunks_exact(atoms).flat_map(|m| m.iter().map(|x| std::array::from_fn(|k| x[k] - sides[k] * ((x[k] - m[0][k]) / sides[k]).round())).collect::<Vec<V>>()).collect();
        let ice = Ice { sides, at, atoms };
        let (x, s, h) = electrons.rest("find0", ice.sides, &ice.at, first(&ice), 30, 6e-4).expect("the crystal given");
        say(format!("the crystal given: holds {:.3} kcal/mol a molecule as it was given a box", hold(&s, &ice)));
        (Ice { at: x, ..ice }, s, h)
    } else {
        let mut found: Vec<(Ice, Said, Matrix)> = Vec::new();
        for n in setting("FROM", 0)..setting("FROM", 0) + setting("STARTS", 3) {
            let mut stream = Stream::at(20270101, n as u128, 0, Purpose::Structure);
            // Balls in a cube's corners and its faces' middles.
            let seats: [V; 4] = [[0.0; 3], [0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]];
            // Three starts in four, the others are the first one turned by half about each side of the box in its turn, as molecules in
            // crystals mostly are to one another; a start that has this keeps it on the way down. The fourth has each turned by itself.
            let half: [V; 4] = [[1.0; 3], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]];
            let like = n % 4 != 3;
            let mut r = turn(&mut stream);
            let shift: V = std::array::from_fn(|_| if like { stream.range(-0.7, 0.7) } else { 0.0 });
            let mut turned: Vec<V> = Vec::new();
            for (k, by) in half.iter().enumerate() {
                if k > 0 && !like {
                    r = turn(&mut stream);
                }
                let by = if like { *by } else { [1.0; 3] };
                turned.extend(own.iter().map(|x| -> V { std::array::from_fn(|c| by[c] * (dot(r[c], *x) + shift[c])) }));
            }
            let put = |edge: f64| Ice { sides: [edge; 3], at: turned.iter().enumerate().map(|(i, x)| std::array::from_fn(|k| x[k] + edge * seats[i / atoms][k])).collect(), atoms };
            let mut edge = 30.0;
            while put(edge).nearest() > 6.3 {
                edge *= 0.99;
            }
            let mut least: Option<(f64, f64)> = None;
            for k in 0..12 {
                let ice = put(edge * 0.95f64.powi(k));
                let Some(s) = electrons.ask(&[(format!("push{n}-{k}z"), ice.sides, ice.at.clone())]).remove(0) else { break };
                if least.is_some_and(|l| s.energy > l.0) {
                    break;
                }
                least = Some((s.energy, ice.sides[0]));
            }
            let Some((_, edge)) = least else { continue };
            let ice = put(edge);
            let Some((x, s, h)) = electrons.rest(&format!("find{n}"), ice.sides, &ice.at, first(&ice), 10, 1e-3) else { continue };
            // Turned to suit each other they fit a smaller box: on, as long as that holds more.
            let mut at = (Ice { at: x, ..ice }, s, h);
            for k in 1..8 {
                let to = at.0.sized(0.96);
                let Some((x, s, h)) = electrons.rest(&format!("find{n}{k}"), to.sides, &to.at, at.2.clone(), 8, 1e-3) else { break };
                if s.energy > at.1.energy {
                    break;
                }
                at = (Ice { at: x, ..to }, s, h);
            }
            say(format!("start {n}{}: holds {:.3} kcal/mol a molecule in a cube of {:.3} bohr", if like { "" } else { ", each by itself" }, hold(&at.1, &at.0), at.0.sides[0]));
            found.push(at);
        }
        // Each took a cube of its own; the lowest is the one that holds most.
        found.sort_by(|a, b| a.1.energy.total_cmp(&b.1.energy));
        found.into_iter().next().expect("a start that came to rest")
    };

    // 3. How much room, and is it a valley? A start whose molecules are turned alike stays so on its way down, and may come to rest on a ridge.
    let (mut stiffness, mut all) = (f64::NAN, Vec::new());
    for round in 0..=setting("ROUNDS", 3) {
        let on = if round == 0 { String::new() } else { format!("{round}-") };
        let mut sizes: Vec<(Ice, Said, Matrix)> = vec![(ice.clone(), now.clone(), learned.clone())];
        for k in 0..10 {
            sizes.sort_by(|a, b| a.0.room().total_cmp(&b.0.room()));
            let low = (0..sizes.len()).min_by(|a, b| sizes[*a].1.energy.total_cmp(&sizes[*b].1.energy)).expect("a size");
            let by = if low == 0 { 0.97 } else if low + 1 == sizes.len() { 1.0 / 0.97 } else { break };
            let (from, _, h) = &sizes[low];
            let to = from.sized(by);
            let (x, s, h) = electrons.rest(&format!("size{on}{k}"), to.sides, &to.at, h.clone(), 15, 6e-4).expect("a box of another size");
            sizes.push((Ice { at: x, ..to }, s, h));
        }
        sizes.sort_by(|a, b| a.0.room().total_cmp(&b.0.room()));
        let low = (0..sizes.len()).min_by(|a, b| sizes[*a].1.energy.total_cmp(&sizes[*b].1.energy)).expect("a size");
        stiffness = f64::NAN;
        if low > 0 && low + 1 < sizes.len() {
            let p: Vec<(f64, f64)> = (low - 1..=low + 1).map(|k| (sizes[k].0.room(), sizes[k].1.energy)).collect();
            let (d0, d1) = ((p[1].1 - p[0].1) / (p[1].0 - p[0].0), (p[2].1 - p[1].1) / (p[2].0 - p[1].0));
            let bend = 2.0 * (d1 - d0) / (p[2].0 - p[0].0);
            let room = 0.5 * (p[0].0 + p[1].0) - d0 / bend;
            stiffness = bend * room * HARTREE / BOHR.powi(3);
            let to = sizes[low].0.sized((room / sizes[low].0.room()).cbrt());
            let (x, s, h) = electrons.rest(&format!("rest{on}"), to.sides, &to.at, sizes[low].2.clone(), 40, 3e-4).expect("the crystal at rest");
            (ice, now, learned) = (Ice { at: x, ..to }, s, h);
        } else {
            // What follows is then of no crystal at rest, and is said to be.
            (ice, now, learned) = sizes.swap_remove(low);
            say("NO SIZE FOUND between two that hold less: what follows is of the last one tried".into());
        }
        if setting("WAVES", 1) == 0 {
            break;
        }
        let h = electrons.stiffness(&format!("wave{on}"), ice.sides, &ice.at, &now, 6);
        let (w, along) = shapes(&h, &mass);
        let grow = w.iter().filter(|w| **w < -GROWS).count();
        all = w;
        let Some(along) = along.filter(|_| round < setting("ROUNDS", 3)) else { break };
        say(format!("on a ridge, {:.3} kcal/mol: {grow} waves grow; pushed along them and let down again", hold(&now, &ice)));
        // The wave's two ways off the ridge: each is followed to its rest, and the lower is gone on with.
        let down: Vec<_> = [0.4, -0.4].iter().enumerate().filter_map(|(k, by)| {
            let step: Vec<f64> = along.iter().map(|x| by * x).collect();
            let (x, s, h) = electrons.rest(&format!("off{on}{k}"), ice.sides, &carried(&ice.at, &step, atoms), h.clone(), 30, 6e-4)?;
            Some((Ice { at: x, ..ice.clone() }, s, h))
        }).collect();
        let Some(lower) = down.into_iter().min_by(|a, b| a.1.energy.total_cmp(&b.1.energy)).filter(|d| d.1.energy < now.energy) else { break };
        (ice, now, learned) = lower;
    }
    let n = ice.molecules();
    let grams = mass.iter().sum::<f64>() / AMU * phys::units::AMU * 1e3 * n as f64 / (ice.room() * (BOHR * 100.0).powi(3));
    say(format!("at rest: holds {:.3} kcal/mol a molecule ({:.0} K); {:.4} g/cm3, sides {:.3} {:.3} {:.3} bohr; stiffness {:.2} GPa; nearest atoms {:.2} bohr; hardest pull left {:.1e}", hold(&now, &ice), (alone.energy - now.energy / n as f64) / K_B, grams, ice.sides[0], ice.sides[1], ice.sides[2], stiffness * 1e-9, ice.nearest(), now.slope.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()))));
    let others = |s: &Said| s.others.clone();
    for ((who, a), (_, b)) in others(&alone).iter().zip(&others(&now)) {
        say(format!("  by {who} at the same places: {:.3}", hold(&now, &ice) + (a - b / n as f64) * KCAL));
    }
    let mut rest = format!("box rest {:.10},{:.10},{:.10} {}\n", ice.sides[0], ice.sides[1], ice.sides[2], ice.at.len());
    ice.at.iter().enumerate().for_each(|(i, x)| writeln!(rest, "{} {:.10} {:.10} {:.10}", z[i % atoms], x[0], x[1], x[2]).expect("text"));
    std::fs::write(format!("{out}/rest.txt"), rest).expect("the crystal");

    // 4. A face, across the third side, where the molecules' middles lie farthest apart along it.
    let (layers, area) = (if given { 1 } else { 2 }, ice.sides[0] * ice.sides[1]);
    let mut stack: Vec<(f64, Vec<V>)> = ice.at.chunks_exact(atoms).map(|m| {
        let up = m.iter().zip(&mass).map(|(x, w)| x[2] * w).sum::<f64>() / mass.iter().sum::<f64>();
        let down = (up / ice.sides[2] + 1e-6).floor() * ice.sides[2];
        (up - down, m.iter().map(|x| [x[0], x[1], x[2] - down]).collect())
    }).collect();
    stack.sort_by(|a, b| a.0.total_cmp(&b.0));
    let gap = |k: usize| if k == 0 { stack[0].0 + ice.sides[2] - stack[n - 1].0 } else { stack[k].0 - stack[k - 1].0 };
    let cut = (0..n).fold(0, |a, b| if gap(b) > gap(a) + 1e-3 { b } else { a });
    let mut slab: Vec<V> = Vec::new();
    for l in 0..layers {
        for (k, (_, m)) in stack.iter().enumerate() {
            let up = (l + usize::from(k < cut)) as f64 * ice.sides[2];
            slab.extend(m.iter().map(|x| [x[0], x[1], x[2] + up]));
        }
    }
    let joules = |e: f64| (e - layers as f64 * now.energy) / (2.0 * area) * HARTREE / (BOHR * BOHR);
    let wide = |g: f64| [ice.sides[0], ice.sides[1], layers as f64 * ice.sides[2] + g];
    // The gaps and what they cost, to take the steepest rise from: two faces' cost over how far they were moved.
    let mut parted: Vec<(f64, f64)> = vec![(0.0, 0.0)];
    for g in [16.0, 1.0, 2.0, 4.0, 8.0] {
        let Some(s) = electrons.ask(&[(format!("face{g:02.0}z"), wide(g), slab.clone())]).remove(0) else { continue };
        parted.push((g, joules(s.energy)));
        say(format!("a gap of {:.2} A: {:.4} J/m2 of face, parted as it was", g * BOHR * 1e10, joules(s.energy)));
        for ((who, _), (b, c)) in s.others.iter().zip(s.others.iter().map(|x| x.1).zip(now.others.iter().map(|x| x.1))) {
            if g == 16.0 {
                say(format!("  by {who}: {:.4}", joules(s.energy + b - layers as f64 * c)));
            }
        }
    }
    parted.sort_by(|a, b| a.0.total_cmp(&b.0));
    let pull = parted.windows(2).map(|p| 2.0 * (p[1].1 - p[0].1) / ((p[1].0 - p[0].0) * BOHR)).fold(0.0f64, f64::max);
    say(format!("the hardest pull as two faces part: {:.2} GPa", pull * 1e-9));
    let many = Ice { sides: wide(16.0), at: slab.clone(), atoms };
    if let Some((_, s, _)) = electrons.rest("bare", many.sides, &many.at, first(&many), 6, 1e-3) {
        say(format!("a face left to settle: {:.4} J/m2", joules(s.energy)));
    }

    // 5. Its waves and the vapour over it.
    if setting("WAVES", 1) == 0 {
        return;
    }
    let _ = learned;
        let soft = &all[3..12];
    let whole = (soft.iter().map(|w| w.abs().max(1.0).ln()).sum::<f64>() / 9.0).exp();
    let grows = all[3..].iter().filter(|w| **w < 0.0).count();
    say(format!("its waves: {} K; the softest besides the three that move it whole {:.0} to {:.0}; {grows} grow; those three taken as {whole:.0}", all.len(), all[3], all[11]));
    let crystal = |t: f64| (3.0 * swing(whole, t) + all[3..].iter().map(|w| swing(*w, t)).sum::<f64>()) / n as f64;
    let sum: f64 = mass.iter().sum();
    let pascal = HARTREE / BOHR.powi(3);
    let hold = (alone.energy - now.energy / n as f64) / K_B;
    let cold = crystal(1e-3) - lone[free..].iter().map(|w| 0.5 * w).sum::<f64>();
    say(format!("a molecule leaves it at nothing kelvin for {:.0} K ({:.2} kcal/mol), the waves at rest counted", hold - cold, (hold - cold) * K_B * KCAL));
    say("kelvin, pascal of its vapour over it, and what a molecule takes along, kcal/mol".into());
    let vapour = |t: f64| {
        let kt = K_B * t;
        let moves = (sum * kt / (2.0 * std::f64::consts::PI)).powf(1.5);
        let turned = if turns.len() == 2 { 2.0 * turns[1] * kt } else { (std::f64::consts::PI * turns.iter().map(|i| 2.0 * i * kt).product::<f64>()).sqrt() } / ways as f64;
        let swings: f64 = lone[free..].iter().map(|w| swing(*w, t)).sum();
        (moves * turned * kt * pascal).ln() - (hold + swings - crystal(t)) / t
    };
    for t in [15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 100.0, 120.0, 150.0, 180.0, 210.0, 240.0, 273.15] {
        let takes = (vapour(t * 1.005) - vapour(t * 0.995)) / 0.01 * t * K_B * KCAL;
        say(format!("{t:7.2} {:.3e} {takes:.3}", vapour(t).exp()));
    }
}

/// The turn that brings a molecule at rest about its middle nearest to how another lies, as rows (Horn, by quaternions).
fn onto(own: &[V], x: &[V]) -> [V; 3] {
    let middle = |x: &[V]| -> V { std::array::from_fn(|k| x.iter().map(|a| a[k]).sum::<f64>() / x.len() as f64) };
    let (a, b) = (middle(own), middle(x));
    let mut s = [[0.0; 3]; 3];
    own.iter().zip(x).for_each(|(p, q)| (0..9).for_each(|k| s[k / 3][k % 3] += (p[k / 3] - a[k / 3]) * (q[k % 3] - b[k % 3])));
    let m = [
        [s[0][0] + s[1][1] + s[2][2], s[1][2] - s[2][1], s[2][0] - s[0][2], s[0][1] - s[1][0]],
        [s[1][2] - s[2][1], s[0][0] - s[1][1] - s[2][2], s[0][1] + s[1][0], s[2][0] + s[0][2]],
        [s[2][0] - s[0][2], s[0][1] + s[1][0], s[1][1] - s[0][0] - s[2][2], s[1][2] + s[2][1]],
        [s[0][1] - s[1][0], s[2][0] + s[0][2], s[1][2] + s[2][1], s[2][2] - s[0][0] - s[1][1]],
    ];
    let (_, v) = eigh(&Matrix { n: 4, a: m.concat() });
    let [w, x, y, z]: [f64; 4] = std::array::from_fn(|i| v.a[i * 4 + 3]);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

#[allow(dead_code)]
fn main() {
    run(std::env::args().skip(1).collect());
}

/// `cargo test --example ice`.
#[cfg(test)]
mod tests {
    use super::*;

    /// Water 2, ammonia 3, methane 12, a bent molecule of three kinds 1 way; a straight one 2 if its ends are alike and 1 if not.
    #[test]
    fn a_molecule_is_turned_onto_itself_in_as_many_ways_as_it_has() {
        let r = 1.19;
        let methane = [[0.0; 3], [r, r, r], [r, -r, -r], [-r, r, -r], [-r, -r, r]];
        assert_eq!(alike(&[6, 1, 1, 1, 1], &methane), 12);
        let c = |k: f64| (k * 2.0943951).cos() * 1.8;
        let n = |k: f64| (k * 2.0943951).sin() * 1.8;
        assert_eq!(alike(&[7, 1, 1, 1], &[[0.0, 0.0, 0.7], [c(0.0), n(0.0), 0.0], [c(1.0), n(1.0), 0.0], [c(2.0), n(2.0), 0.0]]), 3);
        assert_eq!(alike(&[8, 1, 1], &[[0.0; 3], [1.8, 0.0, 0.0], [-0.45, 1.743, 0.0]]), 2);
        assert_eq!(alike(&[6, 8, 8], &[[0.0; 3], [0.0, 0.0, 2.2], [0.0, 0.0, -2.2]]), 2);
        assert_eq!(alike(&[6, 8], &[[0.0; 3], [0.0, 0.0, 2.1]]), 1);
    }

    /// A step that turns a molecule by half a right angle, as a straight line, leaves every length within it as it was.
    #[test]
    fn a_molecule_that_is_turned_is_not_stretched() {
        let at = [[3.0, 1.0, 0.0], [4.8, 1.0, 0.0], [2.55, 2.743, 0.4]];
        let middle: V = std::array::from_fn(|k| at.iter().map(|x| x[k]).sum::<f64>() / 3.0);
        let step: Vec<f64> = at.iter().flat_map(|x| cross([0.3, 0.5, 0.5], off(*x, middle))).collect();
        let to = carried(&at, &step, 3);
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert!((far(to[i], to[j]) - far(at[i], at[j])).abs() < 1e-9);
        }
        assert!(far(to[1], at[1]) > 0.3);
    }

    /// A spring of known strength between two atoms swings as it should, and a wave's free energy is that of its steps summed.
    #[test]
    fn waves_and_their_free_energy() {
        let (k, m) = (0.5, [12.0 * AMU, 16.0 * AMU]);
        let mut h = Matrix::zeros(6);
        for (i, j, v) in [(2, 2, k), (5, 5, k), (2, 5, -k), (5, 2, -k)] {
            h.a[i * 6 + j] = v;
        }
        let w = waves(&h, &m)[5];
        let by_hand = (k * (1.0 / m[0] + 1.0 / m[1])).sqrt() / K_B;
        assert!((w / by_hand - 1.0).abs() < 1e-9);
        let (w, t) = (200.0, 150.0);
        let sum: f64 = (0..200).map(|n| (-(n as f64 + 0.5) * w / t).exp()).sum();
        assert!((swing(w, t) + t * sum.ln()).abs() < 1e-9);
    }
}
