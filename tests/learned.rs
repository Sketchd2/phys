//! The stored surface and the quantum nuclei on it (`src/learned/`).
//!
//! `tests/data/small.surface` is a small network of made-up numbers beside water's real
//! own energy, and `small.answers` what the scripts that teach say of three waters on it.

use phys::learned::ring::{beads, Boxes, Pace, Vessel, FS};
use phys::learned::{CUBE, SQUARE, Answer, Arrangement, Between, Surface};
use phys::liquid::K_B;
use phys::rng::{Purpose, Stream};

fn small() -> Surface {
    Surface::read(include_str!("data/small.surface")).expect("the surface")
}

fn rows() -> Vec<Vec<f64>> {
    include_str!("data/small.answers").lines().skip(1).map(|l| l.split_whitespace().map(|w| w.parse().expect("a number")).collect()).collect()
}

fn three(s: &Surface) -> Arrangement {
    let r = rows();
    Arrangement { lean: SQUARE, sides: CUBE, edge: r[0][0], kinds: s.kinds(3), at: r[1].chunks(3).map(|c| [c[0], c[1], c[2]]).collect() }
}

fn own(s: &Surface, a: &Arrangement) -> Answer {
    let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 };
    for (x, f) in a.at.chunks(3).zip(out.forces.chunks_mut(3)) {
        out.energy += s.own.answer(x, f);
    }
    out
}

/// The engine and the scripts that teach the surface are the same function.
#[test]
fn the_engine_reads_the_surface_as_it_was_taught() {
    let s = small();
    let (a, r) = (three(&s), rows());
    for (i, (name, said)) in [("network", s.network.answer(&a)), ("charges", s.charges.answer(&a)), ("own", own(&s, &a))].iter().enumerate() {
        let (e, slopes) = (r[2 + 2 * i][0], &r[3 + 2 * i]);
        assert!((said.energy - e).abs() < 1e-8 * e.abs().max(1.0), "{name}: {} for {e}", said.energy);
        let worst = said.forces.iter().flatten().zip(slopes).map(|(f, g)| (f + g).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-8, "{name}: a force off by {worst:e}");
    }
}

/// A box and itself once more along one side and twice more along another: the same for each molecule, in
/// everything that is between them, and as a file says it.
#[test]
fn a_box_that_is_no_cube_is_the_cubes_it_is_made_of() {
    let s = small();
    let a = three(&s);
    let times = [1usize, 2, 3];
    let (edge, sides) = phys::learned::sides(std::array::from_fn(|k| times[k] as f64 * a.edge));
    let mut at = Vec::new();
    for j in 0..times[1] {
        for k in 0..times[2] {
            at.extend(a.at.iter().map(|x| [x[0], x[1] + j as f64 * a.edge, x[2] + k as f64 * a.edge]));
        }
    }
    let long = Arrangement { edge, sides, lean: SQUARE, kinds: s.kinds(18), at };
    let mut pressed = small();
    pressed.charges.each = vec![0.0; 3];
    pressed.walls.nearest = vec![7.0, 5.0, 5.0, 6.0];
    for (name, f) in [("network", &(|a: &Arrangement| s.network.answer(a)) as &dyn Fn(&Arrangement) -> Answer), ("charges", &|a| s.charges.answer(a)), ("walls", &|a| pressed.between(&Nothing, std::slice::from_ref(a), &mut 0.0).remove(0))] {
        let (one, six) = (f(&a), f(&long));
        let off = six.forces.iter().zip(one.forces.iter().cycle()).flat_map(|(a, b)| (0..3).map(move |k| (a[k] - b[k]).abs())).fold(0.0, f64::max);
        println!("{name}: {:.10} and {:.10} a box, stretch {:.8} and {:.8}, forces off {off:.1e}", one.energy, six.energy / 6.0, one.stretch, six.stretch / 6.0);
        assert!(one.energy != 0.0 && (six.energy / 6.0 - one.energy).abs() < 1e-8 && (six.stretch / 6.0 - one.stretch).abs() < 1e-7 && off < 1e-8);
    }
    let said = format!("box long {} 54\n{}", long.box_said(), long.at.iter().zip(long.kinds.iter()).map(|(x, k)| format!("{} {:.10} {:.10} {:.10}\n", s.elements[*k], x[0], x[1], x[2])).collect::<String>());
    let read = &phys::learned::teach::arrangements(&s, &said).expect("a box")[0].1;
    assert!((read.edge - edge).abs() < 1e-8 && (0..3).all(|k| (read.sides[k] - sides[k]).abs() < 1e-9) && read.at.len() == 54);
}

/// Forces and the answer to stretching are the energy's own slopes, in a box narrower
/// than twice the reach, where an atom sees its own images.
#[test]
fn forces_and_stretch_are_the_energys_slopes() {
    let s = small();
    let a = three(&s);
    assert!(a.edge < 2.0 * s.network.reach);
    let h = 1e-4;
    // Walls thick enough to be leant on, and no charges to add to them.
    let mut pressed = small();
    pressed.charges.each = vec![0.0; 3];
    pressed.walls.nearest = vec![7.0, 5.0, 5.0, 6.0];
    for (name, f) in [("network", &(|a: &Arrangement| s.network.answer(a)) as &dyn Fn(&Arrangement) -> Answer), ("charges", &|a| s.charges.answer(a)), ("walls", &|a| pressed.between(&Nothing, std::slice::from_ref(a), &mut 0.0).remove(0)), ("own", &|a| own(&s, a))] {
        let said = f(&a);
        for i in 0..9 {
            for x in 0..3 {
                let moved = |d: f64| {
                    let mut b = a.clone();
                    b.at[i][x] += d;
                    f(&b).energy
                };
                let slope = (moved(h) - moved(-h)) / (2.0 * h);
                assert!((slope + said.forces[i][x]).abs() < 2e-7, "{name} atom {i} axis {x}: {slope} against {}", -said.forces[i][x]);
            }
        }
        if name == "own" {
            continue;
        }
        let grown = |d: f64| f(&Arrangement { lean: SQUARE, sides: CUBE, edge: a.edge * d.exp(), kinds: a.kinds.clone(), at: a.at.iter().map(|x| x.map(|x| x * d.exp())).collect() }).energy;
        let slope = (grown(h) - grown(-h)) / (2.0 * h);
        assert!((slope - said.stretch).abs() < 1e-6, "{name}: {slope} against {}", said.stretch);
    }
}

/// Nothing between molecules.
struct Nothing;
impl Between for Nothing {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        a.iter().map(|a| Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 }).collect()
    }
}

/// A lone surface whose own energy is only its quadratic part, so that its quantum
/// energy is known exactly for any number of beads.
fn springs() -> Surface {
    let mut s = small();
    s.charges.each = vec![0.0; 3];
    s.own.words = vec![[1, 1, 0], [0, 0, 2], [2, 0, 0]];
    // Stiff, and with a width so small that the Morse coordinate is the bond itself.
    s.own.morse[0] = 1e-3;
    s.own.numbers = vec![0.0, 0.15, 0.5 / 1e-6];
    s.own.shape = vec![[0.0; 3], [s.own.morse[1], 0.0, 0.0], [s.own.morse[1] * s.own.morse[2], s.own.morse[1] * (1.0 - s.own.morse[2].powi(2)).sqrt(), 0.0]];
    s
}

/// The ring gives a molecule's vibrations their quantum energy, that of a ring of so many
/// beads, and its turning and moving the classical one.
#[test]
fn a_ring_has_the_quantum_energy_of_springs() {
    let s = springs();
    let kelvin = 1000.0;
    let (p, _) = beads(kelvin);
    // The vibrations of the still molecule: its slopes' slopes over the masses.
    let x = &s.own.shape;
    let h = 1e-4;
    let mut m = phys::electrons::linalg::Matrix::zeros(9);
    let force = |i: usize, d: f64| {
        let mut y = x.clone();
        y[i / 3][i % 3] += d;
        let mut f = vec![[0.0; 3]; 3];
        s.own.answer(&y, &mut f);
        f
    };
    for i in 0..9 {
        let (up, down) = (force(i, h), force(i, -h));
        for j in 0..9 {
            let v = -(up[j / 3][j % 3] - down[j / 3][j % 3]) / (2.0 * h) / (s.masses[i / 3] * s.masses[j / 3]).sqrt();
            m.add(i, j, 0.5 * v);
            m.add(j, i, 0.5 * v);
        }
    }
    let w: Vec<f64> = phys::electrons::linalg::eigh(&m).0.into_iter().filter(|w| *w > 1e-8).map(f64::sqrt).collect();
    assert_eq!(w.len(), 3, "{w:?}");
    let kt = K_B * kelvin;
    // A spring's energy with p beads: kT times the sum over the ring's waves of w^2 / (w^2 + w_k^2).
    let exact: f64 = w.iter().map(|w| (0..p).map(|k| kt * w * w / (w * w + (2.0 * kt * p as f64 * (std::f64::consts::PI * k as f64 / p as f64).sin()).powi(2))).sum::<f64>()).sum::<f64>() + 3.0 * kt;
    let boxes = (0..64).map(|i| Vessel::new(&s, 1, 40.0, kelvin, 7, i)).collect();
    let mut b = Boxes { surface: &s, engine: &Nothing, boxes, pace: Pace { bath: 0.05, ..Pace::default() }, spent: [0.0; 3], still: false };
    b.begin(1e-3, 1);
    let (mut sum, mut warm, mut n) = (0.0, 0.0, 0.0);
    for i in 0..1000 {
        b.step();
        if i >= 200 {
            for v in &b.boxes {
                let r = v.reading();
                sum += r.energy;
                warm += r.warmth;
                n += 1.0;
                assert!((r.pressure * 40f64.powi(3) / kt - 1.0).abs() < 1e-9, "one molecule alone presses as an ideal gas");
            }
        }
    }
    let (got, warm) = (sum / n, warm / n);
    println!("quantum energy {got:.6} for {exact:.6}; classical would be {:.6}; warmth {warm:.4}", 6.0 * kt);
    assert!((warm - 1.0).abs() < 0.01, "warmth {warm}");
    assert!((got / exact - 1.0).abs() < 0.015, "{got} for {exact}");
    assert!(exact > 1.5 * 6.0 * kt, "the test is of something quantum");
}

/// The pressure's part from between molecules is the slope of their energy as whole molecules
/// move apart; and with the bath off and the ring one bead the whole energy is kept.
#[test]
fn boxes_press_as_whole_molecules_and_keep_their_energy() {
    let s = small();
    let a = three(&s);
    let kelvin = 9600.0;
    let mut v = Vessel::placed(&s, a.at.clone(), a.edge, kelvin, Stream::at(3, 1, 0, Purpose::Velocities));
    assert_eq!((v.beads, v.seen), (1, 1));
    assert_eq!(v.drawn()[0].at.len(), 9);
    let between = |a: &Arrangement| s.between(&s.network, std::slice::from_ref(a), &mut 0.0)[0].energy;
    let m = &s.masses;
    let apart = |d: f64| {
        let at = a.at.chunks(3).flat_map(|x| {
            let c: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| x[j][i] * m[j]).sum::<f64>() / (m[0] + m[1] + m[2]));
            x.iter().map(move |x| std::array::from_fn(|i| x[i] + c[i] * (d.exp() - 1.0))).collect::<Vec<[f64; 3]>>()
        });
        between(&Arrangement { lean: SQUARE, sides: CUBE, edge: a.edge * d.exp(), kinds: a.kinds.clone(), at: at.collect() })
    };
    let h = 1e-4;
    let slope = (apart(h) - apart(-h)) / (2.0 * h);
    let mut b = Boxes { surface: &s, engine: &s.network, boxes: vec![], pace: Pace { step: 0.05, inner: 2, bath: 0.0 }, spent: [0.0; 3], still: false };
    // `begin` with nothing to ease still takes in the forces.
    b.boxes.push(std::mem::replace(&mut v, Vessel::new(&s, 1, 20.0, kelvin, 1, 0)));
    b.begin(0.0, 0);
    let r = b.boxes[0].reading();
    let kt = K_B * kelvin;
    let want = (3.0 * kt - slope / 3.0) / a.edge.powi(3);
    assert!((r.pressure - want).abs() < 1e-6 * want.abs().max(1e-3), "{} for {want}", r.pressure);
    // Kinetic from the warmth, for a ring of one.
    let total = |b: &Boxes| {
        let r = b.boxes[0].reading();
        r.energy - 13.5 * kt + 13.5 * kt * r.warmth
    };
    let first = total(&b);
    let mut worst: f64 = 0.0;
    for _ in 0..400 {
        b.step();
        worst = worst.max((total(&b) - first).abs());
    }
    println!("over {:.0} fs the energy of three hot waters wanders {worst:.2e} hartree of {:.2e} kinetic", 400.0 * b.covers(), 13.5 * kt);
    assert!(worst < 2e-3 * 13.5 * kt, "{worst}");
    assert!(FS > 41.0);
}

/// With no bath a whole ring keeps its energy, which it does only if what is asked of three drawn
/// beads is given back to all of them as the slope of what was asked.
#[test]
fn a_ring_moved_by_a_few_of_its_beads_keeps_its_energy() {
    let s = small();
    let a = three(&s);
    let kelvin = 400.0;
    let wander = |step: f64| {
        let v = Vessel::placed(&s, a.at.clone(), a.edge, kelvin, Stream::at(9, 1, 0, Purpose::Velocities));
        assert_eq!((v.beads, v.seen), (24, 3));
        let mut b = Boxes { surface: &s, engine: &s.network, boxes: vec![v], pace: Pace { step, inner: 4, bath: 0.0 }, spent: [0.0; 3], still: false };
        b.begin(0.0, 0);
        // A bath of nothing still has the ring's inner waves' own: this one is for those too.
        b.still = true;
        let first = b.boxes[0].kept();
        let mut worst: f64 = 0.0;
        for _ in 0..(20.0 / (4.0 * step)) as usize {
            b.step();
            worst = worst.max((b.boxes[0].kept() - first).abs());
        }
        worst / (13.5 * K_B * kelvin * 24.0 * 24.0)
    };
    let (coarse, fine) = (wander(0.2), wander(0.1));
    println!("a ring of 24 wanders {coarse:.2e} of its heat at 0.2 fs and {fine:.2e} at 0.1");
    assert!(fine < 2e-3, "{fine}");
    // What wanders is the step's, and goes with its square.
    assert!(fine < 0.35 * coarse, "{fine} for {coarse}");
}
