//! A substance from nothing to its properties, in one program: what the electrons are asked, what is
//! learned of it, what is run on that, and what is read off the runs.
//!
//! ```sh
//! cargo run --release --bin phys-substance -- GIVEN WORK RESULTS SOLVER [ARGUMENT..]
//! ```
//!
//! `SOLVER BOXES.txt OUT [ARGUMENT..] NAME..` answers for the electrons (`examples/surface_box.rs`, the
//! graphics card's `box_on_card`, or `examples/stand_in.rs` to try this on); `gpu/examples/substance.rs` is this
//! program and the card's solver in one. The directory `GIVEN` holds
//! `start.surface`, whose elements and masses are used; `molecules.txt`, the
//! shapes of a lone molecule to be solved; and `states.txt`, a line `KELVIN G/CM3` for each state to be run,
//! from the coldest liquid to the hot gas.
//!
//! 1. **The molecule by itself**: `molecules.txt` solved, its own energy fitted; it is solved once more at rest,
//!    and its charges are those that make its dipole.
//! 2. **Two by two**: [`PAIRS`] pairs of molecules, each in a shape its own energy lets it take at the hottest of the
//!    states, turned and placed at random, solved. A first
//!    large network is taught them, those that hold more than [`STEEP`] left out, and the walls are where the nearest of
//!    the taught were: nearer than that it has been told nothing. One pair stays beside every box from here on.
//!    The first round is drawn by what this network says of every two molecules in a box, added up;
//!    of a crowd it has been told nothing, and asked of one it says nonsense.
//! 3. **Rounds** of boxes of eight molecules ([`ROUNDS`]). Each round's arrangements are where the
//!    surface as it stands takes the molecules, by the large network taught on all before. Where a surface knows nothing its
//!    molecules come apart, and what they were like just before is what it most needs to be told. One in
//!    four is solved at a second size, for how hard they push ([`super::teach`]).
//!    What the network says of a round's boxes before it is taught them is its true miss, and is printed.
//! 4. **The small network**, taught by the large one on what the large one's runs went
//!    through, and then again with its own runs added. One arrangement in ten is there a second time with a
//!    molecule carried towards its neighbours, as near as the walls allow: a run seldom shows two molecules at
//!    their nearest, and that is where a network that was not taught it lets one through another.
//! 5. **The states**, with 27 molecules, on the small network. A state that loses a molecule
//!    is a lesson, and it is taught and run again, twice at most.
//! 6. **The last correction**: [`LAST`] boxes from the small network's runs, solved; and the
//!    properties ([`super::free`]).
//!
//! Each stage is left in the directory `WORK`, some hundred megabytes, and not done twice, so the same
//! command goes on where it was stopped. What is worth keeping goes to `RESULTS` as it is made: what was solved,
//! the networks, the states, and `progress.txt` with the hours each stage took.

use super::large::Large;
use super::run::{go, How};
use super::teach::{arrangements, boxes, miss, push, sound, teach, teach_small, Box, Course, Small};
use super::free::turned;
use super::ring::{Boxes, Pace, Vessel};
use super::{Answer, Arrangement, Between, Surface};
use crate::rng::{Purpose, Stream};
use std::fmt::Write;
use std::path::{Path, PathBuf};

/// The boxes of each round. The first are drawn on a surface that knows little and are unlike the
/// liquid: they serve to draw better ones, and four rounds of ten taught half as well as
/// forty boxes of a good surface.
const ROUNDS: [usize; 6] = [6, 6, 10, 14, 14, 14];
/// Of a round's boxes, one in so many is another one at a second size.
const WIDER: usize = 4;
/// Pairs of molecules solved in the open, how near their nearest atoms may be and how far, bohr (the
/// size of any atom, and out of any atom's reach), and the most they may hold to be taught, hartree (40 kcal/mol, some
/// 4 kT at the hottest the goal names).
const PAIRS: usize = 48;
const NEAR: [f64; 2] = [2.0, 8.0];
const STEEP: f64 = 0.064;
/// Boxes for the last correction.
const LAST: usize = 36;
/// Molecules in a box that is solved, and in one that is run.
const FEW: usize = 8;
const MANY: usize = 27;

const MEV: f64 = 27211.386;
const ANGSTROM: f64 = 0.529177210903;

/// What a network says of a box taken two molecules at a time, in the open.
struct TwoByTwo<'a> {
    net: &'a Large,
    atoms: usize,
}

impl TwoByTwo<'_> {
    fn answer(&self, a: &Arrangement) -> Answer {
        let n = self.atoms;
        let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 };
        // Which two molecules, and how many boxes from the first the second is.
        let mut met = std::collections::BTreeSet::new();
        for p in super::network::pairs(a, self.net.reach) {
            let shift: [i32; 3] = std::array::from_fn(|k| if a.edge.is_finite() { ((p.d[k] - (a.at[p.j][k] - a.at[p.i][k])) / a.edge).round() as i32 } else { 0 });
            let (i, j) = (p.i / n, p.j / n);
            if i != j || shift != [0; 3] {
                // A molecule and its own image are met from both sides, and are one meeting.
                met.insert(if i < j || (i == j && shift > [0; 3]) { (i, j, shift) } else { (j, i, shift.map(|x| -x)) });
            }
        }
        for (i, j, shift) in met {
            let mut at = a.at[i * n..][..n].to_vec();
            at.extend(a.at[j * n..][..n].iter().map(|x| -> [f64; 3] { std::array::from_fn(|k| if shift[k] == 0 { x[k] } else { x[k] + a.edge * shift[k] as f64 }) }));
            let kinds = a.kinds[i * n..][..n].iter().chain(&a.kinds[j * n..][..n]).copied().collect();
            let said = self.net.answer(&Arrangement { edge: f64::INFINITY, kinds, at });
            out.energy += said.energy;
            out.stretch += said.stretch;
            for (f, m) in said.forces.iter().zip((i * n..(i + 1) * n).chain(j * n..(j + 1) * n)) {
                (0..3).for_each(|k| out.forces[m][k] += f[k]);
            }
        }
        out
    }
}

impl Between for TwoByTwo<'_> {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        super::shared(a, |a| self.answer(a))
    }
}

struct Work {
    at: PathBuf,
    results: PathBuf,
    solver: Vec<String>,
    clock: std::time::Instant,
}

impl Work {
    fn file(&self, name: &str) -> PathBuf {
        self.at.join(name)
    }

    fn say(&self, line: &str) {
        println!("{line}");
        let line = format!("{:7.3} h  {line}\n", self.clock.elapsed().as_secs_f64() / 3600.0);
        std::fs::OpenOptions::new().create(true).append(true).open(self.results.join("progress.txt")).and_then(|mut f| std::io::Write::write_all(&mut f, line.as_bytes())).expect("the progress");
    }

    /// Copies a stage's file to the results; one of a directory's under that one's name.
    fn keep(&self, name: &str) {
        let to = self.results.join(name);
        std::fs::create_dir_all(to.parent().expect("a directory")).and_then(|_| std::fs::copy(self.file(name), &to)).unwrap_or_else(|e| panic!("{name}: {e}"));
    }

    fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.file(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
    }

    /// Written whole or not at all.
    fn write(&self, name: &str, text: &str) {
        let new = self.file(&format!("{name}.new"));
        std::fs::write(&new, text).and_then(|_| std::fs::rename(&new, self.file(name))).unwrap_or_else(|e| panic!("{name}: {e}"));
    }

    fn has(&self, name: &str) -> bool {
        self.file(name).exists()
    }

    /// Has the electrons answer for every arrangement of a file that they have not yet.
    fn solve(&self, list: &str) {
        let text = self.read(list);
        let left: Vec<&str> = text.lines().filter_map(|l| l.strip_prefix("box ")?.split_whitespace().next()).filter(|n| !self.has(&format!("solved/{n}.txt"))).collect();
        if left.is_empty() {
            return;
        }
        let clock = std::time::Instant::now();
        let end = std::process::Command::new(&self.solver[0]).arg(self.file(list)).arg(self.file("solved")).args(&self.solver[1..]).args(&left).status().unwrap_or_else(|e| panic!("{}: {e}", self.solver[0]));
        assert!(end.success(), "the solver ended badly: {end}");
        self.keep(list);
        left.iter().filter(|n| self.has(&format!("solved/{n}.txt"))).for_each(|n| self.keep(&format!("solved/{n}.txt")));
        self.say(&format!("{} of {list} solved, {:.0} s each", left.len(), clock.elapsed().as_secs_f64() / left.len() as f64));
    }

    fn solved(&self, surface: &Surface, list: &str) -> Vec<Box> {
        boxes(surface, &self.file(list), &self.file("solved")).unwrap_or_else(|e| panic!("{e}"))
    }

    fn surface(&self, name: &str) -> Surface {
        Surface::read(&self.read(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
    }

    /// Everything a run wrote of where its molecules were: by state, and what was like before a loss.
    fn seen(&self, surface: &Surface, run: &str) -> (Vec<(String, Vec<(String, Arrangement)>)>, Vec<(String, Arrangement)>) {
        let mut files: Vec<PathBuf> = std::fs::read_dir(self.file(run)).unwrap_or_else(|e| panic!("{run}: {e}")).flatten().map(|f| f.path()).collect();
        files.sort();
        let of = |f: &Path| arrangements(surface, &std::fs::read_to_string(f).expect("arrangements")).unwrap_or_else(|e| panic!("{}: {e}", f.display()));
        let mut by = Vec::new();
        let mut holes = Vec::new();
        for f in files {
            match f.file_stem().and_then(|s| s.to_str()) {
                Some("holes") => holes = of(&f),
                Some(name) if name.contains('-') => by.push((name.to_string(), of(&f))),
                _ => {}
            }
        }
        (by, holes)
    }
}

/// Before anything between molecules has been learned.
struct Nothing;

impl Between for Nothing {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        a.iter().map(|a| Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 }).collect()
    }
}

/// `n` shapes a molecule by itself takes at a temperature: nuclei are never at rest, and a
/// network that was shown them so throws every bond about when it is first run.
fn shapes(surface: &Surface, kelvin: f64, n: usize) -> Vec<Vec<[f64; 3]>> {
    let alone = (0..n).map(|i| Vessel::new(surface, 1, f64::INFINITY, kelvin, 2, i as u64)).collect();
    let mut all = Boxes { surface, engine: &Nothing, boxes: alone, pace: Pace::default(), spent: [0.0; 3], still: false };
    all.begin(0.05, 2000);
    // Half a picosecond, which is some fifty of a light atom's own swings.
    let steps = (500.0 / all.covers()) as usize;
    (0..steps).for_each(|_| all.step());
    all.boxes.iter().map(|b| b.whole().swap_remove(0)).collect()
}

/// Pairs of molecules, each turned any way and the second in any direction, the nearest of
/// one's atoms to the other's at a distance drawn evenly over [`NEAR`].
fn pairs(surface: &Surface, kelvin: f64) -> String {
    let mut stream = Stream::at(1, 5, 0, Purpose::Teaching);
    let mut out = String::new();
    let shapes = shapes(surface, kelvin, 2 * PAIRS);
    for i in 0..PAIRS {
        let (one, other) = (turned(&shapes[2 * i], &mut stream), turned(&shapes[2 * i + 1], &mut stream));
        let d: [f64; 3] = std::array::from_fn(|_| stream.normal());
        let n = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let want = NEAR[0] + (NEAR[1] - NEAR[0]) * (i as f64 + stream.uniform()) / PAIRS as f64;
        let moved = |by: f64| -> Vec<[f64; 3]> { other.iter().map(|x| std::array::from_fn(|k| x[k] + by * d[k] / n)).collect() };
        let apart = |by: f64| one.iter().flat_map(|a| moved(by).into_iter().map(|b| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()).collect::<Vec<_>>()).fold(f64::INFINITY, f64::min);
        // From far off, in, until they are as near as they are to be.
        let mut by = 50.0;
        while apart(by) > want {
            by -= 0.5 * (apart(by) - want).max(1e-6);
        }
        let mut at = one.clone();
        at.extend(moved(by));
        put(&mut out, surface, &format!("p{i:02}"), &Arrangement { edge: 0.0, kinds: surface.kinds(2), at });
    }
    out
}

/// One arrangement in ten again, with one of its molecules carried whole in some direction until an
/// atom of it is as near another's as somewhere between where the walls stand and where it was.
fn jostled(surface: &Surface, met: &[Arrangement]) -> Vec<Arrangement> {
    let (atoms, kinds) = (surface.own.atoms, surface.elements.len());
    let mut stream = Stream::at(1, 6, 0, Purpose::Teaching);
    // How near the walls the molecule's nearest is, in shares of what they allow.
    let near = |a: &Arrangement, m: usize| super::network::pairs(a, 2.0 * NEAR[1].min(0.5 * a.edge)).iter().filter(|p| (p.i / atoms == m) != (p.j / atoms == m)).map(|p| p.d.iter().map(|x| x * x).sum::<f64>().sqrt() / surface.walls.nearest[a.kinds[p.i] * kinds + a.kinds[p.j]]).fold(f64::INFINITY, f64::min);
    let mut out = Vec::new();
    for a in met.iter().step_by(10).filter(|a| a.at.len() > atoms) {
        let m = (stream.uniform() * (a.at.len() / atoms) as f64) as usize % (a.at.len() / atoms);
        let was = near(a, m);
        let want = 1.0 + stream.uniform() * (was - 1.0);
        let d: [f64; 3] = std::array::from_fn(|_| stream.normal());
        let n = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let mut b = a.clone();
        // By small steps, for its nearest changes as it goes; some directions lead between the others.
        for _ in 0..60 {
            let mut next = b.clone();
            next.at[m * atoms..(m + 1) * atoms].iter_mut().for_each(|x| (0..3).for_each(|k| x[k] += 0.05 * d[k] / n));
            if near(&next, m) < want {
                break;
            }
            b = next;
        }
        if near(&b, m) < was {
            out.push(b);
        }
    }
    out
}

/// The nearest any two kinds of atom of different molecules are in some arrangements, bohr.
fn nearest<'a>(surface: &Surface, of: impl Iterator<Item = &'a Arrangement>) -> Vec<f64> {
    let (kinds, atoms) = (surface.elements.len(), surface.own.atoms);
    let mut out = vec![f64::INFINITY; kinds * kinds];
    for a in of {
        for p in super::network::pairs(a, 2.0 * NEAR[1]).iter().filter(|p| p.i / atoms != p.j / atoms) {
            let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let (i, j) = (a.kinds[p.i], a.kinds[p.j]);
            for k in [i * kinds + j, j * kinds + i] {
                out[k] = out[k].min(r);
            }
        }
    }
    out
}

/// The charges that make the dipole a molecule at rest was found to have. One dipole tells them
/// only where few kinds of atom share it, and what it does not tell is refused. (Taken from
/// every shape solved, bent and stretched, they came out a tenth too small for water at
/// rest, which is what pulls from afar.)
fn charged(surface: &Surface, solved: &str) -> Result<Vec<f64>, String> {
    let d: Vec<f64> = solved.lines().find_map(|l| l.strip_prefix("dipole ")).ok_or("the solver says no dipole")?.split_whitespace().map(|x| x.parse().map_err(|e| format!("{x}: {e}"))).collect::<Result<_, _>>()?;
    let d: [f64; 3] = d.try_into().map_err(|_| "a dipole is three numbers")?;
    let (each, off) = super::charges::from_dipoles(&surface.molecule, &[(surface.own.shape.clone(), d, 1.0)]).ok_or("one dipole does not tell this molecule's charges")?;
    if off > 0.01 {
        return Err(format!("the dipole is missed by {:.0}% with one charge to a kind of atom", 100.0 * off));
    }
    Ok(each)
}

fn put(out: &mut String, surface: &Surface, name: &str, a: &Arrangement) {
    writeln!(out, "box {name} {:.10} {}", a.edge, a.at.len()).expect("text");
    a.at.iter().zip(a.kinds.iter()).for_each(|(x, k)| writeln!(out, "{} {:.8} {:.8} {:.8}", surface.elements[*k], x[0], x[1], x[2]).expect("text"));
}

/// The same molecules, each carried whole as its box grows.
fn wider(a: &Arrangement, atoms: usize, by: f64) -> Arrangement {
    let at = a.at.chunks_exact(atoms).flat_map(|m| m.iter().map(|x| std::array::from_fn(|k| x[k] + (by - 1.0) * m[0][k])).collect::<Vec<[f64; 3]>>()).collect();
    Arrangement { edge: a.edge * by, at, ..a.clone() }
}

/// The boxes to judge by: every other one of the last two rounds that is not also there at a
/// second size. The first round's say little, for its surface took the molecules where they never are.
fn judges(all: &[Box], round: usize) -> Vec<String> {
    let late = |n: &str| (round.saturating_sub(1)..=round).any(|r| n.starts_with(&format!("r{r}n")));
    all.iter().map(|b| &b.name).filter(|n| late(n) && !all.iter().any(|b| b.name == n.replace('n', "w"))).step_by(2).cloned().collect()
}

/// `n` of `of`, spread evenly over them and beginning elsewhere each `round`.
fn spread(of: usize, n: usize, round: usize) -> Vec<usize> {
    // The golden ratio's fractions fall between those before them.
    let from = (0.5 + 0.618034 * round as f64).fract();
    (0..n).map(|i| ((i as f64 + from) * of as f64 / n as f64) as usize % of).collect()
}

/// The program: see the module.
pub fn run(args: Vec<String>) {
    let [from, at, results, solver @ ..] = &args[..] else { panic!("phys-substance GIVEN WORK RESULTS SOLVER [ARGUMENT..]") };
    assert!(!solver.is_empty(), "phys-substance GIVEN WORK RESULTS SOLVER [ARGUMENT..]");
    let w = Work { at: at.into(), results: results.into(), solver: solver.to_vec(), clock: std::time::Instant::now() };
    std::fs::create_dir_all(w.file("solved")).and_then(|_| std::fs::create_dir_all(&w.results)).expect("directories for the work and the results");
    for name in ["start.surface", "molecules.txt", "states.txt"].into_iter().filter(|n| !w.has(n)) {
        w.write(name, &std::fs::read_to_string(Path::new(from).join(name)).unwrap_or_else(|e| panic!("{from}/{name}: {e}")));
    }
    let mut given: Vec<[f64; 2]> = w.read("states.txt").lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).map(|l| {
        let v: Vec<f64> = l.split_whitespace().take(2).map(|x| x.parse().expect("KELVIN G/CM3")).collect();
        [v[0], v[1]]
    }).collect();
    given.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));

    // 1. The molecule by itself.
    if !w.has("own.surface") {
        w.solve("molecules.txt");
        super::teach::run(["lone", &w.file("start.surface").to_string_lossy(), &w.file("own.surface").to_string_lossy(), &format!("{}={}", w.file("solved").display(), w.file("molecules.txt").display())].map(String::from).to_vec());
        w.say("the molecule's own energy is fitted");
    }
    let mut own = w.surface("own.surface");
    if !w.has("rest.txt") {
        let mut out = String::new();
        put(&mut out, &own, "rest", &Arrangement { edge: 0.0, kinds: own.kinds(1), at: own.own.shape.clone() });
        w.write("rest.txt", &out);
    }
    w.solve("rest.txt");
    own.charges.each = charged(&own, &w.read("solved/rest.txt")).unwrap_or_else(|e| panic!("the charges: {e}"));
    w.say(&format!("its charges are {:.4?}", own.charges.each));
    let atoms = own.own.atoms;

    // 2. Two by two.
    if !w.has("pairs.txt") {
        w.write("pairs.txt", &pairs(&own, given.iter().fold(0.0, |t, g| g[0].max(t))));
    }
    w.solve("pairs.txt");
    let mut two = w.solved(&own, "pairs.txt");
    let tried = two.len();
    two.retain(|b| b.solved.energy + own.charges.answer(&b.solved.a).energy < STEEP);
    assert!(two.len() > PAIRS / 4, "of {tried} pairs {} hold little enough to be taught", two.len());
    own.walls.nearest = nearest(&own, two.iter().map(|b| &b.solved.a));
    w.say(&format!("{} of {tried} pairs are taught; none nearer than {:.2?} A by kinds", two.len(), own.walls.nearest.iter().map(|x| x * ANGSTROM).collect::<Vec<_>>()));
    if !w.has("pairs.large") {
        // It is to be used on the states, so what an atom sees is counted by what it will see there.
        let usual = Course::usual(own.elements.len());
        let mean = given.iter().map(|g| g[1]).sum::<f64>() / given.len() as f64;
        let each = own.masses.iter().sum::<f64>() / super::run::GRAM / atoms as f64;
        let crowd = mean / each * super::run::CM.powi(3) * 4.0 / 3.0 * std::f64::consts::PI * usual.reach.powi(3);
        let net = teach(&own, &two, &[], &Course { crowd: Some(crowd), sizes: 0, ..usual }, &mut |_, _| {});
        let off = miss(&net, &two.iter().collect::<Vec<_>>());
        w.write("pairs.large", &net.written());
        w.keep("pairs.large");
        w.say(&format!("a first network is taught them, and is off them by {:.2} meV an atom, forces {:.0} meV/A", off[1] * MEV, off[2] * MEV / ANGSTROM));
    }

    // 3. Rounds.
    let mut all: Vec<Box> = Vec::new();
    for (round, many) in ROUNDS.into_iter().enumerate() {
        let (list, net) = (format!("round-{round}.txt"), format!("round-{round}.large"));
        let before = Large::read(&w.read(&round.checked_sub(1).map_or("pairs.large".into(), |r| format!("round-{r}.large")))).expect("a large network");
        if !w.has(&list) {
            // Two by two costs ten times as much a step, and only where it ends is asked for.
            let (settle, ps) = if round == 0 { (0.2, 0.6) } else { (0.4, 2.0) };
            let states: Vec<[f64; 5]> = spread(given.len(), many, round).into_iter().map(|i| [given[i][0], given[i][1], FEW as f64, 1.0, ps]).collect();
            let run = format!("round-{round}");
            let two = TwoByTwo { net: &before, atoms };
            go(&own, if round == 0 { &two } else { &before }, &w.file(&run), &states, &How { seed: 100 + round as u64, lone: Some(1), settle: Some(settle), whole: true, keep: 0.01, ..How::default() });
            w.write(&list, &chosen(&w, &own, &run, round, many, atoms));
            w.say(&format!("round {round}: the arrangements are drawn"));
        }
        w.solve(&list);
        let new = w.solved(&own, &list);
        // The first round's by the pairs' network is not told: it was not asked for more than two.
        if !new.is_empty() && round > 0 {
            let [mean, scatter, force] = miss(&before, &new.iter().collect::<Vec<_>>());
            let hard = push(&before, &new, atoms).map_or(String::new(), |(n, [m, r])| format!("; {n} at two sizes push off {m:+.0}, {r:.0} bar"));
            w.say(&format!("round {round}: before it was taught them the network was off its {} boxes by {:+.2}, scattered {:.2} meV an atom, forces {:.0} meV/A{hard}", new.len(), mean * MEV, scatter * MEV, force * MEV / ANGSTROM));
        }
        all.extend(new);
        if !w.has(&net) {
            let last = round + 1 == ROUNDS.len();
            // Starts are luck: at the end three are taught, and the one is kept that does best on
            // boxes it was not shown.
            let (kept, shown): (Vec<Box>, Vec<Box>) = all.iter().cloned().partition(|b| last && judges(&all, round).contains(&b.name));
            let course = Course { steps: if last { Course::usual(1).steps } else { 3400 }, ..Course::usual(own.elements.len()) };
            let best = (1..=if last { 3 } else { 1 }).map(|seed| {
                let net = teach(&own, &shown, &two, &Course { seed, ..course }, &mut |_, _| {});
                let off = if last { miss(&net, &kept.iter().collect::<Vec<_>>()) } else { [0.0; 3] };
                if last {
                    w.say(&format!("start {seed}: off by {:+.2}, scattered {:.2} meV an atom, forces {:.0} meV/A on {} boxes kept back", off[0] * MEV, off[1] * MEV, off[2] * MEV / ANGSTROM, kept.len()));
                }
                (off[2], net)
            }).min_by(|a, b| a.0.total_cmp(&b.0)).expect("a start").1;
            w.write(&net, &best.written());
            w.keep(&net);
            w.say(&format!("round {round}: taught {} boxes", shown.len()));
        }
    }
    let large = Large::read(&w.read(&format!("round-{}.large", ROUNDS.len() - 1))).expect("a large network");

    // 4. The small network, on what the large one's runs went through, and then on its own.
    let mut met: Vec<Arrangement> = Vec::new();
    let take = |met: &mut Vec<Arrangement>, run: &str| {
        let (by, holes) = w.seen(&own, run);
        met.extend(by.into_iter().flat_map(|b| b.1).chain(holes).map(|x| x.1));
    };
    for round in 0..ROUNDS.len() {
        take(&mut met, &format!("round-{round}"));
        // Every box as it was solved, too.
        met.extend(all.iter().skip(round).step_by(ROUNDS.len()).map(|b| b.solved.a.clone()));
    }
    let hard = |met: &[Arrangement]| -> Vec<Arrangement> { met.iter().cloned().chain(jostled(&own, met)).collect() };
    if !w.has("first.surface") {
        w.write("first.surface", &teach_small(&own, std::slice::from_ref(&large), hard(&met), &Small { passes: 15, ..Small::usual() }).written());
        w.say(&format!("the small network is taught {} arrangements", met.len()));
    }
    let every = |molecules: usize, copies: f64, ps: f64| given.iter().map(|g| [g[0], g[1], molecules as f64, copies, ps]).collect::<Vec<[f64; 5]>>();
    if !w.has("first/states.txt") {
        let first = w.surface("first.surface");
        go(&first, &first.network, &w.file("first"), &every(FEW, 1.0, 5.0), &How { seed: 200, lone: Some(1), keep: 0.02, ..How::default() });
        w.say("every state is run on it, eight molecules each");
    }
    take(&mut met, "first");
    // 5. The states.
    let mut name = String::from("small-0");
    for again in 0..3 {
        name = format!("small-{again}");
        let file = format!("{name}.surface");
        if !w.has(&file) {
            let from = if again == 0 { own.clone() } else { w.surface(&format!("small-{}.surface", again - 1)) };
            let course = Small { on: again > 0, pace: if again > 0 { 1e-3 } else { Small::usual().pace }, passes: if again > 0 { 10 } else { Small::usual().passes }, ..Small::usual() };
            w.write(&file, &teach_small(&from, std::slice::from_ref(&large), hard(&met), &course).written());
            w.keep(&file);
            w.say(&format!("{name} is taught {} arrangements", met.len()));
        }
        let s = w.surface(&file);
        if !w.has(&format!("{name}/states.txt")) {
            go(&s, &s.network, &w.file(&name), &every(MANY, 1.0, 10.0), &How { seed: 300 + again, ..How::default() });
        }
        w.keep(&format!("{name}/states.txt"));
        let lost = super::free::states(&w.read(&format!("{name}/states.txt"))).expect("states").1;
        w.say(&format!("{name}: every state is run, {lost} lost"));
        if lost == 0 {
            break;
        }
        take(&mut met, &name);
    }

    // 6. The last correction.
    let s = w.surface(&format!("{name}.surface"));
    let beads = format!("{name}-beads");
    if !w.has(&format!("{beads}/states.txt")) {
        go(&s, &s.network, &w.file(&beads), &every(FEW, 2.0, 4.0), &How { seed: 400, settle: Some(0.8), beads: true, ..How::default() });
    }
    if !w.has("last.txt") {
        let by = w.seen(&s, &beads).0;
        let (mut out, mut conditions) = (String::new(), String::new());
        for i in 0..LAST {
            // One state after another, and in each at times as far apart as can be.
            let (state, seen) = &by[i % by.len()];
            let turn = i / by.len();
            let a = &seen[(2 * turn + 1) * seen.len() / (2 * LAST.div_ceil(by.len()))];
            put(&mut out, &s, &format!("l{i:02}"), &a.1);
            writeln!(conditions, "l{i:02} {state} {}", a.0).expect("text");
        }
        w.write("last.conditions", &conditions);
        w.keep("last.conditions");
        w.write("last.txt", &out);
    }
    w.solve("last.txt");
    let path = |n: &str| w.file(n).to_string_lossy().into_owned();
    super::free::run(vec![path(&format!("{name}.surface")), "1.013,10".into(), path(&name), "--".into(), path(&format!("round-{}.large", ROUNDS.len() - 1)), path(&beads), "--".into(), format!("{}={}", path("solved"), path("last.txt")), path("last.conditions")]);
    w.say("done");
}

/// A round's arrangements: from each state's run the last that is whole, or, where a molecule
/// came apart, how it was a tenth of a picosecond before; and the densest few again, wider.
fn chosen(w: &Work, surface: &Surface, run: &str, round: usize, many: usize, atoms: usize) -> String {
    let (by, holes) = w.seen(surface, run);
    let wide = many / WIDER;
    let mut picks: Vec<Arrangement> = Vec::new();
    // Of a box that was lost its glances, the last first; those before it was all wrong are at their end.
    let mut lost: Vec<(&str, Vec<&Arrangement>)> = Vec::new();
    for (name, a) in &holes {
        let of = name.rsplit_once('g').expect("a glance's number").0;
        match lost.last_mut().filter(|l| l.0 == of) {
            Some(l) => l.1.push(a),
            None => lost.push((of, vec![a])),
        }
    }
    let good = |a: &&Arrangement| a.at.len() == FEW * atoms && sound(surface, a);
    picks.extend(lost.iter().filter_map(|(_, l)| l.iter().rev().copied().find(good).cloned()));
    // The last of each state's run, then the middle of each, until there are enough.
    for part in [1.0, 0.5, 0.75, 0.25] {
        for (_, seen) in &by {
            let to = (part * seen.len() as f64) as usize;
            if picks.len() < many - wide {
                picks.extend(seen[..to].iter().rev().map(|x| &x.1).find(good).cloned());
            }
        }
    }
    picks.truncate(many - wide);
    assert!(!picks.is_empty(), "no arrangement of {run} is whole");
    let mut out = String::new();
    picks.iter().enumerate().for_each(|(i, a)| put(&mut out, surface, &format!("r{round}n{i}"), a));
    let mut dense: Vec<usize> = (0..picks.len()).collect();
    dense.sort_by(|a, b| picks[*a].edge.total_cmp(&picks[*b].edge));
    for (k, &i) in dense.iter().take(wide).enumerate() {
        put(&mut out, surface, &format!("r{round}w{i}"), &wider(&picks[i], atoms, [1.03, 1.06, 1.1][k % 3]));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_round_looks_elsewhere() {
        let (a, b) = (spread(32, 10, 0), spread(32, 10, 1));
        assert!(a.windows(2).all(|w| w[0] < w[1]) && a[9] < 32, "{a:?}");
        assert!(a.iter().filter(|i| b.contains(i)).count() < 4, "{a:?} {b:?}");
    }

    #[test]
    fn a_wider_box_has_its_molecules_whole() {
        let a = Arrangement { edge: 10.0, kinds: [0, 1, 1, 0, 1, 1].into(), at: vec![[1.0, 2.0, 3.0], [2.0, 2.0, 3.0], [1.0, 3.0, 3.0], [6.0, 7.0, 8.0], [7.0, 7.0, 8.0], [6.0, 8.0, 8.0]] };
        let b = wider(&a, 3, 1.1);
        assert_eq!(b.edge, 11.0);
        for m in [0, 3] {
            for i in 1..3 {
                (0..3).for_each(|k| assert!((b.at[m + i][k] - b.at[m][k] - a.at[m + i][k] + a.at[m][k]).abs() < 1e-12));
            }
        }
        assert!((b.at[3][0] - b.at[0][0] - 5.5).abs() < 1e-12);
    }

    #[test]
    fn the_charges_are_the_dipoles() {
        let s = Surface::read(include_str!("../../tests/data/small.surface")).expect("a surface");
        let d: [f64; 3] = std::array::from_fn(|k| s.own.shape.iter().zip([-0.8, 0.4, 0.4]).map(|(r, q)| r[k] * q).sum());
        let got = charged(&s, &format!("energy -76\ndipole {} {} {}\n", d[0], d[1], d[2])).expect("charges");
        assert!(got.iter().zip([-0.8, 0.4, 0.4]).all(|(a, b)| (a - b).abs() < 1e-3), "{got:?}");
        // Off the molecule's own axis no charge to a kind makes it.
        assert!(charged(&s, &format!("dipole {} {} {}\n", d[0], d[1], d[2] + 1.0)).is_err());
        assert!(charged(&s, "energy -76\n").is_err());
    }

    #[test]
    fn pairs_are_as_near_as_they_are_to_be() {
        let s = Surface::read(include_str!("../../tests/data/small.surface")).expect("a surface");
        let all = arrangements(&s, &pairs(&s, 1000.0)).expect("pairs");
        assert_eq!(all.len(), PAIRS);
        // No two molecules are of one shape.
        let bond = |m: &[[f64; 3]]| (0..3).map(|k| (m[1][k] - m[0][k]).powi(2)).sum::<f64>().sqrt();
        let bonds: Vec<f64> = all.iter().flat_map(|a| a.1.at.chunks_exact(3).map(bond).collect::<Vec<_>>()).collect();
        let mean = bonds.iter().sum::<f64>() / bonds.len() as f64;
        let spread = (bonds.iter().map(|b| (b - mean).powi(2)).sum::<f64>() / bonds.len() as f64).sqrt();
        assert!(spread > 0.02 * mean && spread < 0.2 * mean, "{mean} {spread}");
        for (i, (_, a)) in all.iter().enumerate() {
            let near = nearest(&s, std::iter::once(a)).into_iter().fold(f64::INFINITY, f64::min);
            let from = NEAR[0] + (NEAR[1] - NEAR[0]) * i as f64 / PAIRS as f64;
            assert!(near > from - 1e-4 && near < from + (NEAR[1] - NEAR[0]) / PAIRS as f64 + 1e-4, "{i}: {near}");
        }
        // By kinds, and the same either way round.
        let walls = nearest(&s, all.iter().map(|a| &a.1));
        assert!(walls[1] == walls[2] && walls.iter().all(|w| *w >= NEAR[0] - 1e-6 && *w < 6.0), "{walls:?}");
    }

    /// Two by two is the whole of two molecules in the open, and of a crowd its forces and its
    /// answer to the edge are its energy's slopes, images and all.
    #[test]
    fn two_by_two_is_one_energy() {
        let shape = super::super::large::Shape { kinds: 2, channels: 3, radials: 3, hidden: 4, last: 3 };
        let mut net = Large::new(shape, 6.0, 0.1, 10.0, 0.0, 3);
        net.numbers.iter_mut().enumerate().for_each(|(i, x)| *x += 0.3 * (i as f64).sin());
        let two = TwoByTwo { net: &net, atoms: 3 };
        let kinds: Vec<usize> = [0, 1, 1].repeat(3);
        let at: Vec<[f64; 3]> = [[0.0, 0.0, 0.0], [4.0, 3.0, 1.0], [2.0, 6.5, 5.5]].iter().flat_map(|m: &[f64; 3]| [[0.0; 3], [1.8, 0.1, 0.0], [-0.5, 1.7, 0.2]].map(|x: [f64; 3]| std::array::from_fn(|k| x[k] + m[k]))).collect();
        let some = Arrangement { edge: f64::INFINITY, kinds: kinds[..6].into(), at: at[..6].to_vec() };
        let (a, b) = (two.answer(&some), net.answer(&some));
        assert!(a.energy.abs() > 1e-6 && (a.energy - b.energy).abs() < 1e-12 && (a.stretch - b.stretch).abs() < 1e-12);
        let a = Arrangement { edge: 7.5, kinds: kinds.into(), at };
        let said = two.answer(&a);
        let h = 1e-4;
        for (i, k) in [(0, 0), (4, 1), (8, 2)] {
            let moved = |by: f64| { let mut b = a.clone(); b.at[i][k] += by; two.answer(&b).energy };
            let want = -(moved(h) - moved(-h)) / (2.0 * h);
            assert!((said.forces[i][k] - want).abs() < 1e-6, "{} {want}", said.forces[i][k]);
        }
        let grown = |by: f64| two.answer(&Arrangement { edge: a.edge * by, at: a.at.iter().map(|x| x.map(|x| x * by)).collect(), ..a.clone() }).energy;
        let want = (grown(1.0 + h) - grown(1.0 - h)) / (2.0 * h);
        assert!((said.stretch - want).abs() < 1e-5, "{} {want}", said.stretch);
    }

    #[test]
    fn a_jostled_molecule_is_nearer_and_not_too_near() {
        let mut s = Surface::read(include_str!("../../tests/data/small.surface")).expect("a surface");
        s.walls.nearest = vec![3.8, 2.7, 2.7, 2.3];
        // Eight molecules on a loose grid, many times over.
        let a = Arrangement { edge: 13.0, kinds: s.kinds(8), at: (0..8).flat_map(|i| s.own.shape.iter().map(|x| std::array::from_fn(|k| x[k] + 6.5 * (i >> k & 1) as f64)).collect::<Vec<[f64; 3]>>()).collect() };
        let met = vec![a.clone(); 400];
        let got = jostled(&s, &met);
        assert!(got.len() > 25 && got.len() <= 40, "{}", got.len());
        let was = nearest(&s, std::iter::once(&a));
        let is = nearest(&s, got.iter());
        assert!(is.iter().zip(&s.walls.nearest).all(|(r, w)| r >= w) && is.iter().zip(&was).any(|(r, w)| *r < 0.8 * w), "{is:?} {was:?}");
        for b in &got {
            // One molecule moved, whole.
            let moved: Vec<usize> = (0..8).filter(|m| (0..3).any(|k| (b.at[3 * m][k] - a.at[3 * m][k]).abs() > 1e-9)).collect();
            assert_eq!(moved.len(), 1);
            (0..3).for_each(|k| assert!((b.at[3 * moved[0] + 1][k] - b.at[3 * moved[0]][k] - s.own.shape[1][k] + s.own.shape[0][k]).abs() < 1e-9));
        }
    }

    #[test]
    fn what_judges_has_no_twin_among_the_taught() {
        let named = |n: &str| Box { name: n.into(), solved: super::super::large::Solved { a: Arrangement { edge: 1.0, kinds: [].into(), at: vec![] }, energy: 0.0, forces: vec![] } };
        let all: Vec<Box> = ["r0n0", "r0n1", "r1n0", "r1n1", "r1n2", "r1w1", "r2n0", "r2n1", "r2n2", "r2w0"].map(named).into();
        assert_eq!(judges(&all, 2), ["r1n0", "r2n1"]);
    }
}
