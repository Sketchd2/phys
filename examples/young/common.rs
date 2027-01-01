//! What the young star's long jobs share: many pieces of work at once, each written down as it is done, gone on with after a stop, and an end in time.
use std::collections::HashSet;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::{atomic::{AtomicBool, AtomicUsize, Ordering}, Mutex};
use std::time::Instant;

/// `OUT HOURS ...`: where to write, how long to go on, and the rest.
pub struct Job {
    pub out: PathBuf,
    /// For what is large and only of use for going on: not among the results, which are pushed.
    pub keep: PathBuf,
    hours: f64,
    before: f64,
    began: Instant,
    pub rest: Vec<String>,
}

impl Job {
    pub fn new(what: &str) -> Job {
        let args: Vec<String> = std::env::args().skip(1).collect();
        if args.len() < 2 { panic!("OUT HOURS ..."); }
        let out = PathBuf::from(&args[0]);
        let name = out.file_name().map_or("here".into(), |n| n.to_string_lossy().into_owned());
        let keep = PathBuf::from("target").join("kept").join(name).join(what);
        for d in [&out, &keep] { std::fs::create_dir_all(d).unwrap_or_else(|e| panic!("{}: {e}", d.display())); }
        let before = std::fs::read_to_string(out.join("hours.txt")).ok().and_then(|t| t.trim().parse().ok()).unwrap_or(0.0);
        if before > 0.0 { println!("going on after {before:.2} hours"); }
        Job { out, keep, hours: args[1].parse().expect("HOURS"), before, began: Instant::now(), rest: args[2..].to_vec() }
    }
    pub fn spent(&self) -> f64 { self.before + self.began.elapsed().as_secs_f64() / 3600.0 }
    /// Hours.
    #[allow(dead_code)]
    pub fn left(&self) -> f64 { (self.hours - self.spent()).max(0.0) }
    pub fn over(&self) -> bool { self.spent() >= self.hours }

    /// `work` on each of `all` not already in `OUT/file` by its name, its first column; what it gives is added there as a line. What is under way when
    /// the time is up is asked to stop ([`Job::over`]) and gives `None`. `hands`: how many at once, 0 for as many as there are processors.
    pub fn each<T: Sync>(&self, file: &str, head: &str, all: &[T], hands: usize, name: impl Fn(&T) -> String + Sync, work: impl Fn(&T) -> Option<String> + Sync) {
        let at = self.out.join(file);
        // A line the power cut short has no end, and is made again.
        let had = std::fs::read_to_string(&at).unwrap_or_default();
        let whole = had.rfind('\n').map_or("", |k| &had[..=k]);
        if whole.len() < had.len() || had.is_empty() { swap(&at, if whole.is_empty() { format!("{head}\n") } else { whole.into() }.as_bytes()); }
        let done: HashSet<&str> = whole.lines().skip(1).filter_map(|l| l.split(',').next()).collect();
        let to: Vec<&T> = all.iter().filter(|t| !done.contains(&name(t)[..])).collect();
        println!("{file}: {} of {} done before", all.len() - to.len(), all.len());
        let cores = std::thread::available_parallelism().map_or(1, |c| c.get());
        let hands = if hands == 0 { cores } else { hands.min(cores) };
        let (next, log, still) = (AtomicUsize::new(0), Mutex::new(std::fs::OpenOptions::new().append(true).open(&at).unwrap()), AtomicBool::new(true));
        std::thread::scope(|s| {
            let clock = s.spawn(|| while still.load(Ordering::Relaxed) {
                swap(&self.out.join("hours.txt"), format!("{:.4}\n", self.spent()).as_bytes());
                for _ in 0..30 { if still.load(Ordering::Relaxed) { std::thread::sleep(std::time::Duration::from_secs(1)); } }
            });
            let hands: Vec<_> = (0..hands.min(to.len())).map(|_| s.spawn(|| while !self.over() {
                let Some(t) = to.get(next.fetch_add(1, Ordering::Relaxed)) else { break };
                if let Some(line) = work(t) { let mut f = log.lock().unwrap(); writeln!(f, "{},{line}", name(t)).unwrap(); f.flush().unwrap(); }
            })).collect();
            let bad = hands.into_iter().filter_map(|h| h.join().err()).count();
            still.store(false, Ordering::Relaxed);
            clock.join().ok();
            if bad > 0 { println!("{bad} of the hands gave up: see above"); }
        });
        swap(&self.out.join("hours.txt"), format!("{:.4}\n", self.spent()).as_bytes());
    }
}

/// Written beside and put in place whole, so that a stop leaves the one or the other.
pub fn swap(at: &Path, what: &[u8]) {
    let new = at.with_extension("new");
    std::fs::write(&new, what).and_then(|_| std::fs::rename(&new, at)).unwrap_or_else(|e| println!("{}: {e}", at.display()));
}
