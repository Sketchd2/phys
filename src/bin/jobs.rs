//! `phys-jobs`: does what a branch lists, and pushes back what came of it — how
//! the owner's PC takes work from the cloud with nobody pasting messages
//! (`docs/CLUSTER.md`, "Work by way of the repository").
//!
//! ```sh
//! phys-jobs DIRECTORY [--name NAME] [--every SECONDS] [--once] [--branch NAME] [--results NAME] [--from URL] [--trial SECONDS] [--gone SECONDS]
//! ```
//!
//! `DIRECTORY` is its own: it keeps a clone to build in (`code`) and one for the
//! results (`results`) there, and touches nothing else. `--from` is the
//! repository: by default the one it had last time, or the first time the `origin`
//! of the one it is started in.
//!
//! Every so often it fetches the branch and does the jobs in `runs/pc/jobs/`, in the
//! order of their names, that have no `outcome.txt` on the results branch yet and that
//! this machine is fit for:
//!
//! ```text
//! commit 7c0f51c59c21cbbd49e0707067925d6f4207387c
//! crate gpu
//! program box_on_card
//! env TOL 1e-7
//! arg runs/e8f/hogg/faster/w27.txt
//! arg OUT
//! arg w27
//! ```
//!
//! `OUT` is the job's place on the results branch, `runs/pc/results/JOB`. A job taken
//! off the branch while it runs is stopped.
//!
//! **Many machines share one list** (the owner's request, 2026-12-30). A machine is called what
//! `--name` says the first time and keeps that name; it says what it has, and that it is
//! there, in `runs/pc/machines/NAME.txt` on the results branch. A job may say what it wants:
//!
//! ```text
//! needs card          a graphics card, or `needs card 8` for one of 8 GB
//! needs memory 32     GB, as a machine is sold: 31.3 will do
//! needs cores 16
//! on NAME             that machine and no other; more such lines, any of those
//! on all              every machine, each into a place of its own, JOB/NAME
//! ```
//!
//! *One job, one machine.* A machine takes a job by pushing `taken.txt` into its place, and nothing
//! else in that push: of two that try at once the repository lets one through, and the other
//! looks again. One that has not been heard of for [`GONE`] has lost what it had taken, and
//! another goes on from the results it had pushed. When it comes back it sees that and stops.
//! *Who takes what:* first what only this machine is fit for of those that are there, then
//! the first of the list. So a machine with a card does not sit at work a plain one can do while
//! work for the card waits. A new runner, below, is `on all` unless it names a machine: each has to be made anew.
//!
//! **It can be made anew from afar.** A job of two lines, `commit` and `rebuild runner`,
//! builds this program at that commit and hands over to it. What is started by hand is
//! only a launcher: it runs the runner that is kept, in `DIRECTORY/runner`, as a
//! process of its own, and that one tries the next. A new one has to look at the branch once before it is kept; one
//! that ends before that, or takes more than [`TRIAL`], is given up for the one before,
//! and the job's outcome says so. What the runner says is in `runs/pc/machines/NAME.log` on the
//! results branch too. A launcher built again by hand starts with itself.
//!
//! **It can keep the repository's whole history safe.** A job of two lines, `commit` and
//! `backup repository`, writes every branch into one file, `DIRECTORY/backup/JOB.bundle`,
//! makes a repository of that file to see that it can be, and puts the branches it then has
//! in the job's `branches.txt`. `git clone JOB.bundle` reads it. Nothing of it is pushed.
//!
//! **What a job may be is decided here and not by the job.** A program from
//! [`PROGRAMS`], settings from [`SETTINGS`], arguments that are plain relative paths and
//! names, and a commit that the branch already contains; anything else is refused and
//! said so. There is no way to state a command. What this does *not* do is make the
//! repository's own code safe: a job builds and runs it, and may put a new runner with
//! other lists in this one's place, so whoever can push to the branch can run code on the
//! machine, as with any build server. The lists keep out mistakes, not them.
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

/// The examples a job may name.
const PROGRAMS: [&str; 13] = ["substance", "learned", "surface_box", "pair_partners", "force_time", "coarse_first", "box_on_card", "box_vdw", "ice", "young_clumps", "young_layer", "young_rocks", "crystal_rounds"];
/// And the programs proper.
const PROPER: [&str; 3] = ["phys-teach", "phys-crystal", "phys-properties"];
/// The settings a job may give them.
const SETTINGS: [&str; 30] = ["RELATIVISTIC", "CUT", "TURNS", "MOST", "BEADS", "SWUNG", "GROWN", "SEED", "SETTLE", "LONE", "FAR", "TOL", "ENERGY", "GRID", "GRIDS", "FULL", "SINGLE", "CARD", "ALONE", "ONLY", "PHYS_PROFILE", "FROM", "STARTS", "WAVES", "UNITS", "ROOM", "LEAST", "FIRST", "APART", "ROUNDS"];
/// How often what is there so far is pushed while a job runs.
const PUSH_EVERY: Duration = Duration::from_secs(1200);
/// Free memory under which a job is stopped, bytes, if it stays there a minute: a peak may
/// lean on the page file for less.
const LEAST_FREE: u64 = 500_000_000;
/// How long a new runner has to show that it can look at the branch: the network may be away a while.
const TRIAL: Duration = Duration::from_secs(1800);
/// How long after a machine was last heard of its work is another's. It is heard of every
/// [`PUSH_EVERY`] at work and every [`BEAT`] with nothing to do.
const GONE: u64 = 3 * 3600;
const BEAT: u64 = 3600;
/// What a runner ends with when another is to be started in its place.
const HAND_OVER: i32 = 75;

/// Where what is said is also written, so that it can be read from afar.
static LOG: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();

/// Says a line: to the log first, for a window whose text is being selected holds up
/// whoever prints to it until a key is pressed.
fn say(line: &str) {
    if let Some(at) = LOG.get().filter(|p| p.parent().is_some_and(|d| d.exists())) {
        use std::io::Write;
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
        let when = format!("{:02}:{:02}:{:02} UTC", now / 3600 % 24, now / 60 % 60, now % 60);
        std::fs::OpenOptions::new().create(true).append(true).open(at).and_then(|mut f| writeln!(f, "{when} {line}")).ok();
    }
    println!("{line}");
}

/// Turns off selecting by a click in this window, which holds up whoever prints to it.
fn no_selecting() {
    #[cfg(windows)]
    {
        use std::ffi::c_void;
        #[link(name = "kernel32")]
        extern "system" {
            fn GetStdHandle(which: u32) -> *mut c_void;
            fn GetConsoleMode(console: *mut c_void, mode: *mut u32) -> i32;
            fn SetConsoleMode(console: *mut c_void, mode: u32) -> i32;
        }
        let mut mode = 0u32;
        // Safety: the handle is this process's own input, and `mode` outlives the call that fills it.
        unsafe {
            let input = GetStdHandle(-10i32 as u32);
            if GetConsoleMode(input, &mut mode) != 0 {
                // Quick edit off; the flag beside it is what makes that heeded.
                SetConsoleMode(input, mode & !0x40 | 0x80);
            }
        }
    }
}

#[derive(Debug, Default, Clone, PartialEq)]
struct Job {
    commit: String,
    /// The directory of the crate whose example it is: the repository's own or `gpu`.
    gpu: bool,
    program: String,
    /// Not a program to run but this one to be built again.
    rebuild: bool,
    /// Nor is this: the repository is written to a file and kept.
    backup: bool,
    settings: Vec<(String, String)>,
    arguments: Vec<String>,
    needs: Needs,
    /// The machines it is for; any, if none is named.
    on: Vec<String>,
    /// Every machine that may do it does.
    each: bool,
}

/// What a machine has to have, GB and cores.
#[derive(Debug, Default, Clone, PartialEq)]
struct Needs {
    card: Option<f64>,
    memory: f64,
    cores: usize,
}

/// A machine, as it says it is.
#[derive(Debug, Default, Clone, PartialEq)]
struct Machine {
    name: String,
    /// Drawn once for its directory: two machines of one name are told apart by it.
    id: String,
    /// When it was last heard of, seconds since 1970.
    beat: u64,
    cores: usize,
    memory: f64,
    /// Its card's memory and what it is called.
    card: Option<(f64, String)>,
}

const GB: f64 = 1024.0 * 1024.0 * 1024.0;

fn now() -> u64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs())
}

/// Whether a machine has as much as is wanted: one sold as 32 GB says some 31.
fn enough(has: f64, wanted: f64) -> bool {
    has * 1.08 >= wanted
}

impl Machine {
    /// What this one has. The name and the draw are its directory's.
    fn here(name: &str, id: &str) -> Machine {
        let asked = Command::new("nvidia-smi").args(["--query-gpu=memory.total,name", "--format=csv,noheader,nounits"]).output().ok();
        let card = asked.and_then(|o| {
            let text = String::from_utf8_lossy(&o.stdout).into_owned();
            let (size, called) = text.lines().next()?.split_once(',')?;
            Some((size.trim().parse::<f64>().ok()? / 1024.0, called.trim().to_string()))
        });
        Machine { name: name.into(), id: id.into(), beat: 0, cores: std::thread::available_parallelism().map_or(1, |n| n.get()), memory: phys::electrons::scf::physical_memory().map_or(0.0, |m| m as f64 / GB), card }
    }

    fn said(&self) -> String {
        let card = self.card.as_ref().map_or(String::new(), |(m, n)| format!("card {m:.1} {n}\n"));
        format!("id {}\nbeat {}\ncores {}\nmemory {:.1}\n{card}", self.id, self.beat, self.cores, self.memory)
    }

    fn read(name: &str, text: &str) -> Machine {
        let mut m = Machine { name: name.into(), ..Machine::default() };
        for (key, value) in text.lines().filter_map(|l| l.split_once(' ')) {
            match key {
                "id" => m.id = value.into(),
                "beat" => m.beat = value.parse().unwrap_or(0),
                "cores" => m.cores = value.parse().unwrap_or(0),
                "memory" => m.memory = value.parse().unwrap_or(0.0),
                "card" => m.card = value.split_once(' ').and_then(|(s, n)| Some((s.parse().ok()?, n.into()))),
                _ => {}
            }
        }
        m
    }

    /// Why a job is not for this machine, if it is not.
    fn unfit(&self, job: &Job) -> Option<String> {
        if !job.on.is_empty() && !job.on.contains(&self.name) {
            return Some(format!("it is for {}", job.on.join(", ")));
        }
        match (&self.card, job.needs.card) {
            (None, Some(_)) => return Some("it needs a card".into()),
            (Some((has, _)), Some(wanted)) if !enough(*has, wanted) => return Some(format!("it needs a card of {wanted} GB, and this has {has:.1}")),
            _ => {}
        }
        if !enough(self.memory, job.needs.memory) {
            return Some(format!("it needs {} GB of memory, and this has {:.1}", job.needs.memory, self.memory));
        }
        (self.cores < job.needs.cores).then(|| format!("it needs {} cores, and this has {}", job.needs.cores, self.cores))
    }
}

/// A job nobody has finished, and who of those that are there has taken it.
struct Open {
    name: String,
    job: Job,
    taken: Option<String>,
}

/// Which of the open jobs `me` is to do, with those of `others` that are there: what it has begun,
/// then the first that none of them is fit for, then the first.
fn choose<'a>(open: &'a [Open], me: &Machine, others: &[Machine]) -> Option<&'a Open> {
    let mine: Vec<&Open> = open.iter().filter(|o| me.unfit(&o.job).is_none()).collect();
    let free = |o: &&&Open| o.taken.is_none();
    let begun = mine.iter().find(|o| o.taken.as_ref() == Some(&me.name));
    let only = mine.iter().filter(free).find(|o| o.job.each || others.iter().all(|m| m.unfit(&o.job).is_some()));
    begun.or(only).or_else(|| mine.iter().find(free)).copied()
}

fn plain(x: &str, more: &str) -> bool {
    !x.is_empty() && x.len() <= 200 && x.chars().all(|c| c.is_ascii_alphanumeric() || more.contains(c))
}

/// What a machine may be called: it is a file's name, and `all` is all of them.
fn named(x: &str) -> bool {
    x != "all" && x.len() <= 30 && !x.starts_with('-') && !x.is_empty() && x.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-')
}

/// The job a file states, or why it is refused.
fn parse(text: &str) -> Result<Job, String> {
    let mut job = Job::default();
    for line in text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
        let (key, value) = line.split_once(' ').ok_or(format!("a line that is one word: {line:?}"))?;
        let value = value.trim();
        match key {
            "commit" if value.len() == 40 && value.chars().all(|c| c.is_ascii_hexdigit()) => job.commit = value.into(),
            "rebuild" if value == "runner" => job.rebuild = true,
            "backup" if value == "repository" => job.backup = true,
            "crate" if value == "gpu" => job.gpu = true,
            "program" if PROGRAMS.contains(&value) || PROPER.contains(&value) => job.program = value.into(),
            "on" if value == "all" => job.each = true,
            "on" if named(value) => job.on.push(value.into()),
            "needs" => {
                let (what, much) = value.split_once(' ').map_or((value, None), |(w, m)| (w, m.trim().parse::<f64>().ok().filter(|m| *m > 0.0 && *m < 1e5)));
                match (what, much, value.contains(' ')) {
                    ("card", much, said) if said == much.is_some() => job.needs.card = Some(much.unwrap_or(0.0)),
                    ("memory", Some(m), _) => job.needs.memory = m,
                    ("cores", Some(m), _) if m.fract() == 0.0 => job.needs.cores = m as usize,
                    _ => return Err(format!("a need that is not understood: {value:?}")),
                }
            }
            "env" => {
                let (name, to) = value.split_once(' ').ok_or(format!("a setting without a value: {value:?}"))?;
                if !SETTINGS.contains(&name) || !plain(to, "-.,;") {
                    return Err(format!("a setting that is not allowed: {value:?}"));
                }
                job.settings.push((name.into(), to.into()));
            }
            // Relative, forward, and never out of the clone.
            "arg" if plain(value, "-_./") && !value.starts_with(['/', '-', '.']) && !value.split('/').any(|p| p == "..") => job.arguments.push(value.into()),
            _ => return Err(format!("not allowed: {line:?}")),
        }
    }
    if job.rebuild || job.backup {
        let only = Job { commit: job.commit.clone(), rebuild: job.rebuild, backup: !job.rebuild, on: job.on.clone(), each: job.each, ..Job::default() };
        if job != only || job.commit.is_empty() {
            return Err("a new runner, or a backup, is a commit, the machines it is for, and nothing else".into());
        }
        // Every machine has a runner of its own.
        job.each |= job.rebuild;
        return Ok(job);
    }
    if job.commit.is_empty() || job.program.is_empty() {
        return Err("a job needs a commit and a program".into());
    }
    Ok(job)
}

/// Runs git in `at` and gives what it printed, or what it complained of.
fn git(at: &Path, arguments: &[&str]) -> Result<String, String> {
    // Never a question nobody is there to answer.
    let out = Command::new("git").arg("-C").arg(at).args(arguments).env("GIT_TERMINAL_PROMPT", "0").output().map_err(|e| format!("git: {e}"))?;
    if out.status.success() {
        Ok(String::from_utf8_lossy(&out.stdout).trim().into())
    } else {
        Err(format!("git {}: {}", arguments.join(" "), String::from_utf8_lossy(&out.stderr).trim()))
    }
}

struct Runner {
    code: PathBuf,
    results: PathBuf,
    /// Where the runners are that were built from afar.
    runners: PathBuf,
    branch: String,
    results_branch: String,
    me: Machine,
    gone: u64,
    /// What was said of jobs that wait for another machine.
    told: std::cell::RefCell<Vec<String>>,
}

/// How a job ended.
enum End {
    Done,
    Failed(String),
    Stopped(String),
    /// A new runner is ready, and this one is to end.
    HandOver,
    /// Another machine has it now.
    Lost,
}

impl Runner {
    fn new(directory: &Path, url: &str, branch: &str, results_branch: &str, me: Machine, gone: u64) -> Result<Runner, String> {
        let (code, results) = (directory.join("code"), directory.join("results"));
        for at in [&code, &results] {
            if !at.join(".git").exists() {
                std::fs::create_dir_all(at).map_err(|e| format!("{}: {e}", at.display()))?;
                git(at, &["init", "-q"])?;
                git(at, &["remote", "add", "origin", url])?;
                // Results come back as they were written.
                git(at, &["config", "core.autocrlf", "false"])?;
            }
            std::fs::create_dir_all(at.join(".git/info")).and_then(|_| std::fs::write(at.join(".git/info/exclude"), "*.part\n*.new\n")).map_err(|e| e.to_string())?;
            if !at.join(".git/HEAD").exists() {
                return Err(format!("{} is not a git repository", at.display()));
            }
        }
        let r = Runner { code, results, runners: directory.join("runner"), branch: branch.into(), results_branch: results_branch.into(), me, gone, told: Default::default() };
        match git(&r.results, &["fetch", "-q", "origin", &r.results_branch]) {
            // What was made here and not pushed before a stop is kept.
            Ok(_) if git(&r.results, &["rev-parse", "-q", "--verify", "HEAD"]).is_err() => drop(git(&r.results, &["checkout", "-q", "-B", &r.results_branch, "FETCH_HEAD"])?),
            Ok(_) => {}
            Err(_) if git(&r.results, &["rev-parse", "-q", "--verify", "HEAD"]).is_ok() => {}
            // A branch of its own, with no history but its results.
            Err(_) => drop(git(&r.results, &["symbolic-ref", "HEAD", &format!("refs/heads/{}", r.results_branch)])?),
        }
        Ok(r)
    }

    fn fetch(&self) -> Result<(), String> {
        git(&self.code, &["fetch", "-q", "origin", &format!("+refs/heads/{0}:refs/remotes/origin/{0}", self.branch)]).map(drop)
    }

    fn tip(&self) -> String {
        format!("refs/remotes/origin/{}", self.branch)
    }

    /// The names of the jobs on the branch, in order.
    fn listed(&self) -> Result<Vec<String>, String> {
        let all = git(&self.code, &["ls-tree", "--name-only", &self.tip(), "runs/pc/jobs/"])?;
        let mut names: Vec<String> = all.lines().filter_map(|l| l.strip_prefix("runs/pc/jobs/")?.strip_suffix(".job")).filter(|n| plain(n, "-_")).map(String::from).collect();
        names.sort();
        Ok(names)
    }

    fn place(&self, name: &str) -> PathBuf {
        self.results.join("runs/pc/results").join(name)
    }

    fn seat(&self, name: &str) -> PathBuf {
        self.results.join("runs/pc/machines").join(format!("{name}.txt"))
    }

    /// The other machines that have been heard of lately.
    fn others(&self) -> Vec<Machine> {
        let mut all: Vec<Machine> = std::fs::read_dir(self.results.join("runs/pc/machines")).into_iter().flatten().flatten().filter_map(|f| {
            let name = f.file_name().to_string_lossy().strip_suffix(".txt")?.to_string();
            Some(Machine::read(&name, &std::fs::read_to_string(f.path()).ok()?))
        }).filter(|m| m.name != self.me.name && m.beat + self.gone > now()).collect();
        all.sort_by(|a, b| a.name.cmp(&b.name));
        all
    }

    /// Writes down that this machine is there and what it is at; with nothing new to say, only once in [`BEAT`].
    fn beat(&self, doing: &str, always: bool) -> Result<(), String> {
        let at = self.seat(&self.me.name);
        let was = std::fs::read_to_string(&at).unwrap_or_default();
        let before = Machine::read(&self.me.name, &was);
        if !before.id.is_empty() && before.id != self.me.id && before.beat + self.gone > now() {
            return Err(format!("another machine is called {}: give this one a name of its own with --name", self.me.name));
        }
        let text = |beat: u64| Machine { beat, ..self.me.clone() }.said() + &if doing.is_empty() { String::new() } else { format!("doing {doing}\n") };
        if always || was != text(before.beat) || before.beat + BEAT < now() {
            std::fs::create_dir_all(at.parent().expect("a directory")).and_then(|_| std::fs::write(&at, text(now()))).map_err(|e| format!("{}: {e}", at.display()))?;
        }
        Ok(())
    }

    /// Who has taken a job, if that machine is still there.
    fn holder(&self, place: &str) -> Option<String> {
        let said = std::fs::read_to_string(self.place(place).join("taken.txt")).ok()?;
        let name = said.lines().next()?.to_string();
        (name == self.me.name || self.others().iter().any(|m| m.name == name)).then_some(name)
    }

    /// Takes a job, unless another machine was first: then false, and all that has changed is known here.
    /// Nothing else of this machine's may be waiting to be pushed.
    fn take(&self, place: &str) -> Result<bool, String> {
        let at = self.place(place);
        std::fs::create_dir_all(&at).and_then(|_| std::fs::write(at.join("taken.txt"), format!("{}\nsince {}\n", self.me.name, now()))).map_err(|e| format!("{}: {e}", at.display()))?;
        self.beat(place, true)?;
        self.commit(&format!("{place}: taken by {}", self.me.name))?;
        let Err(why) = git(&self.results, &["push", "-q", "origin", &format!("HEAD:refs/heads/{}", self.results_branch)]) else { return Ok(true) };
        // It is not taken, whatever the reason; what else that commit had, the log, is kept.
        git(&self.results, &["reset", "-q", "HEAD~1"])?;
        // Who had it before, if one that is gone did.
        if git(&at, &["checkout", "-q", "HEAD", "--", "taken.txt"]).is_err() {
            std::fs::remove_file(at.join("taken.txt")).map_err(|e| e.to_string())?;
        }
        self.beat("", true)?;
        self.commit("here")?;
        git(&self.results, &["fetch", "-q", "origin", &self.results_branch])?;
        if git(&self.results, &["merge-base", "--is-ancestor", "FETCH_HEAD", "HEAD"]).is_ok() {
            // Nobody was first: the repository would not have it.
            return Err(format!("{place} could not be taken: {why}"));
        }
        self.take_in()?;
        Ok(false)
    }

    /// Brings in what the other machines have pushed.
    fn take_in(&self) -> Result<(), String> {
        if git(&self.results, &["ls-remote", "--heads", "origin", &self.results_branch])?.is_empty() {
            return Ok(());
        }
        git(&self.results, &["fetch", "-q", "origin", &self.results_branch])?;
        // Each writes in places of its own; where two did, one had lost the job and the other's counts.
        if let Err(e) = git(&self.results, &["merge", "-q", "--no-edit", "-X", "theirs", "FETCH_HEAD"]) {
            git(&self.results, &["merge", "--abort"]).ok();
            let kept = format!("kept-{}", now());
            git(&self.results, &["branch", &kept])?;
            git(&self.results, &["reset", "-q", "--hard", "FETCH_HEAD"])?;
            say(&format!("  what was here did not go with what the others have, and is kept as {kept}: {e}"));
        }
        Ok(())
    }

    /// Commits everything made that is not committed yet (breakpoints are not:
    /// `Runner::new` has git ignore them) and pushes it.
    fn push(&self, message: &str) -> Result<(), String> {
        self.commit(message)?;
        self.send()
    }

    /// Whether anything waits to be committed but this machine's log, which every start adds a line to.
    fn news(&self) -> Result<bool, String> {
        let log = format!("machines/{}.log", self.me.name);
        Ok(self.results.join("runs").exists() && git(&self.results, &["status", "--porcelain", "--untracked-files=all", "--", "runs"])?.lines().any(|l| !l.ends_with(&log)))
    }

    fn commit(&self, message: &str) -> Result<(), String> {
        if self.results.join("runs").exists() {
            git(&self.results, &["add", "-A", "--", "runs"])?;
            // What git says is waiting, and not the exit of a comparison with a
            // commit that may not be there: the first one on the PC was never made.
            let waiting = git(&self.results, &["status", "--porcelain", "--untracked-files=all", "--", "runs"])?;
            // Git left new files out for an afternoon and gave no error.
            if let Some(out) = waiting.lines().find(|l| l.starts_with("??")) {
                return Err(format!("git would not take a result: {out}"));
            }
            if !waiting.is_empty() {
                git(&self.results, &["commit", "-q", "-m", message])?;
            }
            git(&self.results, &["rev-parse", "-q", "--verify", "HEAD"]).map_err(|_| format!("git committed nothing: {}", git(&self.results, &["status"]).unwrap_or_else(|e| e)))?;
        }
        Ok(())
    }

    /// Pushes what is committed here and not there yet.
    fn send(&self) -> Result<(), String> {
        if git(&self.results, &["rev-parse", "-q", "--verify", "HEAD"]).is_err() {
            return Ok(());
        }
        let to = format!("HEAD:refs/heads/{}", self.results_branch);
        let mut why = String::new();
        for wait in [0, 0, 5, 20] {
            std::thread::sleep(Duration::from_secs(wait));
            match git(&self.results, &["push", "-q", "origin", &to]) {
                Ok(_) => return Ok(()),
                Err(e) => why = e,
            }
            // Another's commit there first.
            self.take_in().ok();
        }
        Err(format!("the results could not be pushed and are kept for the next try: {why}"))
    }

    /// Stops what is still running of the programs this runner built, and nothing else: they
    /// are known by where they are, in its own clone. Stopping a program does not stop the
    /// ones it started on Windows, and one so left slowed a day's boxes to a third.
    fn sweep(&self) {
        let ours = self.code.join("target/release/examples");
        #[cfg(windows)]
        let done = {
            let at = ours.to_string_lossy().replace('/', "\\").replace('\'', "''");
            let ask = format!("$p = @(Get-Process | Where-Object {{ $_.Path -and $_.Path.StartsWith('{at}\\', 'OrdinalIgnoreCase') }}); $p | Stop-Process -Force; $p.Count");
            Command::new("powershell").args(["-NoProfile", "-NonInteractive", "-Command", &ask]).output().map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        };
        #[cfg(not(windows))]
        let done = Command::new("pkill").args(["-c", "-9", "-f", &format!("^{}/", ours.to_string_lossy())]).output().map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string());
        match done {
            Ok(n) if n == "0" || n.is_empty() => {}
            Ok(n) => say(&format!("  stopped {n} left running from before")),
            Err(e) => say(&format!("  could not look for what is left running: {e}")),
        }
    }

    /// Says how the graphics card is: how hot, how fast of how fast it could be, its power, how busy, and what
    /// holds it back (NVIDIA's own bits). Asked before a job builds, it says whether anything
    /// else is using it. On the night of 2026-12-28 every box took half as long again and nothing told why.
    fn card(&self) {
        const ASKED: &str = "--query-gpu=temperature.gpu,clocks.sm,clocks.max.sm,power.draw,power.limit,utilization.gpu,memory.used,clocks_throttle_reasons.active";
        let Ok(out) = Command::new("nvidia-smi").args([ASKED, "--format=csv,noheader,nounits"]).output() else { return };
        let text = String::from_utf8_lossy(&out.stdout).into_owned();
        if let [hot, now, most, power, limit, busy, held, why] = text.lines().next().unwrap_or_default().split(',').map(str::trim).collect::<Vec<_>>()[..] {
            say(&format!("  the card: {hot} C, {now} of {most} MHz, {power} of {limit} W, {busy}% busy, {held} MB held, held back by {why}"));
        }
    }

    /// Whether another machine took this job over, this one having been away.
    fn lost(&self, place: &str) -> bool {
        std::fs::read_to_string(self.place(place).join("taken.txt")).is_ok_and(|t| t.lines().next() != Some(&self.me.name))
    }

    /// Waits for `child`, pushing what there is now and then, and stops it if its
    /// job is taken off the branch or the machine runs out of memory.
    fn attend(&self, name: &str, mut child: Child, every: Duration) -> End {
        let (mut looked, mut pushed, mut short) = (Instant::now(), Instant::now(), 0);
        loop {
            match child.try_wait() {
                Ok(Some(s)) if s.success() => return End::Done,
                Ok(Some(s)) => return End::Failed(format!("the program ended with {s}")),
                Ok(None) => {}
                Err(e) => return End::Failed(format!("the program was lost: {e}")),
            }
            let mut stop = |why: &str| {
                child.kill().ok();
                child.wait().ok();
                self.sweep();
                End::Stopped(why.into())
            };
            short = if phys::electrons::scf::free_physical_memory().is_some_and(|m| m < LEAST_FREE) { short + 1 } else { 0 };
            if short >= 30 {
                return stop("the machine was under 0.5 GB of free memory");
            }
            if looked.elapsed() >= every {
                looked = Instant::now();
                let job = name.split('/').next().unwrap_or(name);
                if self.fetch().is_ok() && self.listed().is_ok_and(|l| !l.iter().any(|n| n == job)) {
                    return stop("taken off the branch");
                }
            }
            if pushed.elapsed() >= PUSH_EVERY {
                pushed = Instant::now();
                self.card();
                self.show_log(name);
                if let Err(e) = self.beat(name, true).and_then(|_| self.push(&format!("{name}: so far"))) {
                    say(&format!("  {e}"));
                }
                if self.lost(name) {
                    stop("");
                    return End::Lost;
                }
            }
            std::thread::sleep(Duration::from_secs(2));
        }
    }

    /// What a job on the branch says, or why it is refused.
    fn stated(&self, name: &str) -> Result<Result<Job, String>, String> {
        Ok(parse(&git(&self.code, &["show", &format!("{}:runs/pc/jobs/{name}.job", self.tip())])?))
    }

    /// Does a job into `name`, its place among the results.
    fn run(&self, name: &str, job: &Job, every: Duration) -> Result<End, String> {
        if git(&self.code, &["merge-base", "--is-ancestor", &job.commit, &self.tip()]).is_err() {
            return Ok(End::Failed(format!("refused: {} is not on {}", job.commit, self.branch)));
        }
        git(&self.code, &["checkout", "-q", "--detach", "--force", &job.commit])?;
        let place = self.place(name);
        if job.rebuild {
            return self.rebuild(name, &job.commit, every);
        }
        if job.backup {
            return self.backup(name, every);
        }
        let log = |file: &str| std::fs::File::create(place.join(file)).map_err(|e| format!("{file}: {e}"));
        let at = if job.gpu { self.code.join("gpu") } else { self.code.clone() };
        let target = self.code.join("target");
        say(&format!("  building {} at {}", job.program, &job.commit[..8]));
        let build = log("build.log")?;
        let proper = PROPER.contains(&&job.program[..]);
        // A thread that gives up is that thread's end and not the program's, for work of days that nobody watches.
        let child = Command::new("cargo").args(["build", "--release", "--config", "profile.release.panic='unwind'", if proper { "--bin" } else { "--example" }, &job.program]).current_dir(&at).env("CARGO_TARGET_DIR", &target).stdin(Stdio::null()).stdout(build.try_clone().map_err(|e| e.to_string())?).stderr(build).spawn().map_err(|e| format!("cargo: {e}"))?;
        match self.attend(name, child, every) {
            End::Done => {}
            End::Failed(e) => return Ok(End::Failed(format!("the build: {e}"))),
            stopped => return Ok(stopped),
        }
        say(&format!("  running"));
        // Not under the name git is to take: Windows tells it a file still open is empty.
        let out = log("log.new")?;
        let program = target.join(if proper { "release" } else { "release/examples" }).join(format!("{}{}", job.program, std::env::consts::EXE_SUFFIX));
        let mut c = Command::new(program);
        // The machine's own settings of the same names do not leak in.
        SETTINGS.iter().for_each(|s| drop(c.env_remove(s)));
        c.envs(job.settings.iter().cloned());
        for a in &job.arguments {
            if a == "OUT" { c.arg(&place) } else { c.arg(a) };
        }
        let child = c.current_dir(&self.code).stdin(Stdio::null()).stdout(out.try_clone().map_err(|e| e.to_string())?).stderr(out).spawn().map_err(|e| format!("{}: {e}", job.program))?;
        let end = self.attend(name, child, every);
        self.show_log(name);
        std::fs::remove_file(place.join("log.new")).ok();
        Ok(end)
    }

    /// What the job's program has printed so far, as `log.txt`.
    fn show_log(&self, name: &str) {
        let place = self.place(name);
        std::fs::copy(place.join("log.new"), place.join("log.txt")).ok();
    }

    /// Builds this program at `commit` and leaves it on trial.
    fn rebuild(&self, name: &str, commit: &str, every: Duration) -> Result<End, String> {
        say(&format!("  building a new runner at {}", &commit[..8]));
        let target = self.code.join("target");
        let build = std::fs::File::create(self.place(name).join("build.log")).map_err(|e| format!("build.log: {e}"))?;
        let child = Command::new("cargo").args(["build", "--release", "--bin", "phys-jobs"]).current_dir(&self.code).env("CARGO_TARGET_DIR", &target).stdin(Stdio::null()).stdout(build.try_clone().map_err(|e| e.to_string())?).stderr(build).spawn().map_err(|e| format!("cargo: {e}"))?;
        match self.attend(name, child, every) {
            End::Done => {}
            End::Failed(e) => return Ok(End::Failed(format!("the build: {e}"))),
            other => return Ok(other),
        }
        // A name of its own: the one that is running cannot be written over.
        let file = format!("{}-{}{}", name.replace('/', "-"), &commit[..12], std::env::consts::EXE_SUFFIX);
        let made = target.join("release").join(format!("phys-jobs{}", std::env::consts::EXE_SUFFIX));
        std::fs::create_dir_all(&self.runners).and_then(|_| std::fs::copy(made, self.runners.join(&file))).map_err(|e| format!("the new runner: {e}"))?;
        std::fs::write(self.runners.join("next"), format!("{file}\n{name}\n{commit}\n")).map_err(|e| format!("the new runner: {e}"))?;
        Ok(End::HandOver)
    }

    /// Writes the whole repository to one file and sees that it can be read back.
    fn backup(&self, name: &str, every: Duration) -> Result<End, String> {
        let kept = self.runners.with_file_name("backup");
        std::fs::create_dir_all(&kept).map_err(|e| format!("{}: {e}", kept.display()))?;
        let (whole, again, file) = (kept.join("whole.git"), kept.join("again.git"), kept.join(format!("{}.bundle", name.replace('/', "-"))));
        let clear = || [&whole, &again].into_iter().for_each(|d| drop(std::fs::remove_dir_all(d)));
        clear(); // What a stop left half made.
        let url = git(&self.code, &["remote", "get-url", "origin"])?;
        let log = std::fs::File::create(self.place(name).join("log.txt")).map_err(|e| format!("log.txt: {e}"))?;
        let path = |p: &Path| p.to_string_lossy().into_owned();
        let (whole_, again_, file_) = (path(&whole), path(&again), path(&file));
        for step in [
            vec!["clone", "-q", "--mirror", &url, &whole_],
            vec!["-C", &whole_, "bundle", "create", "-q", &file_, "--all"],
            // Making a repository of it reads every part and its sum.
            vec!["clone", "-q", "--mirror", &file_, &again_],
            vec!["-C", &again_, "fsck", "--connectivity-only"],
        ] {
            let child = Command::new("git").args(&step).env("GIT_TERMINAL_PROMPT", "0").stdin(Stdio::null()).stdout(log.try_clone().map_err(|e| e.to_string())?).stderr(log.try_clone().map_err(|e| e.to_string())?).spawn().map_err(|e| format!("git: {e}"))?;
            match self.attend(name, child, every) {
                End::Done => {}
                other => {
                    clear();
                    return Ok(other);
                }
            }
        }
        let branches = git(&again, &["for-each-ref", "--format=%(objectname) %(refname)"])?;
        std::fs::write(self.place(name).join("branches.txt"), format!("{branches}\n")).map_err(|e| format!("branches.txt: {e}"))?;
        clear();
        let size = std::fs::metadata(&file).map_err(|e| format!("{}: {e}", file.display()))?.len();
        say(&format!("  {} branches in backup/{name}.bundle, {:.0} MB", branches.lines().count(), size as f64 / 1e6));
        Ok(End::Done)
    }

    fn outcome(&self, name: &str, text: &str) -> Result<(), String> {
        std::fs::create_dir_all(self.place(name)).and_then(|_| std::fs::write(self.place(name).join("outcome.txt"), text)).map_err(|e| e.to_string())
    }

    /// Having looked at the branch, a runner on trial is the one to keep; and one that was
    /// given up is told of by the one before it.
    fn settle_trial(&self) -> Result<(), String> {
        let failed = self.runners.join("failed");
        // `trial` is how runners before the evening of 2026-12-27 left it.
        let trial = [self.runners.join("next"), self.runners.join("trial")].into_iter().find(|f| f.exists()).unwrap_or_else(|| self.runners.join("next"));
        if let Ok(said) = std::fs::read_to_string(&failed) {
            let mut lines = said.lines();
            let name = lines.nth(1).unwrap_or_default().to_string();
            let why = lines.nth(1).unwrap_or_default();
            self.outcome(&name, &format!("failed the new runner was given up for the one before: {why}\n"))?;
            self.push(&format!("{name}: failed"))?;
            std::fs::remove_file(&failed).map_err(|e| e.to_string())?;
        }
        let Ok(said) = std::fs::read_to_string(&trial) else { return Ok(()) };
        let mut lines = said.lines();
        let (file, name, commit) = (lines.next().unwrap_or_default(), lines.next().unwrap_or_default(), lines.next().unwrap_or_default());
        std::fs::rename(&trial, self.runners.join("current")).map_err(|e| e.to_string())?;
        say(&format!("  this is the runner of {commit}"));
        // The ones before it are of no more use.
        for old in std::fs::read_dir(&self.runners).into_iter().flatten().flatten() {
            let n = old.file_name().to_string_lossy().into_owned();
            if n != file && !["current", "started-by", "failed"].contains(&&n[..]) {
                std::fs::remove_file(old.path()).ok();
            }
        }
        self.outcome(name, &format!("done the runner is now that of {commit}\n"))?;
        self.push(&format!("{name}: done")).unwrap_or_else(|e| say(&format!("  {e}")));
        // The one that keeps an eye on this part is still the old one's.
        if trial.ends_with("next") {
            std::process::exit(HAND_OVER);
        }
        Ok(())
    }

    /// A machine that has just been set up was built from what is newest: the runners listed by then are not for it.
    fn arrive(&self) -> Result<(), String> {
        let new = self.runners.with_file_name("new-here");
        if !new.exists() {
            return Ok(());
        }
        for name in self.listed()? {
            if self.stated(&name)?.is_ok_and(|j| j.rebuild) && !self.place(&name).join("outcome.txt").exists() {
                self.outcome(&format!("{name}/{}", self.me.name), "done not wanted: this machine was set up after it\n")?;
            }
        }
        std::fs::remove_file(new).map_err(|e| e.to_string())
    }

    /// Does one job that is open and for this machine; false if there is none.
    fn next(&self, every: Duration) -> Result<bool, String> {
        self.fetch()?;
        if self.news()? {
            self.commit("what was not committed before")?;
        }
        self.take_in()?;
        self.settle_trial()?;
        self.arrive()?;
        self.beat("", false)?;
        if self.news()? {
            self.commit("here")?;
        }
        self.send()?;
        let (name, job) = loop {
            let mut open = Vec::new();
            for name in self.listed()? {
                if self.place(&name).join("outcome.txt").exists() {
                    continue;
                }
                let job = match self.stated(&name)? {
                    Ok(j) => j,
                    // Whoever sees it first says so.
                    Err(why) => {
                        say(&format!("{name}\n  refused: {why}"));
                        self.outcome(&name, &format!("failed refused: {why}\nby {}\n", self.me.name))?;
                        self.push(&format!("{name}: failed"))?;
                        continue;
                    }
                };
                let place = if job.each { format!("{name}/{}", self.me.name) } else { name.clone() };
                if !self.place(&place).join("outcome.txt").exists() {
                    open.push(Open { taken: self.holder(&place), name: place, job });
                }
            }
            let Some(it) = choose(&open, &self.me, &self.others()) else {
                // Said once for as long as it stays so.
                let waits: Vec<String> = open.iter().filter(|o| o.taken.is_none()).filter_map(|o| Some(format!("  {} waits for another machine: {}", o.name, self.me.unfit(&o.job)?))).collect();
                let mut told = self.told.borrow_mut();
                waits.iter().filter(|w| !told.contains(w)).for_each(|w| say(w));
                *told = waits;
                return Ok(false);
            };
            if it.taken.is_some() || self.take(&it.name)? {
                break (it.name.clone(), it.job.clone());
            }
            say(&format!("  {} was taken by another machine a moment before", it.name));
        };
        say(&name);
        self.card();
        let place = self.place(&name);
        std::fs::create_dir_all(&place).map_err(|e| format!("{}: {e}", place.display()))?;
        let clock = Instant::now();
        let (word, why) = match self.run(&name, &job, every)? {
            End::Done => ("done", String::new()),
            End::Failed(e) => ("failed", e),
            End::Stopped(e) => ("stopped", e),
            End::HandOver => ("done", "built; handing over to it".into()),
            End::Lost => {
                say("  another machine took it over while this one was away");
                return Ok(true);
            }
        };
        say(&format!("  {word} after {:.0} s {why}", clock.elapsed().as_secs_f64()));
        std::fs::write(place.join("outcome.txt"), format!("{word} {why}\nseconds {:.0}\nby {}\n", clock.elapsed().as_secs_f64(), self.me.name)).map_err(|e| e.to_string())?;
        self.beat("", true)?;
        self.push(&format!("{name}: {word}")).unwrap_or_else(|e| say(&format!("  {e}")));
        if self.runners.join("next").exists() {
            std::process::exit(HAND_OVER);
        }
        Ok(true)
    }
}

/// What this machine is called and the draw that tells it from another of the name: kept in its directory
/// from the first start on. The one there was before machines had names is `pc`.
fn called(directory: &Path, asked: Option<String>) -> Result<(String, String), String> {
    let at = directory.join("machine");
    let kept = std::fs::read_to_string(&at).unwrap_or_default();
    let (was, id) = kept.trim().split_once(' ').map_or((None, None), |(n, i)| (Some(n.to_string()), Some(i.to_string())));
    let name = asked.or(was).or_else(|| directory.join("results/runs/pc/runner.log").exists().then(|| "pc".into())).ok_or("what is this machine to be called? Say --name NAME the first time: small letters, digits and dashes, and not one that says whose it is or where, for everybody can read it")?;
    if !named(&name) {
        return Err(format!("not a name for a machine: {name:?}; small letters, digits and dashes"));
    }
    if id.is_none() && !directory.join("results").exists() {
        std::fs::create_dir_all(directory).and_then(|_| std::fs::write(directory.join("new-here"), "")).map_err(|e| format!("{}: {e}", directory.display()))?;
    }
    // Drawn from what the system seeds its tables with.
    let id = id.unwrap_or_else(|| format!("{:016x}", std::hash::BuildHasher::hash_one(&std::collections::hash_map::RandomState::new(), now())));
    std::fs::create_dir_all(directory).and_then(|_| std::fs::write(&at, format!("{name} {id}\n"))).map_err(|e| format!("{}: {e}", at.display()))?;
    Ok((name, id))
}

/// Asks Windows not to sleep while this runs; it changes no setting.
fn stay_awake() {
    #[cfg(windows)]
    {
        #[link(name = "kernel32")]
        extern "system" {
            fn SetThreadExecutionState(flags: u32) -> u32;
        }
        // Continuous, system required.
        // Safety: a call with no pointers.
        unsafe { SetThreadExecutionState(0x8000_0001) };
    }
}

/// Starts the runner that is kept, or this one, for as long as it asks to be followed.
fn launch(directory: &Path, arguments: &[String]) -> i32 {
    let at = directory.join("runner");
    let me = std::env::current_exe().expect("this program");
    std::fs::create_dir_all(&at).expect("a directory for the runners");
    // Built again by hand since: then this is the newest.
    let mark = std::fs::metadata(&me).map(|m| format!("{} {:?}", m.len(), m.modified().ok())).unwrap_or_default();
    if std::fs::read_to_string(at.join("started-by")).ok().as_deref() != Some(&mark) {
        ["current", "next", "trial", "failed"].iter().for_each(|f| drop(std::fs::remove_file(at.join(f))));
        std::fs::write(at.join("started-by"), &mark).expect("a place to keep the runners");
    }
    loop {
        let kept = std::fs::read_to_string(at.join("current")).ok().and_then(|s| s.lines().next().map(|f| at.join(f))).filter(|p| p.exists());
        match Command::new(kept.unwrap_or(me.clone())).args(arguments).arg("--worker").status() {
            Ok(s) if s.code() == Some(HAND_OVER) => continue,
            Ok(s) => {
                if !s.success() {
                    say(&format!("  the runner ended with {s}"));
                }
                return s.code().unwrap_or(1);
            }
            Err(e) => {
                say(&format!("  the runner could not be started: {e}"));
                return 1;
            }
        }
    }
}

/// Keeps an eye on the part that does the work, which is this program run once more.
///
/// It is started again when it ends as it should not. When it leaves a new runner ready,
/// that one is tried: it has `trial` to look at the branch, after which it says it is kept
/// and this one makes way for it; if it ends first, or is late, the old one goes on.
///
/// This used to be the launcher's, which cannot be changed from afar, and which held a
/// runner to be on trial for as long as it ran: when such a runner made the next one
/// ready it was taken for one overdue and stopped, twice on 2026-12-27.
fn tend(directory: &Path, arguments: &[String], trial: Duration) -> i32 {
    let me = std::env::current_exe().expect("this program");
    let at = directory.join("runner");
    let next = || std::fs::read_to_string(at.join("next")).ok();
    let mut quick = 0;
    loop {
        let began = Instant::now();
        let tried = next();
        let file = tried.as_ref().and_then(|t| t.lines().next()).map(|f| at.join(f));
        let mut late = false;
        let end = Command::new(file.as_ref().unwrap_or(&me)).args(arguments).arg("--doing").spawn().and_then(|mut child| loop {
            if let Some(s) = child.try_wait()? {
                break Ok(s);
            }
            // Only until it is kept, when its note is gone.
            if tried.is_some() && !late && began.elapsed() > trial && next() == tried {
                late = true;
                child.kill()?;
            }
            std::thread::sleep(Duration::from_millis(500));
        });
        let code = end.as_ref().ok().and_then(|s| s.code());
        let how = end.map_or_else(|e| e.to_string(), |s| s.to_string());
        if let Some(note) = tried {
            if next().as_ref() == Some(&note) {
                let why = if late { format!("it had not looked at the branch after {} s", trial.as_secs()) } else { format!("it ended with {how}") };
                say(&format!("  the new runner is given up: {why}"));
                std::fs::write(at.join("failed"), format!("{note}{why}\n")).expect("a note of it");
                std::fs::remove_file(at.join("next")).expect("the trial to be over");
                continue;
            }
            // Kept: its own keeper is to have this one's place, however it ended.
            return HAND_OVER;
        }
        // Another is ready, however this one ended.
        if next().is_some() {
            continue;
        }
        if code == Some(0) {
            return 0;
        }
        say(&format!("  the runner ended as it should not, after {:.0} s: {how}", began.elapsed().as_secs_f64()));
        quick = if began.elapsed() < Duration::from_secs(120) { quick + 1 } else { 0 };
        if quick == 5 || arguments.iter().any(|x| x == "--once") {
            return code.unwrap_or(1);
        }
        std::thread::sleep(Duration::from_secs(20));
        say("  started again");
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let option = |name: &str| a.iter().position(|x| x == name).and_then(|i| a.get(i + 1)).cloned();
    let Some(directory) = a.first().filter(|x| !x.starts_with('-')) else {
        eprintln!("phys-jobs DIRECTORY [--name NAME] [--every SECONDS] [--once] [--branch NAME] [--results NAME] [--from URL]");
        std::process::exit(2);
    };
    let every = Duration::from_secs(option("--every").map_or(300, |s| s.parse().expect("seconds")));
    let (branch, results) = (option("--branch").unwrap_or("claude/e8f-orchestrator".into()), option("--results").unwrap_or("claude/pc-results".into()));
    let directory = std::path::absolute(directory).expect("a directory");
    let (name, id) = called(&directory, option("--name")).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(2);
    });
    LOG.set(directory.join(format!("results/runs/pc/machines/{name}.log"))).ok();
    no_selecting();
    if !a.iter().any(|x| x == "--worker") {
        std::process::exit(launch(&directory, &a));
    }
    if !a.iter().any(|x| x == "--doing") {
        let trial = option("--trial").map_or(TRIAL, |s| Duration::from_secs(s.parse().expect("seconds")));
        std::process::exit(tend(&directory, &a, trial));
    }
    // Its own clone's, once it has one, wherever it is started.
    let known = |at: &Path| git(at, &["remote", "get-url", "origin"]).ok();
    let Some(url) = option("--from").or_else(|| known(&directory.join("code")).filter(|_| directory.join("code/.git").exists())).or_else(|| known(Path::new("."))) else {
        eprintln!("which repository? Start it the first time from inside a clone of it, or say --from URL");
        std::process::exit(2);
    };
    let gone = option("--gone").map_or(GONE, |s| s.parse().expect("seconds"));
    let me = Machine::here(&name, &id);
    let runner = Runner::new(&directory, &url, &branch, &results, me.clone(), gone).unwrap_or_else(|e| panic!("{e}"));
    stay_awake();
    runner.sweep();
    say(&format!("this is {name}: {} cores, {:.1} GB, {}", me.cores, me.memory, me.card.map_or("no card".into(), |(m, n)| format!("{n} of {m:.1} GB"))));
    say(&format!("doing the jobs of {branch}, looking every {} s; results go to {results}. Ctrl-C ends it.", every.as_secs()));
    loop {
        match runner.next(every) {
            Ok(true) => continue,
            Ok(false) if a.iter().any(|x| x == "--once") => return,
            // What an earlier push did not get through.
            Ok(false) => runner.push("what was not committed before").unwrap_or_else(|e| say(&format!("  {e}"))),
            // The network away, most likely: the next look may do better.
            Err(e) => {
                say(&format!("  {e}"));
                if a.iter().any(|x| x == "--once") {
                    std::process::exit(1);
                }
            }
        }
        std::thread::sleep(every);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const GOOD: &str = "commit 7c0f51c59c21cbbd49e0707067925d6f4207387c\ncrate gpu\nprogram box_on_card\nenv TOL 1e-7\nenv GRIDS 30,8;50,12\narg runs/a_b/w27.txt\narg OUT\narg w27\n";

    #[test]
    fn a_job_is_a_listed_program_with_plain_arguments_and_nothing_else() {
        let j = parse(GOOD).expect("a job");
        assert_eq!((j.gpu, &j.program[..], j.settings.len(), j.arguments.len()), (true, "box_on_card", 2, 3));
        for bad in [
            "program powershell", "program ../x", "program", "crate ../elsewhere", "env PATH x", "env RUSTFLAGS x", "env TOL a b", "env TOL $(x)", "arg ../x", "arg runs/../../x", "arg /etc/passwd", "arg C:/x",
            "arg a\\b", "arg --config", "arg .git/config", "arg a b", "arg a;b", "run x", "commit HEAD", "commit 7c0f51c5",
        ] {
            assert!(parse(&format!("{GOOD}{bad}\n")).is_err(), "{bad:?} was let through");
        }
        assert!(parse("program surface_box\n").is_err(), "no commit");
        let commit = GOOD.lines().next().expect("a line");
        assert!(parse(&format!("{commit}\nrebuild runner\n")).expect("a new runner").rebuild);
        assert!(parse(&format!("{commit}\nbackup repository\n")).expect("a backup").backup);
        assert!(!j.rebuild && !j.backup);
        for bad in [format!("{GOOD}backup repository\n"), format!("{commit}\nbackup C:/x\n"), format!("{commit}\nbackup repository\nrebuild runner\n"), format!("{commit}\nbackup repository\narg OUT\n")] {
            assert!(parse(&bad).is_err(), "{bad:?} was let through");
        }
        assert!(parse(&format!("{commit}\nrebuild runner\non server-1\n")).is_ok_and(|j| j.each && j.on == ["server-1"]), "one machine's runner");
        for bad in [format!("{commit}\nrebuild runner\nneeds card\n"), format!("{GOOD}rebuild runner\n"), format!("{commit}\nrebuild x\n"), "rebuild runner\n".into(), format!("{commit}\nrebuild runner\nenv TOL 1\n"), format!("{commit}\nrebuild runner\narg OUT\n")] {
            assert!(parse(&bad).is_err(), "{bad:?} was let through");
        }
    }

    fn machine(name: &str, cores: usize, memory: f64, card: Option<f64>) -> Machine {
        Machine { name: name.into(), id: "x".into(), beat: 5, cores, memory, card: card.map(|c| (c, "a card of 1".into())) }
    }

    #[test]
    fn a_job_says_what_it_needs_and_whom_it_is_for() {
        let of = |more: &str| parse(&format!("{GOOD}{more}"));
        let j = of("needs card 8\nneeds memory 32\nneeds cores 16\non pc\non server-1\n").expect("a job");
        assert_eq!(j.needs, Needs { card: Some(8.0), memory: 32.0, cores: 16 });
        assert!(j.on == ["pc", "server-1"] && !j.each);
        assert_eq!(of("needs card\n").expect("a job").needs.card, Some(0.0));
        assert!(of("on all\n").expect("a job").each);
        for bad in ["needs", "needs luck", "needs memory", "needs memory much", "needs memory -1", "needs cores 1.5", "needs card big", "on", "on ../x", "on PC", "on a b", "on -x"] {
            assert!(of(&format!("{bad}\n")).is_err(), "{bad:?} was let through");
        }
        // As a machine says it is, and as another reads it.
        let m = machine("pc", 12, 15.9, Some(6.0));
        assert_eq!(Machine::read("pc", &(m.said() + "doing 001\n")), m);
        let fit = |m: &Machine, more: &str| m.unfit(&of(more).expect("a job")).is_none();
        assert!(fit(&m, "needs card\nneeds card 6\nneeds memory 16\nneeds cores 12\non pc\n"));
        for more in ["needs card 8\n", "needs memory 32\n", "needs cores 16\n", "on server-1\n"] {
            assert!(!fit(&m, more), "{more:?}");
        }
        assert!(!fit(&machine("s", 64, 256.0, None), "needs card\n"));
        assert!(fit(&machine("s", 64, 31.2, None), "needs memory 32\n"), "sold as 32");
    }

    #[test]
    fn who_does_what() {
        let (pc, server) = (machine("pc", 12, 16.0, Some(6.0)), machine("server", 32, 128.0, None));
        let list = |jobs: &[(&str, &str, Option<&str>)]| -> Vec<Open> { jobs.iter().map(|(n, more, t)| Open { name: n.to_string(), job: parse(&format!("{GOOD}{more}")).expect("a job"), taken: t.map(String::from) }).collect() };
        let pick = |open: &[Open], me: &Machine, others: &[Machine]| choose(open, me, others).map(|o| o.name.clone()).unwrap_or_default();
        let open = list(&[("1", "", None), ("2", "needs memory 64\n", None), ("3", "needs card\n", None)]);
        // By itself, in the order of the list, passing over what it cannot do.
        assert_eq!(pick(&open, &pc, &[]), "1");
        assert_eq!(pick(&open[1..], &pc, &[]), "3");
        // With another there, what the other cannot do comes first.
        assert_eq!(pick(&open, &pc, std::slice::from_ref(&server)), "3");
        assert_eq!(pick(&open, &server, std::slice::from_ref(&pc)), "2");
        assert_eq!(pick(&open[..1], &server, std::slice::from_ref(&pc)), "1");
        // What it has begun goes before anything, and what another has is let be.
        let open = list(&[("1", "", Some("server")), ("2", "needs card\n", None), ("3", "", Some("pc")), ("4", "", None)]);
        assert_eq!(pick(&open, &pc, std::slice::from_ref(&server)), "3");
        assert_eq!(pick(&open[..1], &pc, std::slice::from_ref(&server)), "");
        assert_eq!(pick(&open, &machine("third", 4, 8.0, None), &[pc, server]), "4");
    }

    /// What is on the list is read here before a machine reads it: a word mistyped is a job refused for good.
    #[test]
    fn every_job_on_the_list_is_one() {
        let at = Path::new(env!("CARGO_MANIFEST_DIR")).join("runs/pc/jobs");
        let mut seen = 0;
        for f in std::fs::read_dir(at).expect("the list").flatten() {
            let text = std::fs::read_to_string(f.path()).expect("a job");
            assert!(parse(&text).is_ok(), "{:?}: {:?}", f.file_name(), parse(&text));
            seen += 1;
        }
        assert!(seen > 0);
    }
}
