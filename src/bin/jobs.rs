//! `phys-jobs`: does what a branch lists, and pushes back what came of it — how
//! the owner's PC takes work from the cloud with nobody pasting messages
//! (`docs/CLUSTER.md`, "Work by way of the repository").
//!
//! ```sh
//! phys-jobs DIRECTORY [--every SECONDS] [--once] [--branch NAME] [--results NAME] [--from URL]
//! ```
//!
//! `DIRECTORY` is its own: it keeps a clone to build in (`code`) and one for the
//! results (`results`) there, and touches nothing else. `--from` is the
//! repository: by default the one it had last time, or the first time the `origin`
//! of the one it is started in.
//!
//! Every so often it fetches the branch and does the jobs in `runs/pc/jobs/`, in the
//! order of their names, that have no `outcome.txt` on the results branch yet:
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
//! **What a job may be is decided here and not by the branch.** A program from
//! [`PROGRAMS`], settings from [`SETTINGS`], arguments that are plain relative paths and
//! names, and a commit that the branch already contains; anything else is refused and
//! said so. There is no way to state a command. What this does *not* do is make the
//! repository's own code safe: a job builds and runs it, so whoever can push to the
//! branch can run code on the machine, as with any build server.
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

/// The examples a job may name.
const PROGRAMS: [&str; 7] = ["learned", "surface_box", "pair_partners", "force_time", "coarse_first", "box_on_card", "box_vdw"];
/// The settings a job may give them.
const SETTINGS: [&str; 14] = ["SEED", "SETTLE", "LONE", "FAR", "TOL", "ENERGY", "GRID", "GRIDS", "FULL", "SINGLE", "CARD", "ALONE", "ONLY", "PHYS_PROFILE"];
/// How often what is there so far is pushed while a job runs.
const PUSH_EVERY: Duration = Duration::from_secs(1200);
/// Free memory under which a job is stopped, bytes, if it stays there a minute: a peak may
/// lean on the page file for less.
const LEAST_FREE: u64 = 500_000_000;

#[derive(Debug, Default, PartialEq)]
struct Job {
    commit: String,
    /// The directory of the crate whose example it is: the repository's own or `gpu`.
    gpu: bool,
    program: String,
    settings: Vec<(String, String)>,
    arguments: Vec<String>,
}

fn plain(x: &str, more: &str) -> bool {
    !x.is_empty() && x.len() <= 200 && x.chars().all(|c| c.is_ascii_alphanumeric() || more.contains(c))
}

/// The job a file states, or why it is refused.
fn parse(text: &str) -> Result<Job, String> {
    let mut job = Job::default();
    for line in text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
        let (key, value) = line.split_once(' ').ok_or(format!("a line that is one word: {line:?}"))?;
        let value = value.trim();
        match key {
            "commit" if value.len() == 40 && value.chars().all(|c| c.is_ascii_hexdigit()) => job.commit = value.into(),
            "crate" if value == "gpu" => job.gpu = true,
            "program" if PROGRAMS.contains(&value) => job.program = value.into(),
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
    branch: String,
    results_branch: String,
}

/// How a job ended.
enum End {
    Done,
    Failed(String),
    Stopped(String),
}

impl Runner {
    fn new(directory: &Path, url: &str, branch: &str, results_branch: &str) -> Result<Runner, String> {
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
        let r = Runner { code, results, branch: branch.into(), results_branch: results_branch.into() };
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

    /// Commits everything made that is not committed yet (breakpoints are not:
    /// `Runner::new` has git ignore them) and pushes it.
    fn push(&self, message: &str) -> Result<(), String> {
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
        self.send()
    }

    /// Pushes what is committed here and not there yet.
    fn send(&self) -> Result<(), String> {
        if git(&self.results, &["rev-parse", "-q", "--verify", "HEAD"]).is_err() {
            return Ok(());
        }
        let to = format!("HEAD:refs/heads/{}", self.results_branch);
        let mut why = String::new();
        for wait in [0, 5, 20] {
            std::thread::sleep(Duration::from_secs(wait));
            match git(&self.results, &["push", "-q", "origin", &to]) {
                Ok(_) => return Ok(()),
                Err(e) => why = e,
            }
            // Someone else's commit there first.
            if git(&self.results, &["fetch", "-q", "origin", &self.results_branch]).is_ok() {
                git(&self.results, &["merge", "-q", "--no-edit", "FETCH_HEAD"])?;
            }
        }
        Err(format!("the results could not be pushed and are kept for the next try: {why}"))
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
                End::Stopped(why.into())
            };
            short = if phys::electrons::scf::free_physical_memory().is_some_and(|m| m < LEAST_FREE) { short + 1 } else { 0 };
            if short >= 30 {
                return stop("the machine was under 0.5 GB of free memory");
            }
            if looked.elapsed() >= every {
                looked = Instant::now();
                if self.fetch().is_ok() && self.listed().is_ok_and(|l| !l.iter().any(|n| n == name)) {
                    return stop("taken off the branch");
                }
            }
            if pushed.elapsed() >= PUSH_EVERY {
                pushed = Instant::now();
                if let Err(e) = self.push(&format!("{name}: so far")) {
                    println!("  {e}");
                }
            }
            std::thread::sleep(Duration::from_secs(2));
        }
    }

    fn run(&self, name: &str, every: Duration) -> Result<End, String> {
        let text = git(&self.code, &["show", &format!("{}:runs/pc/jobs/{name}.job", self.tip())])?;
        let job = match parse(&text) {
            Ok(j) => j,
            Err(why) => return Ok(End::Failed(format!("refused: {why}"))),
        };
        if git(&self.code, &["merge-base", "--is-ancestor", &job.commit, &self.tip()]).is_err() {
            return Ok(End::Failed(format!("refused: {} is not on {}", job.commit, self.branch)));
        }
        git(&self.code, &["checkout", "-q", "--detach", "--force", &job.commit])?;
        let place = self.place(name);
        let log = |file: &str| std::fs::File::create(place.join(file)).map_err(|e| format!("{file}: {e}"));
        let at = if job.gpu { self.code.join("gpu") } else { self.code.clone() };
        let target = self.code.join("target");
        println!("  building {} at {}", job.program, &job.commit[..8]);
        let build = log("build.log")?;
        let child = Command::new("cargo").args(["build", "--release", "--example", &job.program]).current_dir(&at).env("CARGO_TARGET_DIR", &target).stdin(Stdio::null()).stdout(build.try_clone().map_err(|e| e.to_string())?).stderr(build).spawn().map_err(|e| format!("cargo: {e}"))?;
        match self.attend(name, child, every) {
            End::Done => {}
            End::Failed(e) => return Ok(End::Failed(format!("the build: {e}"))),
            stopped => return Ok(stopped),
        }
        println!("  running");
        let out = log("log.txt")?;
        let program = target.join("release/examples").join(format!("{}{}", job.program, std::env::consts::EXE_SUFFIX));
        let mut c = Command::new(program);
        // The machine's own settings of the same names do not leak in.
        SETTINGS.iter().for_each(|s| drop(c.env_remove(s)));
        c.envs(job.settings.iter().cloned());
        for a in &job.arguments {
            if a == "OUT" { c.arg(&place) } else { c.arg(a) };
        }
        let child = c.current_dir(&self.code).stdin(Stdio::null()).stdout(out.try_clone().map_err(|e| e.to_string())?).stderr(out).spawn().map_err(|e| format!("{}: {e}", job.program))?;
        Ok(self.attend(name, child, every))
    }

    /// Does the first job that has not been done; false if there is none.
    fn next(&self, every: Duration) -> Result<bool, String> {
        self.fetch()?;
        let Some(name) = self.listed()?.into_iter().find(|n| !self.place(n).join("outcome.txt").exists()) else { return Ok(false) };
        println!("{name}");
        let place = self.place(&name);
        std::fs::create_dir_all(&place).map_err(|e| format!("{}: {e}", place.display()))?;
        let clock = Instant::now();
        std::fs::write(place.join("started.txt"), "started\n").map_err(|e| e.to_string())?;
        self.push(&format!("{name}: started")).unwrap_or_else(|e| println!("  {e}"));
        let (word, why) = match self.run(&name, every)? {
            End::Done => ("done", String::new()),
            End::Failed(e) => ("failed", e),
            End::Stopped(e) => ("stopped", e),
        };
        println!("  {word} after {:.0} s {why}", clock.elapsed().as_secs_f64());
        std::fs::write(place.join("outcome.txt"), format!("{word} {why}\nseconds {:.0}\n", clock.elapsed().as_secs_f64())).map_err(|e| e.to_string())?;
        self.push(&format!("{name}: {word}")).unwrap_or_else(|e| println!("  {e}"));
        Ok(true)
    }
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

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let option = |name: &str| a.iter().position(|x| x == name).and_then(|i| a.get(i + 1)).cloned();
    let Some(directory) = a.first().filter(|x| !x.starts_with('-')) else {
        eprintln!("phys-jobs DIRECTORY [--every SECONDS] [--once] [--branch NAME] [--results NAME] [--from URL]");
        std::process::exit(2);
    };
    let every = Duration::from_secs(option("--every").map_or(300, |s| s.parse().expect("seconds")));
    let (branch, results) = (option("--branch").unwrap_or("claude/e8f-orchestrator".into()), option("--results").unwrap_or("claude/pc-results".into()));
    let directory = std::path::absolute(directory).expect("a directory");
    // Its own clone's, once it has one, wherever it is started.
    let known = |at: &Path| git(at, &["remote", "get-url", "origin"]).ok();
    let Some(url) = option("--from").or_else(|| known(&directory.join("code")).filter(|_| directory.join("code/.git").exists())).or_else(|| known(Path::new("."))) else {
        eprintln!("which repository? Start it the first time from inside a clone of it, or say --from URL");
        std::process::exit(2);
    };
    let runner = Runner::new(&directory, &url, &branch, &results).unwrap_or_else(|e| panic!("{e}"));
    stay_awake();
    println!("doing the jobs of {branch}, looking every {} s; results go to {results}. Ctrl-C ends it.", every.as_secs());
    loop {
        match runner.next(every) {
            Ok(true) => continue,
            Ok(false) if a.iter().any(|x| x == "--once") => return,
            // What an earlier push did not get through.
            Ok(false) => runner.push("what was not committed before").unwrap_or_else(|e| println!("  {e}")),
            // The network away, most likely: the next look may do better.
            Err(e) => {
                println!("  {e}");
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
    }
}
