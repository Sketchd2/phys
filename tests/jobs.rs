//! `phys-jobs` from end to end, on a repository of its own made here: a job is
//! built at the commit it names and run, its results come back on their own
//! branch, and one that is not allowed is refused and not run. And several machines at one
//! list: each job is done once, by one that is fit for it.
use std::path::{Path, PathBuf};
use std::process::Command;

fn git(at: &Path, a: &[&str]) -> String {
    let out = Command::new("git").arg("-C").arg(at).args(["-c", "user.name=t", "-c", "user.email=t@t"]).args(a).output().expect("git");
    assert!(out.status.success(), "git {a:?}: {}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8_lossy(&out.stdout).trim().into()
}

fn write(at: &Path, text: &str) {
    std::fs::create_dir_all(at.parent().expect("a parent")).expect("a directory");
    std::fs::write(at, text).expect("a file");
}

#[test]
fn listed_jobs_are_done_and_their_results_come_back() {
    let top = std::env::temp_dir().join(format!("phys-jobs-{}", std::process::id()));
    let (remote, work, pc) = (top.join("remote.git"), top.join("work"), top.join("pc"));
    std::fs::create_dir_all(&remote).expect("a directory");
    std::fs::create_dir_all(&work).expect("a directory");
    git(&remote, &["init", "-q", "--bare"]);
    git(&work, &["init", "-q", "-b", "main"]);
    git(&work, &["remote", "add", "origin", remote.to_str().expect("a path")]);
    // A program that writes down its argument and its setting, and a breakpoint.
    write(&work.join("Cargo.toml"), "[package]\nname = \"toy\"\nversion = \"0.1.0\"\nedition = \"2021\"\n[workspace]\n");
    write(&work.join("src/lib.rs"), "");
    let program = |word: &str| format!("fn main() {{ let a: Vec<String> = std::env::args().collect(); std::fs::write(format!(\"{{}}/made.txt\", a[1]), format!(\"{word} {{}} {{:?}}\", a[2], std::env::var(\"TOL\").ok())).unwrap(); std::fs::write(format!(\"{{}}/x.part\", a[1]), \"\").unwrap(); println!(\"said\"); }}");
    write(&work.join("examples/surface_box.rs"), &program("first"));
    git(&work, &["add", "-A"]);
    git(&work, &["commit", "-qm", "one"]);
    let first = git(&work, &["rev-parse", "HEAD"]);
    write(&work.join("examples/surface_box.rs"), &program("second"));
    // A commit the branch does not have.
    git(&work, &["checkout", "-qb", "elsewhere"]);
    git(&work, &["commit", "-qam", "aside"]);
    let aside = git(&work, &["rev-parse", "HEAD"]);
    git(&work, &["push", "-q", "origin", "elsewhere"]);
    git(&work, &["checkout", "-q", "main"]);
    let job = |name: &str, commit: &str, more: &str| write(&work.join(format!("runs/pc/jobs/{name}.job")), &format!("commit {commit}\nprogram surface_box\narg OUT\narg w8\n{more}"));
    job("001-good", &first, "env TOL 1e-7\n");
    job("002-not-allowed", &first, "arg ../../x\n");
    job("003-elsewhere", &aside, "");
    git(&work, &["add", "-A"]);
    git(&work, &["commit", "-qm", "jobs"]);
    git(&work, &["push", "-q", "origin", "main"]);
    let go = |from: Option<&Path>| {
        // From a directory that is no repository.
        let out = Command::new(env!("CARGO_BIN_EXE_phys-jobs")).current_dir(&top).arg(&pc).args(["--once", "--branch", "main", "--results", "back", "--name", "first"]).args(from.iter().flat_map(|f| [Path::new("--from"), *f])).env("TOL", "the machine's own").envs([("GIT_AUTHOR_NAME", "t"), ("GIT_AUTHOR_EMAIL", "t@t"), ("GIT_COMMITTER_NAME", "t"), ("GIT_COMMITTER_EMAIL", "t@t")]).output().expect("the runner");
        println!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
        assert!(out.status.success());
    };
    go(Some(&remote));
    let back = |file: &str| git(&remote, &["show", &format!("back:runs/pc/results/{file}")]);
    // Built at the commit named, not at the branch's tip.
    assert_eq!(back("001-good/made.txt"), "first w8 Some(\"1e-7\")");
    // As it stood when the program ended, and not under the name it was written to.
    assert_eq!(back("001-good/log.txt"), "said");
    assert!(back("001-good/outcome.txt").starts_with("done"));
    assert!(back("002-not-allowed/outcome.txt").starts_with("failed refused"));
    assert!(back("003-elsewhere/outcome.txt").starts_with("failed refused"));
    let files = git(&remote, &["ls-tree", "-r", "--name-only", "back"]);
    assert!(!files.contains(".part") && !files.contains("002-not-allowed/made.txt") && !files.contains("003-elsewhere/made.txt") && files.lines().all(|f| f.starts_with("runs/pc/results/") || ["runs/pc/machines/first.log", "runs/pc/machines/first.txt"].contains(&f)), "{files}");
    // Done once; a new job, and a setting it does not state, on the next look.
    let was = git(&remote, &["rev-parse", "back"]);
    // It knows the repository now.
    go(None);
    assert_eq!(git(&remote, &["rev-parse", "back"]), was, "nothing to do was done");
    job("004-again", &first, "");
    git(&work, &["add", "-A"]);
    git(&work, &["commit", "-qm", "another"]);
    git(&work, &["push", "-q", "origin", "main"]);
    go(None);
    assert_eq!(back("004-again/made.txt"), "first w8 None");
    // The whole repository in a file, every branch of it, and none of that on the results' branch.
    write(&work.join("runs/pc/jobs/005-keep.job"), &format!("commit {first}\nbackup repository\n"));
    git(&work, &["add", "-A"]);
    git(&work, &["commit", "-qm", "a backup"]);
    git(&work, &["push", "-q", "origin", "main"]);
    go(None);
    assert!(back("005-keep/outcome.txt").starts_with("done"), "{}", back("005-keep/log.txt"));
    let branches = back("005-keep/branches.txt");
    assert!(branches.contains(&format!("{aside} refs/heads/elsewhere")) && branches.contains(&format!("{} refs/heads/main", git(&work, &["rev-parse", "HEAD"]))) && branches.contains("refs/heads/back"), "{branches}");
    let read = top.join("read");
    git(&top, &["clone", "-q", "-b", "elsewhere", pc.join("backup/005-keep.bundle").to_str().expect("a path"), read.to_str().expect("a path")]);
    assert_eq!(git(&read, &["rev-parse", "HEAD"]), aside);
    assert_eq!(std::fs::read_dir(pc.join("backup")).expect("a directory").count(), 1, "what it was made by is left");
    assert!(!git(&remote, &["ls-tree", "-r", "--name-only", "back"]).contains(".bundle"));
    std::fs::remove_dir_all(&top).ok();
}

/// A repository whose program says which machine it runs on, by the directory it is built in, and takes a moment.
struct Yard {
    top: PathBuf,
}

impl Yard {
    fn new(name: &str) -> Yard {
        let top = std::env::temp_dir().join(format!("phys-yard-{name}-{}", std::process::id()));
        let y = Yard { top };
        std::fs::create_dir_all(y.at("remote.git")).expect("a directory");
        std::fs::create_dir_all(y.at("work")).expect("a directory");
        git(&y.at("remote.git"), &["init", "-q", "--bare"]);
        git(&y.at("work"), &["init", "-q", "-b", "main"]);
        git(&y.at("work"), &["remote", "add", "origin", y.at("remote.git").to_str().expect("a path")]);
        write(&y.at("work/Cargo.toml"), "[package]\nname = \"toy\"\nversion = \"0.1.0\"\nedition = \"2021\"\n[workspace]\n");
        write(&y.at("work/src/lib.rs"), "");
        // It goes on from what is there.
        write(&y.at("work/examples/surface_box.rs"), "fn main() { let a: Vec<String> = std::env::args().collect(); let f = format!(\"{}/made.txt\", a[1]); let was = std::fs::read_to_string(&f).unwrap_or_default(); std::fs::write(f, format!(\"{was}once\\n\")).unwrap(); std::thread::sleep(std::time::Duration::from_millis(700)); }");
        git(&y.at("work"), &["add", "-A"]);
        git(&y.at("work"), &["commit", "-qm", "one"]);
        y
    }

    fn at(&self, what: &str) -> PathBuf {
        self.top.join(what)
    }

    fn jobs(&self, jobs: &[(&str, &str)]) {
        let commit = git(&self.at("work"), &["rev-parse", "HEAD"]);
        for (name, more) in jobs {
            let what = if more.starts_with("rebuild") { String::new() } else { "program surface_box\narg OUT\n".into() };
            write(&self.at(&format!("work/runs/pc/jobs/{name}.job")), &format!("commit {commit}\n{what}{more}\n"));
        }
        git(&self.at("work"), &["add", "-A"]);
        git(&self.at("work"), &["commit", "-qm", "jobs"]);
        git(&self.at("work"), &["push", "-q", "origin", "main"]);
    }

    fn start(&self, directory: &str, more: &[&str]) -> std::process::Child {
        Command::new(env!("CARGO_BIN_EXE_phys-jobs")).current_dir(&self.top).arg(self.at(directory)).args(["--once", "--branch", "main", "--results", "back", "--from"]).arg(self.at("remote.git")).args(more).envs([("GIT_AUTHOR_NAME", "t"), ("GIT_AUTHOR_EMAIL", "t@t"), ("GIT_COMMITTER_NAME", "t"), ("GIT_COMMITTER_EMAIL", "t@t")]).stdout(std::process::Stdio::piped()).stderr(std::process::Stdio::piped()).spawn().expect("the runner")
    }

    fn go(&self, directory: &str, more: &[&str]) -> (bool, String) {
        let out = self.start(directory, more).wait_with_output().expect("the runner");
        let said = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
        println!("--- {directory}\n{said}");
        (out.status.success(), said)
    }

    fn back(&self, file: &str) -> String {
        git(&self.at("remote.git"), &["show", &format!("back:runs/pc/{file}")])
    }

    fn by(&self, job: &str) -> String {
        let out = self.back(&format!("results/{job}/outcome.txt"));
        assert!(out.starts_with("done"), "{job}: {out}");
        out.lines().find_map(|l| l.strip_prefix("by ")).unwrap_or_default().to_string()
    }
}

impl Drop for Yard {
    fn drop(&mut self) {
        std::fs::remove_dir_all(&self.top).ok();
    }
}

/// Three at once on nine jobs: every job once, and by nobody twice.
#[test]
fn machines_share_a_list_and_do_nothing_twice() {
    let y = Yard::new("share");
    let names: Vec<String> = (0..9).map(|i| format!("{i:03}-x")).collect();
    y.jobs(&names.iter().map(|n| (&n[..], "")).collect::<Vec<_>>());
    let going: Vec<_> = ["a", "b", "c"].iter().map(|m| y.start(m, &["--name", m])).collect();
    for g in going {
        let out = g.wait_with_output().expect("the runner");
        println!("---\n{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
        assert!(out.status.success());
    }
    let mut did = std::collections::BTreeMap::new();
    for n in &names {
        assert_eq!(y.back(&format!("results/{n}/made.txt")), "once", "{n}");
        let by = y.by(n);
        assert!(y.back(&format!("results/{n}/taken.txt")).starts_with(&format!("{by}\n")), "{n}: done by another than had it");
        *did.entry(by).or_insert(0) += 1;
    }
    assert!(did.len() == 3, "one did nothing: {did:?}");
}

#[test]
fn a_job_goes_to_a_machine_that_is_fit_for_it() {
    let y = Yard::new("fit");
    y.jobs(&[("001-big", "needs memory 90000"), ("002-named", "on b"), ("003-each", "on all"), ("004-any", ""), ("005-runner", "rebuild runner")]);
    // Without a name, or with one that will not do, it does not begin.
    assert!(!y.go("a", &[]).0);
    assert!(!y.go("a", &["--name", "My PC"]).0);
    let (_, said) = y.go("a", &["--name", "a"]);
    assert!(said.contains("001-big waits for another machine: it needs 90000 GB") && said.contains("002-named waits for another machine: it is for b"), "{said}");
    // It keeps its name.
    assert!(y.go("a", &[]).0);
    y.go("b", &["--name", "b"]);
    assert_eq!([y.by("002-named"), y.by("003-each/a"), y.by("003-each/b"), y.by("004-any")], ["b", "a", "b", "a"]);
    let files = git(&y.at("remote.git"), &["ls-tree", "-r", "--name-only", "back"]);
    assert!(!files.contains("001-big"), "{files}");
    // Both were set up after that runner was listed.
    assert!(y.back("results/005-runner/a/outcome.txt").starts_with("done not wanted") && y.back("results/005-runner/b/outcome.txt").starts_with("done not wanted"));
    // Another of a name that is there is told so and does nothing.
    y.jobs(&[("006-more", "")]);
    let (well, said) = y.go("c", &["--name", "a"]);
    assert!(!well && said.contains("another machine is called a"), "{said}");
    y.go("a", &[]);
    assert_eq!(y.by("006-more"), "a");
}

/// One that is gone loses its job to another, which goes on from what it had pushed; and does not
/// do it again when it comes back.
#[test]
fn what_a_machine_leaves_is_taken_up() {
    let y = Yard::new("gone");
    y.jobs(&[("001-first", "")]);
    y.go("a", &["--name", "a"]);
    y.jobs(&[("002-left", "")]);
    // As `a` leaves it when its power goes: taken, some of it pushed, and no end.
    let left = y.at("left");
    git(&y.top, &["clone", "-q", "-b", "back", y.at("remote.git").to_str().expect("a path"), left.to_str().expect("a path")]);
    write(&left.join("runs/pc/results/002-left/taken.txt"), "a\nsince 1\n");
    write(&left.join("runs/pc/results/002-left/made.txt"), "some\n");
    git(&left, &["add", "-A"]);
    git(&left, &["commit", "-qm", "so far"]);
    git(&left, &["push", "-q", "origin", "back"]);
    // While it is thought to be there, it keeps it.
    y.go("b", &["--name", "b"]);
    assert!(!git(&y.at("remote.git"), &["ls-tree", "-r", "--name-only", "back"]).contains("002-left/outcome.txt"));
    std::thread::sleep(std::time::Duration::from_secs(2));
    y.go("b", &["--gone", "1"]);
    assert_eq!(y.by("002-left"), "b");
    assert_eq!(y.back("results/002-left/made.txt"), "some\nonce");
    y.go("a", &[]);
    assert_eq!(y.back("results/002-left/made.txt"), "some\nonce");
    // What it had taken itself it takes up again.
    y.jobs(&[("003-own", "")]);
    git(&left, &["pull", "-q", "origin", "back"]);
    write(&left.join("runs/pc/results/003-own/taken.txt"), "a\nsince 1\n");
    git(&left, &["add", "-A"]);
    git(&left, &["commit", "-qm", "taken"]);
    git(&left, &["push", "-q", "origin", "back"]);
    y.go("a", &[]);
    assert_eq!(y.by("003-own"), "a");
}
