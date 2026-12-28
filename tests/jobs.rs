//! `phys-jobs` from end to end, on a repository of its own made here: a job is
//! built at the commit it names and run, its results come back on their own
//! branch, and one that is not allowed is refused and not run.
use std::path::Path;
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
        let out = Command::new(env!("CARGO_BIN_EXE_phys-jobs")).current_dir(&top).arg(&pc).args(["--once", "--branch", "main", "--results", "back"]).args(from.iter().flat_map(|f| [Path::new("--from"), *f])).env("TOL", "the machine's own").envs([("GIT_AUTHOR_NAME", "t"), ("GIT_AUTHOR_EMAIL", "t@t"), ("GIT_COMMITTER_NAME", "t"), ("GIT_COMMITTER_EMAIL", "t@t")]).output().expect("the runner");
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
    assert!(!files.contains(".part") && !files.contains("002-not-allowed/made.txt") && !files.contains("003-elsewhere/made.txt") && files.lines().all(|f| f.starts_with("runs/pc/results/") || f == "runs/pc/runner.log"), "{files}");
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
