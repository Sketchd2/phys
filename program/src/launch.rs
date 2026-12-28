//! Opening a test: building it, finding what was built, and running that with
//! `PHYS_WATCH` set to this viewer's address.
//!
//! The test is run as itself and not through `cargo test`, so that closing the
//! window can stop it.

use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

/// The engine's folder: the one this is run in or under, or else the one this
/// was built from.
pub fn home() -> PathBuf {
    let is_it = |p: &Path| p.join("tests").is_dir() && p.join("src/watch.rs").is_file();
    let here = std::env::current_dir().unwrap_or_default();
    here.ancestors().find(|p| is_it(p)).map(Path::to_path_buf).unwrap_or_else(|| {
        Path::new(env!("CARGO_MANIFEST_DIR")).parent().map(Path::to_path_buf).unwrap_or_default()
    })
}

/// The test files that run a world, which is what makes one worth watching.
pub fn watchable() -> Vec<String> {
    let mut out: Vec<String> = std::fs::read_dir(home().join("tests"))
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|f| {
            let p = f.path();
            let name = p.file_stem()?.to_str()?.to_string();
            (p.extension()? == "rs" && std::fs::read_to_string(&p).ok()?.lines().any(|l| l.contains(".step_frame(") || l.contains(".advance_node("))).then_some(name)
        })
        .collect();
    out.sort();
    out
}

/// Build one of the engine's test files and return the program that came of it.
pub fn build(file: &str) -> Result<PathBuf, String> {
    let out = Command::new("cargo")
        .args(["test", "-p", "phys", "--test", file, "--no-run", "--message-format=json-render-diagnostics"])
        .current_dir(home())
        .stderr(Stdio::inherit())
        .output()
        .map_err(|e| format!("cargo would not start: {e}"))?;
    if !out.status.success() {
        return Err(format!("the test file `{file}` did not build"));
    }
    let text = String::from_utf8_lossy(&out.stdout);
    text.lines()
        .filter(|l| l.contains("\"compiler-artifact\"") && l.contains(&format!("\"name\":\"{file}\"")))
        .find_map(|l| {
            let at = l.find("\"executable\":\"")? + "\"executable\":\"".len();
            let end = l[at..].find('"')? + at;
            Some(PathBuf::from(l[at..end].replace("\\\\", "\\")))
        })
        .ok_or_else(|| format!("cargo built `{file}` and did not say where"))
}

/// Run a test program with this viewer watching: one test, or each in turn.
pub fn run(program: &Path, test: Option<&str>, address: &str, quiet: bool) -> Result<Child, String> {
    let mut c = Command::new(program);
    c.args(["--test-threads=1", "--nocapture"]).current_dir(home()).env(phys::watch::WATCH, address);
    if let Some(t) = test {
        c.arg(t);
    }
    if quiet {
        c.stdout(Stdio::null()).stderr(Stdio::null());
    }
    c.spawn().map_err(|e| format!("the test would not start: {e}"))
}

/// Run a test for whoever comes to a door: from the start when somebody comes,
/// stopped when they have gone, and again for the next to come. A test is not
/// steered and cannot be taken up part of the way through, so a viewer whose line
/// was lost sees it from the start.
pub fn serve(program: &Path, test: Option<&str>, door: &crate::door::Door, quiet: bool) -> Result<std::convert::Infallible, String> {
    let mut seen: Vec<u64> = Vec::new();
    loop {
        door.wait_for_another(&seen);
        door.say("");
        let mut running = Running(run(program, test, &door.inside.to_string(), quiet)?);
        let lost = door.lost();
        // A viewer has several lines and they do not end in one instant.
        let mut nobody: Option<Instant> = None;
        let ended = loop {
            if let Ok(Some(status)) = running.0.try_wait() {
                break Some(status);
            }
            match (door.viewers().is_empty() || door.lost() != lost, nobody) {
                (false, _) => nobody = None,
                (true, None) => nobody = Some(Instant::now()),
                (true, Some(t)) if t.elapsed() > Duration::from_secs(1) => break None,
                _ => {}
            }
            std::thread::sleep(Duration::from_millis(100));
        };
        drop(running);
        seen.clear();
        if let Some(status) = ended {
            seen = door.viewers();
            // Its last line may still be closing and the next not yet made.
            std::thread::sleep(Duration::from_millis(500));
            door.say(if status.success() { "the test passed; connect again to see it again" } else { "the test failed: what it said is in the terminal it was served from" });
            seen.extend(door.viewers());
        }
    }
}

/// Stops a program when it is let go.
pub struct Running(pub Child);

impl Drop for Running {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
