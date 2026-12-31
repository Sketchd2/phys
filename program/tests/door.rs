//! A world on one machine looked at from another: `phys-view --serve` and
//! `phys-view connect`, with a network between them that can be slowed and cut.

use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::atomic::{AtomicU32, AtomicU8, Ordering};
use std::sync::mpsc::Receiver;
use std::sync::Arc;
use std::time::{Duration, Instant};

use phys_program::door::{self, Door};
use phys_program::launch;
use phys_program::net::{self, Event};
use phys_program::optics::Approximate;
use phys_program::session::{attend, Session};
use phys_program::worlds;

const PATIENCE: Duration = Duration::from_secs(60);

/// As a network between two machines is.
const OPEN: u8 = 0;
/// Nothing gets through and nobody is told, as when a laptop is shut.
const SILENT: u8 = 1;

/// A stretch of network in front of `to`, `late` milliseconds long each way.
fn network(to: String, late: u64) -> (String, Arc<AtomicU8>, Arc<AtomicU32>) {
    let at = TcpListener::bind("127.0.0.1:0").unwrap();
    let address = at.local_addr().unwrap().to_string();
    let (state, lines) = (Arc::new(AtomicU8::new(OPEN)), Arc::new(AtomicU32::new(0)));
    let (st, ln) = (state.clone(), lines.clone());
    std::thread::spawn(move || {
        for near in at.incoming().flatten() {
            let Ok(far) = TcpStream::connect(&to) else { continue };
            // A line made while it was cut stays cut.
            ln.fetch_add(1, Ordering::SeqCst);
            for (mut a, mut b) in [(near.try_clone().unwrap(), far.try_clone().unwrap()), (far, near)] {
                let st = st.clone();
                let (tx, rx) = std::sync::mpsc::channel::<(Instant, Vec<u8>)>();
                std::thread::spawn(move || {
                    let mut buf = vec![0u8; 1 << 16];
                    while let Ok(n @ 1..) = a.read(&mut buf) {
                        if st.load(Ordering::SeqCst) == SILENT {
                            // For good: what was lost does not turn up later.
                            std::thread::park();
                        }
                        if tx.send((Instant::now(), buf[..n].to_vec())).is_err() {
                            return;
                        }
                    }
                });
                std::thread::spawn(move || {
                    for (when, bytes) in rx {
                        std::thread::sleep(Duration::from_millis(late).saturating_sub(when.elapsed()));
                        if b.write_all(&bytes).is_err() {
                            break;
                        }
                    }
                    let _ = b.shutdown(std::net::Shutdown::Both);
                });
            }
        }
    });
    (address, state, lines)
}

fn see(events: &Receiver<Event>, scenes: u64) -> Session {
    let s = attend(events, None, PATIENCE, |s| s.known.number >= scenes).expect("a world came");
    assert!(s.over.is_none(), "it was over first: {:?}", s.over);
    s
}

fn a_door(world: &'static str) -> String {
    let door = Door::open("127.0.0.1:0", "127.0.0.1:0").unwrap();
    let at = door.outside.to_string();
    std::thread::spawn(move || worlds::named(world).unwrap().keep(&door, 1));
    at
}

/// A viewer that goes and one that comes after it see one world, further on; and
/// between them it stands still.
#[test]
fn a_world_is_there_for_the_next_to_come() {
    let at = a_door("cloud");
    let first = see(&net::connect(&at).unwrap(), 5);
    let left = first.known.instant;
    assert!(left > 0.0 && first.hello.steerable);
    drop(first);
    std::thread::sleep(Duration::from_secs(2));
    let then = see(&net::connect(&at).unwrap(), 1).known.instant;
    let frame = left / 5.0;
    assert!(then >= left, "it began again: {then} after {left}");
    assert!(then < left + 20.0 * frame, "it ran on with nobody looking: {then} after {left}, at {frame} a frame");
}

/// A laptop shut and opened again finds its world, without being told to look.
#[test]
fn a_line_that_is_lost_is_made_again() {
    let (at, state, lines) = network(a_door("cloud"), 0);
    let events = net::connect(&at).unwrap();
    let first = see(&events, 5);
    let left = first.known.instant;
    state.store(SILENT, Ordering::SeqCst);
    let cut = Instant::now();
    let over = attend_to_the_end(&events, first.id);
    assert_eq!(over, "the line was lost, trying again");
    let mut first = first;
    first.finish(over);
    assert!(cut.elapsed() < Duration::from_secs(20), "it took {:?} to notice", cut.elapsed());
    state.store(OPEN, Ordering::SeqCst);
    let made = lines.load(Ordering::SeqCst);
    // Looked at from where it was, though the window goes on drawing before the
    // first scene of it comes.
    let place = first.camera.as_ref().unwrap().pose(&first.known).unwrap().at;
    let (mut again, mut drawn) = (None::<Session>, 0);
    while again.as_ref().is_none_or(|s| s.known.number < 3) {
        match events.recv_timeout(Duration::from_millis(50)) {
            Ok(Event::Came { id, hello, line }) => {
                let mut s = Session::new(id, hello, Some(line));
                assert!(s.resume(&first), "it is the same world");
                for _ in 0..3 {
                    s.step(0.02, &Default::default(), true);
                    s.picture(&Approximate, 640, 480);
                }
                again = Some(s);
            }
            Ok(Event::Shown { arrival, .. }) => again.as_mut().unwrap().take(*arrival),
            Ok(Event::Gone { why, .. }) => panic!("{why}"),
            _ => {}
        }
        if let Some(s) = &mut again {
            s.step(0.02, &Default::default(), true);
            s.picture(&Approximate, 640, 480);
            drawn += 1;
        }
        assert!(cut.elapsed() < 2 * PATIENCE, "it did not come back");
    }
    let again = again.unwrap();
    assert!(again.id != first.id && again.known.instant >= left && drawn > 3, "{} after {left}", again.known.instant);
    let now = again.camera.as_ref().unwrap().pose(&again.known).unwrap().at;
    assert!((now - place).norm() < 1e-3 * place.norm(), "looked at from {now:?} and not {place:?}");
    assert!(lines.load(Ordering::SeqCst) >= made);
}

fn attend_to_the_end(events: &Receiver<Event>, which: u64) -> String {
    loop {
        match events.recv_timeout(PATIENCE).expect("it is said to be over") {
            Event::Gone { id, why } if id == which => return why,
            _ => {}
        }
    }
}

/// A test on the other machine, forty milliseconds away each way: seen as it is
/// here, said to have passed, and run again for the next viewer and not for the
/// one that has seen it.
#[test]
fn a_test_is_served_and_said_to_have_passed() {
    let program = launch::build("watch").expect("it builds");
    let door = Door::open("127.0.0.1:0", "127.0.0.1:0").unwrap();
    let (at, _, _) = network(door.outside.to_string(), 40);
    std::thread::spawn(move || launch::serve(&program, Some("an_ordinary_test"), &door, true));
    for _ in 0..2 {
        let events = net::connect(&at).unwrap();
        let (mut came, mut scenes, mut session) = (0, 0, None);
        loop {
            match events.recv_timeout(PATIENCE).expect("something is said") {
                Event::Came { id, hello, line } => {
                    came += 1;
                    assert_eq!(hello.name, "an_ordinary_test");
                    assert!(!hello.steerable, "a test is not steered");
                    let mut s = Session::new(id, hello, Some(line));
                    s.step(0.0, &Default::default(), true);
                    session = Some(s);
                }
                Event::Shown { arrival, .. } => {
                    scenes += 1;
                    let s = session.as_mut().unwrap();
                    s.take(*arrival);
                    s.step(0.0, &Default::default(), true);
                }
                Event::Gone { why, .. } => assert_eq!(why, "", "a world that is over is not a line that was lost"),
                Event::Words(w) if w.contains("passed") => break,
                Event::Words(w) => assert!(w.is_empty() || w.starts_with("calling "), "{w}"),
            }
        }
        assert!(came == 1 && scenes > 0, "{came} worlds and {scenes} scenes");
        // Still here, and it is not run again for that.
        assert!(events.recv_timeout(Duration::from_secs(3)).is_err(), "it was run again for a viewer that had seen it");
    }
}

/// Somebody waiting behind another viewer is not taken for gone, however quiet
/// it is, and is given the world when it is free.
#[test]
fn a_quiet_line_is_not_a_lost_one() {
    let at = a_door("cloud");
    let first = see(&net::connect(&at).unwrap(), 1);
    let (behind, _, lines) = network(at, 0);
    let events = net::connect(&behind).unwrap();
    std::thread::sleep(Duration::from_secs(13));
    assert_eq!(lines.load(Ordering::SeqCst), 1, "its line was made again");
    drop(first);
    see(&events, 1);
}

/// A viewer that leaves a test part of the way through and comes straight back
/// sees it from the start, and not nothing until the first run is over.
#[test]
fn a_test_left_is_begun_again() {
    let program = launch::build("lake").expect("it builds");
    let door = Door::open("127.0.0.1:0", "127.0.0.1:0").unwrap();
    let at = door.outside.to_string();
    std::thread::spawn(move || launch::serve(&program, Some("rain_on_a_basin_stands_as_a_lake"), &door, true));
    let first = see(&net::connect(&at).unwrap(), 10).known.instant;
    let began = Instant::now();
    let again = see(&net::connect(&at).unwrap(), 1).known.instant;
    assert!(again < first, "it was taken up at {again} s, having been left at {first}");
    assert!(began.elapsed() < Duration::from_secs(20), "after {:?}", began.elapsed());
}

/// What is not a viewer gets nothing, and what is not a door is said not to be.
#[test]
fn a_stranger_is_turned_away() {
    let at = a_door("cloud");
    let mut s = TcpStream::connect(&at).unwrap();
    s.write_all(b"GET / HTTP/1.1\r\nHost: x\r\n\r\n").unwrap();
    let mut back = Vec::new();
    let _ = s.read_to_end(&mut back);
    assert!(back.is_empty(), "it was answered: {back:?}");
    // One of another version is told so.
    let mut s = TcpStream::connect(&at).unwrap();
    s.write_all(&[&b"physdoor"[..], &1u16.to_le_bytes(), &7u64.to_le_bytes()].concat()).unwrap();
    let _ = s.read_to_end(&mut back);
    assert_eq!(back.len(), 10, "{back:?}");
    // And it is still serving.
    see(&net::connect(&at).unwrap(), 1);

    let other = TcpListener::bind("127.0.0.1:0").unwrap();
    let not_a_door = other.local_addr().unwrap().to_string();
    std::thread::spawn(move || drop(other.accept()));
    let e = door::knock(&not_a_door, 1).unwrap_err().to_string();
    assert!(e.contains("not serving a world"), "{e}");
}

#[test]
fn a_port_is_the_doors_unless_one_is_named() {
    for (said, meant) in [
        ("10.0.0.2", "10.0.0.2:7118"),
        ("10.0.0.2:9000", "10.0.0.2:9000"),
        ("home-pc", "home-pc:7118"),
        ("home-pc:9000", "home-pc:9000"),
        ("fd7a::2", "[fd7a::2]:7118"),
        ("[fd7a::2]:9000", "[fd7a::2]:9000"),
    ] {
        assert_eq!(door::with_port(said), meant);
    }
}

/// What is wrong is said, with what to look at, and is no longer said once it is
/// through.
#[test]
fn what_is_in_the_way_is_said() {
    // A port that was free a moment ago has nothing on it.
    let at = std::net::TcpListener::bind("127.0.0.1:0").unwrap().local_addr().unwrap().to_string();
    let events = net::connect(&at).unwrap();
    let mut next = || loop {
        if let Event::Words(w) = events.recv_timeout(PATIENCE).expect("it is said") {
            return w;
        }
    };
    assert_eq!(next(), format!("calling {at}"));
    let w = next();
    assert!(w.contains(&at) && w.contains("nothing is being served") && w.contains("--serve"), "{w}");
    // Something else that is there, and then the thing itself.
    let door = Door::open(&at, "127.0.0.1:0").unwrap();
    assert_eq!(next(), "");
    drop(door);
}
