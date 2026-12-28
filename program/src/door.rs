//! A world on one machine, looked at from another.
//!
//! `docs/VIEWING.md`, "From another machine". A world reaches a viewer by
//! connecting out to it, which will not do across a network: the machine that
//! is always there is the one with the world on it, and the viewer is what comes
//! and goes. So the machine with the world keeps a [`Door`]. Viewers knock,
//! worlds connect to it as they would to any viewer, and it hands each world to
//! a viewer that is waiting. It does not read what they say to each other.
//!
//! What goes through it is not hidden and nobody is asked who they are: the door
//! opens on one address, and that is to be an address only friends can reach.
//!
//! # The bytes
//!
//! A greeting each way, and then messages: a `u32` length, one byte of what kind
//! it is, and the rest. Each side says [`HERE`] every [`BEAT`], so that either
//! knows within [`SILENCE`] that a laptop was shut or a network went away, which
//! TCP by itself does not say for a quarter of an hour.

use std::io::{Error, ErrorKind, Read, Result, Write};
use std::net::{Shutdown, SocketAddr, TcpListener, TcpStream, ToSocketAddrs};
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::time::{Duration, Instant};

use phys::watch;
use phys::wire::FORMAT_VERSION;

/// The door's port where none is named: the one after `phys-view listen`'s.
pub const PORT: u16 = 7118;

const BEAT: Duration = Duration::from_secs(2);
const SILENCE: Duration = Duration::from_secs(10);
/// How long a world is kept for a viewer to turn up.
const PATIENCE: Duration = Duration::from_secs(20);

const GREETING: &[u8; 8] = b"physdoor";
/// Largest message a viewer may send, bytes: where it is looking from is under
/// two hundred.
const MOST_ASKED: usize = 1 << 12;
/// Largest it may be sent; `phys::watch` has the same.
const MOST_SHOWN: usize = 1 << 28;

/// Still here.
pub const HERE: u8 = 0;
/// What a world says to its viewer, or the viewer to it.
pub const WORLD: u8 = 1;
/// Something to put on the screen.
pub const WORDS: u8 = 2;
/// The world is over, and the line was not lost.
pub const OVER: u8 = 3;

/// An address with a port, given one or not.
pub fn with_port(at: &str) -> String {
    if at.parse::<SocketAddr>().is_ok() {
        return at.into();
    }
    if let Ok(v6) = at.parse::<std::net::Ipv6Addr>() {
        return format!("[{v6}]:{PORT}");
    }
    match at.rsplit_once(':') {
        Some((_, p)) if p.parse::<u16>().is_ok() => at.into(),
        _ => format!("{at}:{PORT}"),
    }
}

pub fn put(to: &mut impl Write, kind: u8, bytes: &[u8]) -> Result<()> {
    let mut head = [0, 0, 0, 0, kind];
    head[..4].copy_from_slice(&(bytes.len() as u32).to_le_bytes());
    // One packet where it will go in one.
    if bytes.len() < 1400 {
        to.write_all(&[&head, bytes].concat())
    } else {
        to.write_all(&head)?;
        to.write_all(bytes)
    }
}

pub fn get(from: &mut impl Read, most: usize) -> Result<(u8, Vec<u8>)> {
    let mut head = [0u8; 5];
    from.read_exact(&mut head)?;
    let n = u32::from_le_bytes([head[0], head[1], head[2], head[3]]) as usize;
    if n > most {
        return Err(Error::new(ErrorKind::InvalidData, format!("a message of {n} bytes")));
    }
    let mut bytes = vec![0u8; n];
    from.read_exact(&mut bytes)?;
    Ok((head[4], bytes))
}

fn held<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

fn ready(s: &TcpStream) -> Result<()> {
    s.set_nodelay(true)?;
    s.set_read_timeout(Some(SILENCE))?;
    s.set_write_timeout(Some(SILENCE))
}

/// Say that this end is here, every so often, for as long as anything else holds
/// the line.
fn keep_saying(line: &Arc<Mutex<TcpStream>>) {
    let line = Arc::downgrade(line);
    let _ = std::thread::Builder::new().name("here".into()).spawn(move || loop {
        std::thread::sleep(BEAT);
        let Some(line) = line.upgrade() else { return };
        let mut s = held(&line);
        if put(&mut *s, HERE, &[]).is_err() {
            let _ = s.shutdown(Shutdown::Both);
            return;
        }
    });
}

// ---------------------------------------------------------------------------
// the viewer's side
// ---------------------------------------------------------------------------

/// Knock at a door. `who` is one number for the whole of a viewer.
pub fn knock(at: &str, who: u64) -> Result<(TcpStream, Arc<Mutex<TcpStream>>)> {
    let mut last = Error::new(ErrorKind::NotFound, "no such address");
    for to in with_port(at).to_socket_addrs()? {
        let mut s = match TcpStream::connect_timeout(&to, Duration::from_secs(5)) {
            Ok(s) => s,
            Err(e) => {
                last = e;
                continue;
            }
        };
        ready(&s)?;
        s.write_all(&[&GREETING[..], &FORMAT_VERSION.to_le_bytes(), &who.to_le_bytes()].concat())?;
        let mut back = [0u8; 10];
        s.read_exact(&mut back).map_err(|_| Error::new(ErrorKind::InvalidData, "something answered that is not serving a world"))?;
        if back[..8] != GREETING[..] {
            return Err(Error::new(ErrorKind::InvalidData, "something answered that is not serving a world"));
        }
        let theirs = u16::from_le_bytes([back[8], back[9]]);
        if theirs != FORMAT_VERSION {
            return Err(Error::new(ErrorKind::InvalidData, format!("it is another version of this program ({theirs}, and this is {FORMAT_VERSION}): build both from the same commit")));
        }
        let line = Arc::new(Mutex::new(s.try_clone()?));
        keep_saying(&line);
        return Ok((s, line));
    }
    Err(last)
}

/// The next thing said through a door that is not only [`HERE`].
pub fn hear(from: &mut TcpStream) -> Result<(u8, Vec<u8>)> {
    loop {
        match get(from, MOST_SHOWN)? {
            (HERE, _) => {}
            m => return Ok(m),
        }
    }
}

// ---------------------------------------------------------------------------
// the world's side
// ---------------------------------------------------------------------------

/// One line from a viewer: it keeps one waiting for the next world besides those
/// it is looking at.
struct Caller {
    who: u64,
    line: Arc<Mutex<TcpStream>>,
    world: Mutex<Option<TcpStream>>,
    given: AtomicBool,
}

#[derive(Default)]
struct Hall {
    callers: Mutex<Vec<Arc<Caller>>>,
    bell: Condvar,
    /// How many worlds have lost the viewer they were given.
    lost: AtomicU32,
}

/// Where viewers knock and worlds are handed to them.
#[derive(Clone)]
pub struct Door {
    hall: Arc<Hall>,
    /// Where viewers knock.
    pub outside: SocketAddr,
    /// Where worlds connect to: what `PHYS_WATCH` is to say.
    pub inside: SocketAddr,
}

impl Door {
    /// Open one at `outside`, with worlds connecting to it at `inside`.
    pub fn open(outside: &str, inside: &str) -> std::result::Result<Door, String> {
        let outside = with_port(outside);
        let knocks = TcpListener::bind(&outside).map_err(|e| format!("cannot serve at {outside}: {e}. It has to be one of this machine's own addresses, with nothing else on that port"))?;
        let worlds = TcpListener::bind(inside).map_err(|e| format!("cannot listen at {inside}: {e}"))?;
        let at = |l: &TcpListener| l.local_addr().map_err(|e| e.to_string());
        let door = Door { hall: Arc::default(), outside: at(&knocks)?, inside: at(&worlds)? };
        let start = |name: &str, f: Box<dyn FnOnce() + Send>| std::thread::Builder::new().name(name.into()).spawn(f).map(|_| ()).map_err(|e| e.to_string());
        let d = door.clone();
        start("door", Box::new(move || {
            for s in knocks.incoming().flatten() {
                let d = d.clone();
                let _ = std::thread::Builder::new().name("caller".into()).spawn(move || d.receive(s));
            }
        }))?;
        let d = door.clone();
        start("worlds", Box::new(move || {
            for s in worlds.incoming().flatten() {
                let d = d.clone();
                let _ = std::thread::Builder::new().name("world".into()).spawn(move || d.hand_over(s));
            }
        }))?;
        Ok(door)
    }

    /// One viewer's line, from its knock to its end.
    fn receive(&self, mut s: TcpStream) {
        let mut said = [0u8; 18];
        if ready(&s).is_err() || s.read_exact(&mut said).is_err() || said[..8] != GREETING[..] {
            return;
        }
        // Answered whatever its version, so that it can say what is wrong.
        let _ = s.write_all(&[&GREETING[..], &FORMAT_VERSION.to_le_bytes()].concat());
        if u16::from_le_bytes([said[8], said[9]]) != FORMAT_VERSION {
            return;
        }
        let who = u64::from_le_bytes(std::array::from_fn(|k| said[10 + k]));
        let Ok(back) = s.try_clone() else { return };
        let caller = Arc::new(Caller { who, line: Arc::new(Mutex::new(back)), world: Mutex::new(None), given: AtomicBool::new(false) });
        keep_saying(&caller.line);
        held(&self.hall.callers).push(caller.clone());
        self.hall.bell.notify_all();
        while let Ok((kind, bytes)) = get(&mut s, MOST_ASKED) {
            if kind == WORLD {
                if let Some(w) = &mut *held(&caller.world) {
                    let _ = watch::send(w, &bytes);
                }
            }
        }
        held(&self.hall.callers).retain(|c| !Arc::ptr_eq(c, &caller));
        self.hall.bell.notify_all();
        let _ = s.shutdown(Shutdown::Both);
        // Its world hears that nobody is looking.
        let world = held(&caller.world).take();
        if let Some(w) = world {
            self.hall.lost.fetch_add(1, Ordering::SeqCst);
            let _ = w.shutdown(Shutdown::Both);
        }
    }

    /// Give a world to the viewer that has waited longest, and carry what it
    /// says.
    fn hand_over(&self, mut world: TcpStream) {
        let _ = world.set_nodelay(true);
        let Some(caller) = self.wait(PATIENCE, |all| all.iter().find(|c| !c.given.swap(true, Ordering::SeqCst)).cloned()) else { return };
        let Ok(back) = world.try_clone() else { return };
        *held(&caller.world) = Some(back);
        // It may have gone while it was being given one.
        if !held(&self.hall.callers).iter().any(|c| Arc::ptr_eq(c, &caller)) {
            let _ = world.shutdown(Shutdown::Both);
            return;
        }
        while let Ok(m) = watch::receive(&mut world) {
            if put(&mut *held(&caller.line), WORLD, &m).is_err() {
                // The thread reading from it hears that it is gone, and says so.
                let _ = held(&caller.line).shutdown(Shutdown::Both);
                return;
            }
        }
        // Over, and not left.
        held(&caller.world).take();
        let mut line = held(&caller.line);
        let _ = put(&mut *line, OVER, &[]);
        let _ = line.shutdown(Shutdown::Both);
    }

    fn wait<T>(&self, patience: Duration, mut what: impl FnMut(&[Arc<Caller>]) -> Option<T>) -> Option<T> {
        let until = Instant::now() + patience;
        let mut all = held(&self.hall.callers);
        loop {
            if let Some(x) = what(&all) {
                return Some(x);
            }
            let left = until.checked_duration_since(Instant::now())?;
            all = self.hall.bell.wait_timeout(all, left).unwrap_or_else(|e| e.into_inner()).0;
        }
    }

    /// Wait until some viewer has no world.
    pub fn wait_for_a_viewer(&self) {
        while self.wait(Duration::from_secs(3600), |all| all.iter().any(|c| !c.given.load(Ordering::SeqCst)).then_some(())).is_none() {}
    }

    /// Wait until some viewer that is none of `seen` has come.
    pub fn wait_for_another(&self, seen: &[u64]) {
        while self.wait(Duration::from_secs(3600), |all| all.iter().any(|c| !seen.contains(&c.who)).then_some(())).is_none() {}
    }

    /// How many worlds have lost the viewer they were given, since it was opened.
    pub fn lost(&self) -> u32 {
        self.hall.lost.load(Ordering::SeqCst)
    }

    /// The viewers there are.
    pub fn viewers(&self) -> Vec<u64> {
        let mut all: Vec<u64> = held(&self.hall.callers).iter().map(|c| c.who).collect();
        all.sort_unstable();
        all.dedup();
        all
    }

    /// Put something on every viewer's screen.
    pub fn say(&self, words: &str) {
        let waiting: Vec<Arc<Caller>> = held(&self.hall.callers).iter().filter(|c| !c.given.load(Ordering::SeqCst)).cloned().collect();
        for c in waiting {
            let _ = put(&mut *held(&c.line), WORDS, words.as_bytes());
        }
    }
}
