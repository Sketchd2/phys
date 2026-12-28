//! Worlds arriving, and what the viewer says back to them.
//!
//! Every world — the program's own on a thread of this process, or a test in
//! another — connects to one listening socket and is read the same way. A world on
//! another machine is reached the other way about ([`connect`]), and from there
//! on is no different.

use std::net::{SocketAddr, TcpListener, TcpStream};
use std::sync::mpsc::{Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::time::Duration;

use phys::ids::PathKey;
use phys::watch::{self, Ask, FromViewer, FromWorld, Hello};

use crate::client::Arrival;
use crate::door;

/// Something that happened on the line.
pub enum Event {
    /// A world turned up; its number is how it is spoken of from here on.
    Came { id: u64, hello: Hello, line: Line },
    Shown { id: u64, arrival: Box<Arrival> },
    /// A world is over, and why where there is a why.
    Gone { id: u64, why: String },
    /// Something for the screen that is of no world: what became of the line to
    /// another machine, or of a test there. Empty when it no longer holds.
    Words(String),
}

/// The way back to a world.
pub struct Line {
    to: Arc<Mutex<TcpStream>>,
    /// Whether it goes through a door, and is said the way a door is spoken to.
    through: bool,
}

impl Line {
    /// Say something. A world that has gone does not hear it, and says so by
    /// the other direction.
    fn say(&self, m: FromViewer) {
        let mut s = self.to.lock().unwrap_or_else(|e| e.into_inner());
        let _ = if self.through { door::put(&mut *s, door::WORLD, &m.encode()) } else { watch::send(&mut *s, &m.encode()) };
    }

    pub fn ask(&self, a: Ask) {
        self.say(FromViewer::Ask(a));
    }

    pub fn resolve(&self, node: PathKey, slot: u32) {
        self.say(FromViewer::Resolve { node, slot });
    }
}

impl Drop for Line {
    fn drop(&mut self) {
        let _ = self.to.lock().unwrap_or_else(|e| e.into_inner()).shutdown(std::net::Shutdown::Both);
    }
}

/// Listen for worlds. `at` may name port zero, for any that is free; the address
/// that was got is returned.
pub fn listen(at: &str) -> std::io::Result<(SocketAddr, Receiver<Event>)> {
    let listener = TcpListener::bind(at)?;
    let address = listener.local_addr()?;
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::Builder::new().name("listen".into()).spawn(move || {
        for (id, stream) in listener.incoming().flatten().enumerate() {
            let tx = tx.clone();
            let _ = std::thread::Builder::new().name("world".into()).spawn(move || hear(id as u64 + 1, stream, tx));
        }
    })?;
    Ok((address, rx))
}

/// Look at whatever is served at `at` on another machine (`door`), for as long as
/// anything is listening to what comes: when the line is lost it is made again.
pub fn connect(at: &str) -> std::io::Result<Receiver<Event>> {
    let at = door::with_port(at);
    let (tx, rx) = std::sync::mpsc::channel();
    let since = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap_or_default().as_nanos() as u64;
    let who = since ^ ((std::process::id() as u64) << 32);
    std::thread::Builder::new().name("knock".into()).spawn(move || {
        let mut last = String::new();
        // Nothing is said twice running.
        let mut say = |words: String| {
            if words == last {
                return true;
            }
            last = words.clone();
            tx.send(Event::Words(words)).is_ok()
        };
        if !say(format!("calling {at}")) {
            return;
        }
        for id in 1.. {
            let (mut stream, to) = match door::knock(&at, who) {
                Ok(s) => s,
                Err(e) => {
                    if !say(format!("cannot reach {at}: {}; trying again", unreached(&e))) {
                        return;
                    }
                    std::thread::sleep(Duration::from_secs(1));
                    continue;
                }
            };
            if !say(String::new()) {
                return;
            }
            // One line is always waiting for the next world, as a test file has
            // many.
            loop {
                match door::hear(&mut stream) {
                    Ok((door::WORLD, first)) => {
                        let Ok(FromWorld::Hello(hello)) = FromWorld::decode(&first) else { break };
                        if tx.send(Event::Came { id, hello, line: Line { to, through: true } }).is_err() {
                            return;
                        }
                        let tx = tx.clone();
                        let _ = std::thread::Builder::new().name("world".into()).spawn(move || {
                            read(id, &tx, || match door::hear(&mut stream) {
                                Ok((door::WORLD, m)) => FromWorld::decode(&m).map_err(|e| format!("a scene that could not be read: {e}")),
                                Ok(_) => Err(String::new()),
                                Err(_) => Err("the line was lost, trying again".into()),
                            })
                        });
                        break;
                    }
                    Ok((door::WORDS, w)) => {
                        if !say(String::from_utf8_lossy(&w).into_owned()) {
                            return;
                        }
                    }
                    _ => {
                        std::thread::sleep(Duration::from_millis(200));
                        break;
                    }
                }
            }
        }
    })?;
    Ok(rx)
}

/// Why a machine was not reached, and what to look at.
fn unreached(e: &std::io::Error) -> String {
    use std::io::ErrorKind as K;
    match e.kind() {
        K::ConnectionRefused => "that machine is there and nothing is being served on it. Start it there with --serve and this same address".into(),
        K::TimedOut => "no answer. Check that it is being served there, the address, the VPN and its firewall".into(),
        K::HostUnreachable | K::NetworkUnreachable => "there is no way to that address from here. Is the VPN up?".into(),
        _ => e.to_string(),
    }
}

fn hear(id: u64, mut stream: TcpStream, tx: Sender<Event>) {
    let _ = stream.set_nodelay(true);
    let hello = match watch::from_world(&mut stream) {
        Ok(FromWorld::Hello(h)) => h,
        // Not a world, or one of another build: nothing to show for it.
        _ => return,
    };
    let Ok(back) = stream.try_clone() else { return };
    let line = Line { to: Arc::new(Mutex::new(back)), through: false };
    if tx.send(Event::Came { id, hello, line }).is_err() {
        return;
    }
    read(id, &tx, || watch::from_world(&mut stream).map_err(|_| String::new()));
}

/// Pass on what a world says until there is no more of it, and why.
fn read(id: u64, tx: &Sender<Event>, mut next: impl FnMut() -> Result<FromWorld, String>) {
    let why = loop {
        match next() {
            Ok(FromWorld::Shown(s)) => match Arrival::of(&s) {
                Ok(a) => {
                    if tx.send(Event::Shown { id, arrival: Box::new(a) }).is_err() {
                        return;
                    }
                }
                Err(e) => break format!("a scene that could not be read: {e}"),
            },
            Ok(FromWorld::Hello(_)) => break "it said hello twice".into(),
            Err(why) => break why,
        }
    };
    let _ = tx.send(Event::Gone { id, why });
}
