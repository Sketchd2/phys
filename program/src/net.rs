//! Worlds arriving, and what the viewer says back to them.
//!
//! Every world — the program's own on a thread of this process, or a test in
//! another — connects to one listening socket and is read the same way.

use std::net::{SocketAddr, TcpListener, TcpStream};
use std::sync::mpsc::{Receiver, Sender};
use std::sync::Mutex;

use phys::ids::PathKey;
use phys::watch::{self, Ask, FromViewer, FromWorld, Hello};

use crate::client::Arrival;

/// Something that happened on the line.
pub enum Event {
    /// A world turned up; its number is how it is spoken of from here on.
    Came { id: u64, hello: Hello, line: Line },
    Shown { id: u64, arrival: Box<Arrival> },
    /// A world is over, and why where there is a why.
    Gone { id: u64, why: String },
}

/// The way back to a world.
pub struct Line(Mutex<TcpStream>);

impl Line {
    /// Say something. A world that has gone does not hear it, and says so by
    /// the other direction.
    fn say(&self, m: FromViewer) {
        let mut s = self.0.lock().unwrap_or_else(|e| e.into_inner());
        let _ = watch::send(&mut *s, &m.encode());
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
        let _ = self.0.lock().unwrap_or_else(|e| e.into_inner()).shutdown(std::net::Shutdown::Both);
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

fn hear(id: u64, mut stream: TcpStream, tx: Sender<Event>) {
    let _ = stream.set_nodelay(true);
    let hello = match watch::from_world(&mut stream) {
        Ok(FromWorld::Hello(h)) => h,
        // Not a world, or one of another build: nothing to show for it.
        _ => return,
    };
    let Ok(back) = stream.try_clone() else { return };
    if tx.send(Event::Came { id, hello, line: Line(Mutex::new(back)) }).is_err() {
        return;
    }
    let why = loop {
        match watch::from_world(&mut stream) {
            Ok(FromWorld::Shown(s)) => match Arrival::of(&s) {
                Ok(a) => {
                    if tx.send(Event::Shown { id, arrival: Box::new(a) }).is_err() {
                        return;
                    }
                }
                Err(e) => break format!("a scene that could not be read: {e}"),
            },
            Ok(FromWorld::Hello(_)) => break "it said hello twice".into(),
            Err(_) => break String::new(),
        }
    };
    let _ = tx.send(Event::Gone { id, why });
}
