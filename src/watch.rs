//! A viewer looking into a running world, from another program.
//!
//! `docs/VIEWING.md`, "How a test is watched". The world asks once, on its first
//! frame, whether `PHYS_WATCH` names an address. If it does not, that is the end
//! of it. If it does, the world connects *out* to the viewer listening there and
//! sends it, after each frame, the scene it last asked for — so **any test that
//! steps a [`World`] can be opened, and none of them knows**:
//!
//! ```sh
//! PHYS_WATCH=127.0.0.1:7117 cargo test --test lake -- --nocapture
//! ```
//!
//! # Watching does not change the world
//!
//! A scene is made by [`World::render_tracked`], which takes `&self`. A viewer
//! that is only watching may say where it is looking from, how finely, and how
//! fast frames should come; none of the three reaches the physics. Its camera is
//! *not* an [`Observer`], because an observer makes the engine refine and
//! promote. Pausing is `step_frame` not having started yet, before the clock the
//! frame budget learns from is read.
//!
//! # Steering does, and is written down
//!
//! A program that opens its own world ([`World::open_to`]) lets the viewer steer
//! it: its camera becomes an `Observer`, it may ask for a body to be made a node,
//! and it sets how fast time runs. Every one of those is an *input*, and each is
//! appended to the link's [`InputLog`] with the frame it was applied before —
//! `docs/PLAY.md` D10's "world state is `f(world_seed, ordered input log)`".
//! [`InputLog::replay`] is that function.
//!
//! # The bytes
//!
//! Messages are a `u32` length and then that many bytes in the crate's own
//! encoding, both ways. A scene goes only when the last one has been taken, so
//! a slow viewer sees fewer frames and never holds the world up by more than the
//! one it is reading.

use std::io::{Read, Write};
use std::net::{TcpStream, ToSocketAddrs};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

use crate::engine::World;
use crate::ids::{NodeIdx, PathKey};
use crate::math::Vec3;
use crate::observe::Observer;
use crate::view::{Client, ViewRequest, Volume};
use crate::wire::{Reader, Result, WireError, Writer};

/// The variable that names the viewer's address.
pub const WATCH: &str = "PHYS_WATCH";

/// Largest message either side accepts, bytes. A scene is a few megabytes at
/// the outside; anything near this is not one.
const MOST: usize = 1 << 28;

/// How long a world waits for the viewer it has reached to say where it is
/// looking from, before running without it.
const PATIENCE: Duration = Duration::from_secs(20);

// ---------------------------------------------------------------------------
// what is said
// ---------------------------------------------------------------------------

/// What a world says of itself when it reaches a viewer.
#[derive(Debug, Clone, PartialEq)]
pub struct Hello {
    /// The test's name, or whatever the program called it.
    pub name: String,
    /// Whether the viewer may steer it.
    pub steerable: bool,
    /// What is being run: the root, or the one node somebody is advancing by
    /// hand. Where a viewer starts when nobody was looking already.
    pub root: PathKey,
    /// Where the world is already being looked at from, which is where a viewer
    /// starts: a scenario that has an observer has said what it is about.
    pub observers: Vec<Eye>,
}

/// A point of view linked to a node, in that node's own axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Eye {
    pub anchor: PathKey,
    /// Metres from the node's centre.
    pub at: Vec3,
    pub look: Vec3,
}

/// What a viewer last asked for. The newest one stands; nothing is queued.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ask {
    pub eye: Eye,
    /// Half-angle, radians, below which a node is a dot. See
    /// [`Volume::detail_angle`].
    pub detail_angle: f64,
    /// How finely a steered world should work out what is looked at:
    /// [`Observer::angular_resolution`] of the camera as its observer. A piece
    /// of ground wider than this, as an angle, is divided under it.
    pub resolution: f64,
    pub max_nodes: u32,
    pub max_bodies: u32,
    /// Whether this world is the one on the screen. One that is not sends
    /// nothing, and runs or waits as the rest do.
    pub shown: bool,
    pub paused: bool,
    /// How many single frames have been asked for in all. The world takes one
    /// each time this grows, paused or not.
    pub steps: u32,
    /// Most frames a second of wall clock; zero for as many as it can.
    pub limit: f64,
    /// World seconds against what the world would have covered by itself. An
    /// input, so only a world that may be steered hears it.
    pub rate: f64,
    /// How many scenes the viewer has taken.
    pub taken: u64,
    /// Times the viewer has lost what it was told and needs all of it again.
    pub resets: u32,
}

impl Default for Ask {
    fn default() -> Ask {
        Ask {
            eye: Eye { anchor: PathKey::ROOT, at: Vec3::ZERO, look: Vec3 { x: 0.0, y: 0.0, z: 1.0 } },
            detail_angle: 1e-3,
            resolution: 0.3,
            max_nodes: 4096,
            max_bodies: 200_000,
            shown: true,
            paused: false,
            steps: 0,
            limit: 20.0,
            rate: 1.0,
            taken: 0,
            resets: 0,
        }
    }
}

/// What a viewer says.
///
/// Encoded by position: append, never reorder.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FromViewer {
    Ask(Ask),
    /// Make the body in this slot of this node a node of its own.
    Resolve { node: PathKey, slot: u32 },
}

/// What a world says.
///
/// Encoded by position: append, never reorder.
#[derive(Debug, Clone, PartialEq)]
pub enum FromWorld {
    Hello(Hello),
    Shown(Shown),
}

/// A scene, and how the world it is of is getting on.
#[derive(Debug, Clone, PartialEq)]
pub struct Shown {
    /// Which scene this is, from one.
    pub number: u64,
    /// Wall-clock seconds the last frame took to work out.
    pub frame_seconds: f64,
    /// [`crate::view::encode`]'s bytes.
    pub scene: Vec<u8>,
}

fn put_eye(w: &mut Writer, e: &Eye) {
    w.u128(e.anchor.0);
    w.vec3(e.at);
    w.vec3(e.look);
}

fn get_eye(r: &mut Reader) -> Result<Eye> {
    Ok(Eye { anchor: PathKey(r.u128()?), at: r.vec3()?, look: r.vec3()? })
}

impl FromWorld {
    pub fn encode(&self) -> Vec<u8> {
        let mut w = Writer::new();
        w.header();
        match self {
            FromWorld::Hello(h) => {
                w.u8(0);
                w.str(&h.name);
                w.bool(h.steerable);
                w.u128(h.root.0);
                w.seq(h.observers.len());
                for e in &h.observers {
                    put_eye(&mut w, e);
                }
            }
            FromWorld::Shown(s) => {
                w.u8(1);
                w.u64(s.number);
                w.f64(s.frame_seconds);
                w.bytes(&s.scene);
            }
        }
        w.finish()
    }

    pub fn decode(bytes: &[u8]) -> Result<FromWorld> {
        let mut r = Reader::new(bytes);
        r.header()?;
        let out = match r.tag("from a world", 2)? {
            0 => {
                let (name, steerable, root) = (r.str()?, r.bool()?, PathKey(r.u128()?));
                let n = r.seq("observers", 16 + 6 * 8)?;
                let observers = (0..n).map(|_| get_eye(&mut r)).collect::<Result<_>>()?;
                FromWorld::Hello(Hello { name, steerable, root, observers })
            }
            _ => FromWorld::Shown(Shown { number: r.u64()?, frame_seconds: r.f64()?, scene: r.bytes()? }),
        };
        r.finish()?;
        Ok(out)
    }
}

impl FromViewer {
    pub fn encode(&self) -> Vec<u8> {
        let mut w = Writer::new();
        w.header();
        match self {
            FromViewer::Ask(a) => {
                w.u8(0);
                put_eye(&mut w, &a.eye);
                w.f64(a.detail_angle);
                w.f64(a.resolution);
                w.u32(a.max_nodes);
                w.u32(a.max_bodies);
                w.bool(a.shown);
                w.bool(a.paused);
                w.u32(a.steps);
                w.f64(a.limit);
                w.f64(a.rate);
                w.u64(a.taken);
                w.u32(a.resets);
            }
            FromViewer::Resolve { node, slot } => {
                w.u8(1);
                w.u128(node.0);
                w.u32(*slot);
            }
        }
        w.finish()
    }

    pub fn decode(bytes: &[u8]) -> Result<FromViewer> {
        let mut r = Reader::new(bytes);
        r.header()?;
        let out = match r.tag("from a viewer", 2)? {
            0 => FromViewer::Ask(Ask {
                eye: get_eye(&mut r)?,
                detail_angle: r.f64()?,
                resolution: r.f64()?,
                max_nodes: r.u32()?,
                max_bodies: r.u32()?,
                shown: r.bool()?,
                paused: r.bool()?,
                steps: r.u32()?,
                limit: r.f64()?,
                rate: r.f64()?,
                taken: r.u64()?,
                resets: r.u32()?,
            }),
            _ => FromViewer::Resolve { node: PathKey(r.u128()?), slot: r.u32()? },
        };
        r.finish()?;
        Ok(out)
    }
}

/// Send one message.
pub fn send(to: &mut impl Write, bytes: &[u8]) -> std::io::Result<()> {
    to.write_all(&(bytes.len() as u32).to_le_bytes())?;
    to.write_all(bytes)?;
    to.flush()
}

/// Wait for one message.
pub fn receive(from: &mut impl Read) -> std::io::Result<Vec<u8>> {
    let mut n = [0u8; 4];
    from.read_exact(&mut n)?;
    let n = u32::from_le_bytes(n) as usize;
    if n > MOST {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, format!("a message of {n} bytes")));
    }
    let mut bytes = vec![0u8; n];
    from.read_exact(&mut bytes)?;
    Ok(bytes)
}

// ---------------------------------------------------------------------------
// the inputs a steered world was given
// ---------------------------------------------------------------------------

/// One thing a viewer did to a world it may steer.
///
/// Encoded by position: append, never reorder.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Input {
    /// Its camera moved.
    Look { eye: Eye, resolution: f64 },
    /// It asked time to run at this many times the world's own rate.
    Rate(f64),
    /// It asked for a body to be made a node.
    Resolve { node: PathKey, slot: u32 },
}

/// Every input a steered world has been given, with the frame it was applied
/// before.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct InputLog {
    pub entries: Vec<(u64, Input)>,
}

impl InputLog {
    pub fn encode(&self) -> Vec<u8> {
        let mut w = Writer::new();
        w.header();
        w.seq(self.entries.len());
        for (frame, input) in &self.entries {
            w.u64(*frame);
            match input {
                Input::Look { eye, resolution } => {
                    w.u8(0);
                    put_eye(&mut w, eye);
                    w.f64(*resolution);
                }
                Input::Rate(x) => {
                    w.u8(1);
                    w.f64(*x);
                }
                Input::Resolve { node, slot } => {
                    w.u8(2);
                    w.u128(node.0);
                    w.u32(*slot);
                }
            }
        }
        w.finish()
    }

    pub fn decode(bytes: &[u8]) -> Result<InputLog> {
        let mut r = Reader::new(bytes);
        r.header()?;
        let n = r.seq("inputs", 8 + 1 + 8)?;
        let mut entries = Vec::with_capacity(n);
        for _ in 0..n {
            let frame = r.u64()?;
            let input = match r.tag("input", 3)? {
                0 => Input::Look { eye: get_eye(&mut r)?, resolution: r.f64()? },
                1 => Input::Rate(r.f64()?),
                _ => Input::Resolve { node: PathKey(r.u128()?), slot: r.u32()? },
            };
            entries.push((frame, input));
        }
        r.finish()?;
        Ok(InputLog { entries })
    }

    /// Run a world built the same way through the same inputs, `frames` frames
    /// at `wall_us` each.
    pub fn replay(&self, world: &mut World, frames: u64, wall_us: f64) {
        let mut eye = None;
        let mut next = self.entries.iter().peekable();
        for _ in 0..frames {
            while let Some((_, input)) = next.next_if(|(f, _)| *f <= world.stats.frames) {
                apply(world, input, &mut eye);
            }
            world.step_frame(wall_us);
        }
    }
}

/// Do one input to a world. `eye` is which of its observers is the viewer's.
fn apply(world: &mut World, input: &Input, eye: &mut Option<usize>) {
    match *input {
        Input::Look { eye: e, resolution } => {
            let Some(anchor) = find(world, e.anchor) else { return };
            // The ground is descended from the body it is on (`World::approach`),
            // so an eye over a piece of one is said from the whole of it: over a
            // patch it could only ever descend inside that patch.
            let ball = ball_over(world, anchor);
            let (anchor, at, look) = if ball == anchor {
                (anchor, e.at, e.look)
            } else {
                let out = world.tree.facing(anchor);
                let into = world.tree.facing(ball).conjugate();
                let at = world.tree.separation(ball, Vec3::ZERO, anchor, Vec3::ZERO).value + out.rotate(e.at);
                (ball, into.rotate(at), into.rotate(out.rotate(e.look)))
            };
            let o = Observer { anchor, offset: at, look, angular_resolution: resolution, ..Default::default() };
            match *eye {
                Some(i) if i < world.observers.len() => world.observers[i] = o,
                _ => *eye = Some(world.add_observer(o)),
            }
        }
        Input::Rate(x) => {
            if x > 0.0 && x.is_finite() {
                world.time_rate = x;
            }
        }
        Input::Resolve { node, slot } => {
            let Some(idx) = find(world, node) else { return };
            let spec = crate::engine::default_spec(world.tree.nodes[idx.get()].tier.finer());
            let child = world.tree.promote(idx, slot as usize, spec);
            if !child.is_none() {
                world.tree.refine(child);
            }
        }
    }
}

/// The body whose ground `idx` is a piece of, or `idx`.
fn ball_over(world: &World, idx: NodeIdx) -> NodeIdx {
    let mut at = idx;
    while !at.is_none() {
        let n = &world.tree.nodes[at.get()];
        match n.morphology.as_ref().and_then(|m| m.recipe.as_ref()) {
            Some(crate::recipe::Recipe::Tiled(t)) if t.is_ball() => return at,
            _ => at = n.parent,
        }
    }
    idx
}

fn find(world: &World, key: PathKey) -> Option<NodeIdx> {
    world.tree.nodes.iter().position(|n| n.alive && n.key == key).map(|i| NodeIdx(i as u32))
}

// ---------------------------------------------------------------------------
// the link
// ---------------------------------------------------------------------------

/// What the thread reading the viewer has heard.
#[derive(Default)]
struct Heard {
    ask: Option<Ask>,
    resolves: Vec<(PathKey, u32)>,
    gone: bool,
}

/// One world's line to the viewer.
pub struct Link {
    stream: TcpStream,
    heard: Arc<(Mutex<Heard>, Condvar)>,
    client: Client,
    steerable: bool,
    /// Which of the world's observers is the viewer's camera.
    eye: Option<usize>,
    /// Every input applied, in order.
    pub log: InputLog,
    /// The node looked from and everything it is in, as of the last scene: where
    /// to look from when it has been folded away.
    chain: Vec<PathKey>,
    sent: u64,
    /// What the last scene was sent in answer to, so that a paused world sends
    /// one when it is asked something new and not over and over.
    answered: Option<Ask>,
    resets: u32,
    steps: u32,
    last_step: Option<Instant>,
    frame_seconds: f64,
}

/// Whether a world is being watched. Asked once, on its first frame.
#[derive(Default)]
pub enum Watched {
    #[default]
    NotAsked,
    No,
    By(Box<Link>),
    /// A viewer steered it and has gone. What it was given is still what the
    /// world is a function of, and the next one to open it goes on from there.
    Left(Box<Left>),
}

/// What a viewer leaves behind in a world it steered.
pub struct Left {
    log: InputLog,
    eye: Option<usize>,
}

impl std::fmt::Debug for Watched {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Watched::NotAsked => "NotAsked",
            Watched::No => "No",
            Watched::By(_) => "By(..)",
            Watched::Left(_) => "Left(..)",
        })
    }
}

impl Link {
    fn open(world: &World, about: NodeIdx, address: &str, name: &str, steerable: bool) -> std::io::Result<Link> {
        let to = address
            .to_socket_addrs()?
            .next()
            .ok_or_else(|| std::io::Error::new(std::io::ErrorKind::NotFound, "no such address"))?;
        let mut stream = TcpStream::connect_timeout(&to, Duration::from_secs(3))?;
        stream.set_nodelay(true)?;
        let observers = world
            .observers
            .iter()
            .filter(|o| !o.anchor.is_none() && o.anchor.get() < world.tree.nodes.len())
            .map(|o| Eye { anchor: world.tree.nodes[o.anchor.get()].key, at: o.offset, look: o.look })
            .collect();
        let hello = Hello { name: name.into(), steerable, root: world.tree.nodes[about.get()].key, observers };
        send(&mut stream, &FromWorld::Hello(hello).encode())?;

        let heard: Arc<(Mutex<Heard>, Condvar)> = Arc::default();
        let (mut from, to) = (stream.try_clone()?, heard.clone());
        std::thread::Builder::new().name("watch".into()).spawn(move || {
            let (lock, bell) = &*to;
            // A message this build cannot read is a viewer of another build,
            // and is the same as no viewer.
            while let Some(m) = receive(&mut from).ok().and_then(|b| FromViewer::decode(&b).ok()) {
                let mut h = lock.lock().unwrap_or_else(|e| e.into_inner());
                match m {
                    FromViewer::Ask(a) => h.ask = Some(a),
                    FromViewer::Resolve { node, slot } => h.resolves.push((node, slot)),
                }
                bell.notify_all();
            }
            lock.lock().unwrap_or_else(|e| e.into_inner()).gone = true;
            bell.notify_all();
        })?;
        Ok(Link {
            stream,
            heard,
            client: Client::new(),
            steerable,
            eye: None,
            log: InputLog::default(),
            chain: Vec::new(),
            sent: 0,
            answered: None,
            resets: 0,
            steps: 0,
            last_step: None,
            frame_seconds: 0.0,
        })
    }

    fn left(mut self) -> (InputLog, Option<usize>) {
        (std::mem::take(&mut self.log), self.eye)
    }

    /// What is left of it when its viewer has gone.
    fn gone(self) -> Watched {
        if !self.steerable {
            return Watched::No;
        }
        let (log, eye) = self.left();
        Watched::Left(Box::new(Left { log, eye }))
    }

    /// Wait until the frame about to be taken should be. Returns false when the
    /// viewer has gone.
    fn before(&mut self, world: &mut World) -> bool {
        let reached = Instant::now();
        // What the last scene showed may not be what is here: a test does
        // things to its world between frames.
        self.answered = None;
        loop {
            let (ask, resolves) = {
                let (lock, bell) = &*self.heard;
                let mut h = lock.lock().unwrap_or_else(|e| e.into_inner());
                loop {
                    if h.gone {
                        return false;
                    }
                    if h.ask.is_some() {
                        break;
                    }
                    if reached.elapsed() > PATIENCE {
                        eprintln!("the viewer said nothing for {PATIENCE:?}: running unwatched");
                        return false;
                    }
                    h = bell.wait_timeout(h, Duration::from_millis(200)).unwrap_or_else(|e| e.into_inner()).0;
                }
                (h.ask.unwrap_or_default(), std::mem::take(&mut h.resolves))
            };
            if self.steerable {
                if !resolves.is_empty() {
                    self.answered = None;
                }
                self.steer(world, &ask, resolves);
            }
            let asked = Ask { taken: 0, ..ask };
            if (ask.paused || self.sent == 0) && self.answered != Some(asked) && !self.show(world, &ask) {
                return false;
            }
            if ask.steps != self.steps {
                self.steps = ask.steps;
                break;
            }
            let wait = if ask.paused {
                Duration::from_millis(100)
            } else {
                let due = if ask.limit > 0.0 { 1.0 / ask.limit } else { 0.0 };
                let since = self.last_step.map(|t| t.elapsed().as_secs_f64()).unwrap_or(f64::INFINITY);
                if since >= due {
                    break;
                }
                Duration::from_secs_f64((due - since).min(0.1))
            };
            // Asleep until it is time, or the viewer says something else.
            let (lock, bell) = &*self.heard;
            let h = lock.lock().unwrap_or_else(|e| e.into_inner());
            if h.ask == Some(ask) && h.resolves.is_empty() && !h.gone {
                drop(bell.wait_timeout(h, wait));
            }
        }
        self.last_step = Some(Instant::now());
        true
    }

    /// Give a steered world what the viewer has asked of it since the last
    /// frame.
    fn steer(&mut self, world: &mut World, ask: &Ask, resolves: Vec<(PathKey, u32)>) {
        let mut inputs: Vec<Input> = resolves.into_iter().map(|(node, slot)| Input::Resolve { node, slot }).collect();
        if ask.rate != world.time_rate {
            inputs.push(Input::Rate(ask.rate));
        }
        let look = Input::Look { eye: ask.eye, resolution: ask.resolution };
        let last = self.log.entries.iter().rev().find(|(_, i)| matches!(i, Input::Look { .. }));
        if last.map(|(_, i)| *i) != Some(look) {
            inputs.push(look);
        }
        for i in inputs {
            // A camera that moves between two frames is one input and not
            // sixty: only where it was when the frame was taken did anything.
            if let (Input::Look { .. }, Some((f, Input::Look { .. }))) = (&i, self.log.entries.last()) {
                if *f == world.stats.frames {
                    self.log.entries.pop();
                }
            }
            apply(world, &i, &mut self.eye);
            self.log.entries.push((world.stats.frames, i));
        }
    }

    fn after(&mut self, world: &World, seconds: f64) -> bool {
        self.frame_seconds = seconds;
        let ask = {
            let h = self.heard.0.lock().unwrap_or_else(|e| e.into_inner());
            if h.gone {
                return false;
            }
            h.ask
        };
        ask.is_none_or(|a| self.show(world, &a))
    }

    /// Send the scene that was asked for, if it is wanted and the last one has
    /// been taken. Returns false when the viewer has gone.
    fn show(&mut self, world: &World, ask: &Ask) -> bool {
        if !ask.shown || ask.taken < self.sent {
            return true;
        }
        if ask.resets != self.resets {
            self.resets = ask.resets;
            self.client.reset();
        }
        // Where it is looking from may have been folded away since it asked. The
        // nearest thing that node was in is still there, and the viewer, which
        // knows where that was, stands on in the same place.
        let node = std::iter::once(&ask.eye.anchor).chain(&self.chain).find_map(|k| find(world, *k)).unwrap_or(world.tree.root);
        let same = world.tree.nodes[node.get()].key == ask.eye.anchor;
        let radius = world.tree.nodes[node.get()].matter.radius.max(1e-300);
        let e = if same { ask.eye.at.scale(1.0 / radius) } else { Vec3::ZERO };
        let request = ViewRequest {
            node,
            max_bodies: ask.max_bodies as usize,
            volume: Some(Volume {
                eye: [e.x, e.y, e.z],
                reach: f64::INFINITY,
                detail_angle: ask.detail_angle,
                max_nodes: ask.max_nodes as usize,
            }),
            placed: true,
            outward: true,
            ..Default::default()
        };
        let (_, bytes) = self.client.frame_encoded(world, &request);
        self.chain.clear();
        let mut up = node;
        while !up.is_none() {
            self.chain.push(world.tree.nodes[up.get()].key);
            up = world.tree.nodes[up.get()].parent;
        }
        self.sent += 1;
        self.answered = Some(Ask { taken: 0, ..*ask });
        let shown = Shown { number: self.sent, frame_seconds: self.frame_seconds, scene: bytes };
        send(&mut self.stream, &FromWorld::Shown(shown).encode()).is_ok()
    }
}

impl Drop for Link {
    /// The thread reading the viewer holds the other end of the stream, so the
    /// viewer would never hear that this world is over.
    fn drop(&mut self) {
        let _ = self.stream.shutdown(std::net::Shutdown::Write);
    }
}

/// What to call the world the calling thread is about to step: the test, where
/// it is one, since a test's thread carries its name.
fn whose() -> String {
    use std::collections::HashMap;
    static SEEN: Mutex<Option<HashMap<String, usize>>> = Mutex::new(None);
    let name = std::thread::current().name().filter(|n| *n != "main").map(str::to_string).unwrap_or_else(|| {
        std::env::current_exe().ok().and_then(|p| p.file_stem().map(|s| s.to_string_lossy().into_owned())).unwrap_or_default()
    });
    let mut seen = SEEN.lock().unwrap_or_else(|e| e.into_inner());
    let n = seen.get_or_insert_with(HashMap::new).entry(name.clone()).or_insert(0);
    *n += 1;
    if *n == 1 {
        name
    } else {
        format!("{name} (world {n})")
    }
}

/// The viewer's address, if this process was told of one. Read once.
fn asked_for() -> Option<&'static str> {
    static ADDRESS: std::sync::OnceLock<Option<String>> = std::sync::OnceLock::new();
    ADDRESS.get_or_init(|| std::env::var(WATCH).ok().filter(|a| !a.is_empty())).as_deref()
}

impl World {
    /// Let the viewer listening at `address` watch this world, or steer it.
    ///
    /// Only for a program that means it: a test is opened by `PHYS_WATCH` and is
    /// never steered. A world whose viewer has gone may be opened again: its
    /// inputs go on in the one log, and the new camera takes the old one's place
    /// rather than leaving an observer behind for every viewer there has been.
    pub fn open_to(&mut self, address: &str, name: &str, steerable: bool) -> std::io::Result<()> {
        let mut link = Link::open(self, self.tree.root, address, name, steerable)?;
        match std::mem::take(&mut self.watch) {
            Watched::By(was) => (link.log, link.eye) = was.left(),
            Watched::Left(was) => (link.log, link.eye) = (was.log, was.eye),
            Watched::NotAsked | Watched::No => {}
        }
        self.watch = Watched::By(Box::new(link));
        Ok(())
    }

    /// The inputs a steered world has been given, if it has or has had a viewer.
    pub fn inputs(&self) -> Option<&InputLog> {
        match &self.watch {
            Watched::By(link) => Some(&link.log),
            Watched::Left(was) => Some(&was.log),
            _ => None,
        }
    }

    /// Whether a viewer is connected.
    pub fn is_watched(&self) -> bool {
        matches!(self.watch, Watched::By(_))
    }

    /// Before a frame of what is `about` one node, the root where it is all of
    /// them, and outside the part of it that is timed.
    #[inline]
    pub(crate) fn before_frame(&mut self, about: NodeIdx) {
        if matches!(self.watch, Watched::No | Watched::Left(_)) {
            return;
        }
        self.meet_viewer(about);
    }

    #[cold]
    fn meet_viewer(&mut self, about: NodeIdx) {
        if matches!(self.watch, Watched::NotAsked) {
            self.watch = match asked_for() {
                None => Watched::No,
                Some(address) => match Link::open(self, about, address, &whose(), false) {
                    Ok(link) => Watched::By(Box::new(link)),
                    Err(e) => {
                        eprintln!("no viewer at {WATCH}={address} ({e}): running unwatched");
                        Watched::No
                    }
                },
            };
        }
        if let Watched::By(mut link) = std::mem::replace(&mut self.watch, Watched::No) {
            self.watch = if link.before(self) { Watched::By(link) } else { link.gone() };
        }
    }

    /// After a frame that took `seconds` to work out.
    #[inline]
    pub(crate) fn after_frame(&mut self, seconds: f64) {
        if !matches!(self.watch, Watched::By(_)) {
            return;
        }
        if let Watched::By(mut link) = std::mem::replace(&mut self.watch, Watched::No) {
            self.watch = if link.after(self, seconds) { Watched::By(link) } else { link.gone() };
        }
    }
}

/// A decoded message, or why it was not one.
pub fn from_world(from: &mut impl Read) -> std::result::Result<FromWorld, WireError> {
    let bytes = receive(from).map_err(|e| WireError::Io(e.to_string()))?;
    FromWorld::decode(&bytes)
}
