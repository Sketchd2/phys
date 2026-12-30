//! `phys-view`: a camera in a running world.
//!
//! ```sh
//! phys-view                      # an Earth, its moon and its sun
//! phys-view open galaxy          # another world of its own; `phys-view worlds` lists them
//! phys-view test lake            # open a test and move about in it while it runs
//! phys-view test tidal_beach NAME
//! phys-view tests                # the tests that can be opened
//! phys-view listen               # wait for anything run with PHYS_WATCH=127.0.0.1:7117
//! phys-view test lake --serve 10.0.0.2   # no window: let another machine look
//! phys-view connect 10.0.0.2     # the window, on the other machine
//! ```

use std::sync::mpsc::Receiver;
use std::sync::Arc;
use std::time::{Duration, Instant};

use phys_program::door::Door;
use phys_program::gpu::{Card, Offscreen, Renderer};
use phys_program::hud::{Line as Say, Said, Setter, Tone};
use phys_program::launch::{self, Running};
use phys_program::net::{self, Event};
use phys_program::optics::Approximate;
use phys_program::picture::Lamp;
use phys_program::session::{attend, Hands, Session};
use phys_program::worlds;
use winit::application::ApplicationHandler;
use winit::dpi::LogicalSize;
use winit::event::{DeviceEvent, ElementState, MouseButton, MouseScrollDelta, WindowEvent};
use winit::event_loop::{ActiveEventLoop, ControlFlow, EventLoop};
use winit::keyboard::{KeyCode, PhysicalKey};
use winit::window::{Window, WindowId};

const USAGE: &str = "phys-view [open WORLD | worlds | test FILE [TEST] | tests | listen [ADDRESS] | connect ADDRESS] [options]

  open WORLD         one of this program's own worlds (`phys-view worlds`); `earth` if nothing is said
  test FILE [TEST]   a test file of the engine's (`phys-view tests`), or one test in it
  listen [ADDRESS]   wait for worlds run with PHYS_WATCH set to ADDRESS (127.0.0.1:7117)
  connect ADDRESS    look at what another machine is serving

  --serve ADDRESS    with open, test or listen: no window, and whoever connects to this address
                     of this machine sees it instead. Port 7118 unless one is named. Anyone who
                     can reach the address can look: give it a private one, such as a VPN's

  --shoot FILE.png   no window: write a picture and stop
  --frames N         ... after N frames of the world (10)
  --size WxH         ... this big (1600x1000)
  --move \"...\"       ... having done this first, one frame apart:
                     orbit R U; look R U; wheel N; fly R U F; follow; wait N; lamp; light; rate X
  --no-words         ... without the words";

fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(1);
    }
}

struct Shoot {
    file: Option<String>,
    frames: u64,
    size: (u32, u32),
    moves: Vec<String>,
    words: bool,
}

fn run() -> Result<(), String> {
    let mut words: Vec<String> = Vec::new();
    let mut shoot = Shoot { file: None, frames: 10, size: (1600, 1000), moves: Vec::new(), words: true };
    let mut serve: Option<String> = None;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut next = || args.next().ok_or(format!("{a} wants something after it\n\n{USAGE}"));
        match a.as_str() {
            "--serve" => serve = Some(next()?),
            "--shoot" => shoot.file = Some(next()?),
            "--frames" => shoot.frames = next()?.parse().map_err(|_| "--frames wants a number")?,
            "--size" => {
                let s = next()?;
                let (w, h) = s.split_once('x').ok_or("--size wants 1600x1000")?;
                shoot.size = (w.parse().map_err(|_| "--size wants 1600x1000")?, h.parse().map_err(|_| "--size wants 1600x1000")?);
            }
            "--move" => shoot.moves = next()?.split(';').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect(),
            "--no-words" => shoot.words = false,
            "-h" | "--help" | "help" => {
                println!("{USAGE}");
                return Ok(());
            }
            _ if a.starts_with("--") => return Err(format!("{a}?\n\n{USAGE}")),
            _ => words.push(a),
        }
    }
    let word = |k: usize| words.get(k).map(String::as_str);
    if let Some(at) = serve {
        return keep_door(&at, word(0).unwrap_or("open"), word(1), word(2));
    }

    let mut test: Option<Running> = None;
    let events = match word(0).unwrap_or("open") {
        "worlds" => {
            for o in worlds::ALL {
                println!("{:<10} {}", o.name, o.blurb);
            }
            return Ok(());
        }
        "tests" => {
            println!("{}", launch::watchable().join("\n"));
            return Ok(());
        }
        "open" => {
            let name = word(1).unwrap_or("earth");
            let world = worlds::named(name).ok_or(format!("no world called `{name}`: `phys-view worlds` lists them"))?;
            let (address, events) = net::listen("127.0.0.1:0").map_err(|e| e.to_string())?;
            world.open(address.to_string(), 1).map_err(|e| e.to_string())?;
            events
        }
        "test" => {
            let file = word(1).ok_or("which test file? `phys-view tests` lists them")?;
            let program = launch::build(file)?;
            let (address, events) = net::listen("127.0.0.1:0").map_err(|e| e.to_string())?;
            test = Some(Running(launch::run(&program, word(2), &address.to_string(), false)?));
            events
        }
        "listen" => {
            let at = word(1).unwrap_or("127.0.0.1:7117");
            let (address, events) = net::listen(at).map_err(|e| format!("cannot listen at {at}: {e}"))?;
            println!("waiting for a world: run one with {}={address}", phys::watch::WATCH);
            events
        }
        "connect" => net::connect(word(1).ok_or("connect to which address? The other machine says it when it serves")?).map_err(|e| e.to_string())?,
        other => return Err(format!("{other}?\n\n{USAGE}")),
    };

    if shoot.file.is_some() {
        let r = take_picture(&events, test.as_mut(), &shoot);
        drop(test);
        return r;
    }
    let event_loop = EventLoop::new().map_err(|e| format!("no screen to open a window on: {e}"))?;
    event_loop.set_control_flow(ControlFlow::Poll);
    let mut app = App::new(events, test);
    event_loop.run_app(&mut app).map_err(|e| e.to_string())?;
    match app.failed {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// `--serve`: until it is stopped.
fn keep_door(at: &str, what: &str, one: Option<&str>, two: Option<&str>) -> Result<(), String> {
    let open = |inside: &str| {
        let door = Door::open(at, inside)?;
        println!("serving at {0}: on the other machine, phys-view connect {0}", door.outside);
        Ok::<_, String>(door)
    };
    match what {
        "open" => {
            let name = one.unwrap_or("earth");
            let world = worlds::named(name).ok_or(format!("no world called `{name}`: `phys-view worlds` lists them"))?;
            let door = open("127.0.0.1:0")?;
            world.keep(&door, 1)
        }
        "test" => {
            let program = launch::build(one.ok_or("which test file? `phys-view tests` lists them")?)?;
            match launch::serve(&program, two, &open("127.0.0.1:0")?, false)? {}
        }
        "listen" => {
            let door = open(one.unwrap_or("127.0.0.1:7117"))?;
            println!("waiting for a world: run one with {}={}", phys::watch::WATCH, door.inside);
            loop {
                std::thread::park();
            }
        }
        other => Err(format!("--serve goes with open, test or listen, and not `{other}`\n\n{USAGE}")),
    }
}

/// `--shoot`.
fn take_picture(events: &Receiver<Event>, test: Option<&mut Running>, how: &Shoot) -> Result<(), String> {
    let mut screen = Offscreen::new(how.size.0, how.size.1, false)?;
    let optics = Approximate;
    let mut moves = how.moves.iter();
    let mut wait = 0u64;
    let mut wrong: Option<String> = None;
    let seq = std::env::var("SEQ").ok();
    let turn: f64 = std::env::var("TURN").ok().and_then(|t| t.parse().ok()).unwrap_or(0.0);
    let mut last = u64::MAX;
    let mut session = attend(events, test, Duration::from_secs(120), |s| {
        if let Some(dir) = &seq {
            if s.known.number != last {
                last = s.known.number;
                let p = s.picture(&optics, how.size.0, how.size.1);
                let _ = screen.shoot(&p, &phys_program::hud::Words::none()).save(&format!("{dir}/{:06}.png", s.known.instant.round() as u64));
                if turn != 0.0 {
                    let mut h = Hands::default();
                    h.orbit = [turn, 0.0];
                    s.step(1.0, &h, true);
                }
            }
            return last >= how.frames;
        }
        if s.known.number < how.frames.max(1) {
            return false;
        }
        // The picture is what says what is in the middle.
        s.picture(&optics, how.size.0, how.size.1);
        if wait > 0 {
            wait -= 1;
            return false;
        }
        let Some(m) = moves.next() else { return true };
        let mut parts = m.split_whitespace();
        let verb = parts.next().unwrap_or_default();
        let n: Vec<f64> = parts.filter_map(|x| x.parse().ok()).collect();
        let at = |k: usize| n.get(k).copied().unwrap_or(0.0);
        let mut hands = Hands::default();
        match verb {
            "orbit" => hands.orbit = [at(0), at(1)],
            "look" => hands.look = [at(0), at(1)],
            "wheel" => hands.wheel = at(0),
            "fly" => hands.fly = [at(0), at(1), at(2)],
            "wait" => wait = at(0) as u64,
            "rate" => s.rate = at(0),
            "lamp" => s.lamp = Lamp::On,
            "light" => s.by_light = true,
            "follow" => {
                s.follow();
                for _ in 0..40 {
                    s.step(0.05, &Hands::default(), true);
                }
            }
            _ => {
                wrong = Some(format!("--move does not know `{m}`"));
                return true;
            }
        }
        s.step(1.0, &hands, true);
        false
    })
    .ok_or("no world came: a test that steps none has nothing to watch, and a name no test has runs none")?;
    if let Some(e) = wrong {
        return Err(e);
    }
    let picture = session.picture(&optics, how.size.0, how.size.1);
    let mut setter = Setter::new();
    if how.words {
        let said = session.words(&optics, picture.light.map(|l| l.lamp), false, &[]);
        setter.set(&said, how.size.0, how.size.1, how.size.1 as f32 / 800.0);
    }
    let image = screen.shoot(&picture, &setter.words);
    let file = how.file.as_deref().unwrap_or("phys.png");
    image.save(file).map_err(|e| format!("{file}: {e}"))?;
    println!("{file}: {} at {:.3e} s, on {}", session.hello.name, session.known.instant, screen.card.name());
    Ok(())
}

struct Shown {
    window: Arc<Window>,
    surface: wgpu::Surface<'static>,
    config: wgpu::SurfaceConfiguration,
    card: Card,
    renderer: Renderer,
}

struct App {
    events: Receiver<Event>,
    test: Option<Running>,
    /// Why the test's program stopped, once it has.
    ended: Option<String>,
    sessions: Vec<Session>,
    /// Which of them is on the screen.
    on: usize,
    screen: Option<Shown>,
    setter: Setter,
    optics: Approximate,
    held: std::collections::HashSet<KeyCode>,
    left: bool,
    right: bool,
    mouse: [f64; 2],
    wheel: f64,
    paused: bool,
    limit: f64,
    help: bool,
    ruled: bool,
    last: Instant,
    /// Seconds a picture takes, smoothed.
    pace: f64,
    note: Option<(Instant, String)>,
    taken: u32,
    failed: Option<String>,
}

impl App {
    fn new(events: Receiver<Event>, test: Option<Running>) -> App {
        App {
            events,
            test,
            ended: None,
            sessions: Vec::new(),
            on: 0,
            screen: None,
            setter: Setter::new(),
            optics: Approximate,
            held: Default::default(),
            left: false,
            right: false,
            mouse: [0.0; 2],
            wheel: 0.0,
            paused: false,
            limit: 20.0,
            help: true,
            ruled: true,
            last: Instant::now(),
            pace: 0.016,
            note: None,
            taken: 0,
            failed: None,
        }
    }

    fn open(&mut self, event_loop: &ActiveEventLoop) -> Result<Shown, String> {
        let window = event_loop
            .create_window(Window::default_attributes().with_title("phys").with_inner_size(LogicalSize::new(1280.0, 800.0)))
            .map_err(|e| format!("no window: {e}"))?;
        let window = Arc::new(window);
        let onto = |i: &wgpu::Instance| i.create_surface(window.clone()).map_err(|e| format!("cannot draw in the window: {e}"));
        let (card, surface) = Card::first(false, onto, |s| Some(s))?;
        println!("drawing on {}", card.name());
        let size = window.inner_size();
        let mut config = surface
            .get_default_config(&card.adapter, size.width.max(1), size.height.max(1))
            .ok_or("the graphics adapter cannot draw in this window")?;
        config.present_mode = wgpu::PresentMode::AutoVsync;
        surface.configure(&card.device, &config);
        let renderer = Renderer::new(&card, config.format);
        Ok(Shown { window, surface, config, card, renderer })
    }

    fn listen(&mut self) {
        while let Ok(e) = self.events.try_recv() {
            match e {
                Event::Came { id, hello, line } => {
                    let mut s = Session::new(id, hello, Some(line));
                    s.paused = self.paused;
                    s.limit(self.limit);
                    // The same world, back after its line was lost, takes its
                    // place.
                    match self.sessions.iter().position(|was| s.resume(was)) {
                        Some(k) => self.sessions[k] = s,
                        None => self.sessions.push(s),
                    }
                    // On to the next when this one is over.
                    if self.sessions.get(self.on).is_none_or(|s| s.over.is_some()) {
                        self.on = self.sessions.len() - 1;
                    }
                }
                Event::Shown { id, arrival } => {
                    if let Some(s) = self.sessions.iter_mut().find(|s| s.id == id) {
                        s.take(*arrival);
                    }
                }
                Event::Words(w) => {
                    // In the terminal as well, where it can be copied.
                    if !w.is_empty() {
                        println!("{w}");
                    }
                    self.ended = Some(w).filter(|w| !w.is_empty());
                }
                Event::Gone { id, why } => {
                    if let Some(s) = self.sessions.iter_mut().find(|s| s.id == id) {
                        s.finish(why);
                    }
                    if self.sessions.get(self.on).is_some_and(|s| s.over.is_some()) {
                        if let Some(k) = self.sessions.iter().position(|s| s.over.is_none()) {
                            self.on = k;
                        }
                    }
                    // What is over and not being looked at is let go.
                    let on = self.sessions.get(self.on).map(|s| s.id);
                    self.sessions.retain(|s| s.over.is_none() || Some(s.id) == on);
                    self.on = self.sessions.iter().position(|s| Some(s.id) == on).unwrap_or(0);
                }
            }
        }
        if let Some(t) = &mut self.test {
            if let Ok(Some(status)) = t.0.try_wait() {
                self.ended = Some(if status.success() { "the test passed".into() } else { "the test failed: what it said is in the terminal".into() });
                self.test = None;
            }
        }
    }

    fn key(&mut self, k: KeyCode, event_loop: &ActiveEventLoop) {
        let many = self.sessions.len();
        match k {
            KeyCode::Escape => event_loop.exit(),
            KeyCode::KeyH => self.help = !self.help,
            KeyCode::KeyG => self.ruled = !self.ruled,
            KeyCode::KeyP => self.keep(),
            KeyCode::Tab if many > 0 => self.on = (self.on + 1) % many,
            KeyCode::Space => self.paused = !self.paused,
            KeyCode::Minus => self.limit = (0.5 * self.limit).max(0.3125),
            KeyCode::Equal => self.limit = (2.0 * self.limit).min(320.0),
            _ => {}
        }
        let limit = self.limit;
        for s in &mut self.sessions {
            s.paused = self.paused;
            s.limit(limit);
        }
        let Some(s) = self.sessions.get_mut(self.on) else { return };
        match k {
            KeyCode::Period => {
                s.step_once();
                self.paused = true;
            }
            KeyCode::KeyF => s.follow(),
            KeyCode::KeyT => s.by_light = !s.by_light,
            KeyCode::Home | KeyCode::KeyR => s.reset(),
            KeyCode::KeyL => {
                s.lamp = match s.lamp {
                    Lamp::IfDark => Lamp::On,
                    Lamp::On => Lamp::Off,
                    Lamp::Off => Lamp::IfDark,
                }
            }
            KeyCode::BracketLeft | KeyCode::BracketRight => {
                if s.hello.steerable {
                    s.rate *= if k == KeyCode::BracketLeft { 0.1 } else { 10.0 };
                    // Ten times a tenth is not quite one.
                    s.rate = 10f64.powi(s.rate.log10().round() as i32);
                } else {
                    self.note = Some((Instant::now(), "a test keeps its own time: - and = change how fast it is shown".into()));
                }
            }
            _ => {}
        }
    }

    /// `P`: what is on the screen, without the words, twice as fine.
    fn keep(&mut self) {
        let Some(s) = self.sessions.get_mut(self.on) else { return };
        let Some(shown) = &self.screen else { return };
        let (w, h) = (2 * shown.config.width, 2 * shown.config.height);
        self.taken += 1;
        let file = loop {
            let f = format!("phys-{:03}.png", self.taken);
            if !std::path::Path::new(&f).exists() {
                break f;
            }
            self.taken += 1;
        };
        let done = Offscreen::new(w, h, false).and_then(|mut o| {
            o.renderer.ruled = self.ruled;
            let p = s.picture(&self.optics, w, h);
            o.shoot(&p, &phys_program::hud::Words::none()).save(&file).map_err(|e| e.to_string())
        });
        self.note = Some((Instant::now(), done.map(|_| format!("kept as {file}")).unwrap_or_else(|e| e)));
    }

    fn frame(&mut self) {
        let now = Instant::now();
        let dt = now.duration_since(self.last).as_secs_f64().min(0.1);
        self.last = now;
        self.pace += 0.05 * (dt - self.pace);
        self.listen();
        let Some(shown) = &mut self.screen else { return };
        let (w, h) = (shown.config.width, shown.config.height);

        let down = |a: KeyCode, b: KeyCode| self.held.contains(&a) as i32 as f64 - self.held.contains(&b) as i32 as f64;
        let either = |a, b| self.held.contains(&a) || self.held.contains(&b);
        let per = 0.0035;
        let drag = std::mem::take(&mut self.mouse).map(|x| x * per);
        let hands = Hands {
            fly: [down(KeyCode::KeyD, KeyCode::KeyA), down(KeyCode::KeyE, KeyCode::KeyQ), down(KeyCode::KeyW, KeyCode::KeyS)],
            look: if self.right { [drag[0], -drag[1]] } else { [0.0; 2] },
            orbit: if self.left && !self.right { [drag[0] * 1.4, drag[1] * 1.4] } else { [0.0; 2] },
            wheel: std::mem::take(&mut self.wheel),
            roll: down(KeyCode::KeyZ, KeyCode::KeyC),
            hurry: if either(KeyCode::ShiftLeft, KeyCode::ShiftRight) {
                6.0
            } else if either(KeyCode::ControlLeft, KeyCode::ControlRight) {
                0.15
            } else {
                1.0
            },
        };
        let mut more: Vec<Say> = Vec::new();
        if self.sessions.len() > 1 {
            more.push((Tone::Quiet, format!("world {} of {}", self.on + 1, self.sessions.len())));
        }
        if let Some(e) = &self.ended {
            more.push((Tone::Warn, e.clone()));
        }
        if let Some((_, n)) = self.note.as_ref().filter(|(at, _)| at.elapsed() < Duration::from_secs(4)) {
            more.push((Tone::Warn, n.clone()));
        }
        for (k, s) in self.sessions.iter_mut().enumerate() {
            if k != self.on {
                s.step(dt, &Hands::default(), false);
            }
        }
        let scale = shown.window.scale_factor() as f32;
        let (picture, said) = match self.sessions.get_mut(self.on) {
            Some(s) => {
                s.step(dt, &hands, true);
                let p = s.picture(&self.optics, w, h);
                more.push((Tone::Quiet, format!("{:.0} pictures a second, scene {:.0} kB", 1.0 / self.pace.max(1e-3), s.bytes as f64 / 1e3)));
                let w = s.words(&self.optics, p.light.map(|l| l.lamp), self.help, &more);
                (p, w)
            }
            None => {
                let mut top = vec![(Tone::Bright, "waiting for a world".to_string())];
                top.extend(more);
                (phys_program::picture::Picture { fov: 1.0, nearest: 1.0, exposure: 1.0, ..Default::default() }, Said { top, ..Default::default() })
            }
        };
        let words = self.setter.set(&said, w, h, scale);

        use wgpu::CurrentSurfaceTexture as Got;
        let frame = match shown.surface.get_current_texture() {
            Got::Success(t) | Got::Suboptimal(t) => t,
            Got::Outdated | Got::Lost => {
                shown.surface.configure(&shown.card.device, &shown.config);
                return;
            }
            _ => {
                std::thread::sleep(Duration::from_millis(10));
                return;
            }
        };
        let view = frame.texture.create_view(&Default::default());
        shown.renderer.ruled = self.ruled;
        shown.renderer.draw(&shown.card, &picture, words, &view, w, h);
        shown.window.pre_present_notify();
        shown.card.queue.present(frame);
    }
}

impl ApplicationHandler for App {
    fn resumed(&mut self, event_loop: &ActiveEventLoop) {
        if self.screen.is_none() {
            match self.open(event_loop) {
                Ok(s) => self.screen = Some(s),
                Err(e) => {
                    self.failed = Some(e);
                    event_loop.exit();
                }
            }
        }
    }

    fn window_event(&mut self, event_loop: &ActiveEventLoop, _: WindowId, event: WindowEvent) {
        match event {
            WindowEvent::CloseRequested => event_loop.exit(),
            WindowEvent::Resized(size) => {
                if let Some(s) = self.screen.as_mut().filter(|_| size.width > 0 && size.height > 0) {
                    (s.config.width, s.config.height) = (size.width, size.height);
                    s.surface.configure(&s.card.device, &s.config);
                }
            }
            WindowEvent::Focused(false) => {
                self.held.clear();
                (self.left, self.right) = (false, false);
            }
            WindowEvent::KeyboardInput { event, .. } => {
                let PhysicalKey::Code(k) = event.physical_key else { return };
                if event.state == ElementState::Pressed {
                    if self.held.insert(k) || k == KeyCode::Period {
                        self.key(k, event_loop);
                    }
                } else {
                    self.held.remove(&k);
                }
            }
            WindowEvent::MouseInput { state, button, .. } => {
                let down = state == ElementState::Pressed;
                match button {
                    MouseButton::Left => self.left = down,
                    MouseButton::Right => self.right = down,
                    _ => {}
                }
            }
            WindowEvent::MouseWheel { delta, .. } => {
                self.wheel += match delta {
                    MouseScrollDelta::LineDelta(_, y) => y as f64,
                    MouseScrollDelta::PixelDelta(p) => p.y / 60.0,
                }
            }
            WindowEvent::RedrawRequested => self.frame(),
            _ => {}
        }
    }

    fn device_event(&mut self, _: &ActiveEventLoop, _: winit::event::DeviceId, event: DeviceEvent) {
        if let DeviceEvent::MouseMotion { delta } = event {
            if self.left || self.right {
                self.mouse[0] += delta.0;
                self.mouse[1] += delta.1;
            }
        }
    }

    fn about_to_wait(&mut self, _: &ActiveEventLoop) {
        if let Some(s) = &self.screen {
            s.window.request_redraw();
        }
    }
}
