//! The program: a camera in a running world.
//!
//! `docs/VIEWING.md`, "The program". The world runs on the processor, in this
//! process or another, and reaches the screen as decoded bytes and nothing else
//! (`phys::watch`): this crate never holds a `World` it draws from. There is one
//! path from a scene to a picture, and it asks what a thing is made of and what
//! shape it is, never which scenario it came from.
//!
//! - [`net`] — worlds arriving, and what a viewer says back.
//! - [`door`] — a world on one machine, looked at from another.
//! - [`client`] — what has been heard of a world so far.
//! - [`crowd`] — the bodies in a node, by where they are.
//! - [`past`] — how it was, and what of that the light has brought.
//! - [`camera`] — where it is looked at from.
//! - [`optics`] — what matter looks like. **Approximate, and the one place that is.**
//! - [`picture`] — a client's world and a camera, turned into things to draw.
//! - [`disc`] — a young star's disc, gathered from its pieces.
//! - [`gpu`] — drawing them.
//! - [`hud`] — the words on the screen.
//! - [`worlds`] — worlds the program can open for itself.
//! - [`launch`] — opening a test.

pub mod camera;
pub mod client;
pub mod crowd;
pub mod disc;
pub mod door;
pub mod gpu;
pub mod hud;
pub mod launch;
pub mod net;
pub mod optics;
pub mod past;
pub mod picture;
pub mod session;
pub mod worlds;
