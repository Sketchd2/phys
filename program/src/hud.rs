//! The words on the screen, set by the processor and laid over the picture.

use ab_glyph::{Font, FontRef, PxScale, ScaleFont};

/// Some words, as a picture of them: linear colour times its cover, and cover.
pub struct Words {
    pub width: u32,
    pub height: u32,
    pub rgba: Vec<u8>,
    /// Changes when they do.
    pub version: u64,
}

impl Words {
    /// Nothing said.
    pub fn none() -> Words {
        Words { width: 1, height: 1, rgba: vec![0; 4], version: 0 }
    }
}

/// How a line is said.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tone {
    Plain,
    /// The thing being looked at.
    Bright,
    Quiet,
    /// Something to know before believing the picture.
    Warn,
}

pub type Line = (Tone, String);

/// Lines at the top left, lines at the bottom left, and a mark in the middle.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Said {
    pub top: Vec<Line>,
    pub bottom: Vec<Line>,
    pub mark: bool,
}

pub struct Setter {
    font: FontRef<'static>,
    last: Said,
    size: (u32, u32),
    pub words: Words,
}

impl Default for Setter {
    fn default() -> Setter {
        Setter::new()
    }
}

impl Setter {
    pub fn new() -> Setter {
        Setter {
            font: FontRef::try_from_slice(epaint_default_fonts::HACK_REGULAR).expect("the font in the crate is a font"),
            last: Said::default(),
            size: (0, 0),
            words: Words::none(),
        }
    }

    /// Set the words for a screen this big, if they are not already.
    pub fn set(&mut self, said: &Said, width: u32, height: u32, scale: f32) -> &Words {
        if *said == self.last && self.size == (width, height) {
            return &self.words;
        }
        self.last = said.clone();
        self.size = (width, height);
        let px = 15.0 * scale;
        let step = (px * 1.32).round();
        let mut page = Page { width, height, rgba: vec![0; 4 * (width * height) as usize] };
        let margin = (10.0 * scale).round();
        let block = |page: &mut Page, lines: &[Line], top: f32| {
            let wide = lines.iter().map(|(_, l)| l.chars().count()).max().unwrap_or(0) as f32;
            if lines.is_empty() {
                return;
            }
            let advance = self.font.as_scaled(PxScale::from(px)).h_advance(self.font.glyph_id('0'));
            page.shade(margin - 0.5 * margin, top - 0.4 * margin, wide * advance + margin, step * lines.len() as f32 + 0.8 * margin);
            for (k, (tone, line)) in lines.iter().enumerate() {
                self.line(page, line, *tone, margin, top + step * k as f32, px);
            }
        };
        block(&mut page, &said.top, margin);
        block(&mut page, &said.bottom, height as f32 - margin - step * said.bottom.len() as f32);
        if said.mark {
            let (cx, cy) = (width as i32 / 2, height as i32 / 2);
            let (a, b) = ((4.0 * scale) as i32, (10.0 * scale) as i32);
            for k in a..=b {
                for (x, y) in [(cx + k, cy), (cx - k, cy), (cx, cy + k), (cx, cy - k)] {
                    page.dot(x, y, 0.45, [1.0; 3]);
                }
            }
        }
        self.words = Words { width, height, rgba: page.rgba, version: self.words.version + 1 };
        &self.words
    }

    fn line(&self, page: &mut Page, line: &str, tone: Tone, x: f32, y: f32, px: f32) {
        let font = self.font.as_scaled(PxScale::from(px));
        let colour = match tone {
            Tone::Plain => [0.80, 0.83, 0.86],
            Tone::Bright => [1.0, 1.0, 1.0],
            Tone::Quiet => [0.60, 0.64, 0.68],
            Tone::Warn => [1.0, 0.62, 0.20],
        };
        let mut at = x;
        for c in line.chars() {
            let id = font.glyph_id(c);
            let g = id.with_scale_and_position(PxScale::from(px), ab_glyph::point(at, y + font.ascent()));
            if let Some(o) = self.font.outline_glyph(g) {
                let b = o.px_bounds();
                o.draw(|gx, gy, cover| page.dot(b.min.x as i32 + gx as i32, b.min.y as i32 + gy as i32, cover, colour));
            }
            at += font.h_advance(id);
        }
    }
}

struct Page {
    width: u32,
    height: u32,
    rgba: Vec<u8>,
}

impl Page {
    fn dot(&mut self, x: i32, y: i32, cover: f32, colour: [f32; 3]) {
        if x < 0 || y < 0 || x >= self.width as i32 || y >= self.height as i32 {
            return;
        }
        let k = 4 * (y as usize * self.width as usize + x as usize);
        let cover = cover.clamp(0.0, 1.0);
        for (i, c) in colour.iter().chain(&[1.0]).enumerate() {
            let was = self.rgba[k + i] as f32 / 255.0;
            self.rgba[k + i] = (255.0 * (c * cover + was * (1.0 - cover))).round() as u8;
        }
    }

    fn shade(&mut self, x: f32, y: f32, w: f32, h: f32) {
        for j in y as i32..(y + h) as i32 {
            for i in x as i32..(x + w) as i32 {
                self.dot(i, j, 0.68, [0.0; 3]);
            }
        }
    }
}
