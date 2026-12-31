//! Borrowed, ordered vector primitives from one frozen plot. Coordinates are canvas
//! pixels from the top left. Capture supplies approved labels and clips geometry
//! before handoff. There are no implicit identifiers, fonts, links or image assets.

#[path = "figure_input.rs"]
pub mod input;
#[path = "figure_pdf.rs"]
pub mod pdf;
#[path = "figure_pptx.rs"]
pub mod pptx;

/// Same area budget as the panel preview, with an independent edge limit.
pub const MAX_AREA: u32 = 16_777_216;
pub const MAX_EDGE: u32 = 16_384;
pub const MAX_PRIMITIVES: usize = 4096;
pub const MAX_POINTS: usize = 250_000;
pub const MAX_TEXT_BYTES: usize = 256 * 1024;
pub const MAX_LABEL_BYTES: usize = 4096;

pub type Point = (f64, f64);
pub type Rgb = [u8; 3];

/// Horizontal reference of the baseline point. Legacy scenes use Start.
#[derive(Clone, Copy, Debug)]
pub enum Anchor {
    Start,
    Middle,
    End,
}

#[derive(Clone, Copy, Debug)]
pub enum Primitive<'a> {
    /// Open path with round joins and butt caps. Use separate paths for gaps.
    Polyline {
        points: &'a [Point],
        width: f64,
        color: Rgb,
    },
    /// Single line, positioned on its alphabetic baseline.
    Label {
        at: Point,
        anchor: Anchor,
        text: &'a str,
        size: f64,
        color: Rgb,
    },
}

#[derive(Debug)]
pub struct Scene<'a> {
    pub width: u32,
    pub height: u32,
    pub background: Option<Rgb>,
    pub primitives: &'a [Primitive<'a>],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SceneError {
    Dimensions,
    Empty,
    Geometry,
    Label,
    Limit,
}

/// Validated totals let an encoder budget its output without inspecting the paths again.
pub struct Totals {
    pub points: usize,
    pub text_bytes: usize,
}

impl Scene<'_> {
    pub fn validate(&self) -> Result<Totals, SceneError> {
        use SceneError::*;
        if !(1..=MAX_EDGE).contains(&self.width)
            || !(1..=MAX_EDGE).contains(&self.height)
            || self.width * self.height > MAX_AREA
        {
            return Err(Dimensions);
        }
        if self.primitives.is_empty() {
            return Err(Empty);
        }
        if self.primitives.len() > MAX_PRIMITIVES {
            return Err(Limit);
        }
        let inside = |(x, y): Point| {
            (0.0..=f64::from(self.width)).contains(&x)
                && (0.0..=f64::from(self.height)).contains(&y)
        };
        let mut totals = Totals {
            points: 0,
            text_bytes: 0,
        };
        for primitive in self.primitives {
            match *primitive {
                Primitive::Polyline { points, width, .. } => {
                    if points.len() > MAX_POINTS - totals.points {
                        return Err(Limit);
                    }
                    if points.len() < 2
                        || !(0.001..=256.0).contains(&width)
                        || !points.iter().copied().all(inside)
                    {
                        return Err(Geometry);
                    }
                    totals.points += points.len();
                }
                Primitive::Label { at, text, size, .. } => {
                    if text.len() > MAX_LABEL_BYTES
                        || text.len() > MAX_TEXT_BYTES - totals.text_bytes
                    {
                        return Err(Limit);
                    }
                    if !inside(at) || !(1.0..=1024.0).contains(&size) {
                        return Err(Geometry);
                    }
                    if text.trim().is_empty()
                        || text.chars().any(|c| {
                            c.is_control()
                                || matches!(c, '\u{fffe}' | '\u{ffff}' | '\u{2028}' | '\u{2029}')
                        })
                    {
                        return Err(Label);
                    }
                    totals.text_bytes += text.len();
                }
            }
        }
        Ok(totals)
    }
}
