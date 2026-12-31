//! Deterministic UTF-8 SVG. Geometry rounds to 0.001 px (at most 0.0005 px per
//! coordinate). Scientific labels keep their original precision. Fonts resolve
//! locally, so glyph metrics can vary. No raster layers or external resources.

use crate::figure_scene::{Anchor, Primitive, Rgb, Scene, SceneError};
use std::fmt::{self, Write};

/// Worst case under the scene limits, including all XML escapes.
pub const MAX_BYTES: usize = 8 * 1024 * 1024;

struct Color(Rgb);

impl fmt::Display for Color {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [r, g, b] = self.0;
        write!(f, "#{r:02x}{g:02x}{b:02x}")
    }
}

fn escape(out: &mut String, text: &str) {
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
}

fn draw(out: &mut String, scene: &Scene<'_>) -> fmt::Result {
    let (w, h) = (scene.width, scene.height);
    writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">"#
    )?;
    out.push_str(&crate::cite::svg_metadata());
    if let Some(bg) = scene.background {
        writeln!(
            out,
            r#"<rect width="{w}" height="{h}" fill="{}"/>"#,
            Color(bg)
        )?;
    }
    for primitive in scene.primitives {
        match *primitive {
            Primitive::Polyline {
                points,
                width,
                color,
            } => {
                write!(
                    out,
                    r#"<polyline fill="none" stroke="{}" stroke-width="{width:.3}" stroke-linejoin="round" points=""#,
                    Color(color)
                )?;
                for (i, (x, y)) in points.iter().enumerate() {
                    if i != 0 {
                        out.push(' ');
                    }
                    write!(out, "{x:.3},{y:.3}")?;
                }
                out.push_str("\"/>\n");
            }
            Primitive::Label {
                at: (x, y),
                anchor,
                text,
                size,
                color,
            } => {
                let align = match anchor {
                    Anchor::Start => "",
                    Anchor::Middle => r#" text-anchor="middle""#,
                    Anchor::End => r#" text-anchor="end""#,
                };
                write!(
                    out,
                    r#"<text x="{x:.3}" y="{y:.3}"{align} fill="{}" font-family="DejaVu Sans, sans-serif" font-size="{size:.3}" xml:space="preserve">"#,
                    Color(color)
                )?;
                escape(out, text);
                out.push_str("</text>\n");
            }
        }
    }
    out.push_str("</svg>\n");
    Ok(())
}

/// Validate before reserving a single output buffer. Each point takes at most
/// "16384.000,16384.000 " (20 bytes), each label byte at most "&quot;".
pub fn encode(scene: &Scene<'_>) -> Result<String, SceneError> {
    let totals = scene.validate()?;
    let capacity = 256
        + crate::cite::svg_metadata().len()
        + 192 * scene.primitives.len()
        + 20 * totals.points
        + 6 * totals.text_bytes;
    if capacity > MAX_BYTES {
        return Err(SceneError::Limit);
    }
    let mut out = String::new();
    out.try_reserve_exact(capacity)
        .map_err(|_| SceneError::Limit)?;
    draw(&mut out, scene).map_err(|_| SceneError::Limit)?;
    debug_assert!(out.len() <= capacity);
    Ok(out)
}

#[cfg(test)]
#[path = "figure_svg_tests.rs"]
mod tests;
