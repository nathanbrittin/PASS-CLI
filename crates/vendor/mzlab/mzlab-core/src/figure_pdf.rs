//! Deterministic single-page PDF 1.4. The scene stays vector at 0.001 px
//! precision. Standard Helvetica is resolved by the reader, so glyph metrics
//! can vary. No font files, raster layers, external resources or timestamps.

use super::{Anchor, Primitive, Rgb, Scene, SceneError};
use std::fmt::{self, Write};

// Standard Helvetica advances for printable ASCII, in thousandths of an em.
// The PDF uses a single Tj operation without kerning or extra spacing.
fn origin(x: f64, anchor: Anchor, text: &str, size: f64) -> f64 {
    const WIDTHS: [u16; 95] = [
        278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556,
        556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722,
        722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722,
        667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556,
        556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500,
        500, 334, 260, 334, 584,
    ];
    let factor = match anchor {
        Anchor::Start => return x,
        Anchor::Middle => 0.5,
        Anchor::End => 1.0,
    };
    let units: u32 = text
        .bytes()
        .map(|b| u32::from(WIDTHS[usize::from(b - b' ')]))
        .sum();
    x - factor * size * f64::from(units) / 1000.0
}

pub const MAX_BYTES: usize = 8 * 1024 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PdfError {
    Scene(SceneError),
    PageSize,
    UnsupportedText,
    Limit,
}

fn color(out: &mut String, [r, g, b]: Rgb, operator: &str) -> fmt::Result {
    let unit = |v| f64::from(v) / 255.0;
    writeln!(
        out,
        "{:.6} {:.6} {:.6} {operator}",
        unit(r),
        unit(g),
        unit(b)
    )
}

fn paint(out: &mut String, scene: &Scene<'_>) -> fmt::Result {
    if let Some(bg) = scene.background {
        color(out, bg, "rg")?;
        writeln!(out, "0 0 {} {} re f", scene.width, scene.height)?;
    }
    out.push_str("1 j\n"); // round joins, default butt caps
    for primitive in scene.primitives {
        match *primitive {
            Primitive::Polyline {
                points,
                width,
                color: ink,
            } => {
                color(out, ink, "RG")?;
                writeln!(out, "{width:.3} w")?;
                for (i, (x, y)) in points.iter().enumerate() {
                    let op = if i == 0 { 'm' } else { 'l' };
                    writeln!(out, "{x:.3} {y:.3} {op}")?;
                }
                out.push_str("S\n");
            }
            Primitive::Label {
                at: (x, y),
                anchor,
                text,
                size,
                color: ink,
            } => {
                let x = origin(x, anchor, text, size);
                color(out, ink, "rg")?;
                // Counter the page flip for upright glyphs. Hex data cannot end
                // the string or introduce PDF operators, even for hostile labels.
                write!(out, "BT /F1 {size:.3} Tf 1 0 0 -1 {x:.3} {y:.3} Tm <")?;
                for byte in text.bytes() {
                    write!(out, "{byte:02X}")?;
                }
                out.push_str("> Tj ET\n");
            }
        }
    }
    Ok(())
}

fn document(out: &mut String, scene: &Scene<'_>, scale: f64) -> fmt::Result {
    let w = f64::from(scene.width) * scale;
    let h = f64::from(scene.height) * scale;
    let mut offsets = [0; 6];
    out.push_str("%PDF-1.4\n");
    offsets[0] = out.len();
    out.push_str("1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n");
    offsets[1] = out.len();
    out.push_str("2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n");
    offsets[2] = out.len();
    writeln!(
        out,
        "3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w:.6} {h:.6}]"
    )?;
    out.push_str("/Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>\nendobj\n");
    offsets[3] = out.len();
    out.push_str("4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>\nendobj\n");
    // An indirect length lets us format the content once into the final buffer.
    offsets[4] = out.len();
    out.push_str("5 0 obj\n<< /Length 6 0 R >>\nstream\n");
    let start = out.len();
    writeln!(out, "{scale:.10} 0 0 -{scale:.10} 0 {h:.6} cm")?;
    paint(out, scene)?;
    let length = out.len() - start;
    out.push_str("endstream\nendobj\n");
    offsets[5] = out.len();
    writeln!(out, "6 0 obj\n{length}\nendobj")?;
    let xref = out.len();
    out.push_str("xref\n0 7\n0000000000 65535 f \n");
    for offset in offsets {
        writeln!(out, "{offset:010} 00000 n ")?;
    }
    writeln!(
        out,
        "trailer\n<< /Size 7 /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF"
    )
}

/// Scale pixels by 72 / dpi points. Refuse pages outside 3–14400 points per
/// axis and labels outside printable ASCII before allocating the output buffer.
pub fn encode(scene: &Scene<'_>, dpi: u32) -> Result<Vec<u8>, PdfError> {
    let totals = scene.validate().map_err(PdfError::Scene)?;
    for edge in [scene.width, scene.height] {
        let units = u64::from(edge) * 72;
        if !(3 * u64::from(dpi)..=14400 * u64::from(dpi)).contains(&units) {
            return Err(PdfError::PageSize);
        }
    }
    for item in scene.primitives {
        if matches!(item, Primitive::Label { text, .. } if !text.bytes().all(|b| (32..=126).contains(&b)))
        {
            return Err(PdfError::UnsupportedText);
        }
    }
    // Validated scene totals bound arithmetic even on wasm32. At most
    // "16384.000 16384.000 l\n" per vertex and two hex digits per text byte.
    let capacity = 2048 + 192 * scene.primitives.len() + 22 * totals.points + 2 * totals.text_bytes;
    if capacity > MAX_BYTES {
        return Err(PdfError::Limit);
    }
    let mut out = String::new();
    out.try_reserve_exact(capacity)
        .map_err(|_| PdfError::Limit)?;
    document(&mut out, scene, 72.0 / f64::from(dpi)).map_err(|_| PdfError::Limit)?;
    debug_assert!(out.len() <= capacity);
    Ok(out.into_bytes())
}

#[cfg(test)]
#[path = "figure_pdf_tests.rs"]
mod tests;
