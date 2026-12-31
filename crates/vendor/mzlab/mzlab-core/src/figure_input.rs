//! Shared CLI and WASM input for a frozen figure. The request is {dpi, scene}
//! with externally tagged Polyline and Label primitives. Read points directly,
//! without a JSON tree or a second copy of the coordinates.

use super::{
    pdf, pptx, Anchor, Point, Primitive, Rgb, Scene, MAX_LABEL_BYTES, MAX_POINTS, MAX_PRIMITIVES,
    MAX_TEXT_BYTES,
};
use crate::error::{Error, Result};
use crate::json::{Value, P};

pub const MAX_INPUT_BYTES: usize = 8 * 1024 * 1024;

#[derive(Debug)]
pub struct Export {
    pub bytes: Vec<u8>,
    pub dpi: u32,
    pub width: u32,
    pub height: u32,
}

fn invalid(reason: &str) -> Error {
    Error::new("err.export.invalid").with("reason", reason)
}

fn syntax() -> Error {
    invalid("invalid_scene")
}

// The index reader replaces unpaired surrogates. Refuse them instead of
// silently changing a scientific label in the SVG.
fn unicode_escape(p: &mut P<'_>) -> Result<()> {
    let unit = |i: usize| {
        let hex = p.b.get(i..i + 4).ok_or_else(syntax)?;
        if !hex.iter().all(u8::is_ascii_hexdigit) {
            return Err(syntax());
        }
        let digits = std::str::from_utf8(hex).map_err(|_| syntax())?;
        u16::from_str_radix(digits, 16).map_err(|_| syntax())
    };
    match unit(p.i + 1)? {
        0xd800..=0xdbff => {
            if p.b.get(p.i + 5..p.i + 7) != Some(br"\u")
                || !(0xdc00..=0xdfff).contains(&unit(p.i + 7)?)
            {
                return Err(syntax());
            }
            p.i += 10;
        }
        0xdc00..=0xdfff => return Err(syntax()),
        _ => p.i += 4,
    }
    Ok(())
}

// The index reader accepts extra escape sequences. Only consume a bounded,
// strictly escaped JSON string here, including when reading an object key.
fn string(p: &mut P<'_>, max: usize) -> Result<String> {
    p.ws();
    let start = p.i;
    p.eat(b'"')?;
    while let Some(&b) = p.b.get(p.i) {
        if p.i - start > 6 * max + 1 {
            return Err(invalid("text_limit"));
        }
        p.i += 1;
        match b {
            b'"' => {
                p.i = start;
                let s = p.string()?;
                return if s.len() <= max {
                    Ok(s)
                } else {
                    Err(invalid("text_limit"))
                };
            }
            b'\\' => {
                match p.b.get(p.i) {
                    Some(b'"' | b'\\' | b'/' | b'n' | b'r' | b't' | b'b' | b'f') => {}
                    Some(b'u') => unicode_escape(p)?,
                    _ => return Err(syntax()),
                }
                p.i += 1;
            }
            0..=31 => return Err(syntax()),
            _ => {}
        }
    }
    Err(syntax())
}

// Read exactly the named fields, once each, in any order. Unknown fields
// (including filenames or unsupported rendering options) cannot pass silently.
fn fields(
    p: &mut P<'_>,
    names: &[&str],
    required: usize,
    mut read: impl FnMut(&mut P<'_>, usize) -> Result<()>,
) -> Result<()> {
    p.eat(b'{')?;
    let mut seen = 0u8;
    for n in 0..names.len() {
        p.ws();
        if n >= required && p.b.get(p.i) == Some(&b'}') {
            break;
        }
        if n != 0 {
            p.eat(b',')?;
        }
        let key = string(p, 16)?;
        let i = names
            .iter()
            .position(|&name| name == key)
            .ok_or_else(syntax)?;
        if seen & (1 << i) != 0 {
            return Err(syntax());
        }
        seen |= 1 << i;
        p.eat(b':')?;
        read(p, i)?;
    }
    let mask = (1u8 << required) - 1;
    if seen & mask != mask {
        return Err(syntax());
    }
    p.eat(b'}')
}

fn number(p: &mut P<'_>) -> Result<f64> {
    p.ws();
    let start = p.i;
    let v = p
        .number()?
        .f64()
        .filter(|n| n.is_finite())
        .ok_or_else(syntax)?;
    let raw = &p.b[start..p.i];
    let digits = raw.strip_prefix(b"-").unwrap_or(raw);
    if !matches!(digits.first(), Some(b'0'..=b'9'))
        || matches!(digits, [b'0', b'0'..=b'9', ..])
        || digits
            .iter()
            .position(|&b| b == b'.')
            .is_some_and(|i| !digits.get(i + 1).is_some_and(u8::is_ascii_digit))
    {
        return Err(syntax());
    }
    Ok(v)
}

fn integer(p: &mut P<'_>) -> Result<u32> {
    p.ws();
    let start = p.i;
    let n = number(p)?;
    if !p.b[start..p.i].iter().all(u8::is_ascii_digit) || n > f64::from(u32::MAX) {
        return Err(syntax());
    }
    Ok(n as u32)
}

fn point(p: &mut P<'_>) -> Result<Point> {
    p.eat(b'[')?;
    let x = number(p)?;
    p.eat(b',')?;
    let y = number(p)?;
    p.eat(b']')?;
    Ok((x, y))
}

fn rgb(p: &mut P<'_>) -> Result<Rgb> {
    p.eat(b'[')?;
    let mut color = [0; 3];
    for (i, c) in color.iter_mut().enumerate() {
        if i != 0 {
            p.eat(b',')?;
        }
        *c = u8::try_from(integer(p)?).map_err(|_| syntax())?;
    }
    p.eat(b']')?;
    Ok(color)
}

fn array<T>(
    p: &mut P<'_>,
    max: usize,
    mut item: impl FnMut(&mut P<'_>) -> Result<T>,
) -> Result<Vec<T>> {
    p.eat(b'[')?;
    let mut values = Vec::new();
    loop {
        p.ws();
        if p.b.get(p.i) == Some(&b']') {
            p.i += 1;
            return Ok(values);
        }
        if values.len() == max {
            return Err(invalid("scene_limit"));
        }
        if !values.is_empty() {
            p.eat(b',')?;
        }
        values.try_reserve(1).map_err(|_| Error::memory_budget())?;
        values.push(item(p)?);
    }
}

enum Owned {
    Line(Vec<Point>, f64, Rgb),
    Label(Point, String, f64, Rgb, Anchor),
}

impl Owned {
    fn borrow(&self) -> Primitive<'_> {
        match self {
            Self::Line(points, width, color) => Primitive::Polyline {
                points,
                width: *width,
                color: *color,
            },
            Self::Label(at, text, size, color, anchor) => Primitive::Label {
                at: *at,
                anchor: *anchor,
                text,
                size: *size,
                color: *color,
            },
        }
    }
}

fn primitive(p: &mut P<'_>, remaining: &mut usize, text_left: &mut usize) -> Result<Owned> {
    p.eat(b'{')?;
    let tag = string(p, 16)?;
    p.eat(b':')?;
    let mut color = [0; 3];
    let mut size = 0.;
    let item = match tag.as_str() {
        "Polyline" => {
            let mut points = Vec::new();
            fields(p, &["points", "width", "color"], 3, |p, i| {
                match i {
                    0 => points = array(p, *remaining, point)?,
                    1 => size = number(p)?,
                    _ => color = rgb(p)?,
                }
                Ok(())
            })?;
            *remaining -= points.len();
            Owned::Line(points, size, color)
        }
        "Label" => {
            let mut at = (0., 0.);
            let mut text = String::new();
            let mut anchor = Anchor::Start;
            fields(p, &["at", "text", "size", "color", "anchor"], 4, |p, i| {
                match i {
                    0 => at = point(p)?,
                    1 => text = string(p, MAX_LABEL_BYTES.min(*text_left))?,
                    2 => size = number(p)?,
                    4 => {
                        anchor = match string(p, 6)?.as_str() {
                            "start" => Anchor::Start,
                            "middle" => Anchor::Middle,
                            "end" => Anchor::End,
                            _ => return Err(syntax()),
                        }
                    }
                    _ => color = rgb(p)?,
                }
                Ok(())
            })?;
            *text_left -= text.len();
            Owned::Label(at, text, size, color, anchor)
        }
        _ => return Err(syntax()),
    };
    p.eat(b'}')?;
    Ok(item)
}

#[derive(Default)]
struct Request {
    width: u32,
    height: u32,
    dpi: u32,
    background: Option<Rgb>,
    items: Vec<Owned>,
}

fn read(input: &str) -> Result<Request> {
    let mut p = P {
        b: input.as_bytes(),
        i: 0,
        scratch: Vec::new(),
    };
    let mut request = Request::default();
    let (mut points, mut text) = (MAX_POINTS, MAX_TEXT_BYTES);
    fields(&mut p, &["dpi", "scene"], 2, |p, i| {
        if i == 0 {
            request.dpi = integer(p)?;
            return Ok(());
        }
        fields(
            p,
            &["width", "height", "background", "primitives"],
            4,
            |p, k| {
                match k {
                    0 => request.width = integer(p)?,
                    1 => request.height = integer(p)?,
                    2 => {
                        p.ws();
                        if p.b.get(p.i) == Some(&b'n') {
                            p.lit(b"null", Value::Null)?;
                        } else {
                            request.background = Some(rgb(p)?);
                        }
                    }
                    _ => {
                        request.items =
                            array(p, MAX_PRIMITIVES, |p| primitive(p, &mut points, &mut text))?
                    }
                }
                Ok(())
            },
        )
    })?;
    p.ws();
    if p.i != p.b.len() {
        return Err(syntax());
    }
    Ok(request)
}

/// Validate the transport limits first. The encoder validates scientific
/// geometry and physical size before reserving any output.
fn encode(input: &str, render: fn(&Scene<'_>, u32) -> Result<Vec<u8>>) -> Result<Export> {
    if input.len() > MAX_INPUT_BYTES {
        return Err(invalid("input_limit"));
    }
    let Request {
        width,
        height,
        dpi,
        background,
        items,
    } = read(input).map_err(|e| {
        if e.key == "error.badIndex" {
            syntax()
        } else {
            e
        }
    })?;
    let primitives: Vec<_> = items.iter().map(Owned::borrow).collect();
    let scene = Scene {
        width,
        height,
        background,
        primitives: &primitives,
    };
    let bytes = render(&scene, dpi)?;
    Ok(Export {
        width,
        height,
        dpi,
        bytes,
    })
}

pub fn encode_pdf(input: &str) -> Result<Export> {
    encode(input, |scene, dpi| {
        pdf::encode(scene, dpi).map_err(|e| match e {
            pdf::PdfError::UnsupportedText => invalid("unsupported_text"),
            pdf::PdfError::PageSize => invalid("page_size"),
            pdf::PdfError::Scene(_) => syntax(),
            pdf::PdfError::Limit => Error::memory_budget(),
        })
    })
}

// The size of the SVG and of the slide does not depend on the DPI: it is only checked, for the summary.
fn unscaled(dpi: u32, file: std::result::Result<Vec<u8>, super::SceneError>) -> Result<Vec<u8>> {
    if !(1..=u32::from(u16::MAX)).contains(&dpi) {
        return Err(invalid("page_size"));
    }
    file.map_err(|e| match e {
        super::SceneError::Limit => Error::memory_budget(),
        _ => syntax(),
    })
}

/// Keep canvas pixels in the SVG. DPI is validated summary metadata only.
pub fn encode_svg(input: &str) -> Result<Export> {
    encode(input, |scene, dpi| {
        unscaled(
            dpi,
            crate::figure_svg::encode(scene).map(String::into_bytes),
        )
    })
}

/// One PowerPoint slide of shapes that can be edited. The plot fills the slide: DPI is validated summary metadata only.
pub fn encode_pptx(input: &str) -> Result<Export> {
    encode(input, |scene, dpi| unscaled(dpi, pptx::encode(scene)))
}
