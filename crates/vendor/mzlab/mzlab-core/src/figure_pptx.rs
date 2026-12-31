//! A PowerPoint file (.pptx) with one 16:9 slide that holds the frozen plot as drawing shapes: lines are freeforms and labels are
//! text boxes, so colour, width, font and words can be changed on the slide. No picture and no data from outside the scene.
//! The plot is scaled to fill the slide inside a margin, whatever its size on screen. The bytes are the same at every export.

use super::{Anchor, Point, Primitive, Rgb, Scene, SceneError};
use std::fmt::{self, Write};

/// Upper bound of the file under the scene limits.
pub const MAX_BYTES: usize = 24 * 1024 * 1024;

// Slide units are EMU: 914400 to the inch, 12700 to the point.
const SLIDE: (i64, i64) = (12_192_000, 6_858_000);
const MARGIN: i64 = 457_200;
const POINT: f64 = 12_700.0;
// Arial, the font of the theme, as fractions of the font size.
const ASCENT: f64 = 0.905;
const LINE: f64 = 1.15;

const HEAD: &str = "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n";
const NS: &str = "xmlns:a=\"http://schemas.openxmlformats.org/drawingml/2006/main\" xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\" xmlns:p=\"http://schemas.openxmlformats.org/presentationml/2006/main\"";
const PART: &str = "application/vnd.openxmlformats-officedocument.presentationml.";
const REL: &str = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/";
const TREE: &str = "<p:nvGrpSpPr><p:cNvPr id=\"1\" name=\"\"/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x=\"0\" y=\"0\"/><a:ext cx=\"0\" cy=\"0\"/><a:chOff x=\"0\" y=\"0\"/><a:chExt cx=\"0\" cy=\"0\"/></a:xfrm></p:grpSpPr>";

// One copy each, out of line: a `concat` or a `format!` at every use takes some kB more in the module of the site.
#[inline(never)]
fn add(o: &mut String, pieces: &[&str]) {
    for p in pieces {
        o.push_str(p);
    }
}

/// An XML part with its declaration.
#[inline(never)]
fn join(pieces: &[&str]) -> String {
    let mut o = String::from(HEAD);
    add(&mut o, pieces);
    o
}

/// The parts of the theme that must be there: twelve colours, two fonts and three styles each of fill, line and effect.
fn theme() -> String {
    let mut o = join(&["<a:theme xmlns:a=\"http://schemas.openxmlformats.org/drawingml/2006/main\" name=\"mzLab\"><a:themeElements><a:clrScheme name=\"mzLab\">"]);
    for (name, rgb) in [
        ("dk1", "000000"),
        ("lt1", "FFFFFF"),
        ("dk2", "44546A"),
        ("lt2", "E7E6E6"),
        ("accent1", "0072B2"),
        ("accent2", "D55E00"),
        ("accent3", "009E73"),
        ("accent4", "CC79A7"),
        ("accent5", "56B4E9"),
        ("accent6", "E69F00"),
        ("hlink", "0563C1"),
        ("folHlink", "954F72"),
    ] {
        add(
            &mut o,
            &[
                "<a:",
                name,
                "><a:srgbClr val=\"",
                rgb,
                "\"/></a:",
                name,
                ">",
            ],
        );
    }
    o += "</a:clrScheme><a:fontScheme name=\"mzLab\">";
    for kind in ["majorFont", "minorFont"] {
        add(
            &mut o,
            &[
                "<a:",
                kind,
                "><a:latin typeface=\"Arial\"/><a:ea typeface=\"\"/><a:cs typeface=\"\"/></a:",
                kind,
                ">",
            ],
        );
    }
    o += "</a:fontScheme><a:fmtScheme name=\"mzLab\">";
    let fill = "<a:solidFill><a:schemeClr val=\"phClr\"/></a:solidFill>";
    let line = ["<a:ln w=\"9525\">", fill, "</a:ln>"].concat();
    for (list, item) in [
        ("fillStyleLst", fill),
        ("lnStyleLst", line.as_str()),
        (
            "effectStyleLst",
            "<a:effectStyle><a:effectLst/></a:effectStyle>",
        ),
        ("bgFillStyleLst", fill),
    ] {
        add(
            &mut o,
            &["<a:", list, ">", &item.repeat(3), "</a:", list, ">"],
        );
    }
    o + "</a:fmtScheme></a:themeElements></a:theme>"
}

/// The relationships of one part: (type, target) in the order of their ids.
fn rels(list: &[(&str, &str)]) -> String {
    let mut o = join(&[
        "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">",
    ]);
    for (i, (kind, target)) in list.iter().enumerate() {
        // the core properties are the one relationship of the package namespace
        let base = match *kind {
            "metadata/core-properties" => {
                "http://schemas.openxmlformats.org/package/2006/relationships/"
            }
            _ => REL,
        };
        let id = (i + 1).to_string();
        add(
            &mut o,
            &[
                "<Relationship Id=\"rId",
                &id,
                "\" Type=\"",
                base,
                kind,
                "\" Target=\"",
                target,
                "\"/>",
            ],
        );
    }
    o + "</Relationships>"
}

fn content_types() -> String {
    let mut o = join(&["<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\"><Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/><Default Extension=\"xml\" ContentType=\"application/xml\"/>"]);
    for (part, base, kind) in [
        ("ppt/presentation", PART, "presentation.main+xml"),
        ("ppt/slideMasters/slideMaster1", PART, "slideMaster+xml"),
        ("ppt/slideLayouts/slideLayout1", PART, "slideLayout+xml"),
        ("ppt/slides/slide1", PART, "slide+xml"),
        (
            "ppt/theme/theme1",
            "application/vnd.openxmlformats-officedocument.",
            "theme+xml",
        ),
        (
            "docProps/core",
            "application/vnd.openxmlformats-package.",
            "core-properties+xml",
        ),
        (
            "docProps/app",
            "application/vnd.openxmlformats-officedocument.",
            "extended-properties+xml",
        ),
    ] {
        add(
            &mut o,
            &[
                "<Override PartName=\"/",
                part,
                ".xml\" ContentType=\"",
                base,
                kind,
                "\"/>",
            ],
        );
    }
    o + "</Types>"
}

struct Color(Rgb);

impl fmt::Display for Color {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [r, g, b] = self.0;
        write!(
            f,
            "<a:solidFill><a:srgbClr val=\"{r:02X}{g:02X}{b:02X}\"/></a:solidFill>"
        )
    }
}

fn escape(out: &mut String, text: &str) {
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            _ => out.push(c),
        }
    }
}

/// Scene pixels to slide units: one scale for both axes, the plot in the middle of the slide.
struct Fit {
    scale: f64,
    left: i64,
    top: i64,
    width: i64,
    height: i64,
}

impl Fit {
    fn new(scene: &Scene<'_>) -> Fit {
        let (w, h) = (f64::from(scene.width), f64::from(scene.height));
        let room = |side: i64| (side - 2 * MARGIN) as f64;
        let scale = (room(SLIDE.0) / w).min(room(SLIDE.1) / h);
        let (width, height) = ((w * scale).round() as i64, (h * scale).round() as i64);
        Fit {
            scale,
            left: (SLIDE.0 - width) / 2,
            top: (SLIDE.1 - height) / 2,
            width,
            height,
        }
    }

    fn at(&self, (x, y): Point) -> (i64, i64) {
        (
            self.left + (x * self.scale).round() as i64,
            self.top + (y * self.scale).round() as i64,
        )
    }
}

/// One freeform of open paths with the same pen. Each path keeps its own start, so gaps stay gaps.
fn lines(
    o: &mut String,
    fit: &Fit,
    id: usize,
    paths: &[&[Point]],
    width: f64,
    color: Rgb,
) -> fmt::Result {
    let (mut x0, mut y0, mut x1, mut y1) = (i64::MAX, i64::MAX, i64::MIN, i64::MIN);
    for &p in paths.iter().copied().flatten() {
        let (x, y) = fit.at(p);
        (x0, y0, x1, y1) = (x0.min(x), y0.min(y), x1.max(x), y1.max(y));
    }
    let (w, h) = (x1 - x0, y1 - y0);
    write!(
        o,
        "<p:sp><p:nvSpPr><p:cNvPr id=\"{id}\" name=\"Line {id}\"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr><a:xfrm><a:off x=\"{x0}\" y=\"{y0}\"/><a:ext cx=\"{w}\" cy=\"{h}\"/></a:xfrm><a:custGeom><a:avLst/><a:gdLst/><a:ahLst/><a:cxnLst/><a:rect l=\"0\" t=\"0\" r=\"r\" b=\"b\"/><a:pathLst><a:path w=\"{w}\" h=\"{h}\" fill=\"none\">"
    )?;
    for path in paths {
        for (i, &p) in path.iter().enumerate() {
            let (x, y) = fit.at(p);
            let tag = if i == 0 { "moveTo" } else { "lnTo" };
            write!(
                o,
                "<a:{tag}><a:pt x=\"{}\" y=\"{}\"/></a:{tag}>",
                x - x0,
                y - y0
            )?;
        }
    }
    // 20116800 is the widest line of the format
    let pen = ((width * fit.scale).round() as i64).clamp(1, 20_116_800);
    write!(
        o,
        "</a:path></a:pathLst></a:custGeom><a:noFill/><a:ln w=\"{pen}\" cap=\"flat\">{}<a:round/></a:ln></p:spPr></p:sp>",
        Color(color)
    )
}

/// A text box as high as its line, with no inner margins, so the baseline falls where the plot has it. The box does not wrap:
/// its width is an estimate, and the alignment keeps the text on its reference point whatever the real width is.
fn label(
    o: &mut String,
    fit: &Fit,
    id: usize,
    item: (Point, Anchor, &str, f64, Rgb),
) -> fmt::Result {
    let (at, anchor, text, size, color) = item;
    let size = size * fit.scale;
    let hundredths = ((size / POINT * 100.0).round() as i64).clamp(100, 400_000);
    let (x, y) = fit.at(at);
    let w = (text.chars().count() as f64 * 0.6 * size).round() as i64;
    let (x, align) = match anchor {
        Anchor::Start => (x, "l"),
        Anchor::Middle => (x - w / 2, "ctr"),
        Anchor::End => (x - w, "r"),
    };
    write!(
        o,
        "<p:sp><p:nvSpPr><p:cNvPr id=\"{id}\" name=\"Text {id}\"/><p:cNvSpPr txBox=\"1\"/><p:nvPr/></p:nvSpPr><p:spPr><a:xfrm><a:off x=\"{x}\" y=\"{}\"/><a:ext cx=\"{w}\" cy=\"{}\"/></a:xfrm><a:prstGeom prst=\"rect\"><a:avLst/></a:prstGeom><a:noFill/></p:spPr><p:txBody><a:bodyPr wrap=\"none\" lIns=\"0\" tIns=\"0\" rIns=\"0\" bIns=\"0\" anchor=\"t\"><a:spAutoFit/></a:bodyPr><a:lstStyle/><a:p><a:pPr algn=\"{align}\"/><a:r><a:rPr lang=\"en-US\" sz=\"{hundredths}\" noProof=\"1\">{}</a:rPr><a:t>",
        y - (ASCENT * size).round() as i64,
        (LINE * size).round() as i64,
        Color(color)
    )?;
    escape(o, text);
    o.push_str("</a:t></a:r></a:p></p:txBody></p:sp>");
    Ok(())
}

fn slide(o: &mut String, scene: &Scene<'_>) -> fmt::Result {
    let fit = Fit::new(scene);
    let frame = |tag: [&str; 2]| {
        format!(
            "<a:{} x=\"{}\" y=\"{}\"/><a:{} cx=\"{}\" cy=\"{}\"/>",
            tag[0], fit.left, fit.top, tag[1], fit.width, fit.height
        )
    };
    let own = frame(["off", "ext"]);
    write!(
        o,
        "{HEAD}<p:sld {NS}><p:cSld><p:spTree>{TREE}<p:grpSp><p:nvGrpSpPr><p:cNvPr id=\"2\" name=\"Plot\"/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm>{own}{}</a:xfrm></p:grpSpPr>",
        frame(["chOff", "chExt"])
    )?;
    let mut id = 3;
    if let Some(color) = scene.background {
        write!(o, "<p:sp><p:nvSpPr><p:cNvPr id=\"{id}\" name=\"Background\"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr><a:xfrm>{own}</a:xfrm><a:prstGeom prst=\"rect\"><a:avLst/></a:prstGeom>{}<a:ln><a:noFill/></a:ln></p:spPr></p:sp>", Color(color))?;
        id += 1;
    }
    let mut rest = scene.primitives;
    while let Some(first) = rest.first() {
        let mut used = 1;
        match *first {
            Primitive::Polyline {
                points,
                width,
                color,
            } => {
                // The sticks of a spectrum and the ticks of an axis are single segments with one pen: one shape, recoloured in one click.
                let mut paths = vec![points];
                while let (
                    2,
                    Some(Primitive::Polyline {
                        points: p,
                        width: w,
                        color: c,
                    }),
                ) = (points.len(), rest.get(used))
                {
                    if p.len() != 2 || *w != width || *c != color {
                        break;
                    }
                    paths.push(p);
                    used += 1;
                }
                lines(o, &fit, id, &paths, width, color)?;
            }
            Primitive::Label {
                at,
                anchor,
                text,
                size,
                color,
            } => label(o, &fit, id, (at, anchor, text, size, color))?,
        }
        id += 1;
        rest = &rest[used..];
    }
    o.push_str(
        "</p:grpSp></p:spTree></p:cSld><p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>",
    );
    Ok(())
}

/// Validate, then build the slide and pack it with the fixed parts. A point takes at most 60 bytes, a shape 900 and a label byte 5.
pub fn encode(scene: &Scene<'_>) -> Result<Vec<u8>, SceneError> {
    let totals = scene.validate()?;
    let room = 4096 + 900 * scene.primitives.len() + 60 * totals.points + 5 * totals.text_bytes;
    if room > MAX_BYTES {
        return Err(SceneError::Limit);
    }
    let mut page = String::new();
    page.try_reserve(room).map_err(|_| SceneError::Limit)?;
    slide(&mut page, scene).map_err(|_| SceneError::Limit)?;
    debug_assert!(page.len() <= room);
    let (w, h) = (SLIDE.0.to_string(), SLIDE.1.to_string());
    let presentation = join(&["<p:presentation ", NS, "><p:sldMasterIdLst><p:sldMasterId id=\"2147483648\" r:id=\"rId1\"/></p:sldMasterIdLst><p:sldIdLst><p:sldId id=\"256\" r:id=\"rId2\"/></p:sldIdLst><p:sldSz cx=\"", &w, "\" cy=\"", &h, "\"/><p:notesSz cx=\"", &h, "\" cy=\"", &w, "\"/></p:presentation>"]);
    let master = join(&["<p:sldMaster ", NS, "><p:cSld><p:bg><p:bgPr><a:solidFill><a:schemeClr val=\"bg1\"/></a:solidFill><a:effectLst/></p:bgPr></p:bg><p:spTree>", TREE, "</p:spTree></p:cSld><p:clrMap bg1=\"lt1\" tx1=\"dk1\" bg2=\"lt2\" tx2=\"dk2\" accent1=\"accent1\" accent2=\"accent2\" accent3=\"accent3\" accent4=\"accent4\" accent5=\"accent5\" accent6=\"accent6\" hlink=\"hlink\" folHlink=\"folHlink\"/><p:sldLayoutIdLst><p:sldLayoutId id=\"2147483649\" r:id=\"rId1\"/></p:sldLayoutIdLst></p:sldMaster>"]);
    let layout = join(&[
        "<p:sldLayout ",
        NS,
        " type=\"blank\" preserve=\"1\"><p:cSld name=\"Blank\"><p:spTree>",
        TREE,
        "</p:spTree></p:cSld><p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sldLayout>",
    ]);
    let core = join(&["<cp:coreProperties xmlns:cp=\"http://schemas.openxmlformats.org/package/2006/metadata/core-properties\" xmlns:dc=\"http://purl.org/dc/elements/1.1/\"><dc:creator>mzLab</dc:creator><dc:description>", &crate::cite::text(), "</dc:description></cp:coreProperties>"]);
    let app = join(&["<Properties xmlns=\"http://schemas.openxmlformats.org/officeDocument/2006/extended-properties\"><Application>mzLab</Application></Properties>"]);
    let (master_rel, layout_rel) = (
        ("slideMaster", "../slideMasters/slideMaster1.xml"),
        ("slideLayout", "../slideLayouts/slideLayout1.xml"),
    );
    let parts = [
        ("[Content_Types].xml", content_types()),
        (
            "_rels/.rels",
            rels(&[
                ("officeDocument", "ppt/presentation.xml"),
                ("metadata/core-properties", "docProps/core.xml"),
                ("extended-properties", "docProps/app.xml"),
            ]),
        ),
        ("docProps/core.xml", core),
        ("docProps/app.xml", app),
        ("ppt/presentation.xml", presentation),
        (
            "ppt/_rels/presentation.xml.rels",
            rels(&[
                ("slideMaster", "slideMasters/slideMaster1.xml"),
                ("slide", "slides/slide1.xml"),
                ("theme", "theme/theme1.xml"),
            ]),
        ),
        ("ppt/slideMasters/slideMaster1.xml", master),
        (
            "ppt/slideMasters/_rels/slideMaster1.xml.rels",
            rels(&[layout_rel, ("theme", "../theme/theme1.xml")]),
        ),
        ("ppt/slideLayouts/slideLayout1.xml", layout),
        (
            "ppt/slideLayouts/_rels/slideLayout1.xml.rels",
            rels(&[master_rel]),
        ),
        ("ppt/theme/theme1.xml", theme()),
        ("ppt/slides/slide1.xml", page),
        ("ppt/slides/_rels/slide1.xml.rels", rels(&[layout_rel])),
    ];
    let files: Vec<(&str, &[u8])> = parts.iter().map(|(n, x)| (*n, x.as_bytes())).collect();
    crate::zip::zip_stored(&files).map_err(|_| SceneError::Limit)
}

#[cfg(test)]
#[path = "figure_pptx_tests.rs"]
mod tests;
