//! `.mcd` of the imaging mass cytometers (Hyperion): pictures of the slide, then the signal of each region, pixel by pixel, and at the end an XML text that says where everything is.
//! Each region is a sample, each pixel a spectrum with one point for each metal.

use super::broken;
use super::plain::{Channel, File, Part, Peaks, PlainReader, Points};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::sortc::SortC as _;

const FORMAT: &str = "imaging mass cytometry";
const EXTENSIONS: [&str; 1] = [".mcd"];
/// A version of the text is written after the other: the last one is the whole one.
const SCHEMA: &str = "<MCDSchema";
const SCHEMA_MAX: u64 = 64 << 20;
/// Column, row and number of the pixel, before the channels.
const PLACE: usize = 3;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "imc-mcd",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSIONS[0]) {
        // the text at the end is the only sign that every version has
        Some(_) => Fiducia::Forse,
        None => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSIONS[0]).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::HYPERION, m, |file, name| {
        let (parts, regions) = find(file, name, limits)?;
        Ok((parts, Box::new(regions) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

/// The last text of the file that describes it.
fn schema(file: &mut File, limits: &Limits) -> Result<String> {
    let sign: Vec<u8> = SCHEMA.encode_utf16().flat_map(u16::to_le_bytes).collect();
    let mut tail = 1u64 << 18;
    loop {
        let len = tail.min(file.len);
        limits.fits(len)?;
        let b = file.bytes(file.len - len, len as usize)?;
        let b = b.unwrap_or_default();
        if let Some(at) = b.windows(sign.len()).rposition(|w| w == sign) {
            let text = b[at..].chunks_exact(2);
            let text: Vec<u16> = text.map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
            return Ok(String::from_utf16_lossy(&text));
        }
        if len == file.len || tail >= SCHEMA_MAX {
            return Err(broken(FORMAT, "the text at the end of the file is missing"));
        }
        tail *= 4;
    }
}

/// The contents of every `<name>…</name>` of the text; these elements do not hold one of the same name.
fn all<'a>(text: &'a str, name: &str) -> Vec<&'a str> {
    let (from, to) = (format!("<{name}>"), format!("</{name}>"));
    let parts = text.split(from.as_str()).skip(1);
    parts
        .filter_map(|p| p.split_once(&to))
        .map(|p| p.0)
        .collect()
}

fn value(text: &str, name: &str) -> String {
    let v = all(text, name).first().copied().unwrap_or_default();
    let v = v.replace("&lt;", "<").replace("&gt;", ">");
    v.replace("&quot;", "\"").replace("&amp;", "&")
}

fn number(text: &str, name: &str) -> Option<u64> {
    value(text, name).trim().parse().ok()
}

/// The mass in the name of a channel: `Ir(191)`, or `191Ir` in the first versions.
fn mass(name: &str) -> Option<f64> {
    let digits = name.split(|c: char| !c.is_ascii_digit());
    let mass: f64 = digits.max_by_key(|d| d.len())?.parse().ok()?;
    (mass > 0.0 && mass < 1000.0).then_some(mass)
}

fn find(file: &mut File, name: &str, limits: &Limits) -> Result<(Vec<Part>, Regions)> {
    let text = schema(file, limits)?;
    let channels = all(&text, "AcquisitionChannel");
    let (mut parts, mut regions) = (Vec::new(), Vec::new());
    let list = all(&text, "Acquisition");
    let settings = |prefix: &str, block: &str, out: &mut Vec<Field>| {
        // each setting is an element with a text alone
        for e in block.split('<').filter(|e| !e.starts_with('/')) {
            let Some((key, _)) = e.split_once('>').filter(|e| !e.0.ends_with('/')) else {
                continue;
            };
            let v = value(block, key);
            let f = Field::new("mcd", &format!("{prefix}{key}"), &v);
            let private = ["Description", "Filename", "Name", "Template"];
            out.push(match private.contains(&key) {
                true => f.id(),
                false => f,
            });
        }
    };
    for block in &list {
        let id = value(block, "ID");
        let mine = |c: &&&str| value(c, "AcquisitionID") == id;
        let mut own: Vec<&str> = channels.iter().filter(mine).copied().collect();
        own.sortc_by_key(|c| number(c, "OrderNumber"));
        own.dedup_by_key(|c| number(c, "OrderNumber"));
        let from = number(block, "DataStartOffset");
        let to = number(block, "DataEndOffset").zip(from);
        let Some((to, from)) = to.filter(|(to, from)| to > from && own.len() > PLACE) else {
            // a region that was drawn and never measured
            continue;
        };
        // some versions of the maker's program write a region twice
        if regions.iter().any(|r: &Region| r.from == from) {
            continue;
        }
        if number(block, "ValueBytes") != Some(4) {
            return Err(broken(FORMAT, "a pixel that is not made of 4-byte numbers"));
        }
        let record = 4 * own.len() as u64;
        let there = to.min(file.len).saturating_sub(from) / record;
        let title = value(block, "Description");
        let label = match title.is_empty() {
            true => format!("{name} {id}"),
            false => format!("{name} {title}"),
        };
        let mut p = Part::new(label, there as usize, limits)?;
        p.declared = ((to - from) / record) as usize;
        if let Ok(hz @ 1.0..) = value(block, "AblationFrequency").trim().parse::<f64>() {
            p.times(|k| k as f64 / hz / 60.0);
        }
        p.about.maker = "Standard BioTools (Fluidigm)";
        p.about.model = "imaging mass cytometer".into();
        p.about.sample = title;
        let start = value(block, "StartTimeStamp");
        p.about.acquired = Some(start).filter(|s| s.len() >= 19);
        p.about.components = vec![
            ("source", "MS:1000059", "inductively coupled plasma"),
            ("analyzer", "MS:1000084", "time-of-flight"),
        ];
        settings("", block, &mut p.about.fields);
        for slide in all(&text, "Slide") {
            settings("Slide.", slide, &mut p.about.fields);
        }
        for c in &own[PLACE..] {
            let metal = value(c, "ChannelName");
            p.channels.push(Channel { mz: mass(&metal) });
            let key = format!("channel {metal}");
            p.about
                .fields
                .push(Field::new("mcd", &key, value(c, "ChannelLabel")));
        }
        parts.push(p);
        regions.push(Region {
            from,
            record: record as usize,
        });
    }
    if parts.is_empty() {
        return Err(broken(FORMAT, "no region was measured"));
    }
    Ok((parts, Regions(regions)))
}

struct Region {
    from: u64,
    /// Bytes of a pixel.
    record: usize,
}

struct Regions(Vec<Region>);

impl Regions {
    fn pixel_of<'a>(&self, file: &'a mut File, c: usize, k: usize) -> Result<&'a [u8]> {
        let r = &self.0[c];
        let b = file.bytes(r.from + (k * r.record) as u64, r.record)?;
        b.ok_or_else(|| broken(FORMAT, "a pixel that is not whole"))
    }
}

fn values(b: &[u8]) -> impl Iterator<Item = f32> + '_ {
    let real = |c: &[u8]| f32::from_le_bytes(c.try_into().unwrap_or_default());
    b.chunks_exact(4).map(real)
}

impl Points for Regions {
    fn points(&mut self, file: &mut File, c: usize, k: usize) -> Result<Peaks> {
        let b = self.pixel_of(file, c, k)?;
        let y = values(b).skip(PLACE).map(f64::from).collect();
        Ok((Vec::new(), y))
    }

    fn pixel(&mut self, file: &mut File, c: usize, k: usize) -> Option<(u32, u32)> {
        let mut place = values(self.pixel_of(file, c, k).ok()?);
        let one = |v: f32| (0.0..1e6).contains(&v).then_some(v as u32 + 1);
        Some((one(place.next()?)?, one(place.next()?)?))
    }
}
