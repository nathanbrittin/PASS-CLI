//! What the section `channels` of an injection says: each channel with its technique, and the columns of its streams, so no layout is fixed here.

use super::package::{id, DEPTH, ELEMENTS};
use crate::markup::xml::{Document, Node};

/// A number of a row: its place in the row and how it is stored.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Column {
    at: usize,
    kind: Kind,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    F64,
    F32,
    I64,
    I32,
    U32,
    I16,
    U16,
    U8,
}

impl Kind {
    fn of(name: &str) -> Option<Kind> {
        Some(match name {
            "double" => Kind::F64,
            "float" => Kind::F32,
            "long" => Kind::I64,
            "int" => Kind::I32,
            "uint" => Kind::U32,
            "short" => Kind::I16,
            "ushort" => Kind::U16,
            "byte" | "boolean" | "bool" => Kind::U8,
            _ => return None,
        })
    }

    fn size(self) -> usize {
        match self {
            Kind::F64 | Kind::I64 => 8,
            Kind::F32 | Kind::I32 | Kind::U32 => 4,
            Kind::I16 | Kind::U16 => 2,
            Kind::U8 => 1,
        }
    }
}

fn bytes<const N: usize>(row: &[u8], at: usize) -> [u8; N] {
    let v = at.checked_add(N).and_then(|end| row.get(at..end));
    v.and_then(|v| v.try_into().ok()).unwrap_or([0; N])
}

impl Column {
    pub(super) fn of(self, row: &[u8]) -> f64 {
        let at = self.at;
        match self.kind {
            Kind::F64 => f64::from_le_bytes(bytes(row, at)),
            Kind::F32 => f64::from(f32::from_le_bytes(bytes(row, at))),
            Kind::I64 => i64::from_le_bytes(bytes(row, at)) as f64,
            Kind::I32 => f64::from(i32::from_le_bytes(bytes(row, at))),
            Kind::U32 => f64::from(u32::from_le_bytes(bytes(row, at))),
            Kind::I16 => f64::from(i16::from_le_bytes(bytes(row, at))),
            Kind::U16 => f64::from(u16::from_le_bytes(bytes(row, at))),
            Kind::U8 => f64::from(bytes::<1>(row, at)[0]),
        }
    }
}

/// The rows of a stream: where it lies, how wide a row is, and its columns by name (the label of a count).
#[derive(Debug, Default)]
pub(super) struct Rows {
    pub(super) stream: String,
    pub(super) width: usize,
    columns: Vec<(String, Column)>,
}

impl Rows {
    /// The columns of `node` and of the streams inside it that lie in the same place: their values follow in the same row. A column with a calculation is
    /// not stored. `None` when a column is of a kind not known, so the width of the row is not known.
    fn read(node: Node) -> Option<Rows> {
        let stream = id(&node.get("location"));
        let mut r = Rows {
            stream,
            ..Rows::default()
        };
        r.add(node)?;
        for inner in node.all("stream") {
            if id(&inner.get("location")) == r.stream {
                r.add(inner)?;
            }
        }
        (r.width > 0).then_some(r)
    }

    fn add(&mut self, node: Node) -> Option<()> {
        for v in node.children().filter(|v| !v.is("stream")) {
            let kind = v.get("dataType");
            if kind.is_empty() || v.first("calculation").is_some() {
                continue;
            }
            let kind = Kind::of(&kind)?;
            let name = if v.is("countVector") {
                v.get("label")
            } else {
                v.name()
            };
            let column = Column {
                at: self.width,
                kind,
            };
            self.columns.push((name, column));
            self.width += kind.size();
        }
        Some(())
    }

    pub(super) fn column(&self, name: &str) -> Option<Column> {
        self.columns.iter().find(|c| c.0 == name).map(|c| c.1)
    }
}

/// The three packed blocks of a scan and where each kind lies.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Block {
    pub(super) size: Column,
    pub(super) stream: String,
}

/// A channel of spectra.
#[derive(Debug)]
pub(super) struct Function {
    pub(super) name: String,
    pub(super) number: u32,
    pub(super) rows: Rows,
    /// Positions, intensities, flags, in the order in which a scan has them.
    pub(super) blocks: [Block; 3],
    pub(super) polarity: i8,
    pub(super) range: Option<(f64, f64)>,
    /// `LOW` or `HIGH` in an MSe run.
    pub(super) energy: String,
    pub(super) resolution: Option<f64>,
    pub(super) analyser: String,
    pub(super) source: String,
    /// The m/z of the reference ions: this channel is the lock mass.
    pub(super) references: Vec<f64>,
    pub(super) masses: Vec<f64>,
    pub(super) positions: Vec<f64>,
    pub(super) errors: Vec<f64>,
}

/// A trace of a detector or of a device.
#[derive(Debug)]
pub(super) struct Trace {
    pub(super) name: String,
    pub(super) rows: Rows,
    pub(super) time: Time,
    pub(super) value: Column,
    /// The vector of the values, as the file calls it (`pressureVector`), and its unit when it says one.
    pub(super) kind: String,
    pub(super) unit: String,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Time {
    /// Start and step, minutes.
    Steps(f64, f64),
    Stored(Column),
}

#[derive(Debug, Default)]
pub(super) struct Channels {
    pub(super) functions: Vec<Function>,
    pub(super) traces: Vec<Trace>,
    /// The table of the lock masses UNIFI measured.
    pub(super) locks: Option<Rows>,
    /// Channels acquired and not read: the name and the kind.
    pub(super) unread: Vec<(String, String)>,
}

/// The channels computed by UNIFI follow the acquired ones. The table of the lock mass is the first of them, and the peak lists come after it.
pub(super) const RESULTS: &[u8] = b"GENERIC_3D_SPARSE";
pub(super) const DERIVED: &[u8] = b"derived=\"true\"";
const LOCK_TABLE: &str = "referenceMassVector";

pub(super) fn read(xml: Vec<u8>) -> Channels {
    let doc = Document::read(xml, ELEMENTS, DEPTH);
    let mut out = Channels::default();
    let Some(root) = doc.root() else {
        return out;
    };
    for c in root.all("channel") {
        if c.get("derived") == "true" {
            let table = c.first("stream").and_then(Rows::read);
            if let Some(t) = table.filter(|t| t.column(LOCK_TABLE).is_some()) {
                out.locks.get_or_insert(t);
            }
            continue;
        }
        let kind = c.get("dataDescription");
        // the TIC and the base peak of a function, drawn from its own rows
        if !c.get("parentChannelId").is_empty() && kind == "MS_CHROMATOGRAM" {
            continue;
        }
        let name = value(c, "channelName");
        if let Some(f) = function(c, &name) {
            out.functions.push(f);
        } else if let Some(t) = trace(c, &name) {
            out.traces.push(t);
        } else {
            out.unread.push((name, kind));
        }
    }
    out
}

/// The text of the first element called `name` below `n`; the names of the settings do not repeat in a channel.
fn value(n: Node, name: &str) -> String {
    n.below(name).next().map_or_else(String::new, Node::text)
}

fn number(n: Node, name: &str) -> Option<f64> {
    let v = n.below(name).next()?.number()?;
    v.is_finite().then_some(v)
}

fn list(n: Node, name: &str) -> Vec<f64> {
    let text = value(n, name);
    let all: Option<Vec<f64>> = text.split(',').map(|x| x.trim().parse().ok()).collect();
    all.unwrap_or_default()
}

fn function(c: Node, name: &str) -> Option<Function> {
    let stats = c.first("stream")?;
    let rows = Rows::read(stats)?;
    // one packed block for each scan; a block with more (the scans of the ion mobility) is of another layout
    let one = |label: &str| {
        let count = stats.all("countVector").find(|v| v.get("label") == label)?;
        (value(count, "coefficients") == "1").then_some(())
    };
    one("scansInBlockStream")?;
    let block = |label: &str, own: &str| {
        let holds = |s: &Node| s.get("name") == label && s.first(own).is_some();
        let packed = ["", "2"].contains(&stats.get("compression").as_str());
        Some(Block {
            size: rows.column(label).filter(|_| packed)?,
            stream: id(&stats.all("stream").find(holds)?.get("location")),
        })
    };
    let blocks = [
        block("compressedIndexBlock", "massIndexBytes")?,
        block("compressedIntensityBlock", "intensityBytes")?,
        block("compressedErrorBlock", "errorBytes")?,
    ];
    rows.column("rtVector")?;
    rows.column("scanSizeVector")?;
    let number_of = |s: &str| s.split_once(':').and_then(|(n, _)| n.trim().parse().ok());
    let range = number(c, "acquisitionLowMass").zip(number(c, "acquisitionHighMass"));
    Some(Function {
        name: name.to_string(),
        number: value(c, "channelNumber")
            .parse()
            .ok()
            .or_else(|| number_of(name))
            .unwrap_or(0),
        rows,
        blocks,
        polarity: match value(c, "ionisationMode").as_str() {
            "+" => 1,
            "-" => -1,
            _ => 0,
        },
        range: range.filter(|(a, b)| a < b),
        energy: value(c, "mseLevel"),
        resolution: number(c, "nominalResolution"),
        analyser: value(c, "massAnalyser"),
        source: value(c, "ionisationType"),
        references: c
            .below("referenceMass")
            .filter_map(|r| r.first("mz")?.number())
            .filter(|m| m.is_finite() && *m > 0.0)
            .collect(),
        masses: list(c, "referenceMOverZs"),
        positions: list(c, "observedPositions"),
        errors: list(c, "observedPositionErrors"),
    })
}

fn trace(c: Node, name: &str) -> Option<Trace> {
    let stream = c.first("stream")?;
    let rows = Rows::read(stream)?;
    let rt = stream.first("rtVector")?;
    let time = match rows.column("rtVector") {
        Some(t) => Time::Stored(t),
        None => {
            let text = value(rt, "coefficients");
            let mut v = text.split_whitespace().map(|x| x.parse::<f64>().ok());
            let (start, step) = (v.next()??, v.next()??);
            // a straight line that goes on
            if v.next().is_some() || !(step > 0.0 && start.is_finite()) {
                return None;
            }
            Time::Steps(start, step)
        }
    };
    let mut values = stream
        .children()
        .filter(|v| v.get("coordinate") == "DefaultY" && !v.is("rtVector"));
    // one value for each time: a spectrum at each time is another kind of channel
    let (v, None) = (values.next()?, values.next()) else {
        return None;
    };
    if stream.first("stream").is_some() {
        return None;
    }
    Some(Trace {
        name: name.to_string(),
        value: rows.column(&v.name())?,
        rows,
        time,
        kind: v.name(),
        unit: v.get("unit"),
    })
}
