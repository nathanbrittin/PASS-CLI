//! `.arw`, the text Empower and Millennium (Waters) export: a trace (time, value) or the matrix of a diode array (a row per time, a column per wavelength),
//! after lines that name the sample and the channel, when the user asked for them (docs/agenti/traces.md). Written from the files themselves.
use crate::traces::{matrix, About, Run, Source, TraceReader};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_hex_bytes, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "empower-arw",
    contratto: CONTRATTO,
    estensioni: &[".arw"],
    riconosci: recognize,
    open,
};

/// The names of a header line, for a file that has one of them per line.
const NAMES: [&str; 6] = [
    "samplename",
    "sample name",
    "sample set name",
    "channel",
    "channel name",
    "channel description",
];

fn find(fs: &FileSet) -> Option<usize> {
    let arw = |n: &str| n.to_ascii_lowercase().ends_with(ENTRY.estensioni[0]);
    fs.members.iter().position(|m| arw(&m.name))
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match find(fs) {
        // a photo of a camera has the same extension
        Some(i) if !fs.testa(i, 4096).contains(&0) => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn refusal(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.traces").with("detail", detail)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = find(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.remove(i);
    limits.fits(m.dim.saturating_mul(3))?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    let file = m.name.rsplit(['/', '\\']).next().unwrap_or("");
    let name = file.rsplit_once('.').map_or(file, |n| n.0).to_string();
    let source = Arw::read(name, &b)?;
    let files = vec![SrcFile {
        sha1: Some(sha1_hex_bytes(&b)),
        name: m.name,
        bytes: m.dim,
    }];
    Ok(Box::new(TraceReader::new(
        ENTRY.id,
        Box::new(source),
        files,
    )))
}

struct Arw {
    name: String,
    /// What the lines before the data say, in their order.
    head: Vec<(String, String)>,
    run: Option<Run>,
}

/// The lines of the file, ended by CR, LF or both, and whether the last one is.
fn lines(b: &[u8]) -> (Vec<&[u8]>, bool) {
    let all = b.split(|c| matches!(c, b'\r' | b'\n'));
    let whole = b.last().is_none_or(|c| matches!(c, b'\r' | b'\n'));
    (all.filter(|l| !l.is_empty()).collect(), whole)
}

fn text(b: &[u8]) -> String {
    let b = b.strip_prefix(b"\xef\xbb\xbf").unwrap_or(b);
    let latin = || b.iter().map(|&c| char::from(c)).collect();
    let t = std::str::from_utf8(b).map_or_else(|_| latin(), String::from);
    t.trim().trim_matches('"').trim().to_string()
}

fn cells(line: &[u8]) -> impl Iterator<Item = &[u8]> {
    line.split(|c| *c == b'\t')
}

/// A number, with a decimal point or a decimal comma.
fn number(cell: &[u8]) -> Option<f64> {
    let t = std::str::from_utf8(cell).ok()?.trim();
    let v = match t.contains(',') {
        true if !t.contains('.') => t.replace(',', ".").parse(),
        _ => t.parse(),
    };
    v.ok().filter(|v: &f64| v.is_finite())
}

/// The numbers of a whole line; `None` when a cell is not one.
fn numbers(line: &[u8]) -> Option<Vec<f64>> {
    cells(line).map(number).collect()
}

/// The first cell of the line, in lower case.
fn starts(line: &[u8]) -> String {
    cells(line)
        .next()
        .map(text)
        .unwrap_or_default()
        .to_lowercase()
}

impl Arw {
    fn read(name: String, b: &[u8]) -> Result<Arw> {
        let (mut lines, whole) = lines(b);
        // the number a cut file ends with may lack digits
        let cut = !whole && lines.pop().is_some();
        let axis = lines.iter().position(|l| starts(l) == "wavelength");
        let data = |l: &&[u8]| numbers(l).is_some_and(|v| v.len() > 1);
        let first = axis.or_else(|| lines.iter().position(data));
        let Some(first) = first else {
            return Err(refusal("the file holds no trace"));
        };
        let head = pairs(&lines[..first]);
        let mut arw = Arw {
            name,
            head,
            run: None,
        };
        let mut run = match axis {
            Some(_) => arw.matrix(&lines[first..])?,
            None => arw.trace(&lines[first..]),
        };
        run.lost |= usize::from(cut);
        arw.run = Some(run);
        Ok(arw)
    }

    fn get(&self, names: &[&str]) -> Option<&str> {
        let found = |n: &&str| self.head.iter().find(|h| h.0.eq_ignore_ascii_case(n));
        let found = names.iter().find_map(found).map(|h| h.1.as_str());
        found.filter(|v| !v.is_empty())
    }

    fn trace(&self, lines: &[&[u8]]) -> Run {
        let rows = lines.iter().map(|l| numbers(l).filter(|v| v.len() == 2));
        let read: Vec<Vec<f64>> = rows.flatten().collect();
        let lost = usize::from(read.len() < lines.len());
        let unit = self.get(&["Det. Units", "Units"]).unwrap_or("");
        let kind = match unit {
            "AU" | "mAU" => ChromKind::Pda,
            _ => ChromKind::Analog,
        };
        let channel = self.get(&["Channel", "Channel Name", "Channel Description"]);
        let trace = Chromatogram {
            index: 0,
            id: channel.unwrap_or("Detector").into(),
            kind,
            q1: None,
            q3: None,
            unit: unit.into(),
            time: read.iter().map(|v| v[0]).collect(),
            intensity: read.iter().map(|v| v[1]).collect(),
        };
        Run {
            masses: None,
            traces: vec![trace],
            dad: None,
            lost,
        }
    }

    /// `lines` from the one of the wavelengths, in mAU: Empower writes absorbance units.
    fn matrix(&self, lines: &[&[u8]]) -> Result<Run> {
        let mau = match self.get(&["Det. Units", "Units"]) {
            Some("AU") | None => 1000.0,
            Some("mAU") => 1.0,
            Some(unit) => return Err(refusal(format!("a matrix in {unit}"))),
        };
        let nm: Option<Vec<f64>> = cells(lines[0]).skip(1).map(number).collect();
        let nm = nm.filter(|v| !v.is_empty() && v.windows(2).all(|w| w[0] < w[1]));
        let nm = nm.ok_or_else(|| refusal("the line of the wavelengths is damaged"))?;
        let mut lost = 0;
        let mut rows = Vec::new();
        for l in lines[1..].iter().filter(|l| starts(l) != "time") {
            match numbers(l).filter(|v| v.len() == nm.len() + 1) {
                Some(v) => {
                    let y = v[1..].iter().map(|y| (y * mau) as f32);
                    rows.push((v[0], y.collect()));
                }
                None => lost = 1,
            }
        }
        if rows.is_empty() {
            return Err(refusal("the file holds no spectrum"));
        }
        Ok(Run {
            masses: None,
            traces: Vec::new(),
            dad: Some(matrix(nm, rows)),
            lost,
        })
    }
}

/// What the lines before the data say: a line of names and one of values, or a name and its value on each line.
fn pairs(lines: &[&[u8]]) -> Vec<(String, String)> {
    let known = |l: &&[u8]| NAMES.contains(&starts(l).as_str());
    let of = |l: &[u8]| cells(l).map(text).collect::<Vec<_>>();
    if lines.iter().filter(|l| known(l)).count() > 1 {
        let one = |l: &&[u8]| {
            let mut c = of(l).into_iter();
            Some((c.next()?, c.next()?))
        };
        return lines.iter().filter_map(one).collect();
    }
    let two = lines.as_chunks::<2>().0.iter();
    two.flat_map(|[names, values]| of(names).into_iter().zip(of(values)))
        .collect()
}

impl Source for Arw {
    fn names(&self) -> Vec<String> {
        vec![self.name.clone()]
    }

    fn run(&mut self, c: usize) -> Result<Run> {
        // the reader asks once: it keeps the run of a file with one
        let run = self.run.take();
        run.ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn about(&self, _c: usize) -> About {
        let get = |names: &[&str]| self.get(names).map(String::from);
        let field = |(k, v): &(String, String)| ("empower", k.clone(), v.clone(), String::new());
        About {
            manufacturer: "Waters",
            term: ("MS:1000126", "Waters instrument model"),
            sample: get(&["SampleName", "Sample Name"]),
            operator: get(&["Acquired By", "Sample Set Acquired By"]),
            fields: self.head.iter().map(field).collect(),
            ..About::default()
        }
    }
}
