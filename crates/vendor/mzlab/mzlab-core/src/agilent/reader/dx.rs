//! `.dx`, one injection of OpenLab CDS 2 (Agilent): a zip with a file for each signal, named by an identifier. `.CH` and `.UV` are the files ChemStation writes
//! (`detector.rs`), `.IT` the readings of the instrument (temperatures, pressures, flow). With a mass spectrometer the zip holds the small files of `AcqData` and
//! the scans are beside it (`run.MSScan.bin`, `run.MSPeak.bin`). Here they get the names they would have in a `.D`, and its reader opens them.
//! Layout: `docs/agenti/agilent-detectors.md`.

use super::*;
use crate::readers::{Member, MEMBER_MISSING};
use crate::zipread::{Archive, Entry};

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "agilent-dx",
    contratto: CONTRATTO,
    estensioni: &[".dx"],
    riconosci,
    open,
};

/// What the program says of the injection, in the zip.
pub(in crate::agilent) const ABOUT: &str = "injection.acmd";
/// The files of the mass spectrometer beside the zip: how each ends, and what it is in a `.D`.
const BESIDE: [(&str, &str); 3] = [
    (".MSScan.bin", SCAN),
    (".MSPeak.bin", PEAK),
    (".MSProfile.bin", PROFILE),
];

fn ends(name: &str, end: &str) -> bool {
    name.to_ascii_lowercase()
        .ends_with(&end.to_ascii_lowercase())
}

fn is_signal(name: &str) -> bool {
    [".ch", ".it", ".uv"].iter().any(|e| ends(name, e))
}

/// The `.dx` among the members: never the one of another format of this name (JCAMP-DX is a text).
fn archive(fs: &mut FileSet) -> Option<usize> {
    let i = fs.find(ENTRY.estensioni[0])?;
    fs.testa(i, 4).starts_with(b"PK\x03\x04").then_some(i)
}

fn riconosci(fs: &mut FileSet) -> Fiducia {
    let Some(i) = archive(fs) else {
        return Fiducia::No;
    };
    // the name of the first file, after its header: a signal, or one of the small files
    let head = fs.testa(i, 30 + 256);
    let n = usize::from(u16::from_le_bytes([
        head.get(26).copied().unwrap_or(0),
        head.get(27).copied().unwrap_or(0),
    ]));
    let first = head.get(30..30 + n).unwrap_or(&[]);
    let first = String::from_utf8_lossy(first);
    if is_signal(&first) || first == ABOUT || first.starts_with("MSData/") {
        Fiducia::Si
    } else {
        Fiducia::Forse
    }
}

/// The name of the run: the one of the file without its extension.
fn stem(name: &str) -> &str {
    let own = name.rsplit(['/', '\\']).next().unwrap_or(name);
    own.get(..own.len() - ENTRY.estensioni[0].len())
        .filter(|s| !s.is_empty())
        .unwrap_or("run")
}

/// The files of the zip under the names of a `.D`.
struct Unpacked {
    members: Vec<Member>,
    /// Bytes the budget still allows.
    left: u64,
}

impl Unpacked {
    fn add(&mut self, zip: &mut Archive, e: &Entry, name: impl FnOnce(&[u8]) -> String) {
        // one that does not fit or does not read is there without bytes: the reader of the run tells it
        let read = (e.size <= self.left).then(|| zip.read(e).ok()).flatten();
        let bytes = read.map_or_else(Vec::new, |b| b.0);
        self.left -= bytes.len() as u64;
        self.members.push(Member {
            name: name(&bytes),
            dim: bytes.len() as u64,
            data: Box::new(bytes),
            sha1: None,
        });
    }

    /// Changes the bytes of the file added last.
    fn change_last(&mut self, to: impl FnOnce(Vec<u8>) -> Vec<u8>) {
        if let Some(m) = self.members.last_mut() {
            let mut b = vec![0; m.dim as usize];
            if m.data.read_at(0, &mut b).is_ok() {
                let b = to(b);
                (m.dim, m.data) = (b.len() as u64, Box::new(b));
            }
        }
    }

    fn has(&self, name: &str) -> bool {
        self.members.iter().any(|m| m.name == name)
    }
}

/// What the program says, without the list of the signals: each file says the same of itself.
fn about(bytes: Vec<u8>) -> Vec<u8> {
    let text = String::from_utf8_lossy(&bytes);
    let (head, rest) = text.split_once("<Signals>").unwrap_or((&text, ""));
    let tail = rest.rsplit_once("</Signals>").map_or("", |(_, t)| t);
    format!("{head}{tail}").into_bytes()
}

fn unpack(zip: &mut Archive, limits: &Limits) -> Unpacked {
    let mut out = Unpacked {
        members: Vec::new(),
        left: limits.byte,
    };
    for e in zip.entries.clone() {
        let own = e.name.rsplit('/').next().unwrap_or(&e.name).to_string();
        if e.name.starts_with("MSData/") {
            out.add(zip, &e, |_| format!("AcqData/{own}"));
        } else if own == ABOUT {
            out.add(zip, &e, |_| ABOUT.into());
            out.change_last(about);
        } else if ends(&own, ".uv") {
            out.add(zip, &e, |_| own.clone());
            out.change_last(super::super::detector::scale_twice);
        } else if is_signal(&own) {
            out.add(zip, &e, |b| {
                let end = &own[own.len() - 3..];
                let named = super::super::detector::channel(b).map(|c| format!("{c}{end}"));
                named.unwrap_or(own.clone())
            });
            // two signals of one name keep their identifiers
            if let Some(last) = out.members.pop() {
                let again = out.has(&last.name);
                let name = if again { own } else { last.name };
                out.members.push(Member { name, ..last });
            }
        }
    }
    if !zip.listed && !out.has(ABOUT) {
        // written last: the files that were between the cut and it are not known
        out.members.push(Member {
            name: "after the cut.it".into(),
            dim: 0,
            data: Box::new(Vec::<u8>::new()),
            sha1: None,
        });
    }
    out
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = archive(&mut fs).ok_or_else(|| fs.not_accepted())?;
    let mut dx = fs.members.remove(i);
    let sha1 = match dx.sha1.take() {
        Some(known) => known,
        None => sha1_of(&mut dx.data, dx.dim)?,
    };
    let name = stem(&dx.name).to_string();
    let mut zip = Archive::open(dx.data, dx.dim, limits)?;
    let mut run = FileSet {
        members: unpack(&mut zip, limits).members,
    };
    let scans_inside = find(&run, XSD).is_some();
    for (end, own) in BESIDE {
        let beside = |m: &Member| {
            let file = m.name.rsplit(['/', '\\']).next().unwrap_or(&m.name);
            file.eq_ignore_ascii_case(&format!("{name}{end}"))
        };
        if let Some(k) = fs.members.iter().position(beside) {
            run.members.push(Member {
                name: own.into(),
                ..fs.members.remove(k)
            });
        }
    }
    // without the points the index is of no use
    let points = find(&run, PEAK).or(find(&run, PROFILE));
    let index = find(&run, SCAN);
    let lacks = match (index, points) {
        _ if !scans_inside => None,
        (None, _) => Some(BESIDE[0].0),
        (_, None) => Some(BESIDE[1].0),
        _ => None,
    };
    if let (Some(k), None) = (index, points) {
        run.members.remove(k);
    }
    open_as(run, limits, move |r| {
        r.d.name.clone_from(&name);
        r.campioni[0].name.clone_from(&name);
        if let Some(end) = lacks {
            r.d.damaged += 1;
            r.d.no_file = Some(MEMBER_MISSING);
            r.d.notes.push(format!(
                "{name}{end} is not beside the .dx: its mass spectra are not read"
            ));
        }
        // the files on the disk are the zip and the ones beside it
        let scan = r.d.file_sha1.iter().find(|f| f.0 == SCAN).cloned();
        r.d.file_sha1 = vec![(dx.name, sha1)];
        (r.d.file_sha1).extend(scan.map(|(_, sha)| (format!("{name}{}", BESIDE[0].0), sha)));
        r.d.beside = Some(name);
    })
}
