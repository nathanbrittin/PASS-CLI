//! The parts of a package. The file ends with a note of validation and, before it, an XML index with the name, the start and the size of every part, each of
//! the two followed by its length. A package cut short has neither: its parts are then found by the tags they start with (`scan`).

use super::broken;
use crate::markup::xml::Document;
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Limits, Member};
use std::collections::BTreeMap;

pub(super) const MAGIC: &[u8] = b"WATERSPACKAGE";
/// Bytes before the first part.
const HEADER: u64 = 100;
/// The most an XML part, or the index of a package, may hold.
const XML_MOST: u64 = 64 << 20;
/// Elements and depth of a part.
pub(super) const ELEMENTS: usize = 2_000_000;
pub(super) const DEPTH: usize = 64;
/// How much of a part says what it is.
const START: u64 = 256;
/// Read at a time while a package is searched, and the longest tag looked for.
const CHUNK: usize = 1 << 20;
const TAG: usize = 32;

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct Part {
    pub(super) start: u64,
    pub(super) size: u64,
}

/// One injection: the part that describes its channels and the ones that describe itself.
#[derive(Debug, Default)]
pub(super) struct Injection {
    pub(super) channels: Part,
    /// The result: sample name, start of the run, vial, volume.
    pub(super) result: Option<Part>,
    /// Its other sections: the settings of the instruments.
    pub(super) records: Vec<Part>,
}

pub(super) struct Package {
    pub(super) file: Member,
    pub(super) injections: Vec<Injection>,
    /// Where each stream lies, by its id.
    pub(super) streams: BTreeMap<String, Part>,
    /// The index at the end is not there: the file is cut short, and the last stream with it.
    pub(super) cut: bool,
    /// The version of UNIFI that wrote it.
    pub(super) version: Option<String>,
}

/// An id as the names of the parts write it: capitals without hyphens.
pub(super) fn id(s: &str) -> String {
    let hex = s.chars().filter(char::is_ascii_hexdigit);
    hex.map(|c| c.to_ascii_uppercase()).collect()
}

pub(super) fn read_part(file: &mut Member, p: Part, limits: &Limits) -> Result<Vec<u8>> {
    let end = p.start.checked_add(p.size);
    if end.is_none_or(|e| e > file.dim) {
        return Err(broken("a part ends beyond the file"));
    }
    limits.fits(p.size)?;
    let mut b = vec![0; p.size as usize];
    file.data.read_at(p.start, &mut b)?;
    Ok(b)
}

/// The XML of a part up to the end of the element where `last` is found, or all of it: the channels an injection was acquired with come first, and the
/// results of UNIFI after them are most of the part.
pub(super) fn read_until(
    file: &mut Member,
    p: Part,
    last: &[u8],
    limits: &Limits,
) -> Result<Vec<u8>> {
    let mut b = Vec::new();
    let mut size = CHUNK as u64 / 4;
    loop {
        let size_now = size.min(p.size);
        let from = b.len();
        let rest = Part {
            start: p.start + from as u64,
            size: size_now - from as u64,
        };
        b.extend(read_part(file, rest, limits)?);
        if let Some(i) = find(&b, from.saturating_sub(last.len()), last) {
            b.truncate(i);
            return Ok(b);
        }
        if size_now == p.size {
            return Ok(b);
        }
        size *= 2;
    }
}

/// Where `word` starts in `b`, from `from` on.
pub(super) fn find(b: &[u8], from: usize, word: &[u8]) -> Option<usize> {
    let rest = b.get(from..)?;
    let first = *word.first()?;
    let mut at = 0;
    while let Some(i) = rest[at..].iter().position(|&c| c == first) {
        if rest[at + i..].starts_with(word) {
            return Some(from + at + i);
        }
        at += i + 1;
    }
    None
}

impl Package {
    pub(super) fn open(mut file: Member, limits: &Limits) -> Result<Package> {
        let named = index(&mut file, limits)?;
        let cut = named.is_none();
        let mut p = Package {
            file,
            injections: Vec::new(),
            streams: BTreeMap::new(),
            cut,
            version: None,
        };
        match named {
            Some(parts) => p.sort(&parts, limits)?,
            None => p.scan(limits)?,
        }
        if p.injections.is_empty() {
            return Err(broken("no injection in the package"));
        }
        Ok(p)
    }

    /// The parts by their names: `ITEM_InstanceData.xml`, `ITEM_ItemMetaData.xml`, `SECTION_SectionXml.xml`, `INTERNAL_STREAM.` and what describes each.
    fn sort(&mut self, parts: &[(String, Part)], limits: &Limits) -> Result<()> {
        let mut results: BTreeMap<&str, Part> = BTreeMap::new();
        // the item of each section
        let mut owner: BTreeMap<String, &str> = BTreeMap::new();
        for (name, part) in parts {
            if let Some(item) = name.strip_suffix("_InstanceData.xml") {
                results.insert(item, *part);
            } else if let Some(item) = name.strip_suffix("_ItemMetaData.xml") {
                let doc = Document::read(read_xml(&mut self.file, *part, limits)?, ELEMENTS, DEPTH);
                let version = doc
                    .root()
                    .and_then(|r| Some(r.below("applicationVersion").next()?.text()));
                self.version = version.filter(|v| !v.is_empty()).or(self.version.take());
                for s in doc.root().iter().flat_map(|r| r.below("section")) {
                    owner.insert(id(&s.get("itemSectionID")), item);
                }
            } else if let Some((_, stream)) =
                name.strip_suffix('.').and_then(|n| n.rsplit_once('_'))
            {
                self.streams.insert(id(stream), *part);
            }
        }
        // without what describes the item, a section is of the result before it
        let mut before = "";
        let mut of: BTreeMap<&str, usize> = BTreeMap::new();
        let mut records: Vec<(&str, Part)> = Vec::new();
        for (name, part) in parts {
            if let Some(item) = name.strip_suffix("_InstanceData.xml") {
                before = item;
            }
            let Some(section) = name.strip_suffix("_SectionXml.xml") else {
                continue;
            };
            let item = owner.get(&id(section)).copied().unwrap_or(before);
            if !self.starts_with(*part, b"<channels")? {
                records.push((item, *part));
                continue;
            }
            of.insert(item, self.injections.len());
            self.injections.push(Injection {
                channels: *part,
                result: results.get(item).copied(),
                records: Vec::new(),
            });
        }
        for (item, part) in records {
            if let Some(&i) = of.get(item) {
                self.injections[i].records.push(part);
            }
        }
        Ok(())
    }

    fn starts_with(&mut self, p: Part, tag: &[u8]) -> Result<bool> {
        let size = p.size.min(START).min(self.file.dim.saturating_sub(p.start));
        let mut b = vec![0; size as usize];
        self.file.data.read_at(p.start, &mut b)?;
        Ok(find(&b, 0, tag).is_some())
    }

    /// The parts of a package without its index, one pass over the file. Each stream is followed by the part that gives its size and its id, and an injection
    /// starts with its result.
    fn scan(&mut self, limits: &Limits) -> Result<()> {
        const RESULT: &[u8] = b"<result ";
        const CHANNELS: &[u8] = b"<channels ";
        const RECORD: &[u8] = b"<expRecord ";
        const STREAM: &[u8] = b"<exportStreamMetaData ";
        const TAGS: [(&[u8], &[u8]); 4] = [
            (RESULT, b"</result>"),
            (CHANNELS, b"</channels>"),
            (RECORD, b"</expRecord>"),
            (STREAM, b"</exportStreamMetaData>"),
        ];
        let mut open: Option<(usize, u64)> = None;
        let mut result = None;
        let mut current: Option<usize> = None;
        let mut buf = vec![0; CHUNK + TAG];
        let mut base = HEADER;
        while base < self.file.dim {
            let n = (self.file.dim - base).min(buf.len() as u64) as usize;
            self.file.data.read_at(base, &mut buf[..n])?;
            let b = &buf[..n];
            let mut at = 0;
            while let Some(i) = find(b, at, b"<").filter(|i| *i < CHUNK) {
                let here = &b[i..];
                at = i + 1;
                match open {
                    None => {
                        let k = TAGS.iter().position(|t| here.starts_with(t.0));
                        open = k.map(|k| (k, base + i as u64));
                    }
                    Some((k, start)) if here.starts_with(TAGS[k].1) => {
                        open = None;
                        let end = base + i as u64 + TAGS[k].1.len() as u64;
                        let part = Part {
                            start,
                            size: end - start,
                        };
                        match TAGS[k].0 {
                            RESULT => {
                                result = Some(part);
                                current = None;
                            }
                            CHANNELS => {
                                current = Some(self.injections.len());
                                self.injections.push(Injection {
                                    channels: part,
                                    result,
                                    records: Vec::new(),
                                });
                            }
                            RECORD => {
                                if let Some(i) = current {
                                    self.injections[i].records.push(part);
                                }
                            }
                            _ => self.stream_before(part, limits)?,
                        }
                    }
                    // a text that only looks like the start of a part has no end
                    Some((_, start)) if base + i as u64 - start > XML_MOST => open = None,
                    Some(_) => {}
                }
            }
            base += CHUNK as u64;
        }
        Ok(())
    }

    /// The stream described by `part`, which follows it.
    fn stream_before(&mut self, part: Part, limits: &Limits) -> Result<()> {
        let doc = Document::read(read_xml(&mut self.file, part, limits)?, ELEMENTS, DEPTH);
        let Some(root) = doc.root() else {
            return Ok(());
        };
        let size: Option<u64> = root.text_of("size").parse().ok();
        let start = size.and_then(|s| part.start.checked_sub(s));
        if let (Some(size), Some(start)) = (size, start.filter(|s| *s >= HEADER)) {
            self.streams
                .insert(id(&root.get("streamID")), Part { start, size });
        }
        Ok(())
    }
}

pub(super) fn read_xml(file: &mut Member, p: Part, limits: &Limits) -> Result<Vec<u8>> {
    if p.size > XML_MOST {
        return Err(broken("an XML part is too long"));
    }
    read_part(file, p, limits)
}

/// The parts the index lists, their names without the folder; `None` when the file does not end with one.
fn index(file: &mut Member, limits: &Limits) -> Result<Option<Vec<(String, Part)>>> {
    let mut end = file.dim;
    let mut block = None;
    // the note of validation, then the index
    for _ in 0..2 {
        let mut b = [0; 4];
        let Some(at) = end.checked_sub(4).filter(|at| *at > HEADER) else {
            return Ok(None);
        };
        file.data.read_at(at, &mut b)?;
        let size = u64::from(u32::from_le_bytes(b));
        let Some(start) = at.checked_sub(size).filter(|s| *s >= HEADER && size > 0) else {
            return Ok(None);
        };
        block = Some(Part { start, size });
        end = start;
    }
    let Some(part) = block.filter(|p| p.size <= XML_MOST) else {
        return Ok(None);
    };
    let doc = Document::read(read_part(file, part, limits)?, ELEMENTS, DEPTH);
    let Some(root) = doc.root().filter(|r| r.is("index")) else {
        return Ok(None);
    };
    let one = |e: crate::markup::xml::Node| {
        let name = e.get("name");
        let name = name.rsplit(['/', '\\']).next().unwrap_or_default();
        let part = Part {
            start: e.get("start").parse().ok()?,
            size: e.get("size").parse().ok()?,
        };
        Some((name.to_string(), part))
    };
    let parts: Vec<_> = root.all("file").filter_map(one).collect();
    Ok((!parts.is_empty()).then_some(parts))
}
