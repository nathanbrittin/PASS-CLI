//! `parentms2/1` of a reference MS2 recorded in a vendor file (a Thermo `.raw`, a SCIEX `.wiff` + `.wiff.scan`, an Agilent `.D` folder): the same
//! document as `parentms2::check` of an mzML, plus a `source` member that says the format, the sample read and which member the SHA-256 is of.
//! The SHA-256 is that of the file the card names (`hashed_member`: the `.wiff`, the `.raw`, the `AcqData/MSScan.bin` of a `.D`); the scan
//! number follows `spectrum get --scan` on that sample (the `scan=N` of the id, else the position + 1). Each face opens the reader its own way
//! (CLI and app: `mzlab_lettori::open_sample`; the site: the engine's readers and the `thermo` module) and calls `check_set`: same bytes.

use base64::Engine;
use sha2::{Digest, Sha256};

use crate::error::{Error, Result};
use crate::idxread::scan_number;
use crate::json::{Out, Value};
use crate::parentms2::{document, no_scan};
use crate::readers::{FileSet, Member, Reader};

/// Bytes hashed per read.
const BLOCK: usize = 1 << 20;

/// How a face opens the reader of a set: the set and the sample asked for (`None`: the first).
pub type Opener<'a> = &'a mut dyn FnMut(FileSet, Option<u32>) -> Result<Box<dyn Reader>>;

/// The member whose SHA-256 the card keeps: the only one, the `.wiff` (not its `.wiff.scan`), the `.raw`, the `AcqData/MSScan.bin` of a `.D`;
/// else the first. `mol parent --ms2` hashes the same member.
pub fn hashed_member(fs: &FileSet) -> usize {
    if fs.members.len() == 1 {
        return 0;
    }
    [".wiff", ".raw", "/acqdata/msscan.bin"]
        .iter()
        .find_map(|s| fs.find(s))
        .unwrap_or(0)
}

/// SHA-256 (hex) and size of member `i`, read in blocks.
pub fn hash_member(m: &mut Member) -> Result<(String, u64)> {
    let mut h = Sha256::new();
    let mut buf = vec![0u8; BLOCK];
    let mut off = 0u64;
    while off < m.dim {
        let n = (m.dim - off).min(BLOCK as u64) as usize;
        m.data.read_at(off, &mut buf[..n])?;
        h.update(&buf[..n]);
        off += n as u64;
    }
    Ok((
        h.finalize().iter().map(|b| format!("{b:02x}")).collect(),
        m.dim,
    ))
}

/// `parentms2/1` of `scan` in sample `sample` (the first when `None`) of the set `fs`, named `file` on the card; `card_sha` the card's SHA-256.
/// Errors: `err.parent.scan` (with `sample`), `err.sample.unknown`, the reader's own.
pub fn check_set(
    mut fs: FileSet,
    open: Opener,
    file: &str,
    sample: Option<u32>,
    scan: i64,
    card_sha: Option<&str>,
) -> Result<String> {
    let i = hashed_member(&fs);
    let (sha, bytes) = hash_member(&mut fs.members[i])?;
    let hashed = fs.members[i].name.clone();
    let names: Vec<String> = fs.members.iter().map(|m| m.name.clone()).collect();
    let mut l = open(fs, sample)?;
    let ids: Vec<u32> = l.samples().iter().map(|s| s.id).collect();
    if let Some(id) = sample {
        crate::readers::selection::resolve(&ids, &[id])?;
    }
    let c = sample
        .and_then(|id| ids.iter().position(|&s| s == id))
        .unwrap_or(0);
    let (id, sample_name) = l
        .samples()
        .get(c)
        .map_or((0, String::new()), |s| (s.id, s.name.clone()));
    let n_samples = ids.len();
    let format = l.format().id();
    let numbers: Vec<i64> = (l.index_without_tic(c)?.iter().enumerate())
        .map(|(k, e)| scan_number(&e.id, k))
        .collect();
    let Some(k) = numbers.iter().position(|&x| x == scan) else {
        return Err(no_scan(
            file,
            scan,
            numbers.len(),
            numbers.first().copied(),
            numbers.last().copied(),
        )
        .with("sample", id));
    };
    let mut s = crate::mzidx_reader::spettro(&mut *l, c, k)?;
    s.index = k;
    if s.id.is_empty() {
        s.id = l.index_without_tic(c)?[k].id.clone();
    }
    let mut o = Out::default();
    o.raw(",\"source\":{\"format\":").str(format);
    o.raw(",\"sample\":")
        .int(id as i64)
        .raw(",\"sample_name\":")
        .str(&sample_name);
    o.raw(",\"samples\":")
        .int(n_samples as i64)
        .raw(",\"hashed\":")
        .str(&hashed);
    o.raw(",\"members\":[");
    for (j, n) in names.iter().enumerate() {
        o.raw(if j > 0 { "," } else { "" }).str(n);
    }
    o.raw("]}");
    Ok(document(
        file,
        (&sha, bytes),
        scan,
        card_sha,
        (numbers.len(), &o.0),
        &s,
    ))
}

/// `check_set` of a request `{"members": [{"name", "data": base64}], "file", "sample", "scan", "card_sha256"}` (the app, whose page has no binary
/// request). A request it cannot read is `err.parent.ms2` with `why`.
pub fn check_set_json(req: &str, open: Opener) -> Result<String> {
    let bad = |why: &str| Error::new("err.parent.ms2").with("why", why);
    let v = crate::json::parse(req.as_bytes()).map_err(|_| bad("request"))?;
    let mut members = Vec::new();
    for m in v.get("members").map_or(&[][..], Value::arr) {
        let name = m
            .get("name")
            .and_then(Value::str)
            .ok_or_else(|| bad("members"))?;
        let data = m
            .get("data")
            .and_then(Value::str)
            .ok_or_else(|| bad("members"))?;
        let bytes = base64::engine::general_purpose::STANDARD
            .decode(data)
            .map_err(|_| bad("members"))?;
        members.push(Member {
            name: name.to_string(),
            dim: bytes.len() as u64,
            data: Box::new(bytes),
            sha1: None,
        });
    }
    if members.is_empty() {
        return Err(bad("members"));
    }
    let file = v
        .get("file")
        .and_then(Value::str)
        .ok_or_else(|| bad("file"))?;
    let whole = |k: &str| {
        v.get(k)
            .and_then(Value::f64)
            .filter(|s| *s >= 0.0 && s.fract() == 0.0)
    };
    let scan = whole("scan").ok_or_else(|| bad("scan"))?;
    let sample = match v.get("sample").filter(|s| !s.is_null()) {
        None => None,
        Some(_) => Some(whole("sample").ok_or_else(|| bad("sample"))? as u32),
    };
    let sha = v.get("card_sha256").and_then(Value::str);
    check_set(FileSet { members }, open, file, sample, scan as i64, sha)
}
