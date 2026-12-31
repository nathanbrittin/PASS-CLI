//! `conversion/1`: what a conversion carried into the mzML and what it left out (and the zlib implementation that wrote the arrays), written in the `<run>` by `readers_mzml::Conversione`.
//! Each reader declares what its format holds and the mzML does not (`Lettore::not_carried`), always with the reason, and the scans it could not read
//! (`Reader::losses`): `declared`, `read`, `partial` and the key `loss` of the cause, so a partial result is never silent.

use crate::error::Result;
use crate::readers::{Field, Reader};

/// Reasons shared by the readers: one text each, so a module carries it once.
pub const NOT_DECODED: &str = "layout not decoded";
pub const WITHOUT_TERM: &str = "no mzML term";
pub const IDENTITY: &str = "identity, kept out of the mzML";
pub const IN_METHOD: &str = "kept in method/1, not in the mzML";
pub const IN_SCAN: &str = "kept in the header of a scan, not in the mzML";
pub const UNTRIED: &str = "no file at hand to validate";
pub const OUT_OF_MODEL: &str = "outside the mzML model";
/// Left out unless the conversion asks for it: the file grows a lot.
pub const WITH_DAD: &str = "written only with conv.dad=true";

/// Gaps of the Thermo readers.
pub const THERMO: &[(&str, &str)] = &[
    ("UV spectra of a PDA detector", WITH_DAD),
    ("analog channels other than the pump pressure", IN_METHOD),
    ("status log series and error log", IN_METHOD),
    ("tune block of LTQ and TSQ files", UNTRIED),
    (
        "embedded LC method of Dionex, EASY-nLC, Accela, Surveyor and ACQUITY",
        IN_METHOD,
    ),
    ("ion trap experiment settings (Scan Event N)", IN_METHOD),
    ("noise and baseline of FT scans", IN_SCAN),
    ("resolution and flags of each peak of FT scans", IN_SCAN),
    (
        "Q1 and Q3 isolation widths of the SRM transitions",
        IN_METHOD,
    ),
];

/// Gaps of the Agilent LC/MS readers.
pub const AGILENT_EXT: &[(&str, &str)] = &[
    (
        "sample type, GC method, effective values, quantification method and audit trail",
        NOT_DECODED,
    ),
    ("UV spectra of a diode array", WITH_DAD),
    (
        "actual values of the modules at each scan (MSActual.bin)",
        IN_METHOD,
    ),
];

/// The header fields that come from the labels of an FT scan (`rawreader/labels.rs`): noise, baseline, resolutions and flags. The mzML does not write them, so they
/// are not counted (`THERMO` declares them).
const LABELS: &str = "thermo:";

/// Scans looked at to count the fields: the first MS1 and the first MSn among the first rows.
const ROWS: usize = 64;

/// The `conversion/1` document of sample `c`: reader, version, how many header fields of a scan have a CV term and how many only a name, the scans declared
/// and read, and the declared gaps.
pub(crate) fn resoconto(l: &mut dyn Reader, c: usize) -> Result<String> {
    let mut seen = [false; 2];
    let mut ks = Vec::new();
    for (k, v) in l.index_without_tic(c)?.iter().take(ROWS).enumerate() {
        let i = usize::from(v.livello > 1);
        if !seen[i] {
            seen[i] = true;
            ks.push(k);
        }
    }
    let mut fields: Vec<Field> = Vec::new();
    for k in ks {
        let head = l.scan_header(c, k)?;
        fields.extend(head.into_iter().filter(|f| !f.name.starts_with(LABELS)));
    }
    let mut names: Vec<&str> = Vec::new();
    for f in &fields {
        if !names.contains(&f.name.as_str()) {
            names.push(&f.name);
        }
    }
    let with_cv = |n: &str| fields.iter().any(|f| f.name == n && f.cv.is_some());
    let cv = names.iter().filter(|n| with_cv(n)).count();
    let mut s = String::from("{\"schema\":\"conversion/1\",\"reader\":\"");
    s += l.format().id();
    s += "\",\"version\":\"";
    s += env!("CARGO_PKG_VERSION");
    s += "\",\"compressor\":\"zlib-rs\",\"cv_fields\":";
    s += &cv.to_string();
    s += ",\"user_fields\":";
    s += &(names.len() - cv).to_string();
    let lost = l.losses(c)?;
    s += ",\"declared\":";
    s += &lost.declared.to_string();
    s += ",\"read\":";
    s += &lost.read.to_string();
    s += if lost.partial() {
        ",\"partial\":true,\"loss\":\""
    } else {
        ",\"partial\":false"
    };
    if lost.partial() {
        // a catalogue key: letters, dots and digits only
        s += lost.cause;
        s.push('"');
        // an MRM sample counts its cycles: the key is there only then, so every other record is as it was
        if !lost.unit.is_empty() {
            s += &format!(",\"unit\":\"{}\"", lost.unit);
        }
    }
    s += ",\"not_carried\":[";
    for (i, (campo, motivo)) in l.not_carried().iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        // The texts are static and carry no quote or backslash.
        s += "{\"field\":\"";
        s += campo;
        s += "\",\"reason\":\"";
        s += motivo;
        s += "\"}";
    }
    s += "]}";
    Ok(s)
}
