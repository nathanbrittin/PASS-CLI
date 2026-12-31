//! The LC/MS layouts: the xsd of a QqQ or Q-TOF run nests complex types (`DataDependentScanParamType`, `SpectrumParamsType`) inside the
//! scan record; they are expanded in place, in order, as the packed record has them.

use super::*;
use crate::agilent::scan::MAX_SKIP;

impl Layout {
    pub fn from_xsd_ext(xsd: &str) -> Result<Layout> {
        Self::from_xsd_ext_sized(xsd, None)
    }

    /// As `from_xsd_ext`, with `file_len` the record length of the file: one field of an unknown type is skipped by the bytes the others leave, as in
    /// `Layout::from_xsd_sized`.
    pub fn from_xsd_ext_sized(xsd: &str, file_len: Option<usize>) -> Result<Layout> {
        let clean = strip_comments(xsd);
        if let Some(e) = elements(&clean, "ScanRecordType")
            .ok()
            .and_then(|s| ims(&s))
        {
            return Err(e);
        }
        let mut flat = Vec::new();
        let mut unknown = Vec::new();
        expand(
            &clean,
            "ScanRecordType",
            0,
            &mut flat,
            &mut { MAX_VISITS },
            &mut unknown,
        )?;
        if !flat.iter().any(|(n, _)| n == "SpectrumOffset") {
            return Err(bad("MSScan.xsd has no SpectrumParamValues".into()));
        }
        let mut skipped = Vec::new();
        if let Some((at, name, ty)) = unknown.first() {
            let known: usize = flat.iter().map(|(_, k)| k.size()).sum();
            let size = match (unknown.len(), file_len) {
                (1, Some(n)) if n > known && n - known <= MAX_SKIP => n - known,
                _ => {
                    return Err(bad(format!(
                        "MSScan.xsd: field {name} has the unknown type {ty}"
                    )))
                }
            };
            flat[*at].1 = Kind::Skip(size as u16);
            skipped.push(format!(
                "MSScan.xsd: field {name} has the unknown type {ty}; its {size} bytes are skipped (the record length of MSScan.bin)"
            ));
        }
        let mut layout = Layout::new(&flat, &[])?;
        layout.skipped = skipped;
        layout.block = spectrum_block(&clean, &flat);
        Ok(layout)
    }

    /// Some xsd files (the ones of the Q-TOF 6520/6530/6540 of MassHunter B.05) declare `ChromScaleFactor` as `double` while the record holds a 4-byte float:
    /// when the declared layout does not divide the records and the float one does, the float one is the layout of the file.
    pub fn fit(self, bytes: &[u8]) -> Layout {
        let start = bytes
            .get(DATA_OFFSET_AT..DATA_OFFSET_AT + 4)
            .map(|b| i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
            .filter(|s| *s >= 0 && (*s as usize) <= bytes.len())
            .map_or(0, |s| s as usize);
        let rest = bytes.len().saturating_sub(start);
        if start == 0 || rest.is_multiple_of(self.record_len) {
            return self;
        }
        let swapped: Vec<(String, Kind)> = self
            .fields
            .iter()
            .map(|f| {
                let k = if f.name == "ChromScaleFactor" && f.kind == Kind::F64 {
                    Kind::F32
                } else {
                    f.kind
                };
                (f.name.clone(), k)
            })
            .collect();
        match Layout::new(&swapped, &[]) {
            Ok(l) if rest.is_multiple_of(l.record_len) => l,
            _ => self,
        }
    }
}

/// The fields of one `SpectrumParamValues` block in the flat list: from `SpectrumFormatID` for as many elements as `SpectrumParamsType` has.
fn spectrum_block(xsd: &str, flat: &[(String, Kind)]) -> Option<(usize, usize)> {
    let own = elements_of_type(xsd, "SpectrumParamsType")?;
    let a = flat.iter().position(|(n, _)| n == "SpectrumFormatID")?;
    let b = a + own.len();
    (b <= flat.len() && flat[a].0 == own.first()?.0).then_some((a, b))
}

/// (name, type) of the elements of the complex type called `type_name` (`<xs:complexType name="…">`, not an element of that name).
fn elements_of_type(xsd: &str, type_name: &str) -> Option<Vec<(String, String)>> {
    let key = format!("<xs:complexType name=\"{type_name}\"");
    let body = &xsd[xsd.find(&key)?..];
    let body = &body[..body.find("</xs:complexType>").unwrap_or(body.len())];
    let mut out = Vec::new();
    for t in body.split("<xs:element").skip(1) {
        let tag = &t[..t.find('>').unwrap_or(t.len())];
        if let (Some(n), Some(ty)) = (attr(tag, "name"), attr(tag, "type")) {
            // the bytes of an optional padding without a size (version 2.1, OpenLab): the records have none
            if n != "PadBytes" {
                out.push((n, ty));
            }
        }
    }
    Some(out)
}

const MAX_VISITS: usize = 4096;

/// The simple fields of `type_name`, a nested complex type replaced by its own fields (at most 4 levels).
fn expand(
    xsd: &str,
    type_name: &str,
    depth: u8,
    out: &mut Vec<(String, Kind)>,
    visits: &mut usize,
    unknown: &mut Vec<(usize, String, String)>,
) -> Result<()> {
    let els = elements_of_type(xsd, type_name)
        .ok_or_else(|| bad(format!("MSScan.xsd has no {type_name}")))?;
    for (name, ty) in els {
        // depth alone does not bound the work: chained types of k elements each visit k^depth fields
        *visits = visits.checked_sub(1).ok_or_else(|| {
            bad(format!(
                "MSScan.xsd expands to more than {MAX_VISITS} fields"
            ))
        })?;
        match Kind::of_xsd(&ty) {
            Some(k) => out.push((name, k)),
            None if depth < 4 && elements_of_type(xsd, local(&ty)).is_some() => {
                expand(xsd, local(&ty), depth + 1, out, visits, unknown)?
            }
            None => {
                unknown.push((out.len(), name.clone(), ty));
                out.push((name, Kind::Skip(0)));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod crafted {
    use super::*;

    /// Five chained types of 30 elements each: 30^5 fields when flattened.
    #[test]
    fn chained_types_are_refused_fast() {
        let k = 30;
        let mut x = String::new();
        let types = ["ScanRecordType", "T1", "T2", "T3", "T4"];
        for (i, t) in types.iter().enumerate() {
            x.push_str(&format!("<xs:complexType name=\"{t}\">"));
            for j in 0..k {
                match types.get(i + 1) {
                    Some(n) => x.push_str(&format!("<xs:element name=\"e{j}\" type=\"{n}\"/>")),
                    None => x.push_str(&format!("<xs:element name=\"e{j}\" type=\"xs:int\"/>")),
                }
            }
            x.push_str("</xs:complexType>");
        }
        let t = std::time::Instant::now();
        let e = Layout::from_xsd_ext(&x).expect_err("refused");
        assert_eq!(e.key, "err.file.agilent");
        assert!(t.elapsed().as_secs_f64() < 1.0);
    }
}
