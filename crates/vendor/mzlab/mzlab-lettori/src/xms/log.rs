//! What `LogFile` says of the instrument: lines of 64 bytes that start with `>>`, the rest of each what an older line left there. The model stands before the
//! serial number, the settings are `name : value` under titles between asterisks, and the tables of the tuning close it.

use mzlab_core::method_fields::Field;

const LINE: usize = 64;

#[derive(Default)]
pub struct Log {
    pub model: Option<String>,
    pub serial: Option<String>,
    pub software: Option<String>,
    /// The term of the ion source: accession and name.
    pub source: Option<(&'static str, &'static str)>,
    pub fields: Vec<Field>,
}

impl Log {
    pub fn read(b: &[u8]) -> Log {
        let line = |l: &[u8]| {
            let l = l.strip_prefix(b">>")?;
            let end = l.iter().position(|&c| c == 0).unwrap_or(l.len());
            Some(String::from_utf8_lossy(&l[..end]).trim().to_string())
        };
        let lines: Vec<String> = b.chunks(LINE).filter_map(line).collect();
        let mut out = Log::default();
        let mut before = "";
        let mut title = "";
        for l in &lines {
            let l = l.as_str();
            if let Some(t) = l.strip_prefix("***") {
                title = t.trim_matches(|c| c == '*' || c == ' ');
            } else if title.is_empty() {
                if let Some(n) = l.strip_prefix("Serial Number:") {
                    out.serial = Some(n.trim().to_string()).filter(|n| !n.is_empty());
                    out.model = Some(before.to_string()).filter(|m| !m.is_empty());
                } else if l.starts_with("MSWS") {
                    out.software = Some(l.to_string());
                }
            } else if title == "File History" {
                // dates, whose colons are not those of a setting
            } else if title == "Tune Tables" {
                // the tables themselves: hundreds of voltages, and the name of the file they came from says how the ions are made
                if l.starts_with("Tune table") && l.contains("_ESI_") {
                    out.source = Some(("MS:1000073", "electrospray ionization"));
                }
            } else if let Some((n, v)) = l.split_once(':') {
                let (n, v) = (n.trim(), v.trim());
                if n.starts_with("EI Filament") {
                    out.source = Some(("MS:1000389", "electron ionization"));
                }
                out.fields.push(Field::new(&format!("xms:{title}"), n, v));
            }
            before = l;
        }
        out
    }

    /// The term of the model: its own when the vocabulary has one, else its series.
    pub fn term(&self) -> Option<(&'static str, &'static str)> {
        let m = self.model.as_deref()?.to_ascii_uppercase();
        let terms = [
            ("GC-TQ", "MS:1003469", "EVOQ GC-TQ"),
            ("LC-TQ", "MS:1003468", "EVOQ LC-TQ"),
            ("EVOQ ELITE", "MS:1002297", "EVOQ Elite"),
            ("EVOQ QUBE", "MS:1002298", "EVOQ Qube"),
            ("EVOQ", "MS:1002294", "Bruker Daltonics EVOQ series"),
            ("SCION TQ", "MS:1002296", "SCION TQ"),
            ("SCION SQ", "MS:1002295", "SCION SQ"),
        ];
        let own = terms.iter().find(|t| m.contains(t.0));
        own.map(|t| (t.1, t.2))
    }
}
