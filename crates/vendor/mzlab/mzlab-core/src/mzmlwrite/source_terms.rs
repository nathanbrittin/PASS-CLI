//! The file format and native ID format of a `sourceFile` known from its name, for a reader that gives no `source_cv`. The PSI mapping rule
//! `sourcefile_must` wants both terms and a checksum on every source; a companion file (`.wiff.scan`, `analysis.tdf_bin`) takes the terms of the
//! file it goes with, the one before it. A name with no known format gets none: no guess.

/// (name ending, file format term, native ID format term), lower case.
const BY_NAME: [(&str, [(&str, &str); 2]); 29] = [
    (
        ".raw",
        [
            ("MS:1000563", "Thermo RAW format"),
            ("MS:1000768", "Thermo nativeID format"),
        ],
    ),
    (
        ".wiff",
        [
            ("MS:1000562", "ABI WIFF format"),
            ("MS:1000770", "WIFF nativeID format"),
        ],
    ),
    (
        ".wiff2",
        [
            ("MS:1003448", "SCIEX WIFF2 format"),
            ("MS:1000770", "WIFF nativeID format"),
        ],
    ),
    (
        ".cdf",
        [
            ("MS:1002441", "Andi-MS format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".mzxml",
        [
            ("MS:1000566", "ISB mzXML format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".tdf",
        [
            ("MS:1002817", "Bruker TDF format"),
            ("MS:1002818", "Bruker TDF nativeID format"),
        ],
    ),
    (
        ".tsf",
        [
            ("MS:1003282", "Bruker TSF format"),
            ("MS:1003283", "Bruker TSF nativeID format"),
        ],
    ),
    (
        ".baf",
        [
            ("MS:1000815", "Bruker BAF format"),
            ("MS:1000772", "Bruker BAF nativeID format"),
        ],
    ),
    (
        ".yep",
        [
            ("MS:1000567", "Bruker/Agilent YEP format"),
            ("MS:1000771", "Bruker/Agilent YEP nativeID format"),
        ],
    ),
    (
        ".lcd",
        [
            ("MS:1003009", "Shimadzu Biotech LCD format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".t2d",
        [
            ("MS:1001560", "SCIEX TOF/TOF T2D format"),
            ("MS:1001559", "SCIEX TOF/TOF T2D nativeID format"),
        ],
    ),
    (
        ".uimf",
        [
            ("MS:1002531", "UIMF format"),
            ("MS:1002532", "UIMF nativeID format"),
        ],
    ),
    (
        ".mbi",
        [
            ("MS:1001185", "Mobilion MBI format"),
            ("MS:1001186", "Mobilion MBI nativeID format"),
        ],
    ),
    (
        ".jpf",
        [
            ("MS:1003974", "JEOL JPF format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".jsp",
        [
            ("MS:1003974", "JEOL JPF format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".peg",
        [
            ("MS:1003973", "LECO PEG format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".mgf",
        [
            ("MS:1001062", "Mascot MGF format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".ms1",
        [
            ("MS:1002597", "MS1 format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".ms2",
        [
            ("MS:1001466", "MS2 format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".dta",
        [
            ("MS:1000613", "DTA format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".pkl",
        [
            ("MS:1000565", "Micromass PKL format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".xy",
        [
            ("MS:1001369", "text format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    (
        ".txt",
        [
            ("MS:1001369", "text format"),
            ("MS:1000776", "scan number only nativeID format"),
        ],
    ),
    // the vocabulary has no term for the format
    (
        ".h5",
        [("", ""), ("MS:1000776", "scan number only nativeID format")],
    ),
    (
        ".itm",
        [("", ""), ("MS:1000776", "scan number only nativeID format")],
    ),
    (
        ".ita",
        [("", ""), ("MS:1000776", "scan number only nativeID format")],
    ),
    (
        ".itmx",
        [("", ""), ("MS:1000776", "scan number only nativeID format")],
    ),
    (".uep", [("", ""), ("MS:1000769", "Waters nativeID format")]),
    (
        ".itax",
        [("", ""), ("MS:1000776", "scan number only nativeID format")],
    ),
];

/// The endings of the formats the vocabulary has no term for, read as numbered scans.
const NUMBERED: &[&str] = &[
    ".smp", ".xms", ".sms", ".jdx", ".dx", ".jcamp", ".spc", ".gaml", ".animl", ".mzdb", ".run",
];
const NUMBER: [(&str, &str); 2] = [("", ""), ("MS:1000776", "scan number only nativeID format")];

const NONE: [(&str, &str); 2] = [("", ""), ("", "")];

/// The terms of each source of `names`, in order (`NONE` where none is known).
pub(super) fn by_name(names: &[String]) -> Vec<&'static [(&'static str, &'static str); 2]> {
    let mut last = &NONE;
    names
        .iter()
        .map(|n| {
            let n = n.to_ascii_lowercase();
            if let Some((_, t)) = BY_NAME.iter().find(|(end, _)| n.ends_with(end)) {
                last = t;
            } else if NUMBERED.iter().any(|end| n.ends_with(end)) {
                last = &NUMBER;
            }
            last
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::by_name;

    #[test]
    fn a_companion_takes_the_terms_of_its_file_and_an_unknown_name_gets_none() {
        let names = ["a.wiff", "a.wiff.scan", "x.qgd"].map(String::from);
        let t = by_name(&names);
        assert_eq!(t[0][0].0, "MS:1000562");
        assert_eq!(t[1], t[0]);
        let names = ["x.qgd", "s.d/analysis.tdf", "s.d/analysis.tdf_bin"].map(String::from);
        let t = by_name(&names);
        assert_eq!(t[0][0].0, "");
        assert_eq!((t[1][0].0, t[2][1].0), ("MS:1002817", "MS:1002818"));
    }
}
