//! Why no reader of this crate takes a file: empty, cut or damaged, named like another format, or of a kind nobody reads here.
#[cfg(any(
    feature = "misc",
    feature = "thermo",
    feature = "traces",
    feature = "tutte"
))]
pub(crate) mod hiden_alone;

use crate::estensioni;
use mzlab_core::error::Error;
use mzlab_core::readers::FileSet;

/// The extensions that name one format read only by this crate: a file so named that no reader takes is a cut or damaged copy, not another format (`.mzML`, `.mzML.gz`,
/// `.wiff` and the folders are left out: the engine reads the plain ones, a `.wiff` needs its pair, a folder member is named by its folder).
const ONLY_HERE: [&str; 40] = [
    ".imzml",
    ".mzxml",
    ".mzxml.gz",
    ".cdf",
    ".nc",
    ".qgd",
    ".lcd",
    ".raw",
    ".wiff.scan",
    ".uimf",
    ".mbi",
    ".h5",
    ".iarc",
    ".t2d",
    ".jpf",
    ".jdx",
    ".jcamp",
    ".xms",
    ".peg",
    ".smp",
    ".uep",
    ".sms",
    ".itm",
    ".ita",
    ".itmx",
    ".itax",
    ".epos",
    ".rhit",
    ".mcd",
    ".sac",
    ".datx",
    ".icp",
    ".did",
    ".caf",
    ".gcd",
    ".unt",
    ".u2",
    ".cmbx",
    ".ch",
    ".uv",
];

/// The open format a file is of whatever its name, from its start.
pub(crate) fn open_kind(head: &[u8]) -> Option<&'static str> {
    let has = |t: &str| head.windows(t.len()).any(|w| w == t.as_bytes());
    if has("<mzXML") || (has("<msRun") && has("sashimi.sourceforge.net")) {
        Some("mzXML")
    } else if has("<mzML") || has("<indexedmzML") {
        Some("mzML")
    } else if head.starts_with(b"CDF\x01") || head.starts_with(b"CDF\x02") {
        Some("CDF")
    } else if head.starts_with(b"TITLE ") && has("TYPE MASSSPEC") {
        // two columns with the lines Data Explorer of the TOF/TOFs writes above them
        Some("xy")
    } else {
        None
    }
}

/// The first character, after a byte order mark and blanks, opens a tag.
fn starts_as_markup(head: &[u8]) -> bool {
    let head = head.strip_prefix(b"\xef\xbb\xbf").unwrap_or(head);
    head.iter().find(|c| !c.is_ascii_whitespace()) == Some(&b'<')
}

/// Why no reader takes `fs`: a member named like a format of the registry that is empty (`err.file.empty`), or whose start is not that of its format
/// (`err.file.notThisFormat`, a cut or damaged copy; `err.file.renamed` when it is an mzML, mzXML or CDF this build does not read, or a .zip); `err.file.atomHits` for the raw words of an atom probe, which hold no mass (docs/agenti/rare.md); a `.imexp` is `err.file.qtegra`; anything else is `err.file.notAccepted` (the engine of the site then asks the readers module).
pub(crate) fn refusal(fs: &mut FileSet, name: String) -> Error {
    let short = |n: &str| n.rsplit(['/', '\\']).next().unwrap_or(n).to_string();
    #[cfg(feature = "tutte")]
    if fs.members.len() == 1 && fs.find(".hits").is_some() {
        return Error::new("err.file.atomHits").with("name", short(&name));
    }
    for i in 0..fs.members.len() {
        let head = fs.testa(i, 4096);
        let kind = open_kind(&head);
        #[cfg(any(feature = "thermo", feature = "tutte"))]
        if let Some(e) = crate::axima_alone::refusal(&mut fs.members, i) {
            return e;
        }
        #[cfg(any(feature = "thermo", feature = "traces", feature = "tutte"))]
        if let Some(e) = hiden_alone::refusal(fs, i) {
            return e;
        }
        // the page and the app open what the archive holds; here the command says to unzip it
        #[cfg(feature = "tutte")]
        let name = fs.members[i].name.clone();
        #[cfg(feature = "tutte")]
        if mzlab_core::zipread::named_as_run(&name, || fs.testa(i, 4)) {
            return Error::new("err.file.renamed")
                .with("name", short(&name))
                .with("kind", "zip");
        }
        let m = &fs.members[i];
        let n = m.name.to_ascii_lowercase();
        let all_of_them = estensioni();
        let Some(e) = all_of_them
            .iter()
            .filter(|e| n.ends_with(**e))
            .max_by_key(|e| e.len())
        else {
            continue;
        };
        if m.dim == 0 {
            return Error::new("err.file.empty").with("name", short(&m.name));
        }
        if let Some(kind) = kind.filter(|k| !n.contains(&k.to_ascii_lowercase()) && *e != ".nc") {
            return Error::new("err.file.renamed")
                .with("name", short(&m.name))
                .with("kind", kind);
        }
        #[cfg(any(feature = "peaktext", feature = "tutte"))]
        if crate::peaktext::reader::named_so(&n) {
            use crate::peaktext::reader::NOT_SPECTRUM;
            return Error::new(NOT_SPECTRUM).with("name", short(&m.name));
        }
        // `.jsp` is also the ending of a web page (Java Server Pages): name it, a copy of a JEOL file is not the only reason
        if *e == ".jsp" && starts_as_markup(&head) {
            return Error::new("err.file.notMass")
                .with("name", short(&m.name))
                .with("kind", "a web page");
        }
        if ONLY_HERE.contains(e) {
            // a `.wiff.scan` has no signature of its own: its pair is refused for the `.wiff` beside it, which is the file to name (only a build with
            // the SCIEX reader knows the extension, and only there is `FileSet::find`, with its Unicode tables, already in the module)
            #[cfg(any(feature = "sciex", feature = "tutte"))]
            let pair = fs.find(".wiff").filter(|_| *e == ".wiff.scan");
            #[cfg(not(any(feature = "sciex", feature = "tutte")))]
            let pair: Option<usize> = None;
            let (m, e) = pair
                .and_then(|i| fs.members.get(i))
                .map_or((m, *e), |w| (w, ".wiff"));
            return Error::new("err.file.notThisFormat")
                .with("name", short(&m.name))
                .with("ext", e)
                .with("size", m.dim);
        }
    }
    // a LabBook of Qtegra is encrypted: only the maker's program gives its numbers
    let key = match name.to_ascii_lowercase().ends_with(".imexp") {
        true => "err.file.qtegra",
        false => "err.file.notAccepted",
    };
    Error::new(key).with("name", name)
}
