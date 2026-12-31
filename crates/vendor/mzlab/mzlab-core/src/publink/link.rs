//! The text a person pastes, read into an archive, a record and maybe one file: a page address, a DOI, an accession or a USI.

use crate::error::{Error, Result};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Archive {
    Zenodo,
    Pride,
    Workbench,
    Massive,
    MetaboLights,
    Figshare,
}

impl Archive {
    pub fn name(self) -> &'static str {
        match self {
            Archive::Zenodo => "Zenodo",
            Archive::Pride => "PRIDE",
            Archive::Workbench => "Metabolomics Workbench",
            Archive::Massive => "MassIVE",
            Archive::MetaboLights => "MetaboLights",
            Archive::Figshare => "Figshare",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Link {
    pub archive: Archive,
    pub id: String,
    /// The file the link names, as its path in the record.
    pub file: Option<String>,
    /// The scan a USI names.
    pub scan: Option<u32>,
    /// The path on the file server of PRIDE, when the link is a file there.
    server: Option<String>,
}

impl Link {
    fn new(archive: Archive, id: &str) -> Link {
        Link {
            archive,
            id: id.into(),
            file: None,
            scan: None,
            server: None,
        }
    }

    /// The page of the record, for a person.
    pub fn page(&self) -> String {
        let id = &self.id;
        match self.archive {
            Archive::Zenodo => format!("https://zenodo.org/records/{id}"),
            Archive::Pride => format!("https://www.ebi.ac.uk/pride/archive/projects/{id}"),
            Archive::Workbench => format!(
                "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID={id}"
            ),
            Archive::MetaboLights => format!("https://www.ebi.ac.uk/metabolights/{id}"),
            Archive::Figshare => format!("https://figshare.com/articles/dataset/_/{id}"),
            Archive::Massive => {
                format!("https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession={id}")
            }
        }
    }

    /// The address and the name of the file, when the link needs no list.
    pub(super) fn direct(&self) -> Option<(String, String)> {
        let path = self.server.as_ref()?;
        Some((
            format!("https://ftp.pride.ebi.ac.uk/{}", super::encode(path, true)),
            self.file.clone()?,
        ))
    }
}

/// The archives named by a prefix and a number: the prefix, the fewest digits.
const CODES: [(&str, usize, Option<Archive>); 6] = [
    ("PXD", 6, Some(Archive::Pride)),
    ("PRD", 6, Some(Archive::Pride)),
    ("MSV", 9, Some(Archive::Massive)),
    ("ST", 6, Some(Archive::Workbench)),
    ("MTBLS", 1, Some(Archive::MetaboLights)),
    ("RMSV", 9, None),
];

/// `%41` as `A`; what is not a valid escape, or not UTF-8, stays as it is.
fn decode(s: &str) -> String {
    let b = s.as_bytes();
    let hex = |i: usize| b.get(i).and_then(|c| (*c as char).to_digit(16));
    let (mut o, mut i) = (Vec::with_capacity(b.len()), 0);
    while i < b.len() {
        match (b[i], hex(i + 1), hex(i + 2)) {
            (b'%', Some(h), Some(l)) => {
                o.push((h * 16 + l) as u8);
                i += 3;
            }
            (c, ..) => {
                o.push(c);
                i += 1;
            }
        }
    }
    String::from_utf8(o).unwrap_or_else(|_| s.into())
}

fn unread(text: &str) -> Error {
    Error::new("err.publink.unread").with("text", text.chars().take(120).collect::<String>())
}

fn not_yet(what: &str) -> Error {
    Error::new("err.publink.archive").with("archive", what)
}

/// An accession that is the whole of `s`.
fn code(s: &str) -> Option<Result<Link>> {
    let up = s.to_ascii_uppercase();
    CODES.iter().find_map(|(pre, digits, archive)| {
        let n = up.strip_prefix(pre)?;
        let ok = n.len() >= *digits && n.len() <= 12 && n.bytes().all(|b| b.is_ascii_digit());
        ok.then(|| match archive {
            Some(a) => Ok(Link::new(*a, &up)),
            None => Err(not_yet("MassIVE reanalyses")),
        })
    })
}

/// The first accession among the words of `s`, and what follows it.
fn code_in(s: &str) -> Option<(Result<Link>, &str)> {
    let word = |c: char| c.is_ascii_alphanumeric();
    let mut at = 0;
    while at < s.len() {
        let rest = &s[at..];
        let skip = rest.find(word)?;
        let from = &rest[skip..];
        let len = from.find(|c| !word(c)).unwrap_or(from.len());
        if let Some(l) = code(&from[..len]) {
            return Some((l, &from[len..]));
        }
        at += skip + len;
    }
    None
}

fn number(s: &str) -> Option<&str> {
    let n = s.split(|c: char| !c.is_ascii_digit()).next()?;
    (!n.is_empty() && n.len() <= 12).then_some(n)
}

fn zenodo(rest: &str) -> Option<Link> {
    Some(Link::new(Archive::Zenodo, number(rest)?))
}

fn figshare(rest: &str) -> Option<Link> {
    Some(Link::new(Archive::Figshare, number(rest)?))
}

/// `mzspec:COLLECTION:FILE[:scan:N...]`
fn usi(rest: &str, all: &str) -> Result<Link> {
    let (coll, file) = rest.split_once(':').unwrap_or((rest, ""));
    let up = coll.to_ascii_uppercase();
    let mut link = match code(coll) {
        Some(l) => l?,
        None => match up
            .strip_prefix("ZENODO")
            .map(|n| n.trim_start_matches(['-', '_']))
        {
            Some(n) => zenodo(n).ok_or_else(|| unread(all))?,
            None => return Err(not_yet(coll)),
        },
    };
    let low = file.to_ascii_lowercase();
    let end = [":scan:", ":index:", ":nativeid:"]
        .iter()
        .filter_map(|k| low.find(k))
        .min();
    if let Some(n) = low.find(":scan:") {
        link.scan = number(&file[n + 6..]).and_then(|n| n.parse().ok());
    }
    let name = &file[..end.unwrap_or(file.len())];
    link.file = (!name.is_empty()).then(|| name.to_string());
    Ok(link)
}

fn doi(s: &str) -> Option<Result<Link>> {
    let low = s.to_ascii_lowercase();
    if let Some(n) = low.strip_prefix("10.5281/zenodo.") {
        return zenodo(n).map(Ok);
    }
    // `10.6084/m9.figshare.N.v2`; a collection (`.c.N`) holds records, not files
    if let Some(n) = low.strip_prefix("10.6084/m9.figshare.") {
        return Some(figshare(n).ok_or_else(|| not_yet("Figshare collections")));
    }
    low.starts_with("10.").then(|| code_in(s).map(|c| c.0))?
}

/// An address of zenodo.org: a record, a file of it, or its DOI.
fn zenodo_page(path: &str, all: &str) -> Result<Link> {
    let p = path.strip_prefix("api/").unwrap_or(path);
    if let Some(d) = p.strip_prefix("doi/") {
        return doi(&decode(d)).unwrap_or_else(|| Err(unread(all)));
    }
    let id = p
        .strip_prefix("records/")
        .or_else(|| p.strip_prefix("record/"));
    let mut link = id.and_then(zenodo).ok_or_else(|| unread(all))?;
    link.file = p.split_once("/files/").map(|(_, f)| {
        decode(
            f.strip_suffix("/content")
                .unwrap_or(f)
                .trim_end_matches('/'),
        )
    });
    link.file = link.file.filter(|f| !f.is_empty());
    Ok(link)
}

fn url(rest: &str, all: &str) -> Result<Link> {
    let at = rest.find(['/', '?', '#']).unwrap_or(rest.len());
    let host = rest[..at].to_ascii_lowercase();
    let host = host.strip_prefix("www.").unwrap_or(&host);
    let tail = &rest[at..];
    let path = tail
        .split(['?', '#'])
        .next()
        .unwrap_or("")
        .trim_start_matches('/');
    match host {
        "doi.org" | "dx.doi.org" => return doi(&decode(path)).unwrap_or_else(|| Err(unread(all))),
        // /articles/TYPE/TITLE/N[/VERSION], on the site of an institution too
        h if h == "figshare.com" || h.ends_with(".figshare.com") => {
            let after = path.split_once("articles/").map_or("", |p| p.1);
            let id = after
                .split('/')
                .rfind(|p| p.len() > 3 && p.bytes().all(|b| b.is_ascii_digit()));
            return id.and_then(figshare).ok_or_else(|| unread(all));
        }
        "zenodo.org" => return zenodo_page(path, all),
        _ => {}
    }
    let known = [
        "ebi.ac.uk",
        "ucsd.edu",
        "metabolomicsworkbench.org",
        "proteomexchange.org",
        "gnps2.org",
    ]
    .iter()
    .any(|h| host == *h || host.strip_suffix(h).is_some_and(|p| p.ends_with('.')));
    if !known {
        return Err(Error::new("err.publink.host").with("host", host));
    }
    let tail = decode(tail);
    let (link, after) = code_in(&tail).ok_or_else(|| unread(all))?;
    let mut link = link?;
    let file = after
        .strip_prefix('/')
        .map(|f| f.split(['?', '#', '&']).next().unwrap_or(""));
    let file = file
        .map(|f| f.trim_end_matches('/'))
        .filter(|f| !f.is_empty());
    match link.archive {
        // the file server: /pride/data/archive/YEAR/MONTH/PXD.../FILE
        Archive::Pride if path.starts_with("pride/data/archive/") => {
            // the raw path: a `?` or a `#` of a name is written with its escape
            let full = decode(path);
            link.file = full
                .split_once(&format!("/{}/", link.id))
                .map(|(_, f)| f.trim_end_matches('/').to_string());
            link.file = link.file.filter(|f| super::safe(f));
            // a folder name has no extension: its files come from the list
            let is_file = link
                .file
                .as_ref()
                .is_some_and(|f| f.rsplit('/').next().is_some_and(|n| n.contains('.')));
            if !is_file {
                link.file = None;
            }
            link.server = Some(full.trim_end_matches('/').to_string());
        }
        Archive::Massive => link.file = file.map(str::to_string),
        // the file server: /pub/databases/metabolights/studies/public/MTBLS.../FILES/NAME
        Archive::MetaboLights if path.starts_with("pub/databases/") => {
            let at = file.filter(|f| *f != "FILES");
            link.file = at.map(str::to_string);
        }
        _ => {}
    }
    Ok(link)
}

/// The archive, the record and the file that `text` names.
pub fn read(text: &str) -> Result<Link> {
    let t = text.trim().trim_matches(['<', '>', '"', '\'']).trim();
    let low = t.to_ascii_lowercase();
    if low.starts_with("mzspec:") {
        return usi(&t[7..], t);
    }
    for scheme in ["https://", "http://", "ftp://"] {
        if low.starts_with(scheme) {
            return url(&t[scheme.len()..], t);
        }
    }
    let bare = if low.starts_with("doi:") {
        t[4..].trim()
    } else {
        t
    };
    if let Some(l) = code(bare).or_else(|| doi(bare)) {
        return l;
    }
    if let Some(n) = low.strip_prefix("zenodo:") {
        return zenodo(n.trim()).ok_or_else(|| unread(t));
    }
    // an address copied without its https://
    match t.split_once('/') {
        Some((h, _)) if h.contains('.') && !h.contains(' ') => url(t, t),
        _ => Err(unread(t)),
    }
}
