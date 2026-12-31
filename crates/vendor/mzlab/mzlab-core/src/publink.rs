//! A public file from a link or a repository code (docs/agenti/public-link.md): which record the text names, which address lists its files, and the list itself
//! (`public-files/1`). No network here: the caller asks `Record::ask`, gives the answer to `Record::take`, and downloads the addresses of `Record::pick`.
//! Shared by `mzlab-cli file fetch`, the app and the site, so a link reads the same in all three.

use crate::error::{Error, Result};
use crate::json::{self, Out, Value};
use crate::zipread;

mod check;
mod far;
mod inside;
mod link;
pub use check::Check;
pub use far::{Cut, Far};
pub use inside::Look;
pub use link::{read, Archive, Link};

/// The only hosts a list or a file may come from, redirects included.
pub const HOSTS: [&str; 9] = [
    "zenodo.org",
    "www.ebi.ac.uk",
    "ftp.pride.ebi.ac.uk",
    "www.metabolomicsworkbench.org",
    "datasetcache.gnps2.org",
    "massive.ucsd.edu",
    "ftp.ebi.ac.uk",
    "api.figshare.com",
    "ndownloader.figshare.com",
];

/// Where Figshare sends a download: its own folders on two shared stores, never the rest of those hosts.
const STORES: [&str; 2] = [
    "https://44c1cec316ec56bca76dfd65d2882b20.r2.cloudflarestorage.com/figshare-com-storage/",
    "https://s3-eu-west-1.amazonaws.com/pstorage-",
];

/// Files of one answer of the archives that give their list in pages.
const PRIDE_PAGE: usize = 100;
const MASSIVE_PAGE: usize = 1000;
/// More pages than any record has: a list that never ends is stopped.
const MAX_PAGES: usize = 1000;

/// True for an https address on one of `HOSTS` or in `STORES`, with no port and no user in it.
pub fn allowed(url: &str) -> bool {
    let Some(rest) = url.strip_prefix("https://") else {
        return false;
    };
    let host = rest.split(['/', '?', '#', '\\']).next().unwrap_or("");
    HOSTS.contains(&host) || STORES.iter().any(|s| url.starts_with(s))
}

/// One file of the record. `bytes` and `md5` are what the archive says; not every archive does.
#[derive(Debug, Clone, PartialEq)]
pub struct Remote {
    /// The path in the record, always relative and inside it.
    pub path: String,
    pub url: String,
    pub bytes: Option<u64>,
    pub md5: Option<String>,
    /// Its place in the list of the `.zip` it lies in (`Record::far`), when the record is the inside of one.
    pub entry: Option<usize>,
}

/// What opens as one item: a file, a `.d` or `.raw` folder, a `.wiff` with its `.wiff.scan`.
#[derive(Debug, PartialEq)]
pub struct Run {
    pub name: String,
    /// True when mzLab opens it.
    pub known: bool,
    pub files: Vec<Remote>,
}

impl Run {
    /// The size, when the archive gives the one of every file.
    pub fn bytes(&self) -> Option<u64> {
        self.files.iter().map(|f| f.bytes).sum()
    }
}

/// The record while its list is read.
#[derive(Debug)]
pub struct Record {
    pub link: Link,
    title: String,
    license: String,
    files: Vec<Remote>,
    page: usize,
    done: bool,
    /// The `.zip` of the record whose files these are: its path and what its directory says.
    inside: Option<(String, Far)>,
}

/// `s` percent-encoded; `/` stays when `slash`.
fn encode(s: &str, slash: bool) -> String {
    let mut o = String::with_capacity(s.len());
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || b"-._~".contains(&b) || (slash && b == b'/') {
            o.push(b as char);
        } else {
            o.push_str(&format!("%{b:02X}"));
        }
    }
    o
}

/// A path that stays inside the folder it is written to, on every system.
fn safe(path: &str) -> bool {
    !path.is_empty()
        && path.split('/').all(|p| {
            !p.is_empty()
                && p != "."
                && p != ".."
                && !p.contains(['\\', ':'])
                && !p.chars().any(char::is_control)
        })
}

fn text(v: &Value, key: &str) -> String {
    v.get(key).and_then(Value::str).unwrap_or("").to_string()
}

/// A size written as a number or as text.
fn size(v: Option<&Value>) -> Option<u64> {
    let v = v?;
    v.f64()
        .filter(|n| *n >= 0.0)
        .map(|n| n as u64)
        .or_else(|| v.str()?.parse().ok())
}

impl Record {
    pub fn new(link: Link) -> Record {
        let mut r = Record {
            link,
            title: String::new(),
            license: String::new(),
            files: Vec::new(),
            page: 0,
            done: false,
            inside: None,
        };
        // the address of one PRIDE file needs no list
        if let Some((url, name)) = r.link.direct() {
            r.files.push(Remote {
                path: name,
                url,
                bytes: None,
                md5: None,
                entry: None,
            });
            r.done = true;
        }
        r
    }

    /// The same for a web page, whose browser reads only the archives that open themselves to other sites: not MassIVE, and not Figshare, whose file server
    /// asks a browser to prove that a person is there (measured 26 Dec 2026, docs/agenti/public-link.md).
    pub fn in_browser(link: Link) -> Result<Record> {
        if matches!(link.archive, Archive::Massive | Archive::Figshare) {
            return Err(Error::new("err.publink.browser")
                .with("archive", link.archive.name())
                .with("page", link.page()));
        }
        Ok(Record::new(link))
    }

    /// The next address to ask, or `None` when the list is complete.
    pub fn ask(&self) -> Option<String> {
        if self.done {
            return None;
        }
        let id = &self.link.id;
        Some(match self.link.archive {
            Archive::Zenodo => format!("https://zenodo.org/api/records/{id}"),
            Archive::Pride => format!(
                "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{id}/files?pageSize={PRIDE_PAGE}&page={}",
                self.page
            ),
            Archive::Workbench => format!(
                "https://www.metabolomicsworkbench.org/data/show_archive_contents_json.php?STUDY_ID={id}"
            ),
            Archive::MetaboLights => format!(
                "https://www.ebi.ac.uk/metabolights/ws/studies/{id}/public-data-files?file_match=true"
            ),
            Archive::Figshare => format!("https://api.figshare.com/v2/articles/{id}"),
            Archive::Massive => format!(
                "https://datasetcache.gnps2.org/datasette/database.json?sql={}&_shape=array",
                encode(
                    &format!(
                        "select filepath,size from filename where dataset='{id}' order by filepath limit {MASSIVE_PAGE} offset {}",
                        self.page * MASSIVE_PAGE
                    ),
                    false
                )
            ),
        })
    }

    /// The answer to the last `ask`.
    pub fn take(&mut self, body: &[u8]) -> Result<()> {
        let v = json::parse(body).map_err(|_| self.bad("the answer is not a file list"))?;
        let n = match self.link.archive {
            Archive::Zenodo => self.zenodo(&v)?,
            Archive::Pride => self.pride(&v),
            Archive::Workbench => self.workbench(&v),
            Archive::Massive => self.massive(&v),
            Archive::MetaboLights => self.metabolights(&v),
            Archive::Figshare => self.figshare(&v),
        };
        self.page += 1;
        let full = match self.link.archive {
            Archive::Pride => PRIDE_PAGE,
            Archive::Massive => MASSIVE_PAGE,
            _ => usize::MAX,
        };
        if n < full {
            return self.end();
        }
        if self.page >= MAX_PAGES {
            return Err(self.bad("the file list does not end"));
        }
        Ok(())
    }

    /// The list is complete.
    fn end(&mut self) -> Result<()> {
        self.done = true;
        if self.files.is_empty() {
            return Err(Error::new("err.publink.empty")
                .with("archive", self.link.archive.name())
                .with("id", &self.link.id));
        }
        Ok(())
    }

    fn bad(&self, detail: &str) -> Error {
        Error::new("err.publink.answer")
            .with("archive", self.link.archive.name())
            .with("detail", detail)
    }

    fn add(&mut self, path: &str, url: String, bytes: Option<u64>, md5: Option<String>) {
        if safe(path) && allowed(&url) {
            self.files.push(Remote {
                path: path.into(),
                url,
                bytes,
                md5,
                entry: None,
            });
        }
    }

    fn zenodo(&mut self, v: &Value) -> Result<usize> {
        // the number of all versions leads to the newest one, which has a number of its own
        if let Some(id) = v.get("id").and_then(Value::f64) {
            self.link.id = format!("{id}");
        }
        let meta = v.get("metadata");
        self.title = meta.map(|m| text(m, "title")).unwrap_or_default();
        self.license = meta
            .and_then(|m| m.get("license"))
            .map(|l| text(l, "id"))
            .unwrap_or_default();
        let list = v.get("files").map_or(&[][..], Value::arr);
        let open = meta.is_none_or(|m| matches!(text(m, "access_right").as_str(), "open" | ""));
        if list.is_empty() && !open {
            return Err(Error::new("err.publink.closed")
                .with("archive", "Zenodo")
                .with("id", &self.link.id));
        }
        for f in list {
            let name = text(f, "key");
            let url = format!(
                "https://zenodo.org/api/records/{}/files/{}/content",
                self.link.id,
                encode(&name, false)
            );
            let md5 = text(f, "checksum")
                .strip_prefix("md5:")
                .map(str::to_ascii_lowercase);
            self.add(&name, url, size(f.get("size")), md5);
        }
        Ok(list.len())
    }

    fn pride(&mut self, v: &Value) -> usize {
        let inside = format!("/{}/", self.link.id);
        for f in v.arr() {
            let at = f
                .get("publicFileLocations")
                .map_or(&[][..], Value::arr)
                .iter()
                .filter_map(|l| l.get("value").and_then(Value::str))
                .find_map(|u| u.strip_prefix("ftp://ftp.pride.ebi.ac.uk/"));
            let Some((_, path)) = at.and_then(|a| a.split_once(&inside)) else {
                continue;
            };
            let url = format!(
                "https://ftp.pride.ebi.ac.uk/{}",
                encode(at.unwrap_or(""), true)
            );
            self.add(path, url, size(f.get("fileSizeBytes")), None);
        }
        v.arr().len()
    }

    /// The files of the study, metadata tables left out by the service itself. It gives no sizes.
    fn metabolights(&mut self, v: &Value) -> usize {
        let list = v.get("files").map_or(&[][..], Value::arr);
        for f in list {
            let path = text(f, "name");
            let url = format!(
                "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/{}/{}",
                self.link.id,
                encode(&path, true)
            );
            self.add(&path, url, None, None);
        }
        list.len()
    }

    fn figshare(&mut self, v: &Value) -> usize {
        self.title = text(v, "title");
        self.license = v
            .get("license")
            .map(|l| text(l, "name"))
            .unwrap_or_default();
        let list = v.get("files").map_or(&[][..], Value::arr);
        for f in list {
            let Some(id) = f.get("id").and_then(Value::f64) else {
                continue;
            };
            // a link to another site is no file of the record
            if f.get("is_link_only").and_then(Value::bool) == Some(true) {
                continue;
            }
            let md5 = Some(text(f, "computed_md5")).filter(|m| !m.is_empty());
            let url = format!("https://ndownloader.figshare.com/files/{id}");
            self.add(&text(f, "name"), url, size(f.get("size")), md5);
        }
        list.len()
    }

    /// The check of the file at `url` of the list.
    pub fn check(&self, url: &str) -> Option<Check> {
        self.files.iter().find(|f| f.url == url).map(Check::new)
    }

    /// The study's archives: the server's own way to take one file out of an archive answers with nothing (26 Dec 2026), the archives themselves download.
    fn workbench(&mut self, v: &Value) -> usize {
        let mut seen: Vec<String> = Vec::new();
        for f in v.arr() {
            let a = text(f, "ARCHIVE");
            if a.is_empty() || seen.contains(&a) {
                continue;
            }
            let url = format!(
                "https://www.metabolomicsworkbench.org/studydownload/{}",
                encode(&a, false)
            );
            self.add(&a, url, None, None);
            seen.push(a);
        }
        v.arr().len()
    }

    fn massive(&mut self, v: &Value) -> usize {
        for f in v.arr() {
            let path = text(f, "filepath");
            let url = format!(
                "https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f.{}/{}&forceDownload=true",
                self.link.id,
                encode(&path, true)
            );
            let bytes = size(f.get("size")).filter(|n| *n > 0);
            self.add(&path, url, bytes, None);
        }
        v.arr().len()
    }

    /// The files put together as mzLab opens them, those it opens first, each part in the order of the names.
    pub fn runs(&self) -> Vec<Run> {
        let mut at = std::collections::BTreeMap::<String, Vec<Remote>>::new();
        for f in &self.files {
            at.entry(run_name(&f.path)).or_default().push(f.clone());
        }
        let mut v: Vec<Run> = at
            .into_iter()
            .map(|(name, files)| Run {
                known: files.iter().any(inside::known),
                name,
                files,
            })
            .collect();
        crate::sortc::slice_by_key(&mut v, |r| !r.known);
        v
    }

    /// The runs called `names`: by the whole name, or by its last part when only one run has it.
    pub fn pick(&self, names: &[String]) -> Result<Vec<Run>> {
        let mut runs = self.runs();
        let mut out: Vec<Run> = Vec::new();
        for want in names {
            let want = run_name(want.trim_matches('/'));
            let hit = |r: &Run| r.name == want;
            let tail = |r: &Run| r.name.rsplit('/').next() == want.rsplit('/').next();
            if out.iter().any(hit) {
                continue;
            }
            let i = runs.iter().position(hit).or_else(|| {
                let mut i = (0..runs.len()).filter(|&i| tail(&runs[i]));
                i.next().filter(|_| i.next().is_none())
            });
            match i {
                Some(i) => out.push(runs.remove(i)),
                None => {
                    return Err(Error::new("err.publink.file")
                        .with("name", want)
                        .with("id", &self.link.id));
                }
            }
        }
        Ok(out)
    }

    /// `public-files/1`: the record and `runs`; `saved` when their files were written, not only listed.
    pub fn json(&self, runs: &[Run], saved: bool) -> String {
        let mut o = Out::default();
        o.raw("{\"schema\":\"public-files/1\",\"archive\":")
            .str(self.link.archive.name())
            .raw(",\"id\":")
            .str(&self.link.id)
            .raw(",\"page\":")
            .str(&self.link.page())
            .raw(",\"title\":")
            .str(&self.title)
            .raw(",\"license\":")
            .str(&self.license)
            .raw(",\"wanted\":");
        match &self.link.file {
            Some(f) => o.str(f),
            None => o.raw("null"),
        };
        o.raw(",\"inside\":");
        match &self.inside {
            Some((zip, _)) => o.str(zip),
            None => o.raw("null"),
        };
        o.raw(",\"scan\":").opt(self.link.scan.map(f64::from));
        o.raw(",\"saved\":")
            .raw(if saved { "true" } else { "false" });
        o.raw(",\"runs\":[");
        for (i, r) in runs.iter().enumerate() {
            o.raw(if i > 0 { ",{\"name\":" } else { "{\"name\":" })
                .str(&r.name)
                .raw(",\"known\":")
                .raw(if r.known { "true" } else { "false" })
                .raw(",\"bytes\":")
                .opt(r.bytes().map(|n| n as f64))
                .raw(",\"files\":[");
            for (k, f) in r.files.iter().enumerate() {
                o.raw(if k > 0 { ",{\"path\":" } else { "{\"path\":" })
                    .str(&f.path)
                    .raw(",\"url\":")
                    .str(&f.url)
                    .raw(",\"bytes\":")
                    .opt(f.bytes.map(|n| n as f64))
                    .raw(",\"md5\":");
                match &f.md5 {
                    Some(m) => o.str(m),
                    None => o.raw("null"),
                };
                o.raw("}");
            }
            o.raw("]}");
        }
        o.raw("]}\n");
        o.0
    }
}

/// True for a file mzLab opens, a `.zip` included.
fn opens(path: &str) -> bool {
    zipread::known(path) || zipread::peak_list(path) || path.to_ascii_lowercase().ends_with(".zip")
}

/// The name of the run a file belongs to: its `.d` or `.raw` folder, its `.wiff`, its `.imzML`, or itself.
fn run_name(path: &str) -> String {
    let mut end = 0;
    for p in path.split('/') {
        end += p.len();
        let l = p.to_ascii_lowercase();
        if end < path.len() && (l.ends_with(".d") || l.ends_with(".raw")) {
            return path[..end].into();
        }
        end += 1;
    }
    let l = path.to_ascii_lowercase();
    if l.ends_with(".wiff.scan") {
        return path[..path.len() - 5].into();
    }
    if l.ends_with(".ibd") {
        return format!("{}.imzML", &path[..path.len() - 4]);
    }
    path.into()
}

#[cfg(test)]
mod tests;
