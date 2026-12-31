//! The one reader of the header of an mzML spectrum or chromatogram, shared by every mzML read path: its terms (spectrum, scan list and scans, in file
//! order), its precursors in file order (isolation window, first selected ion, activation), its products (never a precursor) and the terms of its binary
//! arrays. `referenceableParamGroupRef` replays the group's params where it stands. Fed by tag events (`Reader::start`, `end`, `text`), from the tag
//! scanner (`tags`, for header text) or from a streaming XML parser; names are local (no namespace prefix).

use std::borrow::Cow;

mod groups;
mod immediate;
mod legacy;
mod lookup;
mod rtunit;
pub mod tags;

pub use groups::Groups;
pub use immediate::immediate;
pub use rtunit::RtUnit;
mod terms;
pub use terms::{Stage, Term, Terms};

/// Whether an element of a header is a cvParam with a changed byte: an accession that is missing or holds a character none has, or the accession of a
/// term on an element of another name (only a cvParam has one).
fn broken(name: &str, acc: Option<&str>) -> bool {
    let sound = |a: &str| {
        !a.is_empty()
            && a.bytes()
                .all(|c| c.is_ascii_alphanumeric() || b":_.-".contains(&c))
    };
    (name == "cvParam") != acc.is_some_and(sound)
}

/// One `<binaryDataArray>`: its terms, `arrayLength` and the text of its `<binary>` (only when the reader keeps it).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ArrayHead {
    pub terms: Terms,
    pub length: Option<usize>,
    pub text: String,
    /// The file is a pre-1.0 draft: its arrays are big-endian (`legacy::big_endian`).
    pub big_endian: bool,
}

/// The deepest MSn level taken as written: no instrument goes past MS10 or so, and a level is one byte in the index.
const MAX_LEVEL: f64 = 20.0;

/// The header of one spectrum or chromatogram.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Head {
    pub chromatogram: bool,
    pub id: String,
    pub index: Option<usize>,
    pub length: Option<usize>,
    /// The terms of the element itself, of its scan list and of its scans (and their windows), in file order.
    pub terms: Terms,
    pub scans: usize,
    /// `instrumentConfigurationRef` of the first scan.
    pub ic_ref: Option<String>,
    pub precursors: Vec<Stage>,
    pub products: Vec<Stage>,
    pub arrays: Vec<ArrayHead>,
    /// A tag of the item is malformed, or a param broken (`broken`): what it said is lost.
    pub broken: bool,
}

impl Head {
    /// The level (`MS:1000511`); without one 1, or 2 for a spectrum that says it is an MSn one (`msn`). A level of 0 states no level
    /// (some converted Shimadzu files carry it on ordinary scans): it reads as 2 when the spectrum has a precursor, else 1.
    #[inline(never)]
    pub fn level(&self) -> u8 {
        // a level is a small integer; `as` saturates
        let none = 1 + u8::from(self.msn());
        match self.terms.float("MS:1000511").map(|v| v as u8) {
            Some(0) => 1 + u8::from(!self.precursors.is_empty()),
            Some(l) => l,
            None => none,
        }
    }
    /// Whether something other than the level says that the spectrum is an MSn one: a precursor or the term.
    fn msn(&self) -> bool {
        !self.chromatogram && (self.terms.has("MS:1000580") || !self.precursors.is_empty())
    }
    /// Whether the header states a level or a total ion current that is no number of that kind (changed bytes): what is read in its place is not the
    /// file's, so the spectrum counts as damaged. An empty value states nothing. A retention time that is no number is a NaN (`rt`), counted by
    /// whoever reads it.
    #[inline(never)]
    pub fn odd(&self) -> bool {
        let bad = |acc, ok: fn(f64) -> bool| {
            self.terms
                .get(acc)
                .is_some_and(|t| !t.value.is_empty() && !t.float().is_some_and(ok))
        };
        bad("MS:1000511", |v| {
            (0.0..=MAX_LEVEL).contains(&v) && v.fract() == 0.0
        }) || bad("MS:1000285", |_| true)
            || self.broken
            || self.msn() && !self.terms.has("MS:1000511")
    }
    /// The points the item declares: the `arrayLength` its two main arrays both state (it overrides the default one), else `defaultArrayLength`.
    #[inline(never)]
    pub fn declared(&self) -> Option<usize> {
        let own = |accs: &[&str]| {
            self.arrays
                .iter()
                .find(|a| accs.iter().any(|x| a.terms.has(x)))
                .and_then(|a| a.length)
        };
        own(&["MS:1000514", "MS:1000595"])
            .filter(|n| own(&["MS:1000515", "MS:1000820", "MS:1000821", "MS:1000822"]) == Some(*n))
            .or(self.length)
    }
    /// +1, -1 or 0 (not said).
    #[inline(never)]
    pub fn polarity(&self) -> i8 {
        if self.terms.has("MS:1000130") {
            1
        } else if self.terms.has("MS:1000129") {
            -1
        } else {
            0
        }
    }
    #[inline(never)]
    pub fn profile(&self) -> bool {
        self.terms.has("MS:1000128")
    }
    /// The retention time of the first scan (its first `MS:1000016`) and its unit; NaN when its value is no number, 0 when it is empty.
    pub fn rt(&self) -> Option<(f64, RtUnit)> {
        let t = self.terms.get("MS:1000016")?;
        let none = if t.value.is_empty() { 0.0 } else { f64::NAN };
        Some((t.float().unwrap_or(none), RtUnit::of(t)))
    }
    /// The number of the combination term of a combined spectrum (`MS:1000571` sum, 573 median, 575 mean of spectra), `None` for no combination.
    pub fn combination(&self) -> Option<u16> {
        [571u16, 573, 575]
            .into_iter()
            .find(|n| self.terms.has(&format!("MS:1000{n}")))
    }
    /// The start time (minutes) of the last scan of a spectrum with several scans: where its time range ends.
    pub fn rt_end_minutes(&self) -> Option<f64> {
        // every scan has its time, so the last one is the last scan's own
        let n = self
            .terms
            .0
            .iter()
            .filter(|t| t.acc == "MS:1000016")
            .count();
        let t = self
            .terms
            .0
            .iter()
            .rfind(|t| t.acc == "MS:1000016")
            .filter(|_| self.scans > 1 && n == self.scans)?;
        Some(t.float().unwrap_or(0.0) * RtUnit::of(t).minutes())
    }
    /// Whether the header states a retention time (mzML does not require one); an empty value states nothing.
    pub fn states_time(&self) -> bool {
        (self.terms.get("MS:1000016")).is_some_and(|t| !t.value.is_empty())
    }
    /// Whether the header says something of its scan but not its retention time: a gap in a file whose other scans state one. An empty
    /// `<spectrum/>` says nothing, and a spectrum that declares no point has no data to place in time: nothing of them is lost.
    pub fn lacks_time(&self) -> bool {
        self.rt().is_none() && !self.terms.0.is_empty() && self.declared() != Some(0)
    }
    /// The retention time in minutes (0 when absent).
    #[inline(never)]
    pub fn rt_minutes(&self) -> f64 {
        self.rt().map_or(0.0, |(v, u)| v * u.minutes())
    }
    #[inline(never)]
    pub fn filter(&self) -> &str {
        self.terms
            .get("MS:1000512")
            .map_or("", |t| t.value.as_str())
    }
}

/// Where a param goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ctx {
    Item,
    Scan,
    Precursor,
    Product,
    Window,
    Ion,
    Activation,
    Array,
    Binary,
    Group,
    Other,
}

/// The terms kept in one list (an item, an array, a stage part, a group) and the precursors or products kept per item: lookups take the first
/// occurrence, so a file that repeats a param millions of times costs no more memory than a real header.
pub(crate) const MAX_TERMS: usize = 4096;
pub(crate) const MAX_STAGES: usize = 64;

/// The builder: feed it the tags of a file (or of a header text) and take each spectrum or chromatogram header at its end tag.
#[derive(Default)]
pub struct Reader<'g> {
    /// The groups known so far (borrowed from the file header, or collected while reading).
    pub groups: Cow<'g, Groups>,
    /// Keep the text of `<binary>` in `ArrayHead::text`.
    pub keep_binary: bool,
    stack: Vec<Ctx>,
    cur: Option<Head>,
    group: Option<(String, Vec<Term>)>,
    big: bool,
}

impl<'g> Reader<'g> {
    pub fn new(groups: &'g Groups) -> Reader<'g> {
        Reader {
            groups: Cow::Borrowed(groups),
            big: groups.big_endian,
            ..Reader::default()
        }
    }

    /// An open (or empty, `empty`) element `name` with its attributes.
    pub fn start(&mut self, name: &str, attrs: &[(&str, Cow<str>)], empty: bool) {
        let name = legacy::name(name);
        let get = |k: &str| attrs.iter().find(|(n, _)| *n == k).map(|(_, v)| v.as_ref());
        let top = self.stack.last().copied();
        if let Some(h) = self.cur.as_mut() {
            h.broken |= broken(name, get("accession"));
        }
        let ctx = match name {
            "mzML" => {
                self.big = legacy::big_endian(get("version"));
                Ctx::Other
            }
            "spectrum" | "chromatogram" => {
                let mut h = Head {
                    chromatogram: name == "chromatogram",
                    id: get("id").unwrap_or("").to_string(),
                    index: get("index").and_then(|v| v.trim().parse().ok()),
                    length: get("defaultArrayLength").and_then(|v| v.trim().parse().ok()),
                    ..Head::default()
                };
                legacy::level(&mut h, get("msLevel"));
                self.cur = Some(h);
                Ctx::Item
            }
            "referenceableParamGroup" => {
                self.group = Some((get("id").unwrap_or("").to_string(), Vec::new()));
                Ctx::Group
            }
            "cvParam" | "userParam" => {
                let t = Term::of(attrs, name == "userParam");
                self.put(t);
                Ctx::Other
            }
            "referenceableParamGroupRef" => {
                if let Some(g) = get("ref").and_then(|r| self.groups.get(r)) {
                    for t in g.clone() {
                        self.put(t);
                    }
                }
                Ctx::Other
            }
            _ if self.cur.is_none() => Ctx::Other,
            _ => self.item_tag(name, attrs, top),
        };
        if !empty {
            self.stack.push(ctx);
        } else if ctx == Ctx::Group {
            self.end_group();
        }
    }

    /// An element inside a spectrum or chromatogram (scans, precursors, products, arrays).
    #[inline(never)]
    fn item_tag(&mut self, name: &str, attrs: &[(&str, Cow<str>)], top: Option<Ctx>) -> Ctx {
        let get = |k: &str| attrs.iter().find(|(n, _)| *n == k).map(|(_, v)| v.as_ref());
        match name {
            "scanList" if top == Some(Ctx::Item) => Ctx::Scan,
            "scan" if top == Some(Ctx::Scan) => {
                let h = self.cur.as_mut().expect("in an item");
                if h.scans == 0 {
                    h.ic_ref = get("instrumentConfigurationRef").map(String::from);
                }
                h.scans += 1;
                Ctx::Scan
            }
            "scanWindowList" | "scanWindow" if top == Some(Ctx::Scan) => Ctx::Scan,
            "precursor" | "product" => {
                let h = self.cur.as_mut().expect("in an item");
                let st = Stage {
                    refer: get("spectrumRef").map(String::from),
                    ..Stage::default()
                };
                if name == "precursor" {
                    if h.precursors.len() < MAX_STAGES {
                        h.precursors.push(st);
                    }
                    Ctx::Precursor
                } else {
                    if h.products.len() < MAX_STAGES {
                        h.products.push(st);
                    }
                    Ctx::Product
                }
            }
            "isolationWindow" if matches!(top, Some(Ctx::Precursor | Ctx::Product)) => Ctx::Window,
            "selectedIon" if top == Some(Ctx::Precursor) => {
                let Some(st) = self.stage() else {
                    return Ctx::Other;
                };
                st.ions += 1;
                if st.ions == 1 {
                    Ctx::Ion
                } else {
                    Ctx::Other
                }
            }
            "activation" if top == Some(Ctx::Precursor) => Ctx::Activation,
            "selectedIonList" if top == Some(Ctx::Precursor) => Ctx::Precursor,
            "binaryDataArray" => {
                let h = self.cur.as_mut().expect("in an item");
                h.arrays.push(ArrayHead {
                    length: get("arrayLength").and_then(|v| v.trim().parse().ok()),
                    big_endian: self.big,
                    ..ArrayHead::default()
                });
                Ctx::Array
            }
            "binary" if top == Some(Ctx::Array) => Ctx::Binary,
            _ => Ctx::Other,
        }
    }

    /// The current precursor or product.
    fn stage(&mut self) -> Option<&mut Stage> {
        let h = self.cur.as_mut()?;
        let in_product = self
            .stack
            .iter()
            .rev()
            .find(|c| matches!(c, Ctx::Precursor | Ctx::Product))
            == Some(&Ctx::Product);
        if in_product {
            h.products.last_mut()
        } else {
            h.precursors.last_mut()
        }
    }

    /// Params where the reader stands (a cvParam, a userParam or a replayed group).
    fn put(&mut self, t: Term) {
        let ctx = self.stack.last().copied();
        let to = match ctx {
            Some(Ctx::Group) => self.group.as_mut().map(|(_, g)| g),
            Some(Ctx::Item | Ctx::Scan) => self.cur.as_mut().map(|h| &mut h.terms.0),
            Some(Ctx::Array) => self
                .cur
                .as_mut()
                .and_then(|h| h.arrays.last_mut())
                .map(|a| &mut a.terms.0),
            Some(c @ (Ctx::Window | Ctx::Ion | Ctx::Activation)) => self.stage().map(|st| {
                &mut match c {
                    Ctx::Window => &mut st.window,
                    Ctx::Ion => &mut st.ion,
                    _ => &mut st.activation,
                }
                .0
            }),
            _ => None,
        };
        if let Some(to) = to.filter(|to| to.len() < MAX_TERMS) {
            to.push(t);
        }
    }

    fn end_group(&mut self) {
        if let Some((id, g)) = self.group.take() {
            self.groups.to_mut().insert(id, g);
        }
    }

    /// Whether the reader stands inside a `<binary>` (where only `keep_binary` makes text count).
    pub fn in_binary(&self) -> bool {
        self.stack.last() == Some(&Ctx::Binary)
    }

    /// Character data: kept inside `<binary>` when `keep_binary`. An item has none elsewhere: there it is a tag that lost its `<`.
    pub fn text(&mut self, t: &str) {
        let binary = self.in_binary();
        let Some(h) = self.cur.as_mut() else { return };
        if !binary {
            h.broken |= !t.trim_ascii().is_empty();
        } else if self.keep_binary
            && let Some(a) = h.arrays.last_mut()
        {
            a.text.push_str(t);
        }
    }

    /// The end of element `name`: the finished header at `</spectrum>` or `</chromatogram>`.
    pub fn end(&mut self, name: &str) -> Option<Head> {
        let ctx = self.stack.pop();
        match ctx {
            Some(Ctx::Group) => self.end_group(),
            Some(Ctx::Item) if matches!(name, "spectrum" | "chromatogram") => {
                return self.cur.take();
            }
            _ => {}
        }
        None
    }

    /// The header being read (a text cut before its end tag).
    pub fn take(&mut self) -> Option<Head> {
        self.stack.clear();
        self.cur.take()
    }

    /// Feeds the tags of `text`.
    pub fn feed(&mut self, text: &str, mut each: impl FnMut(Head)) {
        for it in tags::items(text) {
            match it {
                tags::Item::Text(t) => self.text(&t),
                tags::Item::Tag(t) => {
                    match t.kind {
                        tags::Kind::Open => self.start(t.name, &t.attrs, false),
                        tags::Kind::Empty => self.start(t.name, &t.attrs, true),
                        tags::Kind::Close => {
                            if let Some(h) = self.end(t.name) {
                                each(h);
                            }
                        }
                    }
                    if let Some(h) = self.cur.as_mut() {
                        h.broken |= t.broken;
                    }
                }
            }
        }
    }
}

/// The groups defined in a file header text.
pub fn groups(header: &str) -> Groups {
    let mut r = Reader::default();
    r.feed(header, |_| {});
    let mut g = r.groups.into_owned();
    g.big_endian = r.big;
    g
}

/// The header of the one spectrum or chromatogram in `text` (cut anywhere after its start tag), with the file's `groups`.
pub fn parse(text: &str, groups: &Groups) -> Option<Head> {
    parse_with(text, groups, false)
}

/// `parse` that also keeps the text of each `<binary>` (`ArrayHead::text`), for the one item whose arrays are decoded.
pub fn parse_binary(text: &str, groups: &Groups) -> Option<Head> {
    parse_with(text, groups, true)
}

fn parse_with(text: &str, groups: &Groups, keep_binary: bool) -> Option<Head> {
    let mut r = Reader::new(groups);
    r.keep_binary = keep_binary;
    let mut out = None;
    r.feed(text, |h| out = out.take().or(Some(h)));
    out.or_else(|| r.take())
}

#[cfg(test)]
mod tests;
