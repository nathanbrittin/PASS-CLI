//! The rows of the scan table, one spectrum header at a time: from the headers of an mzML (`read`) or the headers `mzmlwrite` would write
//! for the scans of a `Lettore` (`mzidx_lettore`).

use crate::xmltree::markup as esc;
use std::collections::HashMap;
use std::sync::Arc;

use super::analyzer::analyzer_names;
use super::*;
use crate::mzmlwrite::Header;
use crate::spechead::{self, Groups, Stage};

/// A level and the key of a filter path (`path_key`).
type PathKey = (u8, Vec<(i64, String, u64)>);

/// What the file header says that the rows need: the analyzers of the instrument configurations and the default one, and `run.nce`.
#[derive(Debug, PartialEq)]
pub(super) struct Head {
    nce: bool,
    ic: Vec<(String, &'static str)>,
    default_ic: Option<String>,
    /// `count` of the `<spectrumList` that follows the `<run ` tag: what the file says it holds (0 when absent).
    declared: usize,
    /// The `referenceableParamGroup`s of the file header.
    groups: Groups,
    /// The size of a pixel of an imaging run (`pixels::SIZE`).
    pixel: Option<[f64; 2]>,
    lock_mass: Option<&'static str>,
}

impl Head {
    /// `head`: the text before `<run `; `run_text`: the text from `<run ` through `<spectrumList …>` (`run_end`).
    pub(super) fn parse(head: &str, run_text: &str) -> Head {
        let nce = head.contains("accession=\"MS:1000768\"");
        let mut ic: Vec<(String, &'static str)> = Vec::new();
        let mut from = 0;
        while let Some(i) = head[from..].find("<instrumentConfiguration") {
            let s = from + i;
            let after = &head[s + 24..];
            if !after.starts_with(char::is_whitespace) {
                from = s + 24;
                continue;
            }
            let Some(close) = after.find("</instrumentConfiguration>") else {
                break;
            };
            let block = &after[..close];
            from = s + 24 + close;
            let Some(id) = attr(block.split('>').next().unwrap_or(""), "id") else {
                continue;
            };
            ic.push((
                id.to_string(),
                analyzer_from_components(&analyzer_names(block)),
            ));
        }
        let default_ic = run_text
            .find("<run")
            .and_then(|p| {
                let t = &run_text[p..];
                let tag = &t[..t.find('>').unwrap_or(t.len())];
                attr(tag, "defaultInstrumentConfigurationRef").map(String::from)
            })
            .filter(|d| ic.iter().any(|(k, _)| k == d))
            .or_else(|| ic.first().map(|(k, _)| k.clone()));
        let declared = super::head_read::declared_count(run_text);
        let groups = if head.contains("referenceableParamGroup") {
            crate::spechead::groups(head)
        } else {
            Groups::new()
        };
        let pixel = super::pixels::size_of(|n| {
            let from = run_text.find(&format!("name=\"{n}\""))?;
            let tag = &run_text[from..];
            attr(&tag[..tag.find('>')?], "value")
        });
        Head {
            nce,
            ic,
            default_ic,
            declared,
            groups,
            pixel,
            lock_mass: None,
        }
    }

    /// What `parse` reads from the header `mzmlwrite` writes for `h`, without writing it: the instrument configurations (the analyzers are the
    /// `analyzer` components) and `run.nce`. `None` when a name has a character that the text would break on (the caller then goes through the text).
    pub(super) fn da_testata(h: &Header) -> Option<Head> {
        let bad = |t: &str| t.contains(['"', '<', '>']);
        let mut accs: Vec<&str> = Vec::new();
        let mut free: Vec<&str> = Vec::new();
        for (kind, acc, name) in &h.components {
            free.extend([kind.as_str(), name.as_str()]);
            accs.push(acc);
        }
        let sources = if h.sources.is_empty() {
            &[][..]
        } else {
            &h.source_cv[..]
        };
        for (a, n) in h.content.iter().chain(sources).chain(h.instrument.iter()) {
            accs.push(a);
            free.push(n);
        }
        for (a, _, _) in &h.extra_software {
            accs.push(a);
        }
        // a source with no terms of its own is written with those of its name: an mzXML that comes from a Thermo .raw has relative energies too
        if h.source_cv.is_empty() {
            for a in crate::mzmlwrite::terms_by_name(&h.sources) {
                accs.push(a);
            }
        }
        if accs.iter().chain(&free).any(|t| bad(t)) {
            return None;
        }
        let has_nce = accs.contains(&"MS:1000768");
        let of = |parts: &[(String, String, String)]| {
            let names = parts.iter().filter(|c| c.0 == "analyzer");
            let names: Vec<String> = names.map(|c| c.2.clone()).collect();
            analyzer_from_components(&names)
        };
        let mut ic = Vec::new();
        // a run read by several analyzers: a scan names its configuration (`SpectrumExtra::ic`)
        if h.configs.len() >= 2 {
            if h.configs.iter().flatten().any(|c| bad(&c.2)) {
                return None;
            }
            for (i, c) in h.configs.iter().enumerate() {
                ic.push((format!("IC{}", i + 1), of(c)));
            }
        }
        ic.push(("run".to_string(), of(&h.components)));
        let param = |n: &str| {
            let mut all = h.run_params.iter();
            all.find(|(k, _)| k == n).map(|(_, v)| v.as_str())
        };
        Some(Head {
            nce: has_nce,
            ic,
            default_ic: Some("run".to_string()),
            declared: 0,
            groups: Groups::new(),
            pixel: super::pixels::size_of(param),
            lock_mass: crate::lock_mass::state(param(crate::lock_mass::PARAM)),
        })
    }

    #[cfg(test)]
    pub(super) fn nce(&self) -> bool {
        self.nce
    }

    pub(super) fn analyzer(&self, filt: &str, icref: Option<&str>) -> &'static str {
        let tok = filt.split(' ').next().unwrap_or("").to_ascii_uppercase();
        if let Some(a) = ANALYZERS.iter().find(|a| **a == tok) {
            return a;
        }
        let look = |k: &str| self.ic.iter().find(|(n, _)| n == k).map(|(_, a)| *a);
        look(icref.unwrap_or(""))
            .or_else(|| look(self.default_ic.as_deref().unwrap_or("")))
            .unwrap_or("?")
    }
}

/// The rows of a table, one spectrum header at a time (the text from `<spectrum ` up to `<binaryDataArrayList`), linked to their parents by `finish`.
/// `read` feeds it the headers of an mzML; `mzidx_lettore` the headers `mzmlwrite` would write for the scans of a `Lettore`.
pub(crate) struct Rows {
    head: Head,
    rows: Vec<Row>,
    /// The text of the reference of a row to its parent, in the order of the rows (a list, not a map: less code in the `.wasm` modules).
    refs: Vec<(usize, Arc<str>)>,
    level_of: HashMap<Arc<str>, u8>,
    /// The texts that many rows repeat (filter strings, activation names): one allocation each. A map of the type of `level_of` (the value
    /// is not used), so the `.wasm` modules hold the code of one.
    pool: HashMap<Arc<str>, u8>,
    window: super::DeclaredWindow,
    /// Start and end of the optical (DAD/PDA, `MS:1000804`) spectra of the list: counted by `<spectrumList count>` but not scans.
    optical: Vec<(u64, u64)>,
    /// Rows whose header states a value that is no number (`spechead::Head::odd`), beside the ones `finished` finds by their NaN.
    odd: usize,
    /// Rows whose header states a retention time, and rows that lack one (their `rt` is NaN until `finish`) and are odd too.
    timed: usize,
    odd_untimed: usize,
    /// The first row lacks a time and nothing else: MSConvert states none for a SCIEX scan at 0.
    pub(super) from_zero: bool,
    pub(super) pixels: Pixels,
}

impl Rows {
    pub(super) fn with(head: Head) -> Rows {
        Rows {
            window: Default::default(),
            optical: Vec::new(),
            odd: 0,
            timed: 0,
            odd_untimed: 0,
            from_zero: false,
            pixels: Pixels {
                size: head.pixel,
                ..Pixels::default()
            },
            head,
            rows: Vec::new(),
            refs: Vec::new(),
            level_of: HashMap::new(),
            pool: HashMap::new(),
        }
    }

    /// Whether no scan states a retention time (mzML does not require one): the file has none, so no row is damaged for it. A time missing only in
    /// some scans is a gap, and their NaN counts them as damaged (`finished`).
    pub(super) fn no_times(&self) -> bool {
        !self.rows.is_empty() && self.timed == 0
    }

    /// `no_times`, with the times of such a file set to a 0 that stands for "not stated": `Table::no_times` tells it from a measured 0. In a file with
    /// times only the first scan can lack one and be at 0.
    fn settle_times(&mut self) -> bool {
        let none = self.no_times();
        let zeros = if none {
            self.rows.len()
        } else {
            usize::from(self.from_zero)
        };
        self.rows.iter_mut().take(zeros).for_each(|r| r.rt = 0.0);
        none
    }

    /// The rows with a header value that is no number, which their NaN does not count.
    pub(super) fn odd_rows(&self) -> usize {
        self.odd + if self.no_times() { self.odd_untimed } else { 0 }
    }

    /// The rows kept so far.
    pub(crate) fn len(&self) -> usize {
        self.rows.len()
    }

    /// Room for `n` more rows in one allocation (a vector that doubles holds the old and the new buffer together: the peak of a million-scan load).
    pub(crate) fn reserve(&mut self, n: usize) {
        self.rows.reserve_exact(n);
    }

    /// The shared allocation of a text that rows repeat.
    fn intern(&mut self, t: &str) -> Arc<str> {
        let known = self.pool.get_key_value(t).map(|(k, _)| k.clone());
        known.unwrap_or_else(|| {
            let a: Arc<str> = Arc::from(t);
            self.pool.insert(a.clone(), 0);
            a
        })
    }

    /// The text of a reference to another scan: the allocation of that scan's native id when it is already known (a precursor comes after its parent).
    fn shared(&self, t: &str) -> Arc<str> {
        self.level_of
            .get_key_value(t)
            .map_or_else(|| Arc::from(t), |(k, _)| k.clone())
    }

    /// The native id of a row, and the key of `level_of` for it: one allocation for both.
    fn native_id(&mut self, id: &str, level: u8) -> Arc<str> {
        let a: Arc<str> = Arc::from(id);
        self.level_of.insert(a.clone(), level);
        a
    }

    /// Level and polarity of the row added last: what the `.mzidx` builder groups the scan by (the text of an extra can say more than the scan does).
    pub(crate) fn last(&self) -> Option<(u8, i8)> {
        self.rows.last().map(|r| (r.level, r.polarity))
    }

    /// The total trace of the optical spectra, for a file whose chromatograms `list` have none (`mzmlhead/uvtrace.rs`).
    pub(super) fn uv_total(
        &self,
        list: &[crate::mzmlhead::Chrom],
    ) -> Option<crate::mzmlhead::Chrom> {
        crate::mzmlhead::Chrom::of_uv_spectra(list, &self.optical)
    }

    /// Whether the last row alone makes the file high-resolution (`Table::hr1` takes the rows of every MS1 scan).
    pub(crate) fn last_hr(&self) -> bool {
        self.rows.last().is_some_and(|r| super::is_hr(&[r]))
    }

    /// The facts of the row added last: what an XIC read straight from the scans needs (`readerxic`).
    pub(crate) fn last_facts(&self) -> Option<crate::readerxic::Facts> {
        let r = self.rows.last()?;
        Some(crate::readerxic::Facts {
            level: r.level,
            pol: r.polarity,
            rt: r.rt,
            an: r.an,
            res: r.res,
            profile: r.profile,
            lock: r.kind == Some(crate::idxread::LOCK),
            sim: crate::ionscale::has_sim(&r.filter) || r.kind == Some("ER"),
            filter: r.filter.to_string(),
        })
    }
}

impl Rows {
    /// Links every MSn row to its parent (`profile.py::link_parents`) and closes the table.
    /// `chromatograms`: the list of an mzML (`None` only for a vendor file, whose index carries none); `n_chromatograms` is its length for an mzML.
    pub(crate) fn finish(
        mut self,
        n_chromatograms: usize,
        chromatograms: Option<Vec<crate::mzmlhead::Chrom>>,
    ) -> Table {
        let no_times = self.settle_times();
        let Rows {
            head,
            mut rows,
            refs,
            level_of,
            pool,
            window,
            optical,
            pixels,
            ..
        } = self;
        // only reading needed them; the tables below are what the peak of this step is made of
        drop((level_of, pool));
        let by_native: HashMap<&str, usize> = rows
            .iter()
            .enumerate()
            .map(|(i, r)| (&*r.native, i))
            .collect();
        let mut parents: Vec<Option<usize>> = vec![None; rows.len()];
        let named = |i: usize| {
            let k = refs.binary_search_by_key(&i, |r| r.0).ok()?;
            by_native.get(&*refs[k].1).copied()
        };
        // the last MS1 row of each polarity (-1, 0, 1)
        let mut last: [Option<usize>; 3] = [None; 3];
        let sign = |p: i8| (p.signum() + 1) as usize;
        let aside = surveys::beside_the_survey(&rows);
        let is_aside = |s: &Row| {
            crate::functions::of_native(&s.native).is_some_and(|f| aside.contains(&(f, s.polarity)))
        };
        let mut last_path: HashMap<PathKey, usize> = HashMap::new();
        for (i, s) in rows.iter().enumerate() {
            if s.level == 1 {
                if !aside.is_empty() && is_aside(s) {
                    continue;
                }
                last[sign(s.polarity)] = Some(i);
                continue;
            }
            if s.level == 2 {
                parents[i] = named(i).or(last[sign(s.polarity)]).or(last[1]);
            } else if let Some(pa) = s.d().path.as_ref().filter(|_| s.filter.contains('@')) {
                // a path of the precursor list has its links there too
                parents[i] = last_path
                    .get(&(s.level - 1, path_key(&pa[..pa.len() - 1])))
                    .copied();
            } else {
                let j = named(i);
                parents[i] = j.filter(|&j| rows[j].level == s.level - 1);
            }
            if let Some(pa) = &s.d().path {
                last_path.insert((s.level, path_key(pa)), i);
            }
        }
        drop(by_native);
        for (r, p) in rows.iter_mut().zip(parents) {
            r.parent = p;
        }
        let hr1 = is_hr(&rows.iter().filter(|r| r.level == 1).collect::<Vec<_>>());
        Table {
            rows,
            nce: head.nce,
            hr1,
            n_chromatograms,
            chromatograms,
            window: window.span,
            // the list counts the optical spectra too: they are not scans, so a file that holds them all is not cut
            declared: head.declared.saturating_sub(optical.len()),
            optical,
            no_times,
            pixels,
            lock_mass: head.lock_mass,
        }
    }
}

impl Rows {
    /// One spectrum: `a`, `b` are its bytes in the mzML, `h` its header text (read by `spechead`, the reader every mzML path shares).
    pub(crate) fn spectrum(&mut self, a: u64, b: u64, h: &str) {
        let sh = spechead::parse(h, &self.head.groups).unwrap_or_default();
        // a spectrum of the optical detector is not a scan (`mzml_dad` takes it): its term is in the header, damaged or not, or in a param group
        let named = |t: &&str| super::find(h.as_bytes(), t.as_bytes()).is_some();
        if super::OPTICAL.iter().any(|t| named(t) || sh.terms.has(t)) {
            self.optical.push((a, b));
            return;
        }
        self.parsed(a, b, &sh);
    }

    /// `spectrum` of a header already read (or built as its text would be read: `mzmlwrite::spectrum_terms`).
    pub(crate) fn parsed(&mut self, a: u64, b: u64, sh: &spechead::Head) {
        let t = &sh.terms;
        let level = sh.level();
        self.window
            .note_span(t.float("MS:1000501").zip(t.float("MS:1000500")), level);
        let sim = level <= 1 && t.has("MS:1000582");
        let cv = t.get("MS:1001581").map(|c| c.value.as_str());
        let text = table_filter(sh.filter(), cv, sim);
        let filt = text.as_str();
        let mut m = if level > 1 {
            self.msn(sh, level, filt)
        } else {
            Msn::default()
        };
        if m.ce.is_none() {
            m.ce = t
                .float("MS:1000045")
                .or_else(|| sh.precursors.iter().find_map(Stage::energy))
                .or_else(|| t.user(crate::wiff::modes::CE_PARAM).and_then(float));
        }
        let res = t
            .float("MS:1000800")
            .or_else(|| t.user("opentfraw.resolution").and_then(float));
        // the table keeps a native id as the writer escapes it (the direct path's `esc` too)
        let native = if sh.id.is_empty() {
            self.intern("")
        } else {
            self.native_id(&esc(&sh.id), level)
        };
        let act = m.act.map(|a| self.intern(&a));
        let mut detail = Detail {
            precursor: m.prec,
            ce: m.ce,
            iso: m.iso,
            act,
            pint: m.pint,
            path: m.path,
            precs: m.precs,
            charge: m.charge,
        };
        detail.shrink();
        let row = Row {
            start: a,
            end: b,
            at: None,
            level,
            rt: if sh.lacks_time() {
                f64::NAN
            } else {
                sh.rt_minutes()
            },
            polarity: sh.polarity(),
            tic: crate::idxread::tic_cell(t.float("MS:1000285")),
            an: self.head.analyzer(filt, sh.ic_ref.as_deref()),
            kind: direct::kind_at(level, |acc| t.has(acc), filt).or_else(|| {
                t.user(crate::wiff::modes::SCAN_TYPE_PARAM)
                    .and_then(crate::wiff::modes::scan_type_named)
            }),
            mob: super::mobility_of_terms(t),
            fill: super::fill_of_terms(t),
            rt_end: sh.rt_end_minutes().filter(|_| sh.combination().is_some()),
            filter: self.intern(filt),
            profile: sh.profile(),
            parent: None,
            res,
            native,
            detail: (!detail.is_empty()).then(|| Box::new(detail)),
        };
        self.pixels.of_terms(self.rows.len(), t);
        let odd = sh.odd() && row.tic.is_finite();
        self.odd += usize::from(odd && row.rt.is_finite());
        self.odd_untimed += usize::from(odd && sh.lacks_time());
        self.timed += usize::from(sh.states_time());
        self.from_zero |= self.rows.is_empty() && sh.lacks_time() && !sh.odd();
        self.rows.push(row);
    }
}

impl Rows {
    /// From the header of a run, without writing it (`Head::da_testata`); `None` when the text would be needed.
    pub(crate) fn da_testata(h: &Header) -> Option<Rows> {
        Head::da_testata(h).map(Rows::with)
    }

    /// From the text of a document up to its first spectrum (the header `mzmlwrite` writes, with its `<run ` tag).
    pub(crate) fn from_head(doc: &[u8]) -> Rows {
        let at = find(doc, b"<run ");
        let head = String::from_utf8_lossy(&doc[..at.unwrap_or(200000.min(doc.len()))]);
        let lo = at.unwrap_or(0);
        let run_text = String::from_utf8_lossy(&doc[lo..super::head_read::run_end(doc, lo)]);
        Rows::with(Head::parse(&head, &run_text))
    }
}

#[path = "direct.rs"]
mod direct;
mod msn;
use msn::Msn;
mod stages;
pub(super) use direct::table_filter;
mod surveys;
#[cfg(test)]
mod tests_stages;
#[cfg(test)]
mod tests_surveys;
