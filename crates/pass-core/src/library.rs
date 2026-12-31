//! Spectral libraries (MSP and MGF) and the search of MS2 spectra against them.
//!
//! A library is read line by line. Every entry is prepared by the same
//! [`Preparer`] as the MS2 spectra of a run, so library and query peaks are
//! filtered identically. Entries are kept in precursor m/z order, and a
//! library index is a position in that order.
//!
//! A search is cut into block pairs ([`plan`]) that can be scored on any thread
//! ([`search_block`]) and merged in any order ([`Hits`]).

use crate::preprocess::Preparer;
use crate::similarity::{weigh, Scorer, Scratch, Weighted};
use crate::{Error, LevelParams, Metric, Params, RawSpectrum, Result, SpectrumSet, Tolerance};
use std::ops::Range;

/// A longer line means the input is not a text library.
const MAX_LINE_BYTES: usize = 4 << 20;
/// Precursor values further apart than this contradict each other.
const PRECURSOR_AGREEMENT: f64 = 0.01;
/// Query and library spectra per search job, at most.
const QUERY_BLOCK: usize = 256;
const LIBRARY_BLOCK: usize = 2048;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LibraryFormat {
    Msp,
    Mgf,
}

impl LibraryFormat {
    /// By the extension of the file name.
    pub fn from_file_name(name: &str) -> Result<Self> {
        let extension = name.rsplit_once('.').map(|(_, e)| e.to_ascii_lowercase());
        match extension.as_deref() {
            Some("msp") => Ok(Self::Msp),
            Some("mgf") => Ok(Self::Mgf),
            _ => Err(Error::Format("a spectral library must be an .msp or .mgf file".into())),
        }
    }
}

/// What a library says about one of its spectra. Absent fields are empty.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Compound {
    pub name: String,
    pub adduct: String,
    pub formula: String,
    pub smiles: String,
    pub inchikey: String,
    /// The entry's identifier in the database it comes from.
    pub accession: String,
    pub license: String,
}

#[derive(Debug, Clone, Default)]
pub struct Library {
    /// In step with `spectra`.
    pub compounds: Vec<Compound>,
    /// Prepared with the MS2 parameters, ascending by precursor m/z. A missing
    /// or contradictory precursor is 0.
    pub spectra: SpectrumSet,
    /// Malformed entries, which are not in the library.
    pub skipped: u32,
}

#[derive(Debug, Clone, Copy, Default)]
enum Precursor {
    #[default]
    Missing,
    Known(f64),
    /// Unreadable or contradictory values.
    Unusable,
}

impl Precursor {
    fn add(&mut self, text: &str) {
        let text = known(text);
        if text.is_empty() {
            return;
        }
        let value = match text.parse::<f64>() {
            Ok(v) if v.is_finite() && v > 0.0 => v,
            // Zero is a common placeholder for "not known".
            Ok(0.0) => return,
            _ => {
                *self = Precursor::Unusable;
                return;
            }
        };
        match *self {
            Precursor::Missing => *self = Precursor::Known(value),
            Precursor::Known(held) if (held - value).abs() > PRECURSOR_AGREEMENT => *self = Precursor::Unusable,
            _ => {}
        }
    }
}

/// An entry being read.
#[derive(Debug, Default)]
struct Entry {
    compound: Compound,
    /// MGF `TITLE`, the name of last resort.
    title: String,
    precursor: Precursor,
    /// `Parent=` of an MSP comment, used when no precursor field is given.
    parent: Precursor,
    /// Magnitude and sign, 0 when unknown.
    charge: (u8, i8),
    ion_mode: i8,
    /// `Num Peaks`.
    declared: Option<usize>,
    in_peaks: bool,
    broken: bool,
    mz: Vec<f64>,
    intensity: Vec<f32>,
}

/// Reads a library fed to it in chunks of any size.
pub struct LibraryReader {
    format: LibraryFormat,
    preparer: Preparer,
    compounds: Vec<Compound>,
    skipped: u32,
    entry: Option<Entry>,
    /// The start of a line that the next chunk continues.
    pending: Vec<u8>,
    first_line: bool,
}

impl LibraryReader {
    /// Entries are prepared as the MS2 spectra of a run under `params`, except
    /// for the absolute intensity floor: library intensities are only relative,
    /// so a floor in the counts of a run would remove most of their peaks.
    pub fn new(format: LibraryFormat, params: &Params) -> Self {
        let mut params = params.clone();
        params.ms2.min_intensity = 0.0;
        Self {
            format,
            preparer: Preparer::new(&params),
            compounds: Vec::new(),
            skipped: 0,
            entry: None,
            pending: Vec::new(),
            first_line: true,
        }
    }

    pub fn feed(&mut self, mut bytes: &[u8]) -> Result<()> {
        while let Some(end) = bytes.iter().position(|&b| b == b'\n') {
            let (head, tail) = (&bytes[..end], &bytes[end + 1..]);
            if self.pending.is_empty() {
                self.line(head)?;
            } else {
                let mut line = std::mem::take(&mut self.pending);
                line.extend_from_slice(head);
                self.line(&line)?;
                line.clear();
                self.pending = line;
            }
            bytes = tail;
        }
        self.pending.extend_from_slice(bytes);
        check_line_length(&self.pending)
    }

    /// Fails if the input held no usable entry.
    pub fn finish(mut self) -> Result<Library> {
        let last = std::mem::take(&mut self.pending);
        if !last.is_empty() {
            self.line(&last)?;
        }
        match self.format {
            LibraryFormat::Msp => self.finish_entry(),
            // Without `END IONS` the entry is cut off.
            LibraryFormat::Mgf => {
                if self.entry.take().is_some() {
                    self.skipped += 1;
                }
            }
        }
        if self.compounds.is_empty() {
            return Err(Error::Format(format!(
                "no usable spectrum was found in the library ({} malformed entries)",
                self.skipped
            )));
        }
        let spectra = self.preparer.finish(None).ms2;
        let mut order: Vec<u32> = (0..spectra.len() as u32).collect();
        order.sort_by(|&a, &b| {
            spectra.meta[a as usize]
                .precursor_mz
                .total_cmp(&spectra.meta[b as usize].precursor_mz)
        });
        let compounds = order
            .iter()
            .map(|&i| std::mem::take(&mut self.compounds[i as usize]))
            .collect();
        Ok(Library {
            compounds,
            spectra: spectra.select(&order),
            skipped: self.skipped,
        })
    }

    fn line(&mut self, bytes: &[u8]) -> Result<()> {
        check_line_length(bytes)?;
        let bytes = if std::mem::take(&mut self.first_line) {
            bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes)
        } else {
            bytes
        };
        let text = String::from_utf8_lossy(bytes);
        let line = text.trim();
        match self.format {
            LibraryFormat::Msp => self.msp_line(line),
            LibraryFormat::Mgf => self.mgf_line(line),
        }
        Ok(())
    }

    fn msp_line(&mut self, line: &str) {
        if line.is_empty() {
            // Ends an entry once its peaks have begun.
            if self.entry.as_ref().is_some_and(|e| e.in_peaks) {
                self.finish_entry();
            }
            return;
        }
        let field = line.split_once(':').map(|(key, value)| (normalise(key), value.trim()));
        if let Some((key, value)) = &field {
            if key == "name" {
                let complete = |e: &Entry| e.in_peaks || !e.compound.name.is_empty();
                if self.entry.as_ref().is_some_and(complete) {
                    self.finish_entry();
                }
                self.entry.get_or_insert_default().compound.name = (*value).to_owned();
                return;
            }
        }
        if self.entry.is_none() && line.starts_with('#') {
            return;
        }
        let entry = self.entry.get_or_insert_default();
        let starts_a_number = line.starts_with(|c: char| c.is_ascii_digit() || c == '(');
        if entry.in_peaks || starts_a_number {
            // Peaks before `Num Peaks` make the entry malformed.
            entry.broken |= !entry.in_peaks || !push_peaks(line, &mut entry.mz, &mut entry.intensity);
            entry.in_peaks = true;
            return;
        }
        let Some((key, value)) = field else {
            entry.broken = true;
            return;
        };
        match key.as_str() {
            "numpeaks" => {
                entry.declared = value.parse().ok();
                entry.broken |= entry.declared.is_none();
                entry.in_peaks = true;
            }
            "precursormz" | "pepmass" => entry.precursor.add(value),
            "comment" | "comments" => comment_fields(value, entry),
            _ => common_field(&key, value, entry),
        }
    }

    fn mgf_line(&mut self, line: &str) {
        if line.is_empty() || line.starts_with(['#', ';', '!', '/']) {
            return;
        }
        if line.eq_ignore_ascii_case("BEGIN IONS") {
            if self.entry.replace(Entry::default()).is_some() {
                self.skipped += 1;
            }
            return;
        }
        if line.eq_ignore_ascii_case("END IONS") {
            self.finish_entry();
            return;
        }
        // Lines outside an ion block are settings of the search engine.
        let Some(entry) = &mut self.entry else {
            return;
        };
        let header = line.starts_with(|c: char| c.is_ascii_alphabetic());
        match line.split_once('=').filter(|_| header) {
            Some((key, value)) => {
                let (key, value) = (normalise(key), value.trim());
                match key.as_str() {
                    "name" | "compoundname" => entry.compound.name = value.to_owned(),
                    "title" => entry.title = value.to_owned(),
                    // `PEPMASS=m/z [intensity]`.
                    "pepmass" => entry
                        .precursor
                        .add(value.split_ascii_whitespace().next().unwrap_or(value)),
                    "precursormz" => entry.precursor.add(value),
                    _ => common_field(&key, value, entry),
                }
            }
            None => entry.broken |= !push_peaks(line, &mut entry.mz, &mut entry.intensity),
        }
    }

    fn finish_entry(&mut self) {
        let Some(mut entry) = self.entry.take() else {
            return;
        };
        if entry.compound.name.is_empty() && self.format == LibraryFormat::Mgf {
            entry.compound.name = if entry.title.is_empty() {
                format!("entry {}", self.compounds.len() + self.skipped as usize + 1)
            } else {
                entry.title
            };
        }
        let complete = !entry.broken
            && !entry.compound.name.is_empty()
            && entry.intensity.iter().any(|&h| h > 0.0)
            && entry.declared.is_none_or(|n| n == entry.mz.len());
        if !complete {
            self.skipped += 1;
            return;
        }
        let precursor = match (entry.precursor, entry.parent) {
            (Precursor::Known(mz), _) | (Precursor::Missing, Precursor::Known(mz)) => mz as f32,
            _ => 0.0,
        };
        let (adduct_charge, adduct_sign) = adduct_charge(&entry.compound.adduct);
        let (charge, charge_sign) = entry.charge;
        let polarity = [entry.ion_mode, adduct_sign, charge_sign]
            .into_iter()
            .find(|&p| p != 0)
            .unwrap_or(0);
        self.preparer.push(RawSpectrum {
            ms_level: 2,
            precursor_mz: precursor,
            // An unknown charge is preprocessed as multiply charged (only the
            // precursor window is removed). Assuming charge 1 would delete
            // fragments above the precursor that a charge-2 query keeps.
            charge: match (charge, adduct_charge) {
                (0, 0) => 2,
                (0, z) | (z, _) => z,
            },
            polarity,
            mz: entry.mz,
            intensity: entry.intensity,
            ..Default::default()
        });
        self.compounds.push(entry.compound);
    }
}

fn check_line_length(line: &[u8]) -> Result<()> {
    if line.len() > MAX_LINE_BYTES {
        return Err(Error::Format(
            "the library has a line longer than 4 MB; it is not an MSP or MGF file".into(),
        ));
    }
    Ok(())
}

/// Lower case, letters and digits only, so that `Precursor_mz`, `PRECURSORMZ`
/// and `Precursor m/z` are one key.
fn normalise(key: &str) -> String {
    key.chars()
        .filter(char::is_ascii_alphanumeric)
        .map(|c| c.to_ascii_lowercase())
        .collect()
}

fn known(value: &str) -> &str {
    let value = value.trim();
    let placeholder = ["n/a", "na", "null", "none", "-"];
    if placeholder.iter().any(|p| value.eq_ignore_ascii_case(p)) {
        ""
    } else {
        value
    }
}

/// Keeps the first non-empty value.
fn fill(target: &mut String, value: &str) {
    if target.is_empty() {
        known(value).clone_into(target);
    }
}

/// Fields that MSP and MGF spell alike once normalised.
fn common_field(key: &str, value: &str, entry: &mut Entry) {
    match key {
        "precursortype" | "adduct" => fill(&mut entry.compound.adduct, value),
        "formula" | "molecularformula" => fill(&mut entry.compound.formula, value),
        "smiles" => fill(&mut entry.compound.smiles, value),
        // GNPS calls the InChIKey `INCHIAUX`.
        "inchikey" | "inchiaux" => fill(&mut entry.compound.inchikey, value),
        // MassBank writes `DB#`, GNPS `SPECTRUMID`.
        "db" | "accession" | "spectrumid" => fill(&mut entry.compound.accession, value),
        "license" => fill(&mut entry.compound.license, value),
        "ionmode" | "ionpolarity" | "polarity" => {
            entry.ion_mode = match known(value).chars().next() {
                Some('p' | 'P' | '+') => 1,
                Some('n' | 'N' | '-') => -1,
                _ => entry.ion_mode,
            }
        }
        "charge" => entry.charge = parse_charge(value),
        _ => {}
    }
}

/// `key=value` pairs of an MSP comment, quoted (MoNA) or not (NIST).
fn comment_fields(comment: &str, entry: &mut Entry) {
    let mut field = |token: &str| {
        let Some((key, value)) = token.split_once('=') else {
            return;
        };
        match normalise(key).as_str() {
            "smiles" | "computedsmiles" => fill(&mut entry.compound.smiles, value),
            "inchikey" => fill(&mut entry.compound.inchikey, value),
            "accession" => fill(&mut entry.compound.accession, value),
            "license" => fill(&mut entry.compound.license, value),
            "parent" => entry.parent.add(value),
            _ => {}
        }
    };
    for (i, part) in comment.split('"').enumerate() {
        if i % 2 == 1 {
            field(part);
        } else {
            part.split_ascii_whitespace().for_each(&mut field);
        }
    }
}

/// `2+`, `1-`, `+2`, `3`. Anything else, such as `2+ and 3+`, is unknown.
pub(crate) fn parse_charge(value: &str) -> (u8, i8) {
    let value = value.trim();
    let sign = if value.starts_with('+') || value.ends_with('+') {
        1
    } else if value.starts_with('-') || value.ends_with('-') {
        -1
    } else {
        0
    };
    match value.trim_matches(['+', '-']).parse::<u8>() {
        Ok(charge) if charge > 0 => (charge, sign),
        _ => (0, 0),
    }
}

/// Charge written after the bracket of an adduct: `[M+H]+`, `[M-2H]2-`.
fn adduct_charge(adduct: &str) -> (u8, i8) {
    let suffix = adduct.rsplit_once(']').map_or("", |(_, s)| s.trim());
    match suffix {
        // `[M+2H]++`: the signs are the charge.
        "++" => (2, 1),
        "--" => (2, -1),
        "+++" => (3, 1),
        "---" => (3, -1),
        "+" => (1, 1),
        "-" => (1, -1),
        _ if suffix.ends_with(['+', '-']) => parse_charge(suffix),
        // Without brackets only the sign is read, as in `M+H]+` or `M+`.
        _ => match adduct.trim().chars().next_back() {
            Some('+') => (0, 1),
            Some('-') => (0, -1),
            _ => (0, 0),
        },
    }
}

/// Peaks of one line: `mz intensity`, several separated by `;`, with optional
/// quoted annotations. False if the line is not that.
pub(crate) fn push_peaks(line: &str, mz: &mut Vec<f64>, intensity: &mut Vec<f32>) -> bool {
    let unquoted;
    let line = if line.contains('"') {
        unquoted = line.split('"').step_by(2).collect::<Vec<_>>().join(" ");
        unquoted.as_str()
    } else {
        line
    };
    for peak in line.split(';') {
        let mut tokens = peak
            .split(|c: char| c.is_ascii_whitespace() || c == '(' || c == ')')
            .filter(|t| !t.is_empty());
        let Some(first) = tokens.next() else {
            continue;
        };
        let pair = match first.split_once([':', ',']) {
            Some((m, h)) if !h.is_empty() => Some((m, h)),
            _ => tokens.next().map(|h| (first.trim_end_matches([':', ',']), h)),
        };
        let Some((Ok(m), Ok(h))) = pair.map(|(m, h)| (m.parse::<f64>(), h.parse::<f32>())) else {
            return false;
        };
        if !(m.is_finite() && m > 0.0 && h.is_finite() && h >= 0.0) {
            return false;
        }
        mz.push(m);
        intensity.push(h);
    }
    true
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SearchParams {
    /// Precursor window `max(da, mz * ppm * 1e-6)`, ignored by modified metrics.
    pub precursor_da: f32,
    pub precursor_ppm: f32,
    pub min_score: f32,
    /// A hit always shares at least one peak.
    pub min_matched: u32,
    /// Hits kept per query.
    pub top_k: u32,
}

impl SearchParams {
    pub fn validate(&self) -> Result<()> {
        let valid = |v: f32| v.is_finite() && v >= 0.0;
        if !valid(self.precursor_da) || !valid(self.precursor_ppm) {
            return Err(Error::InvalidParams("the precursor tolerances must be >= 0".into()));
        }
        if !(0.0..=1.0).contains(&self.min_score) || self.top_k == 0 {
            return Err(Error::InvalidParams(
                "the minimum score must be in [0, 1] and at least 1 hit kept".into(),
            ));
        }
        Ok(())
    }

    fn window(&self) -> Tolerance {
        Tolerance {
            da: self.precursor_da,
            ppm: self.precursor_ppm,
        }
    }
}

/// `query` and `library` index whatever the producing function says.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hit {
    pub query: u32,
    pub library: u32,
    pub score: f32,
    pub matched: u32,
}

/// Keeps `list` sorted best first (ties by library index) and at most `k` long.
fn offer(list: &mut Vec<Hit>, k: usize, hit: Hit) {
    let better = |a: &Hit, b: &Hit| a.score > b.score || (a.score == b.score && a.library < b.library);
    if list.len() >= k && !list.last().is_some_and(|last| better(&hit, last)) {
        return;
    }
    let at = list.partition_point(|h| better(h, &hit));
    list.truncate(k.saturating_sub(1));
    list.insert(at, hit);
}

/// One block pair: ranges of [`Plan::queries`] and of the library.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Job {
    pub queries: Range<usize>,
    pub library: Range<usize>,
}

impl Job {
    /// Comparisons the job covers, for progress.
    pub fn pairs(&self) -> u64 {
        self.queries.len() as u64 * self.library.len() as u64
    }
}

#[derive(Debug, Clone, Default)]
pub struct Plan {
    /// The query spectra to search, ascending by precursor m/z. Without a
    /// modified metric, spectra with no precursor are left out.
    pub queries: SpectrumSet,
    /// Position of each of `queries` in the set that was given.
    pub source: Vec<u32>,
    pub jobs: Vec<Job>,
}

/// Cut the search of `queries` (prepared MS2 spectra) into jobs. Modified
/// metrics compare everything (analog search); the others only the library
/// entries within the precursor window.
pub fn plan(queries: &SpectrumSet, library: &Library, metric: Metric, params: &SearchParams) -> Plan {
    let precursor = |i: u32| queries.meta[i as usize].precursor_mz;
    let mut source: Vec<u32> = (0..queries.len() as u32)
        .filter(|&i| metric.modified || precursor(i) > 0.0)
        .collect();
    source.sort_by(|&a, &b| precursor(a).total_cmp(&precursor(b)));
    let ordered = queries.select(&source);
    let size = library.spectra.len();

    let mut jobs = Vec::new();
    if metric.modified {
        for q in (0..source.len()).step_by(QUERY_BLOCK) {
            let queries = q..source.len().min(q + QUERY_BLOCK);
            for l in (0..size).step_by(LIBRARY_BLOCK) {
                jobs.push(Job {
                    queries: queries.clone(),
                    library: l..size.min(l + LIBRARY_BLOCK),
                });
            }
        }
    } else {
        let window = params.window();
        let meta = &library.spectra.meta;
        // Generous bounds: `search_block` applies the exact test.
        let candidates = |mz: f32| {
            let margin = 2.0 * window.at(mz) + mz * f32::EPSILON;
            let low = (mz - margin).max(f32::MIN_POSITIVE);
            let start = meta.partition_point(|m| m.precursor_mz < low);
            let end = meta.partition_point(|m| m.precursor_mz <= mz + margin);
            start..end.max(start)
        };
        let mut q = 0;
        while q < source.len() {
            let mut range = candidates(ordered.meta[q].precursor_mz);
            let mut next = q + 1;
            // Take in the following queries while their candidates fit.
            while next < source.len() && next - q < QUERY_BLOCK {
                let more = candidates(ordered.meta[next].precursor_mz);
                let joined = range.start.min(more.start)..range.end.max(more.end);
                if joined.len() > LIBRARY_BLOCK {
                    break;
                }
                range = joined;
                next += 1;
            }
            for l in range.clone().step_by(LIBRARY_BLOCK) {
                jobs.push(Job {
                    queries: q..next,
                    library: l..range.end.min(l + LIBRARY_BLOCK),
                });
            }
            q = next;
        }
    }
    Plan {
        queries: ordered,
        source,
        jobs,
    }
}

/// The best hits of every query of a block among the library spectra of a
/// block. `query` and `library` are positions within the blocks. Unless the
/// metric is modified, a pair needs both precursors, within the window.
/// Spectra of opposite polarity score 0 and so are never hits.
pub fn search_block(scorer: &Scorer, queries: &Weighted, library: &Weighted, params: &SearchParams) -> Vec<Hit> {
    let window = params.window();
    let min_matched = params.min_matched.max(1);
    let mut scratch = Scratch::default();
    let mut hits = Vec::new();
    let mut best = Vec::new();
    for (i, &query_mz) in queries.precursor_mz.iter().enumerate() {
        for (j, &library_mz) in library.precursor_mz.iter().enumerate() {
            let allowed = scorer.metric.modified
                || (query_mz > 0.0
                    && library_mz > 0.0
                    && (query_mz - library_mz).abs() <= window.at(query_mz.max(library_mz)));
            if !allowed {
                continue;
            }
            let score = scorer.score(queries, i, library, j, &mut scratch);
            if score.matched >= min_matched && score.value >= params.min_score {
                let hit = Hit {
                    query: i as u32,
                    library: j as u32,
                    score: score.value,
                    matched: score.matched,
                };
                offer(&mut best, params.top_k as usize, hit);
            }
        }
        hits.append(&mut best);
    }
    hits
}

/// Merges the results of the jobs of one [`Plan`].
#[derive(Debug, Clone, Default)]
pub struct Hits {
    top_k: usize,
    per_query: Vec<Vec<Hit>>,
}

impl Hits {
    pub fn new(plan: &Plan, params: &SearchParams) -> Self {
        Self {
            top_k: params.top_k as usize,
            per_query: vec![Vec::new(); plan.source.len()],
        }
    }

    /// `block` is what [`search_block`] returned for `job`. Entries outside the
    /// job are ignored.
    pub fn add(&mut self, job: &Job, block: &[Hit]) {
        for hit in block {
            let query = job.queries.start + hit.query as usize;
            if query >= job.queries.end || hit.library as usize >= job.library.len() {
                continue;
            }
            if let Some(list) = self.per_query.get_mut(query) {
                let library = job.library.start as u32 + hit.library;
                offer(list, self.top_k, Hit { library, ..*hit });
            }
        }
    }

    /// All hits, with `query` the position in the set given to [`plan`]; sorted
    /// by query, best first.
    pub fn finish(self, plan: &Plan) -> Vec<Hit> {
        let mut hits: Vec<Hit> = self
            .per_query
            .into_iter()
            .zip(&plan.source)
            .flat_map(|(list, &query)| list.into_iter().map(move |h| Hit { query, ..h }))
            .collect();
        // Stable, so the hits of one query keep their order.
        hits.sort_by_key(|h| h.query);
        hits
    }
}

/// How well one hit is supported beyond its score.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Evidence {
    /// The score with the query reduced to the peaks that match the library
    /// entry, so that peaks of co-isolated ions do not count against it.
    pub reverse: f32,
    /// Fraction of the query intensity carried by matched peaks.
    pub explained: f32,
}

/// [`Evidence`] for each of `hits`, whose `query` indexes `queries` (the set
/// given to [`plan`]). Cheapest when the hits of one query are consecutive.
///
/// # Panics
/// If a hit indexes beyond `queries` or the library.
pub fn evidence(
    queries: &SpectrumSet,
    library: &Library,
    hits: &[Hit],
    metric: Metric,
    level: &LevelParams,
) -> Vec<Evidence> {
    let scorer = Scorer {
        metric,
        tolerance: level.tolerance,
    };
    let sum = |values: &[f32]| values.iter().map(|&v| f64::from(v)).sum::<f64>();
    let mut scratch = Scratch::default();
    let mut evidence = Vec::with_capacity(hits.len());
    let (mut matched_mz, mut matched_intensity) = (Vec::new(), Vec::new());
    for of_query in hits.chunk_by(|a, b| a.query == b.query) {
        let q = of_query[0].query as usize;
        let query = weigh(&queries.slice(q..q + 1), metric, level);
        let (mz, intensity) = queries.peaks(q);
        let total = sum(intensity);
        for hit in of_query {
            let e = hit.library as usize;
            let entry = weigh(&library.spectra.slice(e..e + 1), metric, level);
            let (_, matches) = scorer.matches(&query, 0, &entry, 0, &mut scratch);

            matched_mz.clear();
            matched_intensity.clear();
            // Ascending by query peak, as `matches` returns them.
            for m in &matches {
                matched_mz.push(mz[m.a as usize]);
                matched_intensity.push(intensity[m.a as usize]);
            }
            let mut matched = SpectrumSet::default();
            matched.push(queries.meta[q], &matched_mz, &matched_intensity);
            evidence.push(Evidence {
                reverse: scorer
                    .score(&weigh(&matched, metric, level), 0, &entry, 0, &mut scratch)
                    .value,
                explained: if total > 0.0 {
                    (sum(&matched_intensity) / total) as f32
                } else {
                    0.0
                },
            });
        }
    }
    evidence
}

/// [`plan`], [`search_block`] and [`Hits`] on the calling thread.
pub fn search(
    queries: &SpectrumSet,
    library: &Library,
    metric: Metric,
    level: &LevelParams,
    params: &SearchParams,
) -> Result<Vec<Hit>> {
    params.validate()?;
    let plan = plan(queries, library, metric, params);
    let scorer = Scorer {
        metric,
        tolerance: level.tolerance,
    };
    let mut hits = Hits::new(&plan, params);
    for job in &plan.jobs {
        let queries = weigh(&plan.queries.slice(job.queries.clone()), metric, level);
        let entries = weigh(&library.spectra.slice(job.library.clone()), metric, level);
        hits.add(job, &search_block(&scorer, &queries, &entries, params));
    }
    Ok(hits.finish(&plan))
}
