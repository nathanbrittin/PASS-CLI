//! Spectral library loading and search.
//!
//! The core worker reads the library ([`LibraryParser`]), plans a [`Search`]
//! and merges the results of its jobs, which the score workers compute with
//! [`search_block`].

use crate::{decode, error, matched_pair, parse_metric, scoring, Pair, Session};
use pass_core::library::{self, Evidence, Hit, Hits, Library, LibraryFormat, LibraryReader, Plan, SearchParams};
use pass_core::similarity::{weigh, Scorer};
use pass_core::{LevelParams, Metric, Params, SpectrumSet};
use std::rc::Rc;
use wasm_bindgen::prelude::*;

/// Words per hit in the result of [`search_block`].
const HIT_WORDS: usize = 4;

#[wasm_bindgen]
pub struct LibraryParser {
    reader: LibraryReader,
}

#[wasm_bindgen]
impl LibraryParser {
    /// `params_json` holds the parameters of the loaded run; the defaults are
    /// used without one.
    #[wasm_bindgen(constructor)]
    pub fn new(file_name: &str, params_json: Option<String>) -> Result<LibraryParser, JsError> {
        let params = match params_json {
            Some(json) => serde_json::from_str(&json).map_err(error)?,
            None => Params::default(),
        };
        let format = LibraryFormat::from_file_name(file_name).map_err(error)?;
        Ok(LibraryParser {
            reader: LibraryReader::new(format, &params),
        })
    }

    pub fn feed(&mut self, chunk: &[u8]) -> Result<(), JsError> {
        self.reader.feed(chunk).map_err(error)
    }

    pub fn finish(self) -> Result<SpectralLibrary, JsError> {
        Ok(SpectralLibrary {
            library: Rc::new(self.reader.finish().map_err(error)?),
        })
    }
}

/// A prepared library; a library index is a position in it.
#[wasm_bindgen]
pub struct SpectralLibrary {
    library: Rc<Library>,
}

impl SpectralLibrary {
    fn entry(&self, index: u32) -> Result<usize, JsError> {
        let index = index as usize;
        if index < self.library.compounds.len() {
            Ok(index)
        } else {
            Err(error("library entry out of range"))
        }
    }
}

#[wasm_bindgen]
impl SpectralLibrary {
    pub fn entries(&self) -> u32 {
        self.library.compounds.len() as u32
    }

    pub fn skipped(&self) -> u32 {
        self.library.skipped
    }

    pub fn name(&self, index: u32) -> Result<String, JsError> {
        Ok(self.library.compounds[self.entry(index)?].name.clone())
    }

    /// Empty when the entry gives none.
    pub fn smiles(&self, index: u32) -> Result<String, JsError> {
        Ok(self.library.compounds[self.entry(index)?].smiles.clone())
    }

    pub fn formula(&self, index: u32) -> Result<String, JsError> {
        Ok(self.library.compounds[self.entry(index)?].formula.clone())
    }

    /// The ion form as the library writes it, or empty.
    pub fn adduct(&self, index: u32) -> Result<String, JsError> {
        Ok(self.library.compounds[self.entry(index)?].adduct.clone())
    }

    pub fn inchikey(&self, index: u32) -> Result<String, JsError> {
        Ok(self.library.compounds[self.entry(index)?].inchikey.clone())
    }

    #[wasm_bindgen(js_name = precursorMz)]
    pub fn precursor_mz(&self, index: u32) -> Result<f32, JsError> {
        Ok(self.library.spectra.meta[self.entry(index)?].precursor_mz)
    }

    pub fn mz(&self, index: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.library.spectra.peaks(self.entry(index)?).0.to_vec())
    }

    pub fn intensity(&self, index: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.library.spectra.peaks(self.entry(index)?).1.to_vec())
    }
}

impl Session {
    /// Position in the MS2 level of the spectrum with this acquisition index.
    fn query(&self, index: u32) -> Result<usize, JsError> {
        self.ms2_ids
            .binary_search(&index)
            .map_err(|_| error("this is not an MS2 spectrum with peaks"))
    }
}

#[wasm_bindgen]
impl Session {
    #[wasm_bindgen(js_name = queryLabel)]
    pub fn query_label(&self, index: u32) -> Result<String, JsError> {
        Ok(self.at(2).labels[self.query(index)?].clone())
    }

    /// Prepared peaks of an MS2 spectrum, as searched.
    #[wasm_bindgen(js_name = queryMz)]
    pub fn query_mz(&self, index: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.at(2).set.peaks(self.query(index)?).0.to_vec())
    }

    #[wasm_bindgen(js_name = queryIntensity)]
    pub fn query_intensity(&self, index: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.at(2).set.peaks(self.query(index)?).1.to_vec())
    }

    /// Retention time in minutes of an MS2 spectrum.
    #[wasm_bindgen(js_name = queryRt)]
    pub fn query_rt(&self, index: u32) -> Result<f32, JsError> {
        Ok(self.at(2).set.meta[self.query(index)?].rt_s / 60.0)
    }

    #[wasm_bindgen(js_name = queryPrecursorMz)]
    pub fn query_precursor_mz(&self, index: u32) -> Result<f32, JsError> {
        Ok(self.at(2).set.meta[self.query(index)?].precursor_mz)
    }

    /// An MS2 spectrum (`a`) against a library entry (`b`).
    #[wasm_bindgen(js_name = libraryMatch)]
    pub fn library_match(
        &self,
        library: &SpectralLibrary,
        query: u32,
        entry: u32,
        metric: &str,
    ) -> Result<Pair, JsError> {
        let metric = parse_metric(metric)?;
        let level = self.params.level(2);
        let mut both = self.at(2).set.select(&[self.query(query)? as u32]);
        let entry = library.entry(entry)?;
        let spectra = &library.library.spectra;
        let (mz, intensity) = spectra.peaks(entry);
        both.push(spectra.meta[entry], mz, intensity);
        let scorer = Scorer {
            metric,
            tolerance: level.tolerance,
        };
        Ok(matched_pair(&scorer, &weigh(&both, metric, level)))
    }
}

/// A search of the MS2 spectra of a run against a library, job by job.
#[wasm_bindgen]
pub struct Search {
    library: Rc<Library>,
    /// The prepared MS2 spectra of the run.
    queries: Rc<SpectrumSet>,
    metric: Metric,
    plan: Plan,
    hits: Hits,
    level: LevelParams,
    /// Acquisition index of each MS2 spectrum.
    ids: Vec<u32>,
}

#[wasm_bindgen]
impl Search {
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        session: &Session,
        library: &SpectralLibrary,
        metric: &str,
        precursor_da: f32,
        precursor_ppm: f32,
        min_score: f32,
        min_matched: u32,
        top_k: u32,
    ) -> Result<Search, JsError> {
        let metric = parse_metric(metric)?;
        let params = SearchParams {
            precursor_da,
            precursor_ppm,
            min_score,
            min_matched,
            top_k,
        };
        params.validate().map_err(error)?;
        let plan = library::plan(&session.at(2).set, &library.library, metric, &params);
        Ok(Search {
            library: Rc::clone(&library.library),
            queries: Rc::clone(&session.at(2).set),
            metric,
            hits: Hits::new(&plan, &params),
            plan,
            level: session.params.level(2).clone(),
            ids: session.ms2_ids.clone(),
        })
    }

    /// Spectra being searched.
    pub fn queries(&self) -> u32 {
        self.plan.source.len() as u32
    }

    pub fn jobs(&self) -> u32 {
        self.plan.jobs.len() as u32
    }

    /// Comparisons of job `i`, for progress.
    pub fn pairs(&self, i: u32) -> f64 {
        self.plan.jobs.get(i as usize).map_or(0.0, |job| job.pairs() as f64)
    }

    #[wasm_bindgen(js_name = levelJson)]
    pub fn level_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&self.level).map_err(error)
    }

    #[wasm_bindgen(js_name = queryBytes)]
    pub fn query_bytes(&self, i: u32) -> Result<Vec<u8>, JsError> {
        let job = self
            .plan
            .jobs
            .get(i as usize)
            .ok_or_else(|| error("no such search job"))?;
        Ok(self.plan.queries.slice(job.queries.clone()).to_bytes())
    }

    #[wasm_bindgen(js_name = libraryBytes)]
    pub fn library_bytes(&self, i: u32) -> Result<Vec<u8>, JsError> {
        let job = self
            .plan
            .jobs
            .get(i as usize)
            .ok_or_else(|| error("no such search job"))?;
        Ok(self.library.spectra.slice(job.library.clone()).to_bytes())
    }

    /// Merge what [`search_block`] returned for job `i`.
    pub fn add(&mut self, i: u32, block: &[u32]) -> Result<(), JsError> {
        let job = self
            .plan
            .jobs
            .get(i as usize)
            .ok_or_else(|| error("no such search job"))?;
        let (hits, rest) = block.as_chunks::<HIT_WORDS>();
        if !rest.is_empty() {
            return Err(error("a calculation worker returned malformed data"));
        }
        let hits: Vec<Hit> = hits
            .iter()
            .map(|&[query, library, score, matched]| Hit {
                query,
                library,
                score: f32::from_bits(score),
                matched,
            })
            .collect();
        self.hits.add(job, &hits);
        Ok(())
    }

    pub fn finish(self) -> SearchHits {
        let mut hits = self.hits.finish(&self.plan);
        let evidence = library::evidence(&self.queries, &self.library, &hits, self.metric, &self.level);
        for hit in &mut hits {
            hit.query = self.ids[hit.query as usize];
        }
        SearchHits {
            hits,
            evidence,
            library: self.library,
        }
    }
}

/// The hits of a finished search, by query in acquisition order, best first.
/// The column getters are parallel.
#[wasm_bindgen]
pub struct SearchHits {
    hits: Vec<Hit>,
    /// Parallel to `hits`.
    evidence: Vec<Evidence>,
    library: Rc<Library>,
}

impl SearchHits {
    fn text(&self, field: impl Fn(&library::Compound) -> &str) -> Vec<String> {
        self.hits
            .iter()
            .map(|h| field(&self.library.compounds[h.library as usize]).to_owned())
            .collect()
    }
}

#[wasm_bindgen]
impl SearchHits {
    pub fn count(&self) -> u32 {
        self.hits.len() as u32
    }

    #[wasm_bindgen(js_name = queryIndex)]
    pub fn query_index(&self) -> Vec<u32> {
        self.hits.iter().map(|h| h.query).collect()
    }

    #[wasm_bindgen(js_name = libraryIndex)]
    pub fn library_index(&self) -> Vec<u32> {
        self.hits.iter().map(|h| h.library).collect()
    }

    pub fn score(&self) -> Vec<f32> {
        self.hits.iter().map(|h| h.score).collect()
    }

    pub fn matched(&self) -> Vec<u32> {
        self.hits.iter().map(|h| h.matched).collect()
    }

    #[wasm_bindgen(js_name = libraryPrecursorMz)]
    pub fn library_precursor_mz(&self) -> Vec<f32> {
        self.hits
            .iter()
            .map(|h| self.library.spectra.meta[h.library as usize].precursor_mz)
            .collect()
    }

    pub fn names(&self) -> Vec<String> {
        self.text(|c| &c.name)
    }

    pub fn adducts(&self) -> Vec<String> {
        self.text(|c| &c.adduct)
    }

    pub fn formulas(&self) -> Vec<String> {
        self.text(|c| &c.formula)
    }

    pub fn smiles(&self) -> Vec<String> {
        self.text(|c| &c.smiles)
    }

    pub fn inchikeys(&self) -> Vec<String> {
        self.text(|c| &c.inchikey)
    }

    pub fn accessions(&self) -> Vec<String> {
        self.text(|c| &c.accession)
    }

    pub fn licenses(&self) -> Vec<String> {
        self.text(|c| &c.license)
    }

    #[wasm_bindgen(js_name = reverseScore)]
    pub fn reverse_score(&self) -> Vec<f32> {
        self.evidence.iter().map(|e| e.reverse).collect()
    }

    pub fn explained(&self) -> Vec<f32> {
        self.evidence.iter().map(|e| e.explained).collect()
    }
}

/// The hits of one job of a [`Search`], [`HIT_WORDS`] words each: query and
/// library position within the blocks, score bits, matched peaks.
#[wasm_bindgen(js_name = searchBlock)]
#[allow(clippy::too_many_arguments)]
pub fn search_block(
    queries: &[u8],
    entries: &[u8],
    metric: &str,
    level_json: &str,
    precursor_da: f32,
    precursor_ppm: f32,
    min_score: f32,
    min_matched: u32,
    top_k: u32,
) -> Result<Vec<u32>, JsError> {
    let (scorer, level) = scoring(metric, level_json)?;
    let queries = decode(queries, scorer.metric, &level)?;
    let entries = decode(entries, scorer.metric, &level)?;
    let params = SearchParams {
        precursor_da,
        precursor_ppm,
        min_score,
        min_matched,
        top_k,
    };
    let hits = library::search_block(&scorer, &queries, &entries, &params);
    let mut out = Vec::with_capacity(hits.len() * HIT_WORDS);
    for h in hits {
        out.extend([h.query, h.library, h.score.to_bits(), h.matched]);
    }
    Ok(out)
}
