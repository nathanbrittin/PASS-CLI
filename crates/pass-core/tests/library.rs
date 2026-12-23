//! Spectral libraries and search, checked against hand-computed values.

use pass_core::export::{hits_csv_header, hits_csv_rows};
use pass_core::library::{search, Hit, Library, LibraryFormat, LibraryReader, SearchParams};
use pass_core::preprocess::Preparer;
use pass_core::raw::Scans;
use pass_core::similarity::{weigh, Score, Scorer, Scratch};
use pass_core::{Metric, Params, RawSpectrum, SpectrumSet};

/// Against the query (100: 100, 200: 25) at precursor 300: Alanine scores 1,
/// Betaine 0.8, Caffeine 0.8 plain and 1 modified, Dopamine is of the other
/// polarity and Ethanol has no precursor.
const MSP: &str = "\u{feff}Name: Alanine\r
Precursor_type: [M+H]+\r
PrecursorMZ: 300.000\r
Ion_mode: P\r
Formula: C3H7NO2\r
Comments: \"SMILES=CC(N)C(=O)O\" \"InChIKey=QNAYBMKLOCPYGJ-UHFFFAOYSA-N\"\r
Num Peaks: 2\r
100 100 \"b1; 0.1 ppm\"\r
200 25\r
\r
NAME: Betaine, hydrate\r
PRECURSORMZ: 300.005\r
PRECURSORTYPE: [M+H]+\r
IONMODE: Positive\r
SMILES: C[N+](C)(C)CC([O-])=O\r
Num Peaks: 2\r
100\t25; 200\t100;\r
\r
Name: Caffeine\r
Precursor_mz: 314\r
Comment: Parent=999 computed_SMILES=ignored\r
Num peaks: 2\r
(100 100) ; (214 25)\r
\r
Name: Dopamine\r
PrecursorMZ: 300\r
Ion_mode: NEGATIVE\r
Num Peaks: 2\r
100 100\r
200 25\r
Name: Ethanol\r
Num Peaks: 2\r
100 100\r
200 25\r
\r
Name: WrongCount\r
PrecursorMZ: 300\r
Num Peaks: 3\r
100 100\r
\r
Name: BadPeak\r
PrecursorMZ: 300\r
Num Peaks: 2\r
100 100\r
200 lots\r
\r
PrecursorMZ: 300\r
Num Peaks: 1\r
100 100\r
\r
Name: NoPeaks\r
PrecursorMZ: 300\r
";

fn read(format: LibraryFormat, text: &str, chunk: usize) -> Library {
    let mut reader = LibraryReader::new(format, &Params::default());
    for bytes in text.as_bytes().chunks(chunk) {
        reader.feed(bytes).unwrap();
    }
    reader.finish().unwrap()
}

fn names(library: &Library) -> Vec<&str> {
    library.compounds.iter().map(|c| c.name.as_str()).collect()
}

fn entry<'a>(library: &'a Library, name: &str) -> (usize, &'a pass_core::library::Compound) {
    let i = names(library).iter().position(|&n| n == name).unwrap();
    (i, &library.compounds[i])
}

#[test]
fn entries_of_unknown_charge_keep_fragments_above_the_precursor() {
    // Without a charge the peak at 500 must survive, or a charge-2 spectrum
    // would not score 1 against its own library entry. `N/A` is not negative.
    let text = "NAME: x\nPRECURSORMZ: 300\nIONMODE: N/A\nPRECURSORTYPE: [M+H]+\nNum Peaks: 2\n100 5\n500 9\n\n\
                NAME: y\nPRECURSORMZ: 301\nIONMODE: N/A\nNum Peaks: 2\n100 5\n500 9\n";
    let library = read(LibraryFormat::Msp, text, 64);
    let polarity: Vec<i8> = library.spectra.meta.iter().map(|m| m.polarity).collect();
    assert_eq!(polarity, [1, 0]);
    // `[M+H]+` states charge 1, so its peak above the precursor is removed.
    assert_eq!(library.spectra.peaks(0).0, [100.0]);
    assert_eq!(library.spectra.peaks(1).0, [100.0, 500.0]);
}

#[test]
fn msp_entries_are_read_across_dialects_and_malformed_ones_counted() {
    // Lines split across chunks.
    let library = read(LibraryFormat::Msp, MSP, 7);
    // Ascending precursor m/z, unknown first, ties in file order.
    assert_eq!(
        names(&library),
        ["Ethanol", "Alanine", "Dopamine", "Betaine, hydrate", "Caffeine"]
    );
    assert_eq!(library.skipped, 4);
    let precursors: Vec<f32> = library.spectra.meta.iter().map(|m| m.precursor_mz).collect();
    assert_eq!(precursors, [0.0, 300.0, 300.0, 300.005, 314.0]);
    let polarity: Vec<i8> = library.spectra.meta.iter().map(|m| m.polarity).collect();
    assert_eq!(polarity, [0, 1, -1, 1, 0]);

    let (i, alanine) = entry(&library, "Alanine");
    assert_eq!(alanine.adduct, "[M+H]+");
    assert_eq!(alanine.formula, "C3H7NO2");
    assert_eq!(alanine.smiles, "CC(N)C(=O)O");
    assert_eq!(alanine.inchikey, "QNAYBMKLOCPYGJ-UHFFFAOYSA-N");
    assert_eq!(
        library.spectra.peaks(i),
        (&[100.0f32, 200.0][..], &[100.0f32, 25.0][..])
    );
    assert_eq!(library.spectra.meta[i].charge, 1);
    let (i, betaine) = entry(&library, "Betaine, hydrate");
    assert_eq!(betaine.smiles, "C[N+](C)(C)CC([O-])=O");
    assert_eq!(library.spectra.peaks(i).1, [25.0, 100.0]);
}

#[test]
fn mgf_entries_are_read_and_malformed_ones_counted() {
    let mgf = "# comment
CHARGE=2+
BEGIN IONS
TITLE=spectrum 1
NAME=Alanine
PEPMASS=300.0 12345
CHARGE=1+
IONMODE=positive
INCHIAUX=QNAYBMKLOCPYGJ-UHFFFAOYSA-N
FORMULA=N/A
200 25 1+
100 100
END IONS
BEGIN IONS
TITLE=only a title
PRECURSOR_MZ=150.5
CHARGE=1-
100 100
END IONS
BEGIN IONS
NAME=Conflict
PEPMASS=300
PRECURSOR_MZ=400
100 100
END IONS
BEGIN IONS
NAME=BadPeak
100 x
END IONS
BEGIN IONS
NAME=Unterminated
100 100
";
    let library = read(LibraryFormat::Mgf, mgf, 4096);
    assert_eq!(names(&library), ["Conflict", "only a title", "Alanine"]);
    assert_eq!(library.skipped, 2);
    let meta = &library.spectra.meta;
    assert_eq!(
        [meta[0].precursor_mz, meta[1].precursor_mz, meta[2].precursor_mz],
        [0.0, 150.5, 300.0]
    );
    assert_eq!([meta[0].polarity, meta[1].polarity, meta[2].polarity], [0, -1, 1]);
    let (i, alanine) = entry(&library, "Alanine");
    assert_eq!(alanine.inchikey, "QNAYBMKLOCPYGJ-UHFFFAOYSA-N");
    assert_eq!(alanine.formula, "");
    assert_eq!(library.spectra.peaks(i).0, [100.0, 200.0]);
}

#[test]
fn unusable_libraries_are_rejected() {
    assert!(LibraryFormat::from_file_name("library.MSP").is_ok());
    assert!(LibraryFormat::from_file_name("a.b.mgf").is_ok());
    assert!(LibraryFormat::from_file_name("library.txt").is_err());
    let mut reader = LibraryReader::new(LibraryFormat::Msp, &Params::default());
    reader.feed(b"not a library\n").unwrap();
    assert!(reader.finish().is_err());
}

/// A positive query with precursor 300 and one without a precursor.
fn queries() -> SpectrumSet {
    let mut preparer = Preparer::new(&Params::default());
    for precursor_mz in [300.0, 0.0] {
        preparer.push(RawSpectrum {
            ms_level: 2,
            precursor_mz,
            charge: 1,
            polarity: 1,
            mz: vec![100.0, 200.0],
            intensity: vec![100.0, 25.0],
            ..Default::default()
        });
    }
    preparer.finish(None).ms2
}

fn run(metric: &str, top_k: u32) -> Vec<(u32, &'static str, f32, u32)> {
    let library = read(LibraryFormat::Msp, MSP, 4096);
    let params = SearchParams {
        precursor_da: 0.01,
        precursor_ppm: 10.0,
        min_score: 0.7,
        min_matched: 2,
        top_k,
    };
    let metric: Metric = metric.parse().unwrap();
    let level = Params::default().ms2;
    let hits = search(&queries(), &library, metric, &level, &params).unwrap();
    hits.iter()
        .map(|h| {
            let name = ["Alanine", "Betaine, hydrate", "Caffeine", "Dopamine", "Ethanol"]
                .into_iter()
                .find(|&n| n == library.compounds[h.library as usize].name)
                .unwrap();
            (h.query, name, (h.score * 1e4).round() / 1e4, h.matched)
        })
        .collect()
}

#[test]
fn search_filters_by_precursor_and_ion_mode() {
    assert_eq!(
        run("cosine", 10),
        [(0, "Alanine", 1.0, 2), (0, "Betaine, hydrate", 0.8, 2)]
    );
    assert_eq!(run("cosine", 1), [(0, "Alanine", 1.0, 2)]);
}

#[test]
fn analog_search_ignores_the_precursor_window_but_not_the_ion_mode() {
    let hits = run("modified-cosine", 10);
    let of = |query| -> Vec<_> { hits.iter().filter(|h| h.0 == query).map(|h| (h.1, h.2)).collect() };
    // Ties are in library order; Dopamine is negative.
    assert_eq!(
        of(0),
        [
            ("Ethanol", 1.0),
            ("Alanine", 1.0),
            ("Caffeine", 1.0),
            ("Betaine, hydrate", 0.8)
        ]
    );
    // No precursor, so only direct matches: Caffeine shares just one peak.
    assert_eq!(of(1), [("Ethanol", 1.0), ("Alanine", 1.0), ("Betaine, hydrate", 0.8)]);
}

#[test]
fn opposite_polarity_scores_zero_in_every_metric() {
    let mut set = SpectrumSet::default();
    let queries = queries();
    let (mz, intensity) = queries.peaks(0);
    for polarity in [1, -1, 0] {
        let mut meta = queries.meta[0];
        meta.polarity = polarity;
        set.push(meta, mz, intensity);
    }
    let set = SpectrumSet::from_bytes(&set.to_bytes()).expect("round trip");
    assert_eq!(set.meta.iter().map(|m| m.polarity).collect::<Vec<_>>(), [1, -1, 0]);

    let level = Params::default().ms2;
    for name in Metric::NAMES {
        let scorer = Scorer {
            metric: name.parse().unwrap(),
            tolerance: level.tolerance,
        };
        let w = weigh(&set, scorer.metric, &level);
        let mut scratch = Scratch::default();
        assert_eq!(scorer.score(&w, 0, &w, 1, &mut scratch), Score::default(), "{name}");
        assert!(scorer.matches(&w, 1, &w, 0, &mut scratch).1.is_empty(), "{name}");
        for known in [0, 1] {
            let score = scorer.score(&w, known, &w, 2, &mut scratch);
            assert!((score.value - 1.0).abs() < 1e-6, "{name}");
        }
    }
}

#[test]
fn hits_export_as_csv_with_quoted_text() {
    let library = read(LibraryFormat::Msp, MSP, 4096);
    let (betaine, _) = entry(&library, "Betaine, hydrate");
    let scans = Scans {
        scan: vec![42],
        rt: vec![1.5],
        precursor_mz: vec![300.0],
        ..Default::default()
    };
    let hit = Hit {
        query: 0,
        library: betaine as u32,
        score: 0.8,
        matched: 2,
    };
    let mut out = Vec::new();
    hits_csv_header(&mut out).unwrap();
    hits_csv_rows(&mut out, &[hit], &library, &scans).unwrap();
    let text = String::from_utf8(out).unwrap();
    assert_eq!(
        text.lines().nth(1).unwrap(),
        format!("0,42,1.5000,300.0000,{betaine},\"Betaine, hydrate\",0.8000,2,300.0050,[M+H]+,,C[N+](C)(C)CC([O-])=O,")
    );
}
