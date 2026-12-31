use super::fdr::q_values;
use super::matching::{ions, Hit};
use super::*;
use crate::peptide::{FragmentOpts, Peptide, Series, Site};

/// Invented proteins, always the same ones.
fn proteins(n: usize) -> String {
    let mut state = 7u64;
    let mut next = |most: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 33) % most as u64) as usize
    };
    let mut out = String::new();
    for k in 0..n {
        out.push_str(&format!(">T{k} invented\n"));
        for _ in 0..300 {
            out.push(char::from(b"AACDEEFGGHIKKLLLMNPQRRSSTTVVWY"[next(30)]));
        }
        out.push('\n');
    }
    out
}

fn settings(variable: &[&str]) -> Settings {
    let variable = variable.iter().map(|v| ModRule::parse(v).unwrap());
    Settings {
        variable: variable.collect(),
        ..Settings::standard().unwrap()
    }
}

fn database(text: &str, s: &Settings) -> Database {
    Database::new(Fasta::read(text.as_bytes()).unwrap(), s).unwrap()
}

/// The b and y ions of a peptide written in ProForma, from the peptide engine and not from the search.
fn spectrum(text: &str, charge: i32) -> Spectrum {
    let p = Peptide::parse(text).unwrap();
    let forms = p.forms().unwrap();
    let found = p.fragments(&forms, &FragmentOpts::default()).unwrap();
    Spectrum {
        precursor_mz: p.atoms(&forms[0]).unwrap().mz(charge),
        charge: Some(charge),
        intensity: (0..found.len())
            .map(|i| 100.0 + (i * 37 % 50) as f64)
            .collect(),
        mz: found.iter().map(|f| f.mz).collect(),
        electrons: false,
    }
}

/// Peptides of the list, target or decoy, in the notation of the engine.
fn texts(db: &Database, decoy: bool, step: usize) -> Vec<String> {
    let hit = |peptide| Hit {
        spectrum: 0,
        peptide,
        decoy,
        charge: 2,
        isotope: 0,
        spots: vec![],
        score: 0.0,
        next: 0.0,
        ties: vec![],
        ions: (0, 0),
        error_ppm: 0.0,
    };
    (0..db.len())
        .step_by(step)
        .map(|p| db.text(&hit(p)))
        .collect()
}

#[test]
fn the_ions_are_those_of_the_peptide_engine() {
    let mut s = settings(&["Oxidation@M", "Acetyl@protein:N-term"]);
    s.series = Series::ALL.to_vec();
    s.fixed.push(ModRule::parse("TMT6plex@K,N-term").unwrap());
    s.fixed.push(ModRule::parse("Amidated@C-term").unwrap());
    let db = database(&proteins(3), &s);
    let opts = FragmentOpts {
        series: s.series.clone(),
        max_charge: 2,
        losses: false,
    };
    let mut compared = 0;
    for peptide in (0..db.len()).step_by(7) {
        let c = db.candidate(peptide);
        for decoy in [false, true] {
            let (chain, letters) = c.chain(&[], &[], decoy);
            let mut ours = vec![];
            ions(&db.masses, (&chain, &letters), 2, |e, number, mz| {
                let k = db
                    .masses
                    .ends
                    .iter()
                    .position(|x| std::ptr::eq(x, e))
                    .unwrap();
                let series = s.series[k];

                ours.extend(
                    mz.enumerate()
                        .map(|(z, mz)| (series, number, z as u8 + 1, mz)),
                );
            });
            ours.sort_by_key(|a| (a.0, a.1, a.2));
            let mut hit = db.search(&[], 1).unwrap();
            assert!(hit.is_empty());
            hit.push(Hit {
                spectrum: 0,
                peptide,
                decoy,
                charge: 2,
                isotope: 0,
                spots: vec![],
                score: 0.0,
                next: 0.0,
                ties: vec![],
                ions: (0, 0),
                error_ppm: 0.0,
            });
            let text = db.text(&hit[0]);
            let p = Peptide::parse(&text).unwrap();
            let forms = p.forms().unwrap();
            assert!((p.atoms(&forms[0]).unwrap().mass() - c.mass).abs() < 1e-6);
            let engine = p.fragments(&forms, &opts).unwrap();
            assert_eq!(ours.len(), engine.len(), "{text}");
            for (a, b) in ours.iter().zip(&engine) {
                assert_eq!((a.0, a.1, a.2), (b.series, b.number, b.charge), "{text}");
                assert!((a.3 - b.mz).abs() < 1e-6, "{text} {a:?} {}", b.mz);
                compared += 1;
            }
        }
    }
    assert!(compared > 10_000, "{compared}");
}

#[test]
fn every_peptide_has_one_decoy_of_its_own() {
    let db = database(&proteins(20), &settings(&[]));
    let fold = |s: &str| s.replace('I', "L");
    let sorted = |s: &str| {
        let mut b = s.as_bytes().to_vec();
        b.sort();
        b
    };
    let mut seen = std::collections::BTreeSet::new();
    for p in 0..db.len() {
        seen.insert(fold(&db.sequence(p, false)));
    }
    assert_eq!(seen.len(), db.len());
    for p in 0..db.len() {
        let (t, d) = (db.sequence(p, false), db.sequence(p, true));
        assert_eq!(sorted(&t), sorted(&d));
        assert_eq!(t.as_bytes().last(), d.as_bytes().last());
        assert!(seen.insert(fold(&d)), "{t} {d} is there twice");
    }
    // Asp-N cuts before D: the first residue stays
    let mut s = settings(&[]);
    s.enzyme = Enzyme::AspN;
    let db = database(">P\nDAGSTLKDEFGHWKR\n", &s);
    for p in 0..db.len() {
        assert!(db.sequence(p, true).starts_with('D'));
    }
}

#[test]
fn a_palindrome_is_shuffled_and_a_repeat_is_left_out() {
    // reversed, AGSTSGAK is itself; AAAAAAAK has no other order
    let db = database(">P\nAGSTSGAKAAAAAAAKLLFWDER\n", &{
        let mut s = settings(&[]);
        s.missed = 0;
        s
    });
    assert_eq!(db.left.no_decoy, 1);
    let all: Vec<String> = (0..db.len()).map(|p| db.sequence(p, false)).collect();
    assert!(all.contains(&"AGSTSGAK".to_string()));
    for (p, t) in all.iter().enumerate() {
        assert_ne!(db.sequence(p, true), *t);
    }
}

#[test]
fn leucine_and_isoleucine_are_one_peptide() {
    let db = database(
        ">P1\nAAGLSTDEK\n>P2\nCCKAAGISTDEKAAGXSTDEK\n",
        &Settings {
            missed: 0,
            ..settings(&[])
        },
    );
    assert_eq!((db.len(), db.left.unknown), (1, 1));
    let found = db.proteins(0);
    let found: Vec<_> = found
        .iter()
        .map(|(p, at)| (p.accession.as_str(), *at))
        .collect();
    assert_eq!(found, [("P1", 0), ("P2", 3)]);
}

#[test]
fn every_spectrum_of_the_list_finds_its_peptide() {
    let db = database(&proteins(20), &settings(&["Oxidation@M"]));
    for decoy in [false, true] {
        let texts = texts(&db, decoy, 23);
        let spectra: Vec<_> = texts.iter().map(|t| spectrum(t, 2)).collect();
        let hits = db.search(&spectra, 3).unwrap();
        assert_eq!(hits, db.search(&spectra, 1).unwrap());
        assert_eq!(hits.len(), texts.len());
        for (h, t) in hits.iter().zip(&texts) {
            assert_eq!((h.decoy, &db.text(h)), (decoy, t));
            assert_eq!(h.ions.0, h.ions.1);
            assert!(h.error_ppm.abs() < 1e-3 && h.next < h.score && h.ties.is_empty());
        }
    }
}

#[test]
fn modifications_isotope_and_unknown_charge() {
    let s = settings(&["Oxidation@M", "Acetyl@protein:N-term"]);
    let db = database(">P\nMAGMSTVDERLLFWMDEK\n", &s);
    let one = |text: &str, change: &dyn Fn(&mut Spectrum)| {
        let mut q = spectrum(text, 3);
        change(&mut q);
        let hits = db.search(&[q], 1).unwrap();
        (db.text(&hits[0]), hits[0].charge, hits[0].isotope)
    };
    let text = "[Acetyl]-AGM[Oxidation]STVDER";
    assert_eq!(one(text, &|_| {}), (text.into(), 3, 0));
    // the second isotope was selected, and the file has no charge
    let hard = |q: &mut Spectrum| {
        q.precursor_mz += masses::ISOTOPE / 3.0;
        q.charge = None;
    };
    assert_eq!(one(text, &hard), (text.into(), 3, 1));
    // the acetyl group goes on the end of the protein only
    let inside = db.search(&[spectrum("[Acetyl]-LLFWMDEK", 2)], 1).unwrap();
    assert!(inside.iter().all(|h| db.text(h) != "[Acetyl]-LLFWMDEK"));
}

#[test]
fn a_site_the_spectrum_does_not_show_is_shared() {
    // the chance of the serine, and of the threonine
    let chances = |q: &Spectrum, text: &str| {
        let db = database(&format!(">P\n{text}\n"), &settings(&["Phospho@S,T"]));
        let hit = db.search(std::slice::from_ref(q), 1).unwrap().remove(0);
        assert_eq!(db.sequence(hit.peptide, false), text);
        let sites = db.site_chances(q, &hit);
        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].site, Site::Residue(2));
        (sites[0].chance, sites[1].chance)
    };
    let even = |c: (f64, f64)| (c.0 - 0.5).abs() < 1e-9 && (c.1 - 0.5).abs() < 1e-9;
    let text = "AGS[Phospho]VTDELK";
    let whole = spectrum(text, 2);
    assert!(chances(&whole, "AGSVTDELK").0 > 0.99);
    // the ions that tell the two sites apart: b3 and b4 carry the phosphate, y5 and y6 do not
    let p = Peptide::parse(text).unwrap();
    let all = p
        .fragments(&p.forms().unwrap(), &FragmentOpts::default())
        .unwrap();
    let ion = |series, n| {
        let f = all.iter().find(|f| f.series == series && f.number == n);
        f.unwrap().mz
    };
    let [b3, b4] = [3, 4].map(|n| ion(Series::B, n));
    let [y5, y6] = [5, 6].map(|n| ion(Series::Y, n));
    let without = |gone: &[f64]| {
        let mut q = whole.clone();
        q.mz.retain(|m| !gone.contains(m));
        q.intensity.truncate(q.mz.len());
        q
    };
    assert!(chances(&without(&[b3]), "AGSVTDELK").0 > 0.99);
    for gone in [&[b3, b4, y5, y6][..], &[b3, y6], &[b3, b4]] {
        assert!(even(chances(&without(gone), "AGSVTDELK")), "{gone:?}");
    }
    // all four, and also two heavier ions of the other site
    let mut both = whole.clone();
    for mz in [y5, y6].map(|m| m + 79.966_33) {
        let at = both.mz.partition_point(|m| *m < mz);
        both.mz.insert(at, mz);
        both.intensity.push(1.0);
    }
    assert!(even(chances(&both, "AGSVTDELK")));
    // side by side only two ions tell them apart, and that is not enough
    let beside = spectrum("AGS[Phospho]TVDELK", 2);
    assert!(even(chances(&beside, "AGSTVDELK")));
}

#[test]
fn equal_matches_are_told_and_the_decoy_wins() {
    // the ions of the first bond, b1 and y8, are the only ones that tell AG from GA
    let db = database(">P1\nAGSTVDELK\n>P2\nGASTVDELK\n", &settings(&[]));
    let mut q = spectrum("GASTVDELK", 2);
    let first = [58.029, 862.452];
    q.mz.retain(|m| first.iter().all(|f| (m - f).abs() > 0.01));
    assert_eq!(q.mz.len(), 14);
    q.intensity.truncate(14);
    let hit = db.search(&[q], 1).unwrap().remove(0);
    assert_eq!((hit.decoy, hit.ties.len()), (false, 1));
    assert_eq!(hit.next, hit.score);
    // only the y ions of the residues a decoy has in the same place: y1 is common to both
    let s = Settings {
        min_ions: 1,
        ..settings(&[])
    };
    let db = database(">P\nAGSTVDELK\n", &s);
    let mut q = spectrum("AGSTVDELK", 2);
    let y1 = Peptide::parse("AGSTVDELK").unwrap();
    let y1 = y1
        .fragments(&y1.forms().unwrap(), &FragmentOpts::default())
        .unwrap();
    let y1 = y1
        .iter()
        .find(|f| f.series == Series::Y && f.number == 1)
        .unwrap()
        .mz;
    q.mz = vec![y1];
    q.intensity = vec![1.0];
    let hit = db.search(&[q], 1).unwrap().remove(0);
    assert!(hit.decoy);
    assert_eq!(hit.ties, [(0, false)]);
}

#[test]
fn error_rates_by_hand() {
    let t = |s: f64| (s, false);
    let d = |s: f64| (s, true);
    // (0 + 1) / 4 at 6; at 5 a target and a decoy enter together: 2 / 5
    let q = q_values(&[t(9.0), t(8.0), t(7.0), t(6.0), t(5.0), d(5.0), t(4.0)]);
    let expected = [0.25, 0.25, 0.25, 0.25, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0];
    for (a, b) in q.iter().zip(expected) {
        assert!((a - b).abs() < 1e-12, "{q:?}");
    }
    assert_eq!(q_values(&[d(1.0)]), [1.0]);
    let hit = |spectrum, peptide, decoy, score| Hit {
        spectrum,
        peptide,
        decoy,
        charge: 2,
        isotope: 0,
        spots: vec![],
        score,
        next: 0.0,
        ties: vec![],
        ions: (5, 10),
        error_ppm: 0.0,
    };
    let c = confidence(&[
        hit(0, 3, false, 9.0),
        hit(1, 3, false, 11.0),
        hit(2, 3, true, 10.0),
        hit(3, 5, false, 8.0),
        hit(4, 5, true, 8.0),
    ]);
    let rows: Vec<_> = c
        .peptides
        .iter()
        .map(|p| (p.peptide, p.decoy, p.best))
        .collect();
    assert_eq!(rows, [(3, false, 1), (5, true, 4)]);
    assert_eq!(confidence(&[]), Confidence::default());
}

/// Half of the spectra come from proteins that are not in the file: the error among the accepted ones stays near the one asked.
#[test]
fn foreign_spectra_do_not_pass() {
    let all = proteins(60);
    let half = all.find(">T30 ").unwrap();
    let s = settings(&[]);
    let (known, foreign) = (database(&all[..half], &s), database(&all[half..], &s));
    let mut spectra = vec![];
    let mut own = 0;
    for (k, db) in [&known, &foreign].into_iter().enumerate() {
        for (i, t) in texts(db, false, 3).iter().enumerate() {
            let mut q = spectrum(t, 2);
            // some ions are missing, and there are peaks of other things
            let keep = |j: &usize| !(i + j * 7).is_multiple_of(3);
            q.mz = (0..q.mz.len()).filter(keep).map(|j| q.mz[j]).collect();
            q.mz.extend((0..60).map(|j| 110.0 + ((i * 7919 + j * 104_729) % 9000) as f64 / 10.0));
            q.intensity = (0..q.mz.len())
                .map(|j| 50.0 + (j * 31 % 97) as f64)
                .collect();
            spectra.push(q);
        }
        if k == 0 {
            own = spectra.len();
        }
    }
    let hits = known.search(&spectra, 2).unwrap();
    let c = confidence(&hits);
    let good = |h: &Hit, q: f64| !h.decoy && q <= 0.01;
    let accepted: Vec<&Hit> = hits
        .iter()
        .zip(&c.spectra)
        .filter(|(h, q)| good(h, **q))
        .map(|(h, _)| h)
        .collect();
    let wrong = accepted.iter().filter(|h| h.spectrum >= own).count();
    assert!(accepted.len() > own / 2, "{} of {own}", accepted.len());
    assert!(
        wrong * 50 <= accepted.len(),
        "{wrong} of {}",
        accepted.len()
    );
}

#[test]
fn spectra_that_hold_nothing() {
    let db = database(&proteins(3), &settings(&[]));
    let q = |mz: Vec<f64>, intensity: Vec<f64>, precursor_mz| Spectrum {
        precursor_mz,
        charge: Some(2),
        mz,
        intensity,
        electrons: false,
    };
    let bad = [
        Spectrum::default(),
        q(vec![f64::NAN; 9], vec![1.0; 9], 500.0),
        q(vec![200.0; 9], vec![0.0; 9], 500.0),
        q(vec![1e300; 9], vec![1e300; 9], f64::INFINITY),
        q((1..99).map(f64::from).collect(), vec![1.0; 2], -5.0),
    ];
    assert!(db.search(&bad, 2).unwrap().is_empty());
}
