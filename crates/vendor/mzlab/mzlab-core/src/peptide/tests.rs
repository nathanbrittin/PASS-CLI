use super::*;
use crate::error::Error;

pub(super) fn read(text: &str) -> Peptide {
    Peptide::parse(text).unwrap_or_else(|e| panic!("{text}: {e}"))
}

fn error(text: &str) -> Error {
    match Peptide::parse(text) {
        Ok(p) => panic!("{text} was read as {p}"),
        Err(e) => e,
    }
}

fn feature(text: &str) -> String {
    let e = error(text);
    assert_eq!(e.key, "err.peptide.unsupported", "{text}: {e}");
    e.params[0].1.clone()
}

pub(super) fn mass(text: &str) -> f64 {
    let m = read(text).molecules().unwrap();
    assert_eq!(m.len(), 1, "{text}");
    m[0].mass()
}

/// Pyteomics 5 uses an older table of atomic masses: two microdalton over a whole peptide.
const TOL: f64 = 2e-6;

#[test]
fn masses_and_fragments_like_pyteomics() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/data/peptide/reference.json"
    );
    let v: serde_json::Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    let opts = FragmentOpts {
        series: Series::ALL.to_vec(),
        max_charge: 2,
        losses: false,
    };
    for case in v["cases"].as_array().unwrap() {
        let text = case["text"].as_str().unwrap();
        let p = read(text);
        let forms = p.forms().unwrap();
        let want = case["forms"].as_array().unwrap();
        assert_eq!(forms.len(), want.len(), "{text}: number of forms");
        let got = p.fragments(&forms, &opts).unwrap();
        for (k, (form, want)) in forms.iter().zip(want).enumerate() {
            let m = p.atoms(form).unwrap().mass();
            let ref_mass = want["mass"].as_f64().unwrap();
            assert!((m - ref_mass).abs() < TOL, "{text}: {m} against {ref_mass}");
            let mine: Vec<&Fragment> = got.iter().filter(|f| f.forms.contains(&k)).collect();
            let ions = want["ions"].as_array().unwrap();
            assert_eq!(mine.len(), ions.len(), "{text}: number of fragments");
            for ion in ions {
                let near = |f: &&&Fragment| {
                    f.series.name() == ion[0]
                        && f.number as u64 == ion[1]
                        && u64::from(f.charge) == ion[2]
                };
                let f = mine
                    .iter()
                    .find(near)
                    .unwrap_or_else(|| panic!("{text}: no {ion}"));
                let d = f.mz - ion[3].as_f64().unwrap();
                assert!(d.abs() < TOL, "{text} form {k}: {ion} is {} here", f.mz);
            }
        }
    }
}

#[test]
fn the_tables_are_readable() {
    for k in &KNOWN {
        assert!(Atoms::parse(k.formula).is_ok(), "{}", k.name);
        assert!(
            super::bracket::parse_targets(k.sites).is_some(),
            "{}",
            k.name
        );
        for (_, lost) in k.losses {
            assert!(Atoms::parse(lost).is_ok(), "{}", k.name);
        }
        let by_id = read(&format!("A[UNIMOD:{}]", k.id));
        assert_eq!(by_id.placed[0].modification.known, Some(k));
        let by_name = read(&format!("A[U:{}]", k.name.to_lowercase()));
        assert_eq!(by_name.placed[0].modification.known, Some(k));
    }
    for r in b"ACDEFGHIJKLMNOPQRSTUVWY" {
        let a = super::residues::atoms_of(*r).unwrap();
        assert!(a.mass() > 50.0, "{}", char::from(*r));
    }
}

#[test]
fn text_and_model_go_both_ways() {
    for text in [
        "PEPTIDE",
        "VAEJBZK/2",
        "EM[Oxidation]EVEES[UNIMOD:21]PEK",
        "EM[U:Oxidation]EVEES[Obs:+79.978]PEK",
        "ELVIS[Phospho|O-phospho-L-serine|Obs:+79.966]K",
        "ELVIS[Phospho|INFO:newly discovered [new-to-science] #cool]K",
        "RTAAX[+367.0537]WT",
        "SEQUEN[Formula:[13C2][12C-2]H2N]CE",
        "[Acetyl][Carbamyl]-QPEPTIDEG-[Methyl][Amidated]",
        "{Hex}{Phospho}[iTRAQ4plex]-EM[Oxidation]EVK[Label:13C(6)15N(2)][Acetyl]",
        "[Phospho]^2?[Acetyl]-EM[Oxidation]EVTSESPEK",
        "[Phospho]^2[Sulfo]?EVTSESPEK",
        "[Oxidation|Position:M,N-term:E]?EMEVM",
        "EM[Oxidation]EVT[#g1]S[#g1]ES[Phospho#g1][Formyl#g2]PEK[#g2]",
        "EVT[#g1(0.01)]S[#g1(0.09)]ES[Phospho#g1(0.90)]PEK",
        "[Phospho#s1]?EVT[#s1(0.01)]S[#s1(0.09)]ES[#s1(0.90)]PEK",
        "[Acetyl#n]-AK[#n]",
        "PRT(EC[Carbamidomethyl]FRMS)[+19.0523]ISK",
        "PEPTI(MERMERMERM)[Oxidation|Position:M][Oxidation|Position:M]DE",
        "ENFEG(?DQ)NGTWEM[Oxidation]ESNYM[Oxidation]K",
        "EN(?GGE)[+100.00]KL",
        "EN(?G[+100.00#g1]G[#g1]E[#g1])KL",
        "EDTAVYYC(SRWGGDGFAMDY)[INFO:CDR3]WGQGTL",
        "<13C><15N>ATPEILTVNSIGQLK",
        "<[Gln->pyro-Glu]@N-term:Q><[Oxidation]@W,C-term:G>QATPEILTWCNSIGCLKG",
        "<[TMT6plex]@K,N-term>ATPEILTCNSIGCLK/3",
        "A[+1|INFO:x|#g1]C[#g1]",
    ] {
        let p = read(text);
        assert_eq!(p.to_string(), text);
        assert_eq!(read(&p.to_string()), p, "{text}");
    }
}

#[test]
fn other_spellings_have_one_way_back() {
    for (text, want) in [
        ("peptide/+2", "PEPTIDE/2"),
        ("<D>AK", "<2H>AK"),
        ("[Phospho][Phospho]?SST", "[Phospho]^2?SST"),
        ("A[+1#g1|INFO:x]C[#g1]", "A[+1|INFO:x|#g1]C[#g1]"),
        (
            "A[#g1][Oxidation]M[Phospho#g1]",
            "A[#g1][Oxidation]M[Phospho#g1]",
        ),
        ("(AM)[+1][+2][+1]K", "(AM)[+1][+1][+2]K"),
        ("<[Oxidation]@m,n-TERM>MK", "<[Oxidation]@M,N-term>MK"),
    ] {
        let p = read(text);
        assert_eq!(p.to_string(), want);
        assert_eq!(read(want), p, "{text}");
    }
}

#[test]
fn a_text_the_standard_refuses_says_where() {
    for (text, at) in [
        ("", "1"),
        ("PEP TIDE", "4"),
        ("PEP1", "4"),
        ("ELVIS[Phospho|INFO:newly]discovered]K", "36"),
        ("ELVIS[Phospho", "6"),
        ("A[+1]-", "7"),
        ("[Acetyl]-[Phospho]^2?EM", "10"),
        ("[Phospho]^0?EM", "11"),
        ("PRT(EC)[+19.0523]^2ISK", "18"),
        ("P(RT(ES)[+19.0523]IS)[+19.0523]K", "5"),
        ("AA(?A(A)[+1])AA", "6"),
        ("()[Dehydro]S", "2"),
        ("(AS)K", "5"),
        ("<[TMT6plex]>AA", "12"),
        ("<[TMT6plex#g1]@A>AA", "2"),
        ("<13C><12C>AA", "7"),
        ("<99C>AA", "2"),
        ("AA/0", "4"),
        ("AA/2/", "5"),
        ("A[]K", "2"),
        ("A[+1#g-1]K", "2"),
        ("è", "1"),
    ] {
        let e = error(text);
        if text == "AA/2/" {
            assert_eq!(e.key, "err.peptide.unsupported");
            continue;
        }
        assert_eq!(e.key, "err.peptide.syntax", "{text}: {e}");
        assert_eq!(e.params[0].1, at, "{text}: {e}");
    }
}

#[test]
fn a_modification_with_no_mass_or_two_is_an_error() {
    for text in [
        "A[Nonsense]",
        "A[UNIMOD:99999]",
        "A[MOD:00046]",
        "A[15.99]",
        "A[+1e3]",
        "A[Glycan:Hex]",
    ] {
        assert_eq!(error(text).key, "err.peptide.modification", "{text}");
    }
    // the mass beside an accession of another list is enough
    assert!((mass("S[MOD:00046|+79.966331]") - mass("S[Phospho]")).abs() < 1e-5);
    for text in ["S[Phospho|Sulfo]", "S[Phospho|+15.99]", "S[+1|+2]"] {
        assert_eq!(error(text).key, "err.peptide.differ", "{text}");
    }
    for text in [
        "A[Formula:C0]",
        "A[Formula:]",
        "A[Formula:Ht1]",
        "A[Formula:15N1]",
        "A[Formula:[15NH3]",
        "A[Formula:c2]",
    ] {
        assert!(Peptide::parse(text).is_err(), "{text}");
    }
}

#[test]
fn groups_have_one_name_and_no_site_twice() {
    for text in [
        "AS[#g1]K",
        "S[Phospho#g1]S[Phospho#g1]",
        "S[Phospho#g1][#g1]K",
        "S[Phospho#g1]T[#G1]",
        "[Phospho#g1]?SK",
    ] {
        assert_eq!(error(text).key, "err.peptide.group", "{text}");
    }
}

#[test]
fn what_is_not_covered_has_a_name() {
    for (text, want) in [
        ("AK[XLMOD:02001#XL1]AK[#XL1]", "crosslink"),
        ("AK//AK", "crosslink"),
        ("AK+AR", "chimeric"),
        ("AK/2+AR/2", "chimeric"),
        ("AK/[Na:z+1]", "adduct"),
        ("AK/-1", "negativeCharge"),
        ("(>name)AK", "name"),
        ("A[Formula:Zn:z+2]K", "chargedFormula"),
        ("[Oxidation|Limit:2]^4?PEMK", "placement"),
        ("{Hex#g1}AS[#g1]", "labileSites"),
        ("(AS)[+1#g1(0.1)]K[#g1(0.9)]", "rangeScore"),
        ("[+42#g1]?ELV[INFO:new|#g1]I[#g1]S", "labelNote"),
    ] {
        assert_eq!(feature(text), want, "{text}");
    }
    assert_eq!(feature(&"A".repeat(MAX_RESIDUES + 1)), "length");
}

/// The residues where each form puts its modifications, from 1.
fn where_(text: &str) -> Vec<Vec<usize>> {
    let place = |s: &Spot| match s {
        Spot::Site(Site::Residue(i)) => i + 1,
        Spot::Site(Site::NTerm) => 0,
        _ => 99,
    };
    let forms = read(text).forms().unwrap();
    forms
        .iter()
        .map(|f| f.spots.iter().map(|(_, s)| place(s)).collect())
        .collect()
}

#[test]
fn every_form_once() {
    assert_eq!(where_("PEPTIDE"), [Vec::<usize>::new()]);
    // two copies nobody can tell apart: three pairs of three sites, not six
    assert_eq!(where_("[Phospho]^2?SATY"), [[1, 3], [1, 4], [3, 4]]);
    // a site already taken is not free, and two open modifications never share one
    assert_eq!(where_("[Phospho]?S[Sulfo]AT"), [[3]]);
    assert_eq!(where_("[Phospho][Sulfo]?SAT"), [[1, 3], [3, 1]]);
    assert_eq!(
        where_("S[Phospho#a]T[#a][Sulfo#b]S[#b]"),
        [[1, 2], [1, 3], [2, 3]]
    );
    // the usual sites, then the sites asked for, then every free site when the usual ones are too few
    assert_eq!(where_("[Acetyl]?AKK"), [[0], [2], [3]]);
    assert_eq!(where_("[Phospho|Position:D]?SADD"), [[3], [4]]);
    assert_eq!(where_("(AG)[Phospho]K"), [[1], [2]]);
    assert_eq!(where_("(AG)[+10.5]K"), [[1], [2]]);
    // a part with no order has no sites to tell apart
    assert_eq!(where_("A(?GGE)[+10.5]K"), [[99]]);
    // a comment takes no site and makes no form
    assert_eq!(where_("[Phospho]?S[INFO:x]AK"), [[1]]);
    assert_eq!(read("BZB").forms().unwrap().len(), 8);
    // aspartic acid with glutamine is asparagine with glutamic acid: four compositions
    assert_eq!(read("BZB").molecules().unwrap().len(), 4);
}

#[test]
fn too_many_forms_or_none_is_an_error() {
    let key = |t: &str| read(t).forms().unwrap_err().key;
    assert_eq!(
        key(&format!("[Phospho]^8?{}", "S".repeat(40))),
        "err.peptide.forms"
    );
    // fewer sites than modifications: it must stop, not try every set of 30 sites
    let hopeless = format!("[Phospho]^20[Sulfo]^20?{}", "S".repeat(30));
    assert_eq!(key(&hopeless), "err.peptide.forms");
    assert_eq!(key("[Phospho|Position:Y]?SAK"), "err.peptide.noSite");
    // the mass does not need the forms
    assert_eq!(read(&hopeless).molecules().unwrap().len(), 1);
    assert_eq!(key(&"B".repeat(13)), "err.peptide.forms");
}

#[test]
fn a_mass_needs_every_residue_and_every_atom() {
    let e = read("AXK").molecules().unwrap_err();
    assert_eq!((e.key, e.params[1].1.as_str()), ("err.peptide.noMass", "2"));
    assert!(
        read("AX[Phospho]K").molecules().is_err(),
        "a named modification is not the mass of a gap"
    );
    assert!((mass("AX[+128.094963]") - mass("AK")).abs() < 1e-5);
    let e = read("G[Formula:C-9]").molecules().unwrap_err();
    assert_eq!(e.key, "err.peptide.negative");
    let gap = read("A[+10.5]K").molecules().unwrap().remove(0);
    assert_eq!(gap.formula(), None);
    assert_eq!(
        gap.isotopes(1, 1.0).unwrap_err().key,
        "err.peptide.noFormula"
    );
}

#[test]
fn an_isotope_of_the_whole_peptide_leaves_the_written_ones() {
    // the example of section 11.3.1, whose text says 75 carbons: the residues have 70, as counted by hand and by Pyteomics
    let p = read("<12C>ATPEILTVNS[Formula:C-1[13C1]]IGQLK");
    let a = p.molecules().unwrap().remove(0);
    assert_eq!(
        (a.counts.get("12C"), a.counts.get("13C"), a.counts.get("C")),
        (Some(&69), Some(&1), None)
    );
    let a = read("SEQUEN[Formula:[13C2][12C-2]H2N]CE")
        .molecules()
        .unwrap()
        .remove(0);
    assert_eq!(a.counts.get("13C"), Some(&2));
    assert_eq!(a.counts.get("12C"), None);
    // the ammonia lost from a 15N peptide is 15NH3
    let o = FragmentOpts {
        losses: true,
        ..FragmentOpts::default()
    };
    let p = read("<15N>KA");
    let f = p.fragments(&p.forms().unwrap(), &o).unwrap();
    let mz = |loss| {
        f.iter()
            .find(|f| f.series == Series::B && f.loss == loss)
            .unwrap()
            .mz
    };
    assert!((mz(None) - mz(Some("NH3")) - 18.023_584).abs() < 1e-5);
}

#[test]
fn charges_and_isotopes() {
    let a = read("AGK").molecules().unwrap().remove(0);
    assert_eq!(a.formula().as_deref(), Some("C11H22N4O4"));
    assert!((a.mz(1) - a.mass() - 1.007_276_5).abs() < 1e-6);
    assert!((a.mz(-1) - a.mass() + 1.007_276_5).abs() < 1e-6);
    assert!((a.mz(2) - (a.mass() / 2.0 + 1.007_276_5)).abs() < 1e-6);
    let peaks = a.isotopes(2, 0.001).unwrap();
    assert!((peaks[0].mz - a.mz(2)).abs() < 1e-9 && peaks[0].rel == 100.0);
    // first isotope peak: each heavy atom alone, from the abundances
    let odds = [
        (11.0, 0.0107 / 0.9893),
        (24.0, 0.000115 / 0.999885),
        (4.0, 0.00364 / 0.99636),
        (4.0, 0.00038 / 0.99757),
    ];
    let want: f64 = odds.iter().map(|(n, r)| 100.0 * n * r).sum();
    let got: f64 = peaks
        .iter()
        .filter(|p| (p.mz - a.mz(2) - 0.5).abs() < 0.1)
        .map(|p| p.rel)
        .sum();
    assert!((got - want).abs() < 1e-3, "{got} against {want}");
    assert!(a.isotopes(0, 1.0).is_err());
    // a chain long enough that its lightest peak is nearly gone still shows its tallest one
    let long = read(&"PEPTIDEK".repeat(25)).molecules().unwrap().remove(0);
    let peaks = long.isotopes(10, 1.0).unwrap();
    assert!(peaks.iter().any(|p| p.rel == 100.0) && peaks[0].mz > long.mz(10) + 0.2);
}

#[test]
fn a_rule_adds_once() {
    let twice = mass("<[Carbamidomethyl]@C>AC[Carbamidomethyl]K");
    assert!((twice - mass("AC[Carbamidomethyl]K")).abs() < 1e-9);
    assert!((mass("<[Oxidation]@M,N-term:M>MK") - mass("M[Oxidation]K")).abs() < 1e-9);
    assert!((mass("<[Oxidation]@C-term:K>KAK") - mass("KAK[Oxidation]")).abs() < 1e-9);
}

/// Texts cut, doubled and shuffled byte by byte: never a panic, and what is read is written and read back the same.
#[test]
fn any_text_is_read_or_refused() {
    let seeds = [
        "<13C><[TMT6plex]@K,N-term>[Phospho]^2[+1.5#a]?{Hex}[Acetyl]-EM[Oxidation]T[#a(0.5)]S(ES)[+2]K(?DQ)-[Amidated]/2",
        "A[Formula:[13C2]C-2 H2|INFO:n[x]]BZX[+10.25]T[#g1]S[Phospho#g1(0.9)]K",
    ];
    let mut state = 7u64;
    let mut next = |n: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        (state >> 33) as usize % n
    };
    let mut good = 0;
    for turn in 0..20_000 {
        let mut b = seeds[turn % 2].as_bytes().to_vec();
        for _ in 0..=next(3) {
            let (i, j) = (next(b.len()), next(b.len()));
            match next(3) {
                0 => drop(b.remove(i)),
                1 => b.insert(i, b[j]),
                _ => b.swap(i, j),
            }
        }
        let text = String::from_utf8(b).unwrap();
        if let Ok(p) = Peptide::parse(&text) {
            good += 1;
            let back = p.to_string();
            assert_eq!(read(&back), p, "{text} -> {back}");
            let _ = p.molecules();
        }
    }
    assert!(good > 500, "{good} texts read: the test tries too little");
}
