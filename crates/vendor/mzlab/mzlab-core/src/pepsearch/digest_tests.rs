use super::digest::{digest, Enzyme};
use super::*;

const PROTEIN: &[u8] = b"MAKPGRSTDEKLLFWR";

fn cut(sequence: &[u8], enzyme: Enzyme, missed: usize) -> Vec<String> {
    digest(sequence, enzyme, missed, (1, 100))
        .into_iter()
        .map(|r| String::from_utf8(sequence[r].to_vec()).unwrap())
        .collect()
}

#[test]
fn each_enzyme_cuts_where_its_rule_says() {
    // the first methionine is there or gone
    let cases: [(Enzyme, &[&str]); 7] = [
        (Enzyme::Trypsin, &["MAKPGR", "AKPGR", "STDEK", "LLFWR"]),
        (Enzyme::TrypsinP, &["MAK", "AK", "PGR", "STDEK", "LLFWR"]),
        (Enzyme::LysC, &["MAK", "AK", "PGRSTDEK", "LLFWR"]),
        (Enzyme::ArgC, &["MAKPGR", "AKPGR", "STDEKLLFWR"]),
        (Enzyme::GluC, &["MAKPGRSTD", "AKPGRSTD", "E", "KLLFWR"]),
        (Enzyme::AspN, &["MAKPGRST", "AKPGRST", "DEKLLFWR"]),
        (
            Enzyme::Chymotrypsin,
            &["MAKPGRSTDEKL", "AKPGRSTDEKL", "L", "F", "W", "R"],
        ),
    ];
    for (enzyme, expected) in cases {
        assert_eq!(cut(PROTEIN, enzyme, 0), expected, "{}", enzyme.name());
        assert_eq!(Enzyme::named(&enzyme.name().to_uppercase()), Some(enzyme));
    }
    assert_eq!(Enzyme::named("pepsin"), None);
}

#[test]
fn missed_cuts_stops_and_lengths() {
    let one = ["MAKPGR", "AKPGR", "MAKPGRSTDEK", "AKPGRSTDEK"];
    assert_eq!(cut(PROTEIN, Enzyme::Trypsin, 1)[..4], one);
    // a stop ends the peptide, and what follows it does not lose a methionine
    assert_eq!(cut(b"AAK*MCCK*", Enzyme::Trypsin, 2), ["AAK", "MCCK"]);
    let long = digest(PROTEIN, Enzyme::Trypsin, 2, (6, 10));
    let long: Vec<_> = long.into_iter().map(|r| (r.start, r.end)).collect();
    assert_eq!(long, [(0, 6), (1, 11), (6, 16)]);
}

#[test]
fn fasta_texts() {
    let text = "\u{feff}; old comment\n>P1 First protein\r\nmak pgr\r\nSTK*\r\n\n>P2\nAAK\n>rev_P1\nKTS\n>P3 broken\nAA1K\n>P4 empty\n";
    let f = Fasta::read(text.as_bytes()).unwrap();
    let names: Vec<_> = f.proteins.iter().map(|p| p.accession.as_str()).collect();
    assert_eq!(names, ["P1", "P2"]);
    assert_eq!(f.proteins[0].description, "First protein");
    assert_eq!(f.proteins[0].sequence, b"MAKPGRSTK*");
    assert_eq!(f.decoys, 1);
    assert_eq!(f.damaged, ["P3", "P4"]);
    for bad in ["", "ACDEFGHIK\n", ">only a name\n", "{\"json\": 1}"] {
        assert_eq!(
            Fasta::read(bad.as_bytes()).unwrap_err().key,
            "err.pepsearch.fasta"
        );
    }
}

#[test]
fn settings_that_cannot_be() {
    let standard = Settings::standard().unwrap();
    let fasta = || Fasta::read(b">P1\nAAAGGGSTDEKLLFWR\n").unwrap();
    let mut wrong = vec![];
    for name in ["length", "fragment", "charges", "series", "max_variable"] {
        let mut s = standard.clone();
        match name {
            "length" => s.length = (20, 10),
            "fragment" => s.fragment = Tolerance::Ppm(f64::NAN),
            "charges" => s.charges = (0, 3),
            "series" => s.series.clear(),
            _ => s.max_variable = 5,
        }
        wrong.push((name, s));
    }
    // a heavy residue and an ion that shares an atom with it
    let mut s = standard.clone();
    s.fixed.push(ModRule::parse("Label:13C(6)@K").unwrap());
    assert!(Database::new(fasta(), &s).is_ok());
    s.series.push(crate::peptide::Series::C);
    wrong.push(("series", s));
    for (name, s) in wrong {
        let e = Database::new(fasta(), &s).err().unwrap();
        assert_eq!(e.key, "err.pepsearch.setting", "{name}");
        assert_eq!(e.params[0].1, name);
    }
    for text in ["Oxidation", "INFO:x@M", "Acetyl@protein:K", "Oxidation@"] {
        assert!(ModRule::parse(text).is_err(), "{text}");
    }
    let short = Fasta::read(b">P1\nAAK\n").unwrap();
    let e = Database::new(short, &standard).err().unwrap();
    assert_eq!(e.key, "err.pepsearch.empty");
}
