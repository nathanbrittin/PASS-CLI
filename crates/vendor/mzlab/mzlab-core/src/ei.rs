//! Whether a run is electron ionisation (GC-MS): the one rule, for `api/fileinfo` and `mzlab-cli lib default`; the page reads the filters by the same word (amdis-azione.js). A scan filter with the word EI says it
//! (`EI Scan`, `EI SIM 91.0`, Thermo `+ c EI Full ms`), or the source of the mzML header, for a file whose scans carry no filter (MSConvert of a GC run).

/// A scan filter names electron ionisation: EI as a word of its own (not `EIC`, not `ESI`).
pub fn in_filter(filter: &str) -> bool {
    filter
        .split_ascii_whitespace()
        .any(|w| w.eq_ignore_ascii_case("ei"))
}

/// The names of the instrument components (`Metadata::components`) hold an electron ionisation source: cvParam MS:1000389, or the older wording of ANDI.
pub fn in_components(components: &[String]) -> bool {
    components.iter().any(|c| {
        let c = c.to_ascii_lowercase();
        c.contains("electron ionization") || c.contains("electron impact")
    })
}

#[cfg(test)]
mod tests {
    use super::{in_components, in_filter};

    #[test]
    fn ei_is_a_word_of_the_filter() {
        for f in [
            "EI Scan",
            "EI SIM 91.0,120.0",
            "+ c EI Full ms [50.00-450.00]",
            "ei",
        ] {
            assert!(in_filter(f), "{f}");
        }
        for f in [
            "",
            "Scan",
            "EIC 91.0",
            "+ p ESI Full ms [50.00-450.00]",
            "+ c APCI Q1MS",
            "SIM",
        ] {
            assert!(!in_filter(f), "{f}");
        }
    }

    #[test]
    fn the_source_of_the_header_is_read() {
        let c = |l: &[&str]| in_components(&l.iter().map(|x| x.to_string()).collect::<Vec<_>>());
        assert!(c(&[
            "electron ionization",
            "quadrupole",
            "electron multiplier"
        ]));
        assert!(
            !c(&[
                "electrospray ionization",
                "quadrupole",
                "electron multiplier"
            ]) && !c(&[])
        );
    }
}
