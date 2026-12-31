//! The id of a transition with what only its terms state. The rest of the program takes the collision energy and the dwell time of a trace that comes
//! from a reader from its id alone (`mzmlhead::srm_id`, `mzmlsrm::id_dwell`), but msconvert writes them in the XML for most makers.

use mzlab_core::mzmlhead::{srm_id, Chrom};
use mzlab_core::mzmlsrm::id_dwell;

/// Adds `ce=` and `dwell=` (ms) to the id of `t` when the file states them and the id does not. A name goes on to the end of the id, so they stand before it.
pub(super) fn spell(t: &mut Chrom) {
    if t.kind != "srm" {
        return;
    }
    let mut more = String::new();
    if let Some(ce) = t.ce.filter(|_| srm_id(&t.id).2.is_none()) {
        more += &format!(" ce={ce}");
    }
    if let Some(s) = t.dwell.filter(|_| id_dwell(&t.id).is_none()) {
        more += &format!(" dwell={}", mzlab_core::json::round(s * 1000.0, 4));
    }
    let at = t.id.find(" name=").unwrap_or(t.id.len());
    t.id.insert_str(at, &more);
}

#[cfg(test)]
mod tests {
    use super::spell;
    use mzlab_core::mzmlhead::{srm_id, Chrom};

    fn spelled(id: &str, ce: Option<f64>, dwell: Option<f64>) -> String {
        let mut t = Chrom {
            id: id.into(),
            kind: "srm".into(),
            ce,
            dwell,
            ..Default::default()
        };
        spell(&mut t);
        t.id
    }

    #[test]
    fn the_id_says_what_the_terms_say() {
        let id = spelled("SRM SIC 300.1,150.2", Some(20.5), Some(0.05));
        assert_eq!(id, "SRM SIC 300.1,150.2 ce=20.5 dwell=50");
        assert_eq!(srm_id(&id).2, Some(20.5));
        let named = spelled("SRM SIC Q1=300 Q3=150 name=my drug", Some(-9.0), None);
        assert_eq!(named, "SRM SIC Q1=300 Q3=150 ce=-9 name=my drug");
        assert_eq!(
            (srm_id(&named).2, srm_id(&named).3),
            (Some(-9.0), "my drug".into())
        );
    }

    #[test]
    fn an_id_that_says_it_stays() {
        for id in ["SRM SIC Q1=300 Q3=150 ce=20 dwell=50", "SRM SIC 300,150"] {
            let (ce, dwell) = if id.contains("ce=") {
                (Some(20.0), Some(0.05))
            } else {
                (None, None)
            };
            assert_eq!(spelled(id, ce, dwell), id);
        }
    }
}
