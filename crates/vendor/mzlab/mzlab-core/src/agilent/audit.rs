//! The audit trail of the acquisition (`AcqData-CumulativeAuditTrail.xml` of a MassHunter GC/MS `.D`) as the entries of `method/1.log`: `at`, the date and time the
//! file states (the clock of the computer, not a retention time), and `text`, the comment. The trail of the method folder (who edited the method) is not the run's.

use super::meta::Item;
use crate::method::{obj, text, V};

const FILE: &str = "AcqData-CumulativeAuditTrail.xml";
const ENTRY: &str = "AuditTrailDataSet/AuditTrailEntry/";

pub(super) fn entries(items: &[Item]) -> Vec<V> {
    let (mut out, mut at) = (Vec::new(), None);
    for i in items.iter().filter(|i| i.origin == FILE) {
        match i.name.strip_prefix(ENTRY) {
            // each entry begins with its number: a time never passes to the next one
            Some("ID") => at = None,
            Some("TimeStamp") => at = text(&i.value),
            Some("Comment") => out.extend(obj(vec![("at", at.take()), ("text", text(&i.value))])),
            _ => {}
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_comment_has_the_time_of_its_own_entry() {
        let x = |id: u8, t: &str, c: &str| {
            format!("<AuditTrailEntry><ID>{id}</ID><User>u</User>{t}<Comment>{c}</Comment></AuditTrailEntry>")
        };
        let doc = format!(
            "<AuditTrailDataSet>{}{}</AuditTrailDataSet>",
            x(
                0,
                "<TimeStamp>2030-01-02T03:04:05+01:00</TimeStamp>",
                "Run begun."
            ),
            x(1, "", "Run saved.")
        );
        let read = |name: &str| {
            entries(&super::super::meta::collect(&[(name, doc.as_bytes())]))
                .iter()
                .map(V::json)
                .collect::<Vec<_>>()
        };
        assert_eq!(
            read(FILE),
            [
                r#"{"at":"2030-01-02T03:04:05+01:00","text":"Run begun."}"#,
                r#"{"text":"Run saved."}"#
            ]
        );
        assert!(read("AcqData/X.M/CumulativeAuditTrail.xml").is_empty());
    }
}
