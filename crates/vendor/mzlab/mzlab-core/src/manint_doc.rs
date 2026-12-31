//! The windows document of `manint::table_text` in its two accepted shapes (a bare list, or `{"windows": [...], "columns"?, "max_shift"?}`):
//! one reader checks it and adds the optional columns and default `max_shift`, so the CLI and the page hand the engine the same bytes.

use super::*;
use crate::json::{write_value, Out};

/// The windows of a document: the list itself or the `windows` of an object; none when there is no list or it is empty.
pub fn windows_list(doc: &Value) -> Option<&[Value]> {
    let l = match doc {
        Value::Obj(_) => doc.get("windows")?,
        v => v,
    };
    matches!(l, Value::Arr(_))
        .then(|| l.arr())
        .filter(|a| !a.is_empty())
}

/// `windows` checked (`err.manint.windows`, param `file` = `name`: not JSON, no `windows` list or an empty one) and with `columns` / `max_shift` put in it (replacing the document's own; none given = the text unchanged).
pub fn windows_doc(
    name: &str,
    windows: &str,
    columns: &[String],
    max_shift: Option<f64>,
) -> Result<String> {
    let bad = || Error::new("err.manint.windows").with("file", name);
    let doc = parse(windows.as_bytes()).map_err(|_| bad())?;
    windows_list(&doc).ok_or_else(bad)?;
    if columns.is_empty() && max_shift.is_none() {
        return Ok(windows.to_string());
    }
    let mut o = Out::default();
    o.raw("{");
    let mut first = true;
    let mut put = |o: &mut Out, k: &str| {
        if !std::mem::take(&mut first) {
            o.raw(",");
        }
        o.str(k).raw(":");
    };
    if let Value::Obj(_) = doc {
        for (k, v) in doc.entries() {
            let own = (k == "columns" && !columns.is_empty())
                || (k == "max_shift" && max_shift.is_some());
            if !own {
                put(&mut o, k);
                write_value(&mut o, v);
            }
        }
    } else {
        put(&mut o, "windows");
        write_value(&mut o, &doc);
    }
    if !columns.is_empty() {
        put(&mut o, "columns");
        o.raw("[");
        for (i, c) in columns.iter().enumerate() {
            if i > 0 {
                o.raw(",");
            }
            o.str(c);
        }
        o.raw("]");
    }
    if let Some(m) = max_shift {
        put(&mut o, "max_shift");
        o.num(m);
    }
    Ok(o.raw("}").0.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_shapes_take_the_options_and_a_document_without_a_window_is_refused() {
        let cols = vec!["sn".to_string()];
        let list = windows_doc("w", r#"[{"a":1}]"#, &cols, Some(0.5)).unwrap();
        let obj = windows_doc(
            "w",
            r#"{"windows":[{"a":1}],"columns":["fig"]}"#,
            &cols,
            Some(0.5),
        )
        .unwrap();
        assert_eq!(
            list,
            r#"{"windows":[{"a":1}],"columns":["sn"],"max_shift":0.5}"#
        );
        assert_eq!(obj, list);
        for bad in ["[]", "{}", "x", r#"{"windows":1}"#] {
            assert_eq!(
                windows_doc("w", bad, &[], None).unwrap_err().key,
                "err.manint.windows"
            );
        }
    }
}
