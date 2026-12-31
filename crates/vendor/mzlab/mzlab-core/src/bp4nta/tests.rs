use super::*;

const RECORD: &[u8] = include_bytes!("../../../../tests/data/mzrun/record.mzrun.json");
const PRESET: &[u8] = include_bytes!("../../../../tests/data/mzrun/preset.mzrun.json");

/// Three invented features: two fluorinated fragments and one formula (level 4), the same with three formulas (5b), no MS2 (none).
pub(crate) const PFAS: &str = r#"{"format":"pfas/1","algorithm":"pfas_evidence","params":{},"choices":[],"ms2_files":1,"features":[
{"id":"1","mz":412.5,"rt":7.25,"formula":"C8HF15O2","candidates":1,"ms2":{"fragments":[{"id":"CF3"},{"id":"C2F5"},{"id":"SO3"}],"losses":[{"id":"HF"}],"cf2_pairs":2}},
{"id":"2","mz":498.25,"rt":8.5,"formula":"C8HF17O3S","candidates":3,"ms2":{"fragments":[{"id":"FSO3"},{"id":"C3F7"}],"losses":[],"cf2_pairs":0}},
{"id":"3","mz":301.75,"rt":4.0,"formula":null,"candidates":0,"ms2":null}]}"#;

fn inp<'a>(pfas: Option<&'a [u8]>, notes: Option<&'a [u8]>) -> Inputs<'a> {
    Inputs {
        record: RECORD,
        pfas,
        notes,
        min_fragments: MIN_FRAGMENTS,
    }
}

fn v(t: &str) -> Value {
    parse(t.as_bytes()).unwrap()
}

fn field<'a>(d: &'a Value, id: &str) -> &'a Value {
    d.get("fields")
        .unwrap()
        .arr()
        .iter()
        .find(|f| f.get("id").and_then(Value::str) == Some(id))
        .unwrap()
}

#[test]
fn every_field_is_filled_from_the_record_or_listed_as_missing() {
    let d = v(&sheet_text(&inp(None, None)).unwrap());
    assert_eq!(d.get("schema").unwrap().str(), Some("bp4nta/1"));
    let fields = d.get("fields").unwrap().arr();
    assert_eq!(fields.len(), FIELDS.len());
    let missing: Vec<&str> = d
        .get("missing")
        .unwrap()
        .arr()
        .iter()
        .filter_map(Value::str)
        .collect();
    for f in fields {
        let id = f.get("id").unwrap().str().unwrap();
        let st = f.get("status").unwrap().str().unwrap();
        assert_eq!(st == "missing", missing.contains(&id), "{id}");
        assert_eq!(st == "missing", f.get("value").unwrap().is_null(), "{id}");
    }
    assert_eq!(
        field(&d, "samples").get("value").unwrap().str(),
        Some("2 files by role: blank 1, sample 1; series: A 2")
    );
    assert_eq!(
        field(&d, "qc_samples").get("value").unwrap().str(),
        Some("blank 1; blank kinds: procedure 1")
    );
    assert!(field(&d, "software")
        .get("value")
        .unwrap()
        .str()
        .unwrap()
        .starts_with("mzLab 1.0.0, commit 0000"));
    assert_eq!(
        field(&d, "workflow").get("value").unwrap().str(),
        Some("detect: features.detect (masstrace@1)")
    );
    assert_eq!(
        field(&d, "decisions").get("value").unwrap().str(),
        Some("1 recorded: role 1")
    );
    assert_eq!(
        field(&d, "limits").get("value").unwrap().str(),
        Some("vendor.conversion.external: synthetic")
    );
    for id in [
        "objectives",
        "chromatography",
        "instrument",
        "statistics",
        "identifications",
        "confidence_scale",
    ] {
        assert!(missing.contains(&id), "{id}");
    }
    assert!(d.get("pfas").unwrap().is_null());
    let c = d.get("counts").unwrap();
    assert_eq!(
        c.get("filled").unwrap().f64().unwrap() + c.get("missing").unwrap().f64().unwrap(),
        FIELDS.len() as f64
    );
}

#[test]
fn pfas_levels_stop_at_4_and_5b_and_say_what_the_next_level_needs() {
    let d = v(&sheet_text(&inp(Some(PFAS.as_bytes()), None)).unwrap());
    let p = d.get("pfas").unwrap();
    let rows = p.get("rows").unwrap().arr();
    let lv: Vec<Option<&str>> = rows
        .iter()
        .map(|r| r.get("pfas_level").unwrap().str())
        .collect();
    assert_eq!(lv, [Some("4"), Some("5b"), None]);
    let sch: Vec<Option<&str>> = rows
        .iter()
        .map(|r| r.get("schymanski").unwrap().str())
        .collect();
    assert_eq!(sch, [Some("4"), Some("5"), None]);
    assert_eq!(
        rows[0].get("reasons").unwrap().at(0).unwrap().str(),
        Some("2 fluorinated fragment(s) of 2 needed: CF3 C2F5")
    );
    assert!(rows[2]
        .get("next")
        .unwrap()
        .str()
        .unwrap()
        .starts_with("level 5b needs"));
    assert_eq!(
        field(&d, "identifications").get("value").unwrap().str(),
        Some("PFAS levels: 4: 1, 5b: 1, none: 1")
    );
    assert!(field(&d, "confidence_scale")
        .get("value")
        .unwrap()
        .str()
        .unwrap()
        .contains("Charbonnet"));
    // a stricter threshold lowers the rows, never raises them
    let strict = Inputs {
        min_fragments: 3,
        ..inp(Some(PFAS.as_bytes()), None)
    };
    let d = v(&sheet_text(&strict).unwrap());
    assert_eq!(
        d.get("pfas")
            .unwrap()
            .get("counts")
            .unwrap()
            .get("none")
            .unwrap()
            .f64(),
        Some(3.0)
    );
}

#[test]
fn notes_fill_missing_fields_and_an_unknown_field_is_refused_with_the_list() {
    let n = br#"{"chromatography":"C18, 15 min gradient","samples":"river water"}"#;
    let d = v(&sheet_text(&inp(None, Some(n))).unwrap());
    let c = field(&d, "chromatography");
    assert_eq!(c.get("status").unwrap().str(), Some("filled_by_note"));
    assert_eq!(c.get("note").unwrap().str(), Some("C18, 15 min gradient"));
    assert_eq!(
        field(&d, "samples").get("status").unwrap().str(),
        Some("filled")
    );
    let e = sheet_text(&inp(None, Some(br#"{"column":"x"}"#))).unwrap_err();
    assert_eq!(e.key, "err.bp4nta.field");
    assert!(e.to_string().contains("chromatography"));
}

#[test]
fn a_preset_or_another_document_is_an_input_error() {
    let e = sheet_text(&Inputs {
        record: PRESET,
        ..inp(None, None)
    })
    .unwrap_err();
    assert_eq!(e.key, "err.bp4nta.input");
    let e = sheet_text(&inp(Some(b"{\"format\":\"compare/1\"}"), None)).unwrap_err();
    assert_eq!(e.key, "err.bp4nta.input");
    assert!(sheet_text(&Inputs {
        record: b"nope",
        ..inp(None, None)
    })
    .is_err());
}

#[test]
fn the_csv_has_one_row_per_field_then_one_per_feature() {
    let t = sheet_csv(&inp(Some(PFAS.as_bytes()), None)).unwrap();
    let lines: Vec<&str> = t.lines().collect();
    assert_eq!(
        lines[0],
        "section,category,subcategory,id,status,value,note"
    );
    assert_eq!(lines.len(), 1 + FIELDS.len() + 2 + 3);
    assert!(lines[FIELDS.len() + 3].starts_with("feature,1,412.5,7.25,C8HF15O2,4,4,"));
}

/// A sample table without polarity does not leave the field empty when the plan read it from the files.
#[test]
fn the_polarity_comes_from_the_plan_when_the_sample_table_has_none() {
    let mut rec: String = std::str::from_utf8(RECORD).unwrap().to_string();
    let sheet = |rec: &str| {
        let mut i = inp(None, None);
        i.record = rec.as_bytes();
        let d = v(&sheet_text(&i).unwrap());
        let value = field(&d, "polarity").get("value").unwrap().clone();
        value.str().map(str::to_string)
    };
    assert_eq!(sheet(&rec).as_deref(), Some("positive 2"));
    rec = rec.replace("\"polarity\":\"+\",", "");
    assert_eq!(sheet(&rec), None);
    let (one, two) = ("\"bytes\":1000,\"name\"", "\"bytes\":900,\"name\"");
    rec = rec.replace(one, &format!("\"facets\":{{\"polarity\":[-1]}},{one}"));
    rec = rec.replace(two, &format!("\"facets\":{{\"polarity\":[1,-1]}},{two}"));
    assert_eq!(
        sheet(&rec).as_deref(),
        Some("negative 1, positive and negative 1")
    );
}
