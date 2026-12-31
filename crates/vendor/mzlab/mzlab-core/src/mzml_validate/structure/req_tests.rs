//! Regressions for bounded required-child tracking in the streaming mzML validator (#8881).

use super::{required_bit, run, Frame, Walk, REQUIRED};
use crate::mzml_validate::elements::Attrs;
use crate::mzml_validate::Severity;

fn required_errors(xml: &str) -> Vec<String> {
    let report = run(xml.as_bytes(), &mut |_| {}, usize::MAX).unwrap();
    report
        .problems
        .into_iter()
        .filter(|p| p.severity == Severity::Error && p.code == "required")
        .map(|p| p.message)
        .collect()
}

fn minimal_mzml(extra_mzml: &str, file_desc: &str, software: &str, binary: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <cvList count="1"><cv id="MS" fullName="MS" URI="https://example.org/ms"/></cvList>
  <fileDescription>{file_desc}</fileDescription>
  {software}
  <instrumentConfigurationList count="1"><instrumentConfiguration id="IC1"/></instrumentConfigurationList>
  <dataProcessingList count="1"><dataProcessing id="DP1"/></dataProcessingList>
  <run id="r1" defaultInstrumentConfigurationRef="IC1">
    <spectrumList count="1" defaultDataProcessingRef="DP1">
      <spectrum index="0" id="scan=1" defaultArrayLength="0">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/>
        <binaryDataArrayList count="1">
          <binaryDataArray encodedLength="0">{binary}</binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
  {extra_mzml}
</mzML>"#
    )
}

#[test]
fn required_table_fits_in_u8() {
    for (parent, needed) in REQUIRED {
        assert!(
            needed.len() <= u8::BITS as usize,
            "{parent} has {} required children",
            needed.len()
        );
        let mut mask = 0u8;
        for child in needed {
            let bit = required_bit(parent, child);
            assert_eq!(bit.count_ones(), 1, "{parent}/{child}");
            assert_eq!(mask & bit, 0, "duplicate bit for {parent}/{child}");
            mask |= bit;
        }
        assert_eq!(required_bit(parent, "cvParam"), 0);
        assert_eq!(required_bit(parent, "userParam"), 0);
        assert_eq!(required_bit(parent, "referenceableParamGroupRef"), 0);
        assert_eq!(required_bit(parent, "notRequired"), 0);
    }
    assert_eq!(required_bit("spectrumList", "spectrum"), 0);
}

#[test]
fn repeated_siblings_keep_required_tracking_bounded() {
    assert_eq!(std::mem::size_of::<u8>(), 1);
    let mut sink = |_| {};
    let mut walk = Walk::new(&mut sink);
    let tag = quick_xml::events::BytesStart::from_content("x", 1);
    let empty = Attrs::of(&tag);
    walk.start("mzML", &empty, 0);
    let base_size = std::mem::size_of::<Frame>();
    // 10,000 repeated siblings (params, non-required elements, and duplicated required child).
    for _ in 0..10_000 {
        walk.start("cvParam", &empty, 0);
        walk.end("cvParam");
        walk.start("userParam", &empty, 0);
        walk.end("userParam");
        walk.start("referenceableParamGroupRef", &empty, 0);
        walk.end("referenceableParamGroupRef");
        walk.start("extraSibling", &empty, 0);
        walk.end("extraSibling");
        walk.start("cvList", &empty, 0);
        walk.end("cvList");
    }
    let frame = walk.stack.last().unwrap();
    assert_eq!(std::mem::size_of_val(frame), base_size);
    // Parameters are excluded from `kids`; only extraSibling and cvList count (2 * 10,000).
    assert_eq!(frame.kids, 20_000);
    // Duplicated `cvList` sets only its single required bit once.
    assert_eq!(frame.seen_req, required_bit("mzML", "cvList"));
    assert_eq!(frame.seen_req.count_ones(), 1);
}

#[test]
fn missing_present_and_duplicated_required_children_are_preserved() {
    let ok = minimal_mzml(
        "",
        "<fileContent/>",
        r#"<softwareList count="1"><software id="s1" version="1"/></softwareList>"#,
        "<binary/>",
    );
    assert!(
        required_errors(&ok).is_empty(),
        "{:?}",
        required_errors(&ok)
    );

    let missing_fc = minimal_mzml(
        "",
        "",
        r#"<softwareList count="1"><software id="s1" version="1"/></softwareList>"#,
        "<binary/>",
    );
    assert_eq!(
        required_errors(&missing_fc),
        vec!["fileDescription has no fileContent"]
    );

    let missing_bin = minimal_mzml(
        "",
        "<fileContent/>",
        r#"<softwareList count="1"><software id="s1" version="1"/></softwareList>"#,
        "",
    );
    assert_eq!(
        required_errors(&missing_bin),
        vec!["binaryDataArray has no binary"]
    );

    let missing_sw = minimal_mzml("", "<fileContent/>", "", "<binary/>");
    assert_eq!(
        required_errors(&missing_sw),
        vec!["mzML has no softwareList"]
    );

    let duplicated = minimal_mzml(
        r#"<cvList count="0"/>"#,
        "<fileContent/><fileContent/>",
        r#"<softwareList count="1"><software id="s1" version="1"/></softwareList>"#,
        "<binary/><binary/>",
    );
    assert!(
        required_errors(&duplicated).is_empty(),
        "{:?}",
        required_errors(&duplicated)
    );

    let many_params = "<userParam name=\"x\" value=\"1\"/>".repeat(1_500);
    let with_many = minimal_mzml(
        &many_params,
        "<fileContent/>",
        r#"<softwareList count="1"><software id="s1" version="1"/></softwareList>"#,
        "<binary/>",
    );
    let rep = run(with_many.as_bytes(), &mut |_| {}, usize::MAX).unwrap();
    assert!(
        rep.problems
            .iter()
            .all(|p| p.severity != Severity::Error || p.code != "required"),
        "{:?}",
        rep.problems
    );
    assert_eq!(rep.spectra, 1);

    // Parameter tags before a spectrum must not advance its ordinal diagnostic.
    let bad_ord = ok.replacen(
        r#"<spectrum index="0" id="scan=1""#,
        r#"<userParam name="p" value="1"/><spectrum index="5" id="scan=1""#,
        1,
    );
    let ord_rep = run(bad_ord.as_bytes(), &mut |_| {}, usize::MAX).unwrap();
    let ord = ord_rep
        .problems
        .iter()
        .find(|p| p.code == "index")
        .expect("expected ordinal index diagnostic");
    assert_eq!(ord.message, "index is 5 and the spectrum is number 0");
}
