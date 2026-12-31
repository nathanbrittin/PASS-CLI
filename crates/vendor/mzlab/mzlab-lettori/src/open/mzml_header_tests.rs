//! The header of an mzML with two instrument configurations: the model, the serial number and the components come from the first one only.
#![allow(clippy::unwrap_used)]
use super::*;

const HEAD: &str = r#"<mzML><instrumentConfigurationList count="2">
<instrumentConfiguration id="IC1"><cvParam cvRef="MS" accession="MS:1000031" name="instrument model" value=""/>
<cvParam cvRef="MS" accession="MS:1000529" name="instrument serial number" value="S-1"/>
<componentList count="1"><source order="1"><cvParam cvRef="MS" accession="MS:1000073" name="electrospray ionization" value=""/></source></componentList></instrumentConfiguration>
<instrumentConfiguration id="IC2"><cvParam cvRef="MS" accession="MS:1000121" name="other model" value=""/>
<cvParam cvRef="MS" accession="MS:1000529" name="instrument serial number" value="S-2"/>
<componentList count="1"><analyzer order="1"><cvParam cvRef="MS" accession="MS:1000081" name="quadrupole" value=""/></analyzer></componentList></instrumentConfiguration>
</instrumentConfigurationList><run id="r1" startTimeStamp="2020-01-02T03:04:05Z">"#;

#[test]
fn only_the_first_instrument_configuration_makes_the_header() {
    let h = header_from(HEAD, "a.mzML", &Limits::sito()).unwrap();
    assert_eq!(
        h.instrument,
        Some(("MS:1000031".into(), "instrument model".into()))
    );
    assert_eq!(h.serial.as_deref(), Some("S-1"));
    assert_eq!(
        h.components,
        [(
            "source".to_string(),
            "MS:1000073".to_string(),
            "electrospray ionization".to_string()
        )]
    );
    assert_eq!(
        (h.run.as_str(), h.acquired.as_deref()),
        ("r1", Some("2020-01-02T03:04:05Z"))
    );
}

const SETTINGS_HEAD: &str = r#"<mzML><fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/></fileContent>
<sourceFileList count="1"><sourceFile id="RAW1" name="a.raw" location="file:///x"/></sourceFileList>
<contact><cvParam cvRef="MS" accession="MS:1000586" name="contact name" value="Ada &amp; Co"/></contact></fileDescription>
<scanSettingsList count="1"><scanSettings id="SS1"><sourceFileRefList count="1"><sourceFileRef ref="RAW1"/></sourceFileRefList>
<targetList count="1"><target><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500.25"/></target></targetList></scanSettings></scanSettingsList>
<run id="r1">"#;

#[test]
fn contact_and_scan_settings_go_to_the_written_header_unchanged() {
    use mzlab_core::mzmlwrite::MzmlWriter;
    let h = header_from(SETTINGS_HEAD, "a.mzML", &Limits::sito()).unwrap();
    assert_eq!(h.opaque.contacts.len(), 1);
    let w = MzmlWriter::new(Vec::new(), &h).unwrap();
    let text = String::from_utf8(w.finish().unwrap()).unwrap();
    let contact = r#"<contact><cvParam cvRef="MS" accession="MS:1000586" name="contact name" value="Ada &amp; Co"/></contact>"#;
    assert!(text.contains(&format!("</sourceFileList>{contact}</fileDescription>")));
    let at = text.find("<scanSettingsList").unwrap();
    assert!(at > text.find("</softwareList>").unwrap());
    assert!(at < text.find("<instrumentConfigurationList").unwrap());
    // the source of the original is named as the writer names it
    assert!(text.contains(r#"<sourceFileRef ref="SRC1"/>"#));
    assert!(text.contains(r#"value="500.25""#));
}

#[test]
fn a_block_that_is_not_well_formed_or_cites_an_unknown_source_is_left_out() {
    let torn = SETTINGS_HEAD.replace("</target>", "");
    assert!(header_from(&torn, "a.mzML", &Limits::sito())
        .unwrap()
        .opaque
        .scan_settings
        .is_none());
    let other = SETTINGS_HEAD.replace(r#"ref="RAW1""#, r#"ref="NOPE""#);
    assert!(header_from(&other, "a.mzML", &Limits::sito())
        .unwrap()
        .opaque
        .scan_settings
        .is_none());
}

fn settings_of(head: &str) -> mzlab_core::mzmlwrite::opaque::Opaque {
    header_from(head, "a.mzML", &Limits::sito()).unwrap().opaque
}

#[test]
fn a_block_is_kept_only_as_well_formed_xml_the_writer_can_declare() {
    let kept = |h: &str| settings_of(h).contacts.len();
    let with = |c: &str| SETTINGS_HEAD.replace("<contact>", &format!("<contact>{c}"));
    // an attribute with a bare `&`, an unquoted one, a prefixed name and an unknown vocabulary are refused
    assert_eq!(kept(&with(r#"<userParam name="n" value="A & B"/>"#)), 0);
    assert_eq!(kept(&with(r#"<userParam name=n value="x"/>"#)), 0);
    assert_eq!(kept(&with(r#"<m:x/>"#)), 0);
    assert_eq!(
        kept(&with(r#"<cvParam cvRef="XLS" accession="X:1" name="x"/>"#)),
        0
    );
    // a group reference is an element, a word in an attribute is not
    assert_eq!(kept(&with(r#"<referenceableParamGroupRef ref="g"/>"#)), 0);
    assert_eq!(
        kept(&with(
            r#"<userParam name="n" value="referenceableParamGroupRef"/>"#
        )),
        1
    );
    // a comment, even one that names the closing tag, is no part of the block
    let c = with("<!-- </contact> -->");
    assert!(!settings_of(&c).contacts[0].contains("<!--"));
    assert_eq!(kept(&c), 1);
}

#[test]
fn source_refs_are_rewritten_whatever_their_spelling() {
    for r in [
        r#"<sourceFileRef ref='RAW1'/>"#,
        "<sourceFileRef\nref=\"RAW1\"/>",
        r#"<sourceFileRef ref="RAW1"></sourceFileRef>"#,
    ] {
        let h = SETTINGS_HEAD.replace(r#"<sourceFileRef ref="RAW1"/>"#, r);
        let t = settings_of(&h).scan_settings.unwrap();
        assert!(t.contains(r#"<sourceFileRef ref="SRC1"/>"#), "{r}: {t}");
        assert!(
            !t.contains("RAW1") && !t.contains("</sourceFileRef>"),
            "{r}: {t}"
        );
    }
}

#[test]
fn an_old_name_and_an_unregistered_program_get_the_term_of_today() {
    let head = HEAD
        .replace(
            r#"<source order="1"><cvParam cvRef="MS" accession="MS:1000073" name="electrospray ionization" value=""/></source>"#,
            r#"<analyzer order="2"><cvParam cvRef="MS" accession="MS:1000079" name="fourier transform ion cyclotron resonance mass spectrometer" value=""/></analyzer>"#,
        )
        .replace(
            "<instrumentConfigurationList",
            r#"<softwareList count="1"><software id="s" version="2.0"><cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool" value="Peak &amp; Co"/></software></softwareList><instrumentConfigurationList"#,
        );
    let h = header_from(&head, "a.mzML", &Limits::sito()).unwrap();
    assert_eq!(
        h.components[0].2,
        "fourier transform ion cyclotron resonance"
    );
    let acq = ("MS:1000799".into(), "Peak & Co".into(), "2.0".into());
    assert_eq!(h.extra_software, [acq]);
    let w = mzlab_core::mzmlwrite::MzmlWriter::new(Vec::new(), &h).unwrap();
    let text = String::from_utf8(w.finish().unwrap()).unwrap();
    assert!(text.contains(r#"name="custom unreleased software tool" value="Peak &amp; Co"/>"#));
}

/// The official PSI example with a PDA has the names of 2009 in its source files and in its contact.
#[test]
fn a_source_and_a_contact_with_old_names_are_written_valid() {
    let head = r#"<mzML><fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/></fileContent>
<sourceFileList count="1"><sourceFile id="S" name="a.u2" location="file:///x"><cvParam cvRef="MS" accession="MS:1000816" name="Bruker U2 file" value=""/></sourceFile></sourceFileList>
<contact><cvParam cvRef="MS" accession="MS:1000590" value="contact organization" name = 'contact organization'/></contact></fileDescription>
<run id="r1">"#;
    let h = header_from(head, "a.mzML", &Limits::sito()).unwrap();
    let w = mzlab_core::mzmlwrite::MzmlWriter::new(Vec::new(), &h).unwrap();
    let written = w.finish().unwrap();
    let text = String::from_utf8_lossy(&written);
    assert!(text.contains(r#"name="Bruker U2 format""#));
    assert!(text.contains("value=\"contact organization\" name = 'contact affiliation'/>"));
    let r = mzlab_core::mzml_validate::validate(written.as_slice()).unwrap();
    assert!(r.problems.iter().all(|p| p.code != "name"));
}

/// OpenMS writes the attributes of a component (accuracy, inlet, reflectron) before its type; with no type the last attribute stays.
#[test]
fn a_component_is_its_type_wherever_it_stands() {
    let cv = |acc: &str, name: &str, value: &str| {
        format!(r#"<cvParam cvRef="MS" accession="{acc}" name="{name}" value="{value}"/>"#)
    };
    let head = |analyzer: &str| {
        format!(
            r#"<mzML><instrumentConfigurationList count="1"><instrumentConfiguration id="IC1"><componentList count="3"><source order="1">{}{}</source><analyzer order="2">{analyzer}</analyzer><detector order="3">{}{}</detector></componentList></instrumentConfiguration></instrumentConfigurationList><run id="r">"#,
            cv("MS:1000485", "nanospray inlet", ""),
            cv("MS:1000398", "nanoelectrospray", ""),
            cv("MS:1000028", "detector resolution", "0"),
            cv("MS:1000624", "inductive detector", ""),
        )
    };
    let accuracy = cv("MS:1000014", "accuracy", "0");
    let of = |analyzer: &str| -> Vec<String> {
        let h = header_from(&head(analyzer), "a.mzML", &Limits::sito()).unwrap();
        h.components.into_iter().map(|c| c.1).collect()
    };
    let full = format!(
        "{accuracy}{}{}",
        cv("MS:1000105", "reflectron off", ""),
        cv("MS:1000484", "orbitrap", "")
    );
    assert_eq!(of(&full), ["MS:1000398", "MS:1000484", "MS:1000624"]);
    assert_eq!(of(&accuracy), ["MS:1000398", "MS:1000014", "MS:1000624"]);
}
