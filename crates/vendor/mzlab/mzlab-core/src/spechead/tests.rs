use super::*;

const GROUPS: &str = r#"<mzML><referenceableParamGroupList count="2">
<referenceableParamGroup id="ms2neg"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000129" name="negative scan"/>
<cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum"/></referenceableParamGroup>
<referenceableParamGroup id="f32z"><cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/><cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/></referenceableParamGroup>
</referenceableParamGroupList><run id="r">"#;

#[test]
fn quotes_order_entities_and_prefixes_do_not_matter() {
    let h = parse(
        r#"<m:spectrum xmlns:m="http://psi.hupo.org/ms/mzml" id='scan=1 &amp; b' index = "0" defaultArrayLength="4">
<m:cvParam value='2' name="ms level" accession='MS:1000511' cvRef="MS"/><!-- a comment <cvParam accession="MS:1000130"/> -->
<m:scanList><m:scan><m:cvParam unitName='minute' value="5.5" accession="MS:1000016" unitAccession='UO:0000031'/></m:scan></m:scanList>"#,
        &Groups::new(),
    )
    .unwrap();
    assert_eq!(h.id, "scan=1 & b");
    assert_eq!(
        (h.index, h.length, h.level(), h.polarity()),
        (Some(0), Some(4), 2, 0)
    );
    assert_eq!(h.rt(), Some((5.5, RtUnit::Minute)));
}

#[test]
fn groups_resolve_for_the_spectrum_and_its_arrays() {
    let g = groups(GROUPS);
    let h = parse(
        r#"<spectrum id="s" defaultArrayLength="2"><referenceableParamGroupRef ref="ms2neg"/>
<binaryDataArrayList count="1"><binaryDataArray encodedLength="4"><referenceableParamGroupRef ref="f32z"/><cvParam accession="MS:1000514" name="m/z array"/>
<binary><![CDATA[AAAA]]></binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        &g,
    )
    .unwrap();
    assert_eq!((h.level(), h.polarity(), h.profile()), (2, -1, true));
    let a = &h.arrays[0].terms;
    assert!(a.has("MS:1000521") && a.has("MS:1000574") && a.has("MS:1000514"));
}

#[test]
fn binary_text_and_cdata_are_kept_when_asked() {
    let g = Groups::new();
    let mut r = Reader::new(&g);
    r.keep_binary = true;
    let mut got = Vec::new();
    r.feed(
        r#"<spectrum id="a"><binaryDataArray><binary><![CDATA[AAAA]]></binary></binaryDataArray></spectrum><spectrum id="b"><binaryDataArray><binary>BB&#x41;A</binary></binaryDataArray></spectrum>"#,
        |h| got.push(h),
    );
    let texts: Vec<_> = got.iter().map(|h| h.arrays[0].text.as_str()).collect();
    assert_eq!(texts, ["AAAA", "BBAA"]);
}

#[test]
fn every_unit_of_a_retention_time_becomes_minutes() {
    for (unit, v, min) in [
        (r#"unitAccession="UO:0000031" unitName="minute""#, 1.5, 1.5),
        (r#"unitAccession="UO:0000010" unitName="second""#, 90.0, 1.5),
        (
            r#"unitAccession="UO:0000028" unitName="millisecond""#,
            120000.0,
            2.0,
        ),
        (r#"unitAccession="UO:0000032" unitName="hour""#, 0.5, 30.0),
        ("", 3.0, 3.0),
    ] {
        let h = parse(
            &format!(r#"<spectrum id="s"><scanList><scan><cvParam accession="MS:1000016" value="{v}" {unit}/></scan></scanList>"#),
            &Groups::new(),
        )
        .unwrap();
        assert!(
            (h.rt_minutes() - min).abs() < 1e-12,
            "{unit}: {}",
            h.rt_minutes()
        );
        assert_eq!(h.rt().unwrap().1 == RtUnit::Missing, unit.is_empty());
    }
}

#[test]
fn the_first_scan_gives_the_time_and_the_configuration() {
    let h = parse(
        r#"<spectrum id="s"><scanList count="2"><scan instrumentConfigurationRef="IC2"><cvParam accession="MS:1000016" value="1" unitName="minute"/></scan>
<scan instrumentConfigurationRef="IC3"><cvParam accession="MS:1000016" value="9" unitName="minute"/></scan></scanList></spectrum>"#,
        &Groups::new(),
    )
    .unwrap();
    assert_eq!(
        (h.rt_minutes(), h.scans, h.ic_ref.as_deref()),
        (1.0, 2, Some("IC2"))
    );
}

#[test]
fn precursors_keep_their_order_and_a_product_is_never_one() {
    let h = parse(
        r#"<spectrum id="s"><cvParam accession="MS:1000511" value="3"/><precursorList count="2">
<precursor spectrumRef="scan=1"><isolationWindow><cvParam accession="MS:1000827" value="600"/><cvParam accession="MS:1000828" value="1"/><cvParam accession="MS:1000829" value="2"/></isolationWindow>
<selectedIonList><selectedIon><cvParam accession="MS:1000744" value="600.3"/><cvParam accession="MS:1000041" value="2"/></selectedIon><selectedIon><cvParam accession="MS:1000744" value="1"/></selectedIon></selectedIonList>
<activation><cvParam accession="MS:1000133" name="collision-induced dissociation"/><cvParam accession="MS:1000045" value="35"/></activation></precursor>
<precursor spectrumRef="scan=2"><selectedIonList><selectedIon><cvParam accession="MS:1000744" value="400"/></selectedIon></selectedIonList></precursor></precursorList>
<productList><product><isolationWindow><cvParam accession="MS:1000827" value="250"/></isolationWindow></product></productList>"#,
        &Groups::new(),
    )
    .unwrap();
    let p = &h.precursors;
    assert_eq!(p.len(), 2);
    assert_eq!(
        (p[0].target(), p[0].edges(), p[0].selected(), p[0].charge()),
        (
            Some(600.0),
            (Some(599.0), Some(602.0)),
            Some(600.3),
            Some(2.0)
        )
    );
    assert_eq!(
        (p[0].energy(), p[0].method(), p[0].refer.as_deref()),
        (Some(35.0), Some("CID"), Some("scan=1"))
    );
    assert_eq!(
        (p[1].selected(), p[1].refer.as_deref()),
        (Some(400.0), Some("scan=2"))
    );
    assert_eq!(h.products[0].target(), Some(250.0));
    assert!(!h.terms.has("MS:1000827") && !h.terms.has("MS:1000744"));
}

#[test]
fn cut_or_broken_text_ends_the_scan_without_a_panic() {
    for t in [
        r#"<spectrum id="s"><cvParam accession="MS:1000511" value="2"/><cvPar"#,
        r#"<spectrum id="s"><cvParam accession=MS:1/>"#,
        "<",
        "<spectrum",
        "",
    ] {
        let _ = parse(t, &Groups::new());
    }
    let h = parse(
        r#"<spectrum id="s"><cvParam accession="MS:1000511" value="2"/><cvPar"#,
        &Groups::new(),
    )
    .unwrap();
    assert_eq!(h.level(), 2);
}

#[test]
fn unescape_keeps_a_broken_reference_and_normalizes_attribute_white_space() {
    assert_eq!(
        tags::unescape("a&lt;b&#65;&#x42;&bogus;&", false),
        "a<bAB&bogus;&"
    );
    assert_eq!(tags::unescape("a\tb\nc", true), "a b c");
    assert_eq!(tags::unescape("a&#9;b", true), "a\tb");
}

#[test]
fn the_byte_walks_agree_with_the_string_searches() {
    // namespace prefix: the last colon, also after characters of several bytes
    for name in [
        "spectrum",
        "m:spectrum",
        "a:b:c",
        ":x",
        "x:",
        "\u{e9}t\u{e9}:\u{f1}",
        "",
    ] {
        assert_eq!(
            tags::local(name),
            name.rsplit_once(':').map_or(name, |(_, l)| l)
        );
    }
    // text and values with characters of several bytes around the quote, the tag and the white space
    let text =
        "\u{b5}g <m:cvParam name='\u{e9}\tl\u{f1}' value=\"5 \u{b0}C &amp; more\"/>\u{2030}\n";
    let got: Vec<String> = tags::items(text)
        .map(|it| match it {
            tags::Item::Text(t) => format!("text {t}"),
            tags::Item::Tag(t) => format!("{} {:?} {:?}", t.name, t.attrs, t.kind),
        })
        .collect();
    assert_eq!(
        got,
        [
            "text \u{b5}g ",
            "cvParam [(\"name\", \"\u{e9} l\u{f1}\"), (\"value\", \"5 \u{b0}C & more\")] Empty",
            "text \u{2030}\n",
        ]
    );
    // text keeps its tab and line feed, an attribute value does not
    assert_eq!(tags::unescape("\u{e9}\t\n", false), "\u{e9}\t\n");
    assert_eq!(tags::unescape("\u{e9}\r", true), "\u{e9} ");
}

#[test]
fn an_empty_spectrum_in_a_precursor_does_not_panic() {
    let t = r#"<spectrum id="s"><precursorList><precursor><spectrum/><selectedIonList><selectedIon><cvParam accession="MS:1000744" value="400"/></selectedIon></selectedIonList></precursor></precursorList>"#;
    let _ = parse(t, &Groups::new());
}

#[test]
fn a_draft_0_99_spectrum_reads_like_its_1_1_twin() {
    // the 0.9x drafts: `msLevel` attribute, `paramGroupRef`, `spectrumDescription` and `ionSelection` with the selected m/z as `MS:1000040`
    let g = groups(
        r#"<mzML><referenceableParamGroupList count="1"><referenceableParamGroup id="ms2">
<cvParam cvLabel="MS" accession="MS:1000130" name="positive scan" value=""/></referenceableParamGroup></referenceableParamGroupList><run id="r">"#,
    );
    let h = parse(
        r#"<spectrum id="S20" scanNumber="20" msLevel="2"><spectrumDescription>
<cvParam cvLabel="MS" accession="MS:1000127" name="centroid mass spectrum" value=""/>
<precursorList count="1"><precursor spectrumRef="S19"><ionSelection><cvParam cvLabel="MS" accession="MS:1000040" name="m/z" value="445.34"/></ionSelection>
<activation><cvParam cvLabel="MS" accession="MS:1000045" name="collision energy" value="35"/></activation></precursor></precursorList>
<scan instrumentRef="LCQ"><paramGroupRef ref="ms2"/><cvParam cvLabel="MS" accession="MS:1000016" name="scan time" value="5.99" unitName="minute"/></scan>
</spectrumDescription></spectrum>"#,
        &g,
    )
    .unwrap();
    assert_eq!((h.level(), h.polarity(), h.rt_minutes()), (2, 1, 5.99));
    assert!(h.terms.has("MS:1000127"));
    let p = &h.precursors[0];
    assert_eq!((p.selected(), p.energy()), (Some(445.34), Some(35.0)));
}

#[test]
fn only_valid_draft_levels_take_precedence_over_the_body() {
    for (attr, expected) in [
        ("", 2),
        ("0", 2),
        ("-1", 2),
        ("1.5", 2),
        ("bad", 2),
        ("256", 2),
        (" 3 ", 3),
    ] {
        let xml = format!(
            r#"<spectrum msLevel="{attr}"><cvParam accession="MS:1000511" value="2"/></spectrum>"#
        );
        assert_eq!(
            parse(&xml, &Groups::new()).unwrap().level(),
            expected,
            "{attr}"
        );
    }
}

/// An MS2 header whose level param is `level`.
fn ms2_with(level: &str) -> Head {
    let xml = format!(
        r#"<spectrum id="s" defaultArrayLength="1">{level}<cvParam accession="MS:1000580" value=""/><userParam name="note" value="1"/><scanList count="1"><scan><cvParam accession="MS:1000016" value="1" unitAccession="UO:0000031"/></scan></scanList>
<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam accession="MS:1000744" value="250.5"/></selectedIon></selectedIonList></precursor></precursorList></spectrum>"#
    );
    parse(&xml, &Groups::new()).unwrap()
}

#[test]
fn a_broken_level_param_never_makes_an_ms2_an_ms1_and_is_told() {
    let whole = ms2_with(r#"<cvParam cvRef="MS" accession="MS:1000511" value="2"/>"#);
    assert_eq!((whole.level(), whole.odd()), (2, false));
    // an empty value states nothing and is no damage
    let empty = ms2_with(r#"<cvParam cvRef="MS" accession="MS:1000511" value=""/>"#);
    assert_eq!((empty.level(), empty.odd()), (2, false));
    // one byte changed: the name of the element, the accession, the name of its attribute
    for level in [
        r#"<cvPara/ cvRef="MS" accession="MS:1000511" value="2"/>"#,
        r#"<cvParam cvRef="MS" accession="MS:1000/11" value="2"/>"#,
        r#"<cvParam cvRef="MS" accession="MS:1000511" value="2/>"#,
        r#"<cvParam cvRef="MS" accession="MS:1000511 value="2"/>"#,
        r#"<cvParam cvRef="MS" accession="MS:1000611" value="2"/>"#,
        r#"<cvParam cvRef="MS" accessiom="MS:1000511" value="2"/>"#,
        "",
    ] {
        let h = ms2_with(level);
        assert_eq!((h.level(), h.odd()), (2, true), "{level}");
        // what follows the broken param is read
        assert_eq!((h.rt_minutes(), h.precursors.len()), (1.0, 1), "{level}");
    }
}

#[test]
fn an_ms1_without_a_level_is_not_odd_and_a_broken_param_of_another_term_is() {
    let one = |p: &str| {
        let xml = format!(r#"<spectrum id="s" defaultArrayLength="1">{p}</spectrum>"#);
        let h = parse(&xml, &Groups::new()).unwrap();
        (h.level(), h.odd())
    };
    assert_eq!(one(""), (1, false));
    assert_eq!(
        one(r#"<cvParam accession="MS:1000129" value=""/>"#),
        (1, false)
    );
    assert_eq!(
        one(r#"<cvPar#m accession="MS:1000129" value=""/>"#),
        (1, true)
    );
}

#[test]
fn a_changed_byte_in_any_tag_of_the_header_is_told_and_the_rest_is_read() {
    let text = r#"<spectrum index="2" id="scan=3" defaultArrayLength="1"><cvParam accession="MS:1000511" value="2"/><scanList><scan><cvParam accession="MS:1000016" value="1" unitAccession="UO:0000031"/></scan></scanList><precursorList count="1"><precursor/></precursorList>"#;
    let whole = parse(text, &Groups::new()).unwrap();
    assert!(!whole.odd() && whole.rt_minutes() == 1.0);
    // a byte of the start tag, and the `<` of a param
    for (from, to) in [
        ("index", "/ndex"),
        ("id=", "i/="),
        (" default", "/default"),
        ("\"1\"><cv", "\"1\">/cv"),
        ("<scan>", "/scan>"),
    ] {
        let h = parse(&text.replacen(from, to, 1), &Groups::new()).unwrap();
        assert_eq!((h.level(), h.odd()), (2, true), "{to}");
    }
}

#[test]
fn a_level_of_zero_states_no_level() {
    // msconvert writes `ms level 0` on ordinary scans of some files, with `MSn spectrum` and no precursor
    let plain = r#"<spectrum id="scan=1" index="0" defaultArrayLength="2"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="0"/>
<cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/>
<scanList><scan><cvParam accession="MS:1000016" name="scan start time" value="0.5" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>"#;
    let h = parse(plain, &Groups::new()).unwrap();
    assert_eq!((h.level(), h.odd()), (1, false));
    let with_precursor = format!(
        "{plain}<precursorList count=\"1\"><precursor><selectedIonList count=\"1\"><selectedIon><cvParam accession=\"MS:1000744\" name=\"selected ion m/z\" value=\"400.2\"/></selectedIon></selectedIonList></precursor></precursorList>"
    );
    assert_eq!(parse(&with_precursor, &Groups::new()).unwrap().level(), 2);
}
