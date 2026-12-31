//! A list of offsets that skips a spectrum (a file cut or edited by hand with its index left as it was): the table holds every spectrum, as the walk
//! of the file does, so it agrees with the engine's sequential read.

use super::*;

/// An indexed mzML of `n` spectra whose index lists the spectra of `listed` only, and where each spectrum starts.
fn indexed(n: usize, listed: &[usize]) -> (Vec<u8>, Vec<u64>) {
    indexed_with(n, listed, "", "", "", "")
}

fn indexed_with(
    n: usize,
    listed: &[usize],
    gap: &str,
    space: &str,
    prolog: &str,
    before_close: &str,
) -> (Vec<u8>, Vec<u64>) {
    let mut s = format!(
        "<?xml version=\"1.0\"?>{prolog}<indexedmzML><mzML><run id=\"r\"><spectrumList count=\"",
    );
    s.push_str(&format!("{n}\">\n"));
    s.push_str(gap);
    let mut starts = Vec::new();
    for i in 0..n {
        let padding = if i == 0 { space } else { "" };
        let extra = if i == 0 { before_close } else { "" };
        starts.push(s.len() as u64);
        s.push_str(&format!(
            "<spectrum index=\"{i}\" id=\"scan={}\" defaultArrayLength=\"0\"><cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/><scanList count=\"1\"><scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{}\" unitName=\"minute\"/></scan></scanList><binaryDataArrayList count=\"0\"></binaryDataArrayList>{extra}</spectrum{padding}>\n",
            i + 1,
            i as f64 * 0.5
        ));
    }
    s.push_str("</spectrumList></run></mzML>\n");
    let list = s.len();
    s.push_str("<indexList count=\"1\"><index name=\"spectrum\">\n");
    for &i in listed {
        s.push_str(&format!(
            "<offset idRef=\"scan={}\">{}</offset>\n",
            i + 1,
            starts[i]
        ));
    }
    s.push_str(&format!(
        "</index></indexList><indexListOffset>{list}</indexListOffset></indexedmzML>\n"
    ));
    (s.into_bytes(), starts)
}

fn rows_of(data: &[u8]) -> Vec<(u64, f64)> {
    let mut d = data.to_vec();
    let t = read(&mut d, data.len() as u64).unwrap();
    t.rows.iter().map(|r| (r.start, r.rt)).collect()
}

#[test]
fn a_whole_list_is_used_and_a_list_that_skips_a_spectrum_is_set_aside() {
    let n = 6;
    let all: Vec<usize> = (0..n).collect();
    let (data, starts) = indexed(n, &all);
    let want: Vec<(u64, f64)> = starts
        .iter()
        .enumerate()
        .map(|(i, &a)| (a, i as f64 * 0.5))
        .collect();
    assert_eq!(rows_of(&data), want);
    // the last one left out of the index, one in the middle, the first
    for skip in [
        vec![0, 1, 2, 3, 4],
        vec![0, 1, 3, 4, 5],
        vec![1, 2, 3, 4, 5],
    ] {
        let (data, _) = indexed(n, &skip);
        assert_eq!(rows_of(&data), want, "index of {skip:?}");
    }
}

#[test]
fn the_index_attribute_is_read_only_as_a_whole_attribute() {
    assert_eq!(
        listed_check::index_attr(b"<spectrum index=\"7\" id=\"a\">"),
        Some(7)
    );
    assert_eq!(
        listed_check::index_attr(b"<spectrum\n  index='3'>"),
        Some(3)
    );
    assert_eq!(
        listed_check::index_attr(b"<spectrum scanIndex=\"9\" id=\"a\">"),
        None
    );
    assert_eq!(listed_check::index_attr(b"<spectrum id=\"a\">"), None);
}

#[test]
fn spaced_index_attributes_still_detect_missing_offsets() {
    let mut first = None;
    assert!(!listed_check::skipped(
        &mut first,
        0,
        br#"<spectrum index="0">"#
    ));
    assert!(listed_check::skipped(
        &mut first,
        1,
        br#"<spectrum id="scan index='1'" scanIndex="1" index = "2">"#
    ));
    assert_eq!(
        listed_check::index_attr(b"<spectrum index\t=\n' 7 '>"),
        Some(7)
    );
}

#[test]
fn a_comment_cannot_hide_a_later_unlisted_spectrum() {
    let mut bytes =
        b"<!-- </spectrumList> --><spectrum index='1'></spectrum></spectrumList>".to_vec();
    let mut src = Source {
        size: bytes.len() as u64,
        r: &mut bytes,
        spare: Vec::new(),
    };
    assert!(listed_check::more_after(&mut src, 0).unwrap());
}

#[test]
fn a_fake_close_in_a_comment_does_not_truncate_walked_scan_metadata() {
    let (data, _) = indexed(2, &[]);
    let xml = String::from_utf8(data)
        .unwrap()
        .replace("<spectrum index=", "<!-- gap --><spectrum index=")
        .replace(
            "<cvParam cvRef=\"MS\" accession=\"MS:1000511\"",
            "<!-- </spectrum> --><cvParam cvRef=\"MS\" accession=\"MS:1000511\"",
        )
        .replace(
            "name=\"ms level\" value=\"1\"",
            "name=\"ms level\" value=\"2\"",
        );
    let mut bytes = xml
        .split("<indexList ")
        .next()
        .unwrap()
        .trim_start_matches("<?xml version=\"1.0\"?><indexedmzML>")
        .as_bytes()
        .to_vec();
    let size = bytes.len() as u64;
    let table = read(&mut bytes, size).unwrap();
    assert_eq!(table.rows.len(), 2);
    assert_eq!((table.rows[1].level, table.rows[1].rt), (2, 0.5));
}

#[test]
fn an_encoded_index_cannot_hide_a_missing_scan() {
    let (data, starts) = indexed(3, &[0, 2]);
    for value in ["&#50;", "&#x32;"] {
        // Only the last spectrum grows, so the spectrum offsets stay valid.
        let xml = String::from_utf8(data.clone())
            .unwrap()
            .replace("index=\"2\"", &format!("index=\"{value}\""));
        let list = xml.find("<indexList ").unwrap();
        let (prefix, _) = xml.split_once("<indexListOffset>").unwrap();
        let fixed = format!("{prefix}<indexListOffset>{list}</indexListOffset></indexedmzML>");
        assert_eq!(
            rows_of(fixed.as_bytes()),
            [(starts[0], 0.0), (starts[1], 0.5), (starts[2], 1.0)]
        );
    }
}

#[test]
fn repeated_commented_closers_and_partial_comment_need_a_real_close() {
    let mut xml = "<!-- </spectrum> -->".repeat(4096);
    xml.push_str("<!-- </spectrum>");
    assert_eq!(source::closing(xml.as_bytes(), b"</spectrum>"), None);
    xml.push_str(" -->");
    let end = xml.len();
    xml.push_str("</spectrum>");
    assert_eq!(source::closing(xml.as_bytes(), b"</spectrum>"), Some(end));
}

#[test]
fn walked_comment_spanning_blocks_hides_fake_spectrum() {
    let (data, starts) = indexed(1, &[0]);
    let xml = String::from_utf8(data).unwrap();
    let (head, tail) = xml.split_at(starts[0] as usize);
    let (rest, index) = tail.split_once("<indexList ").unwrap();
    let padding = " ".repeat(1 << 20);
    let prefix = format!("{head}<!--{padding}<spectrum index=\"77\" id=\"fake\"></spectrum>-->");
    let index = index
        .replace(
            &format!(">{}</offset>", starts[0]),
            &format!(">{}</offset>", prefix.len()),
        )
        .replace(
            &format!(">{}</indexListOffset>", head.len() + rest.len()),
            &format!(">{}</indexListOffset>", prefix.len() + rest.len()),
        );
    let data = format!("{prefix}{rest}<indexList {index}");
    assert_eq!(rows_of(data.as_bytes()), [(prefix.len() as u64, 0.0)]);
}

#[test]
fn processing_instructions_do_not_open_comments_or_supply_spectrum_tags() {
    let (data, _) = indexed(1, &[]);
    let xml = String::from_utf8(data).unwrap();
    let body = xml
        .split_once("<indexList ")
        .unwrap()
        .0
        .trim_start_matches("<?xml version=\"1.0\"?><indexedmzML>");
    let xml = body
        .replace("</spectrum>", "<?note <!-- ?></spectrum>")
        .replace(
            "<spectrum index=",
            "<?note <spectrum id=\"fake\"></spectrum> <!-- ?><spectrum index=",
        );
    let start = xml.find("<spectrum index=").unwrap();
    assert_eq!(rows_of(xml.as_bytes()), [(start as u64, 0.0)]);
}

#[test]
fn spaced_spectrum_end_preserves_both_offsets_and_sequential_indexing() {
    for gap in ["", "<!-- gap -->"] {
        let (mut data, starts) = indexed_with(2, &[0, 1], gap, " \t\r\n ", "", "");
        let size = data.len() as u64;
        let table = read(&mut data, size).unwrap();
        assert_eq!(table.rows.len(), 2);
        assert_eq!(table.rows[0].end, starts[1] - 1);
        assert_eq!(table.rows[1].start, starts[1]);
        let prep = crate::upload::prepare_in(&mut data, size, "spaced.mzML", None, None).unwrap();
        let (_, stats) = crate::mzidx::build_mzml_to_vec(&prep.table, &data, 64 << 20).unwrap();
        assert_eq!((stats.scans, stats.missing), (2, 0));
    }
}

#[test]
fn spectrum_closer_requires_a_complete_xml_end_tag() {
    assert_eq!(source::spectrum_end(b"</spectrumList>"), None);
    assert_eq!(source::spectrum_end(b"</spectrum \t"), None);
    let s = b"<!-- </spectrum > --></spectrum \t>";
    assert_eq!(source::spectrum_end(s), Some((s.len() - 13, s.len())));
}

#[test]
fn listed_tail_inside_a_comment_uses_the_real_spectrum_end() {
    let comment = format!("<!--{}</spectrum>-->", " ".repeat(80));
    let (mut data, starts) = indexed_with(2, &[0, 1], "", "", "", &comment);
    let size = data.len() as u64;
    let table = read(&mut data, size).unwrap();
    assert_eq!(table.rows.len(), 2);
    assert_eq!(table.rows[0].end, starts[1] - 1);
}

#[test]
fn walked_doctype_skips_quoted_spectra_even_across_blocks() {
    for padding in [0, 1 << 20] {
        let prolog = format!(
            r#"<!DOCTYPE indexedmzML [<!-- ]> --><?note ]> ?><!ENTITY unused '{}]<spectrum index="77" id="fake"></spectrum>'>]>"#,
            " ".repeat(padding)
        );
        let (data, starts) = indexed_with(1, &[0], "<!-- gap -->", "", &prolog, "");
        assert_eq!(rows_of(&data), [(starts[0], 0.0)]);
    }
}

#[test]
#[cfg(not(target_arch = "wasm32"))]
fn immediate_and_late_uploads_distinguish_a_bad_count_from_a_cut_file() {
    let (data, _) = indexed(2, &[0, 1]);
    let xml = String::from_utf8(data)
        .unwrap()
        .replace("spectrumList count=\"2\"", "spectrumList count=\"3\"");
    let (before_end, _) = xml.split_once("</mzML>").unwrap();
    let cut = format!("{before_end}<!-- </mzML> --><![CDATA[</mzML>]]></mzML ");
    let closed = format!("{before_end}<?ignore </mzML>?></mzML \n>");
    for (input, cause) in [
        (xml, crate::mzml::FEWER),
        (closed, crate::mzml::FEWER),
        (cut, crate::readers::TRUNCATED),
    ] {
        let mut bytes = input.into_bytes();
        let size = bytes.len() as u64;
        let name = "short.mzML";
        let ready = crate::upload::prepare(&mut bytes, size, name).unwrap();
        let source = ready.table.source_json;
        assert!(source.contains(cause), "{source}");
        let other = bytes.clone();
        let (_, mut late) = crate::upload::prepare_late(&mut bytes, other, size, name).unwrap();
        assert_eq!(late().unwrap(), source);
    }
}

#[test]
fn mzml_close_split_across_tail_blocks_ignores_comment_text() {
    let mut bytes = vec![b' '; (1 << 20) - 2];
    bytes.extend_from_slice(b"<!-- </mzML> -->");
    bytes.resize((2 << 20) - 5, b' ');
    bytes.extend_from_slice(b"</mzML>");
    let size = bytes.len() as u64;
    let mut src = Source {
        r: &mut bytes,
        size,
        spare: Vec::new(),
    };
    assert!(src.mzml_closed(0).unwrap());
    src.size -= 1;
    assert!(!src.mzml_closed(0).unwrap());
}

#[test]
fn fallback_walk_reads_large_spectrum_bodies_in_blocks() {
    struct Bounded(Vec<u8>);
    impl ReadAt for Bounded {
        fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
            // Only read_head needs more than a single 1 MiB block.
            assert!(buf.len() <= 1 << 20 || (off == 0 && buf.len() <= 4 << 20));
            self.0.read_at(off, buf)
        }
    }
    let body = format!("<!--{}</spectrum>-->", " ".repeat(5 << 20));
    let (data, starts) = indexed_with(2, &[0, 1], "<!-- gap -->", " \n", "", &body);
    let size = data.len() as u64;
    let table = read_in(&mut Bounded(data), size, Some(&MemBudget::mb(12.0))).unwrap();
    assert_eq!(table.rows.len(), 2);
    assert_eq!(table.rows[0].end, starts[1] - 1);
    assert_eq!(table.rows[1].start, starts[1]);
}
