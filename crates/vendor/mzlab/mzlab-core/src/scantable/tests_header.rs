//! `read_head` against the previous header code (three source reads) under a counting source and the window cache.

use super::rows::Head;
use super::*;
use crate::window::Windowed;

struct Counting {
    data: Vec<u8>,
    calls: usize,
    bytes: u64,
}

impl ReadAt for Counting {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        self.calls += 1;
        self.bytes += buf.len() as u64;
        self.data.read_at(off, buf)
    }
}

/// The header code before `read_head`: the first read is only searched, then the head and the run text are read again.
fn old_head<R: ReadAt>(src: &mut Source<'_, R>) -> Result<Head> {
    let size = src.size;
    let head_end = {
        let first = src.read(0, size.min(4 << 20))?;
        find(&first, b"<run ").map(|p| p as u64)
    };
    let head_bytes = src.read(0, head_end.unwrap_or(200000.min(size)))?;
    let run_tag_lo = head_end.unwrap_or(0);
    let run_text = src.read(run_tag_lo, (run_tag_lo + 2000).min(size))?;
    Ok(Head::parse(
        &String::from_utf8_lossy(&head_bytes),
        &String::from_utf8_lossy(&run_text),
    ))
}

fn header(pad: usize, tail: usize, with_run: bool) -> Vec<u8> {
    let mut s = String::from("<mzML><instrumentConfigurationList count=\"1\"><instrumentConfiguration id=\"IC1\"><cvParam accession=\"MS:1000768\" name=\"x\"/><cvParam accession=\"MS:1000084\" name=\"TQMS\"/></instrumentConfiguration></instrumentConfigurationList>");
    s.push_str("<!--");
    s.push_str(&"x".repeat(pad));
    s.push_str("-->");
    if with_run {
        s.push_str("<run id=\"r\" defaultInstrumentConfigurationRef=\"IC1\" startTimeStamp=\"2020-01-01T00:00:00Z\">");
    }
    s.push_str(&"y".repeat(tail));
    s.into_bytes()
}

/// (calls, bytes) the source sees for `f` under the window cache.
fn measure(data: &[u8], new: bool) -> (Head, usize, u64) {
    let size = data.len() as u64;
    let mut c = Counting {
        data: data.to_vec(),
        calls: 0,
        bytes: 0,
    };
    let h = {
        let mut w = Windowed::new(&mut c, size);
        let mut src = Source {
            r: &mut w,
            size,
            spare: Vec::new(),
        };
        if new {
            read_head(&mut src)
        } else {
            old_head(&mut src)
        }
        .unwrap()
    };
    (h, c.calls, c.bytes)
}

#[test]
fn head_is_unchanged_and_the_first_read_is_reused() {
    // `<run ` near the start, after 4 MB (outside the first read), and absent
    let near = header(5_000, 3_000_000, true);
    let far = header(4_300_000, 1_000_000, true);
    let none = header(300_000, 3_000_000, false);
    let tiny = header(10, 5000, false);
    for data in [&near, &far, &none, &tiny] {
        let (old, _, _) = measure(data, false);
        let (new, _, _) = measure(data, true);
        assert_eq!(old, new);
    }
    let (_, oc, ob) = measure(&near, false);
    let (_, nc, nb) = measure(&near, true);
    eprintln!("near: {oc} reads {ob} B -> {nc} reads {nb} B");
    assert_eq!(oc - nc, 1, "one source read less");
    assert!(ob - nb >= 1 << 20, "about a window less: {ob} -> {nb}");
    // no `<run ` and a 200 000 B head that fits in the first read: one read
    let (_, nc, _) = measure(&none, true);
    assert_eq!(nc, 1);
    // `<run ` beyond the first read: the old reads are kept
    let (_, oc, _) = measure(&far, false);
    let (_, nc, _) = measure(&far, true);
    assert!(nc <= oc);
}

#[test]
fn scan_start_time_in_seconds_by_unit_name_or_accession() {
    let rt = |u: &str| {
        let h = format!("<spectrum id=\"s\"><scanList><scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"90\" {u}/>");
        crate::spechead::parse(&h, &Default::default())
            .unwrap()
            .rt_minutes()
    };
    assert_eq!(rt("unitName=\"second\""), 1.5);
    assert_eq!(rt("unitAccession=\"UO:0000010\""), 1.5);
    assert_eq!(rt("unitAccession=\"UO:0000010\" unitName=\"second\""), 1.5);
    assert_eq!(rt("unitAccession=\"UO:0000031\" unitName=\"minute\""), 90.0);
}

#[test]
fn the_header_read_directly_is_the_one_of_its_text_for_a_source_known_by_name() {
    for (name, nce) in [("run.RAW", true), ("run.wiff", false), ("run.yep", false)] {
        let h = crate::mzmlwrite::Header {
            sources: vec![name.into()],
            ..Default::default()
        };
        let doc = crate::mzmlwrite::MzmlWriter::new(Vec::new(), &h)
            .unwrap()
            .finish()
            .unwrap();
        let text = String::from_utf8(doc).unwrap();
        let written = super::rows::Head::parse(&text[..text.find("<run ").unwrap()], "");
        let direct = super::rows::Head::da_testata(&h).unwrap();
        assert_eq!((direct.nce(), written.nce()), (nce, nce), "{name}");
    }
}
