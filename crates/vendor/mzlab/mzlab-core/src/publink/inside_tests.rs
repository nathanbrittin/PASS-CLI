//! The inside of a `.zip` of a record read from its directory alone, and the small archive made of the bytes of one run.
use super::super::*;
use super::record;
use crate::idxread::ReadAt;
use crate::pack_read::FileSink;
use crate::zip::crc32;

struct Mem(Vec<u8>);
impl ReadAt for Mem {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let o = off as usize;
        let s = self.0.get(o..o + buf.len());
        buf.copy_from_slice(s.ok_or_else(|| Error::new("err.zip.bad"))?);
        Ok(())
    }
}

#[derive(Default)]
struct Files(Vec<(String, Vec<u8>)>);
impl FileSink for Files {
    fn exists(&mut self, _: &str) -> Result<bool> {
        Ok(false)
    }
    fn begin(&mut self, p: &str) -> Result<()> {
        self.0.push((p.into(), vec![]));
        Ok(())
    }
    fn write(&mut self, b: &[u8]) -> Result<()> {
        self.0.last_mut().unwrap().1.extend_from_slice(b);
        Ok(())
    }
    fn end(&mut self, keep: bool) -> Result<()> {
        assert!(keep);
        Ok(())
    }
}

/// Stored entries, each with a local extra field of its own length, which the directory does not tell.
fn zip(files: &[(&str, Vec<u8>)]) -> Vec<u8> {
    let (mut z, mut dir) = (Vec::new(), Vec::new());
    for (i, (name, d)) in files.iter().enumerate() {
        let at = z.len() as u32;
        let mut sizes = crc32(d).to_le_bytes().to_vec();
        sizes.extend((d.len() as u32).to_le_bytes());
        sizes.extend((d.len() as u32).to_le_bytes());
        sizes.extend((name.len() as u16).to_le_bytes());
        z.extend([0x50, 0x4B, 3, 4, 20, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        z.extend(&sizes);
        z.extend((4 * i as u16).to_le_bytes());
        z.extend(name.as_bytes());
        z.extend(vec![0; 4 * i]);
        z.extend(d);
        dir.extend([0x50, 0x4B, 1, 2, 20, 0, 20, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        dir.extend(&sizes);
        dir.extend([0; 12]);
        dir.extend(at.to_le_bytes());
        dir.extend(name.as_bytes());
    }
    let (n, size, at) = (files.len() as u16, dir.len() as u32, z.len() as u32);
    z.extend(dir);
    z.extend([0x50, 0x4B, 5, 6, 0, 0, 0, 0]);
    z.extend(n.to_le_bytes());
    z.extend(n.to_le_bytes());
    z.extend(size.to_le_bytes());
    z.extend(at.to_le_bytes());
    z.extend([0, 0]);
    z
}

fn sample() -> Vec<u8> {
    zip(&[
        ("day 1/a.mzML", b"first run".to_vec()),
        ("S.d/AcqData/x.bin", vec![1; 9]),
        ("notes.pdf", vec![2; 3 << 20]),
        ("S.d/AcqData/y.bin", vec![3; 8]),
        ("__MACOSX/day 1/._a.mzML", vec![4; 5]),
        ("more.zip", vec![5; 6]),
    ])
}

fn outer(len: usize) -> Record {
    let list = format!(
        r#"{{"id":7,"metadata":{{"title":"Invented","access_right":"open"}},"files":[{{"key":"A.zip","size":{len}}},{{"key":"b.mzML","size":5}}]}}"#
    );
    record("zenodo:7", &[&list])
}

/// The inside of `A.zip`, and how many bytes were asked for it.
fn inside(z: &[u8]) -> (Record, u64) {
    let mut look = Look::new(&outer(z.len()), "A.zip", None).unwrap();
    let mut asked = 0;
    while let Some((at, n)) = look.ask().unwrap() {
        asked += n;
        look.take(z[at as usize..(at + n) as usize].to_vec())
            .unwrap();
    }
    (look.record(), asked)
}

#[test]
fn the_inside_of_an_archive_is_listed_from_its_directory_alone() {
    let z = sample();
    let (r, asked) = inside(&z);
    assert!(asked < 70_000, "{asked} of {}", z.len());
    let runs = r.runs();
    let seen: Vec<_> = runs
        .iter()
        .map(|x| (&*x.name, x.known, x.bytes()))
        .collect();
    assert_eq!(
        seen,
        [
            ("S.d", true, Some(17)),
            ("day 1/a.mzML", true, Some(9)),
            ("more.zip", false, Some(6)),
            ("notes.pdf", false, Some(3 << 20)),
        ]
    );
    let doc = json::parse(r.json(&runs, false).as_bytes()).unwrap();
    assert_eq!(doc.get("inside").and_then(Value::str), Some("A.zip"));
    assert_eq!(doc.get("title").and_then(Value::str), Some("Invented"));
}

#[test]
fn the_bytes_of_one_run_make_an_archive_with_the_same_files() {
    let z = sample();
    let (r, _) = inside(&z);
    let run = &r.pick(&["S.d".into()]).unwrap()[0];
    let cut = r.cut(run).unwrap();
    assert_eq!(
        cut.spans.len(),
        2,
        "the big file between the two is not read"
    );
    let mut small: Vec<u8> = Vec::new();
    for &(from, to) in &cut.spans {
        small.extend(&z[from as usize..to as usize]);
    }
    small.extend(&cut.tail);
    assert!(small.len() < 1000, "{}", small.len());
    let (len, mut out) = (small.len() as u64, Files::default());
    let limit = zipread::Limit::Asked(1 << 20);
    zipread::unzip(
        &mut Mem(small),
        len,
        "S.d.zip",
        &mut out,
        limit,
        false,
        false,
    )
    .unwrap();
    assert_eq!(
        out.0,
        [
            ("S.d/AcqData/x.bin".to_string(), vec![1; 9]),
            ("S.d/AcqData/y.bin".to_string(), vec![3; 8]),
        ]
    );
}

#[test]
fn what_is_no_archive_or_does_not_arrive_whole_is_refused() {
    let z = sample();
    let key = |x: Result<Look>| x.err().unwrap().key;
    assert_eq!(
        key(Look::new(&outer(9), "b.mzML", None)),
        "err.publink.notZip"
    );
    assert_eq!(key(Look::new(&outer(9), "c.zip", None)), "err.publink.file");
    let mut look = Look::new(&outer(z.len()), "A.zip", None).unwrap();
    look.ask().unwrap().unwrap();
    assert_eq!(
        look.take(vec![0; 3]).unwrap_err().key,
        "err.publink.damaged"
    );
    // not a .zip: said once its end was read
    let mut look = Look::new(&outer(1000), "A.zip", None).unwrap();
    let (_, n) = look.ask().unwrap().unwrap();
    look.take(vec![0; n as usize]).unwrap();
    assert_eq!(look.ask().unwrap_err().key, "err.zip.bad");
}
