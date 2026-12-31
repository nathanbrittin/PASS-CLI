//! `zipread` on archives built here: nested folders, stored and deflate entries, a bomb, an archive with only text, damaged ones.
use super::*;
use flate2::write::DeflateEncoder;
use flate2::Compression;
use std::io::Write;

struct Mem(Vec<u8>);
impl ReadAt for Mem {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let o = off as usize;
        buf.copy_from_slice(self.0.get(o..o + buf.len()).ok_or_else(|| bad("short"))?);
        Ok(())
    }
}

#[derive(Default)]
struct Sink {
    files: Vec<(String, Vec<u8>)>,
    open: bool,
}
impl FileSink for Sink {
    fn exists(&mut self, _: &str) -> Result<bool> {
        Ok(false)
    }
    fn begin(&mut self, p: &str) -> Result<()> {
        self.files.push((p.into(), vec![]));
        self.open = true;
        Ok(())
    }
    fn write(&mut self, b: &[u8]) -> Result<()> {
        self.files.last_mut().unwrap().1.extend_from_slice(b);
        Ok(())
    }
    fn end(&mut self, keep: bool) -> Result<()> {
        self.open = false;
        if !keep {
            self.files.pop();
        }
        Ok(())
    }
}

fn deflate(d: &[u8]) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), Compression::default());
    e.write_all(d).unwrap();
    e.finish().unwrap()
}

/// (name, method, bytes); `lie` changes the size the directory declares.
fn zip(files: &[(&str, u16, &[u8])], lie: u64) -> Vec<u8> {
    let (mut z, mut cd) = (Vec::new(), Vec::new());
    for (n, m, d) in files {
        let c = if *m == 8 { deflate(d) } else { d.to_vec() };
        let off = z.len() as u32;
        let crc = crate::zip::crc32(d);
        let size = d.len() as u64 + lie;
        z.extend_from_slice(&[0x50, 0x4B, 3, 4, 20, 0, 0, 0]);
        z.extend_from_slice(&m.to_le_bytes());
        z.extend_from_slice(&[0; 4]);
        z.extend_from_slice(&crc.to_le_bytes());
        z.extend_from_slice(&(c.len() as u32).to_le_bytes());
        z.extend_from_slice(&(size as u32).to_le_bytes());
        z.extend_from_slice(&(n.len() as u16).to_le_bytes());
        z.extend_from_slice(&[0, 0]);
        z.extend_from_slice(n.as_bytes());
        z.extend_from_slice(&c);
        cd.extend_from_slice(&[0x50, 0x4B, 1, 2, 20, 0, 20, 0, 0, 0]);
        cd.extend_from_slice(&m.to_le_bytes());
        cd.extend_from_slice(&[0; 4]);
        cd.extend_from_slice(&crc.to_le_bytes());
        cd.extend_from_slice(&(c.len() as u32).to_le_bytes());
        cd.extend_from_slice(&(size as u32).to_le_bytes());
        cd.extend_from_slice(&(n.len() as u16).to_le_bytes());
        cd.extend_from_slice(&[0; 12]);
        cd.extend_from_slice(&off.to_le_bytes());
        cd.extend_from_slice(n.as_bytes());
    }
    let at = z.len() as u32;
    z.extend_from_slice(&cd);
    z.extend_from_slice(&[0x50, 0x4B, 5, 6, 0, 0, 0, 0]);
    z.extend_from_slice(&(files.len() as u16).to_le_bytes());
    z.extend_from_slice(&(files.len() as u16).to_le_bytes());
    z.extend_from_slice(&(cd.len() as u32).to_le_bytes());
    z.extend_from_slice(&at.to_le_bytes());
    z.extend_from_slice(&[0, 0]);
    z
}

fn open(z: Vec<u8>) -> (Mem, u64) {
    let l = z.len() as u64;
    (Mem(z), l)
}

#[test]
fn nested_folders_are_kept_together_and_the_rest_is_left_out() {
    let xml = "<mzML>".repeat(500);
    let (mut m, l) = open(zip(
        &[
            ("run/a.mzML", 8, xml.as_bytes()),
            ("run/S1.d/analysis.tdf", 8, b"tdf bytes"),
            ("run/S1.d/sub/x.bin", 0, b"bin"),
            ("run/notes.txt", 0, b"hello"),
            ("__MACOSX/run/._a.mzML", 0, b"fork"),
        ],
        0,
    ));
    let es = list(&mut m, l).unwrap();
    let p = plan(&es, l, Limit::Usual(1 << 30)).unwrap();
    assert_eq!(p.keep.len(), 3);
    assert_eq!(p.ignored, 2);
    let mut s = Sink::default();
    for &i in &p.keep {
        extract(&mut m, l, &es[i], &es[i].name, &mut s).unwrap();
    }
    assert_eq!(s.files[0], ("run/a.mzML".to_string(), xml.into_bytes()));
    assert_eq!(s.files[2].0, "run/S1.d/sub/x.bin");
}

#[test]
fn a_zip_with_only_text_says_what_it_holds() {
    let (mut m, l) = open(zip(&[("a.txt", 0, b"x"), ("b.csv", 0, b"y")], 0));
    let e = plan(&list(&mut m, l).unwrap(), l, Limit::Usual(1 << 30)).unwrap_err();
    assert_eq!(e.key, "err.zip.noKnown");
    assert!(e
        .params
        .iter()
        .any(|(k, v)| *k == "names" && v == "a.txt, b.csv"));
}

/// Windows writes a file over 2 GB with method 9.
#[test]
fn a_deflate64_entry_is_read_and_checked() {
    let packed: Vec<u8> = vec![
        0x73, 0x74, 0x1c, 0xbd, 0xff, 0x07, 0xa3, 0xf7, 0xff, 0xc0, 0x71, 0xf4, 0xfe, 0x1f, 0x38,
        0x8e, 0x2e, 0x35, 0, 0,
    ];
    let mut z = zip(&[("run/a.mzML", 9, &packed)], 0);
    let (size, crc) = (200_000u32, crate::zip::crc32(&vec![b'A'; 200_000]));
    let cd = z.windows(4).position(|w| w == [0x50, 0x4B, 1, 2]).unwrap();
    z[cd + 16..cd + 20].copy_from_slice(&crc.to_le_bytes());
    z[cd + 24..cd + 28].copy_from_slice(&size.to_le_bytes());
    let (mut m, l) = open(z);
    let es = list(&mut m, l).unwrap();
    let mut s = Sink::default();
    extract(&mut m, l, &es[0], "a.mzML", &mut s).unwrap();
    assert_eq!(s.files[0].1, vec![b'A'; 200_000]);
    // a size the directory gets wrong is seen as for any entry
    m.0[cd + 24] ^= 1;
    let es = list(&mut m, l).unwrap();
    assert!(extract(&mut m, l, &es[0], "a.mzML", &mut s).is_err());
}

#[test]
fn a_bomb_is_stopped_by_the_declared_size_and_by_the_real_one() {
    // 100 MB of zeros in a few KB: the directory declares more than deflate can give
    let big = vec![0u8; 100 << 20];
    let (mut m, l) = open(zip(&[("b.mzML", 8, &big)], 0));
    assert_eq!(
        plan(&list(&mut m, l).unwrap(), l, Limit::Usual(1 << 20))
            .unwrap_err()
            .key,
        "err.zip.tooBig"
    );
    // declared small, real big: stops at the first byte over
    let (mut m, l) = open(zip(&[("b.mzML", 8, &big)], 0));
    let mut es = list(&mut m, l).unwrap();
    es[0].size = 4096;
    let mut s = Sink::default();
    let e = extract(&mut m, l, &es[0], "b.mzML", &mut s).unwrap_err();
    assert_eq!(e.key, "err.zip.bomb");
    assert!(s.files.is_empty());
    // a size no deflate stream can reach
    let (mut m, l) = open(zip(&[("b.mzML", 8, b"abc")], 5_000_000));
    assert_eq!(list(&mut m, l).unwrap_err().key, "err.zip.bomb");
}

#[test]
fn damaged_and_unsafe_archives_are_refused() {
    let (mut m, l) = open(zip(&[("../evil.mzML", 0, b"x")], 0));
    assert_eq!(list(&mut m, l).unwrap_err().key, "err.zip.unsafe");
    let (mut m, l) = open(zip(&[("/abs.mzML", 0, b"x")], 0));
    assert_eq!(list(&mut m, l).unwrap_err().key, "err.zip.unsafe");
    let (mut m, l) = open(vec![1, 2, 3, 4, 5]);
    assert_eq!(list(&mut m, l).unwrap_err().key, "err.zip.bad");
    // a flipped byte of the data: the CRC says so and nothing is kept
    let mut z = zip(&[("a.mzML", 0, b"<mzML>")], 0);
    z[36] ^= 1;
    let (mut m, l) = open(z);
    let es = list(&mut m, l).unwrap();
    let mut s = Sink::default();
    assert_eq!(
        extract(&mut m, l, &es[0], "a.mzML", &mut s)
            .unwrap_err()
            .key,
        "err.zip.crc"
    );
    assert!(s.files.is_empty());
}

#[test]
fn the_dry_run_document_lists_the_kept_files() {
    let (mut m, l) = open(zip(&[("a.mzML", 0, b"<mzML>"), ("t.txt", 0, b"x")], 0));
    let es = list(&mut m, l).unwrap();
    let p = plan(&es, l, Limit::Usual(1 << 30)).unwrap();
    assert_eq!(
        run_json(&es, &p, true),
        "{\"schema\":\"unzip-run/1\",\"ok\":true,\"dry_run\":true,\"files\":[{\"path\":\"a.mzML\",\"name\":\"a.mzML\",\"size\":6}],\"bytes\":6,\"ignored\":1}\n"
    );
}

#[test]
fn names_follow_the_folder_rule_and_clashes_are_refused() {
    assert_eq!(display_name("run/a.mzML"), "a.mzML");
    assert_eq!(
        display_name("run/S1.d/AcqData/MSScan.bin"),
        "S1.d/AcqData/MSScan.bin"
    );
    assert_eq!(display_name("x.RAW/_FUNC001.DAT"), "x.RAW/_FUNC001.DAT");
    // a Bruker flex sample: the spectra and their parameters, below the folder of the spots
    let fid = "data/mix/0_B1/1/1SRef/fid";
    assert_eq!(display_name(fid), "mix/0_B1/1/1SRef/fid");
    assert!(known(fid) && known("mix/0_B1/1/650.5.LIFT/1SRef/acqus"));
    assert!(!known("mix/0_B1/1/1SRef/pdata/1/procs") && !known("nmr/1/fid"));
    // a run whose folder lost its `.d`: its files stay together under the name of the folder
    for f in [
        "S 1/analysis.baf",
        "S 1/Calibrator.ami",
        "S 1/analysis.tdf_bin",
        "S 1/AcqData/MSScan.bin",
        "S 1/AcqData/x.m/acqmeth.xml",
        "S 1/DATA.MS",
        "S 1/_FUNC001.DAT",
        "S 1/_extern.inf",
        "S 1/Storage.mcf_idx",
        "S 1/ab_1.mcf",
    ] {
        let path = format!("study/raw/{f}");
        assert!(known(&path), "{f}");
        assert_eq!(display_name(&path), f);
    }
    // the instrument of a MASsoft run, never the settings of a program
    assert!(known("gas/run 1.env") && !known("site/.env"));
    assert!(!known("S 1/SampleInfo.xml") && !known("analysis.tdf_bin") && !known("S 1/_notes.txt"));
    let (mut m, l) = open(zip(&[("a/run.mzML", 0, b"x"), ("b/RUN.mzml", 0, b"y")], 0));
    assert_eq!(
        plan(&list(&mut m, l).unwrap(), l, Limit::Usual(1 << 20))
            .unwrap_err()
            .key,
        "err.zip.duplicate"
    );
}

/// `n` files of `size` bytes, each packed in `csize`.
fn sized(n: u64, csize: u64, size: u64) -> Vec<Entry> {
    (0..n)
        .map(|i| Entry {
            name: format!("r{i}.raw"),
            method: 8,
            csize,
            size,
            crc: 0,
            offset: i * (csize + 30),
        })
        .collect()
}

#[test]
fn an_archive_far_denser_than_measurement_files_is_refused_and_large_real_ones_pass() {
    const M: u64 = 1 << 20;
    let usual = Limit::Usual(64 << 30);
    let dense = sized(40, 200 << 10, 200 * M);
    let e = plan(&dense, 9 * M, usual).unwrap_err();
    assert_eq!(e.key, "err.zip.dense");
    // the limit typed by hand is the only one
    assert_eq!(
        plan(&dense, 9 * M, Limit::Asked(10 << 30)).unwrap().bytes,
        8000 * M
    );
    // the packed sizes cannot be inflated past the archive to get round the rule
    let mut lie = dense.clone();
    lie.push(sized(1, 1 << 40, 1 << 20).remove(0));
    lie[40].name = "x.raw".into();
    assert_eq!(plan(&lie, 9 * M, usual).unwrap_err().key, "err.zip.dense");
    // 60 GiB of large files packed 1.3, 20 and 200 times; a small run of blanks packed 1000 times
    for (csize, size) in [
        (3150 * M, 4096 * M),
        (205 * M, 4096 * M),
        (21 * M, 4096 * M),
    ] {
        let es = sized(15, csize, size);
        assert_eq!(plan(&es, 60 << 30, usual).unwrap().keep.len(), 15);
    }
    assert!(plan(&sized(1, M, 1000 * M), 2 * M, usual).is_ok());
}

/// A sink on a disk with `free` bytes left.
struct Tight {
    free: u64,
    old: bool,
    begun: usize,
}
impl FileSink for Tight {
    fn exists(&mut self, _: &str) -> Result<bool> {
        Ok(self.old)
    }
    fn begin(&mut self, _: &str) -> Result<()> {
        self.begun += 1;
        Ok(())
    }
    fn write(&mut self, _: &[u8]) -> Result<()> {
        Ok(())
    }
    fn end(&mut self, _: bool) -> Result<()> {
        Ok(())
    }
    fn room(&mut self, need: u64) -> Result<()> {
        if need > self.free {
            return Err(Error::new("full"));
        }
        Ok(())
    }
}

#[test]
fn the_room_is_asked_before_the_first_file_and_only_for_new_files() {
    let z = zip(&[("a.mzML", 8, &[7; 5000]), ("b.mzML", 0, &[8; 5000])], 0);
    let go = |free, old| {
        let (mut m, l) = open(z.clone());
        let mut s = Tight {
            free,
            old,
            begun: 0,
        };
        let r = unzip(
            &mut m,
            l,
            "a.zip",
            &mut s,
            Limit::Usual(1 << 30),
            true,
            false,
        );
        (r.map(|_| ()).map_err(|e| e.key), s.begun)
    };
    assert_eq!(go(9_999, false), (Err("full"), 0));
    assert_eq!(go(10_000, false), (Ok(()), 2));
    assert_eq!(go(0, true), (Ok(()), 2));
}

#[test]
fn only_an_archive_with_the_name_of_a_run_is_one_and_other_files_are_not_read() {
    let is = |n: &str, b: &[u8]| named_as_run(n, || b.to_vec());
    assert!(is("S1.raw", b"PK\x03\x04") && is("a/S1.D", b"PK\x03\x04rest"));
    assert!(is("S1.wiff", b"PK\x03\x04") && !is("S1.raw", b"PK\x03"));
    assert!(!is("S1.raw", b"\x01\xa1F\0") && !is("raw.dx", b"PK\x03\x04"));
    assert!(!named_as_run("S1.mzpeak", || unreachable!()));
}

#[test]
fn an_export_of_unicorn_is_written_whole() {
    let curve = [80, 75, 3, 4, 0, 0];
    let of: [(&str, u16, &[u8]); 3] = [
        ("Result.xml", 8, b"<Result/>"),
        ("Chrom.1.Xml", 8, b"<Chromatogram />"),
        ("Chrom.1_1_True", 0, &curve),
    ];
    let z = zip(&of, 0);
    let got = |z: Vec<u8>, name: &str| {
        let mut out = Sink::default();
        let (mut src, len) = open(z);
        unzip(
            &mut src,
            len,
            name,
            &mut out,
            Limit::Usual(1 << 30),
            false,
            false,
        )
        .map(|_| out.files)
    };
    let one = vec![("run 7.Result".to_string(), z.clone())];
    assert_eq!(got(z, "run 7.zip").unwrap(), one);
    // with a run beside it, or with no curve, it is an archive like the others
    let more: Vec<_> = of
        .into_iter()
        .chain([("a.mzML", 0, &b"<mzML/>"[..])])
        .collect();
    assert_eq!(got(zip(&more, 0), "run 7.zip").unwrap()[0].0, "a.mzML");
    assert!(got(zip(&of[..2], 0), "run 7.zip").is_err());
}

/// The peak lists beside a run are not runs of their own; an archive of peak lists alone gives them all.
#[test]
fn peak_lists_are_kept_only_when_the_archive_has_no_run() {
    let kept = |names: &[&str]| {
        let e: Vec<_> = names.iter().map(|n| (*n, 0, b"x".as_slice())).collect();
        let (mut m, l) = open(zip(&e, 0));
        let all = list(&mut m, l).unwrap();
        let p = plan(&all, l, Limit::Usual(1 << 20));
        p.map(|p| p.keep.len()).map_err(|e| e.key)
    };
    assert_eq!(kept(&["run.mzML", "run.mgf", "notes.txt"]), Ok(1));
    assert_eq!(
        kept(&["a/one.MGF", "two.pkl", "notes.txt", "__MACOSX/._two.pkl"]),
        Ok(2)
    );
    assert_eq!(kept(&["notes.txt", "s.1.1.2.dta"]), Err("err.zip.noKnown"));
}
