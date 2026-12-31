#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)] // a test builds a file by offsets

use super::*;

const END: u32 = 0xFFFF_FFFE;
const NONE: u32 = 0xFFFF_FFFF;
pub(crate) const TSQ: &str = "Experiment Type: SRM\nCycle Time (sec): 0.600\nCompound Name | Start Time (min) | End Time (min) | Polarity | Precursor (m/z) | Product (m/z) | Collision Energy (V) | RF Lens | \n  Alpha |            1.000 |          2.800 | Positive |         200.100 |        90.200 |               12.500 |      46.000 | \n";

/// A synthetic OLE2 file with one device (`Dev`) and its stream `Text` of `text` (padded past the mini stream cutoff, so it is a big stream).
pub(crate) fn meth(text: &str) -> Vec<u8> {
    let mut body = text.as_bytes().to_vec();
    body.resize(body.len().max(4096) + 3, b'\n');
    let sectors = body.len().div_ceil(512);
    let mut h = vec![0u8; 512];
    h[..8].copy_from_slice(&ole_raw::SIGNATURE);
    h[0x1E..0x20].copy_from_slice(&9u16.to_le_bytes());
    h[0x20..0x22].copy_from_slice(&6u16.to_le_bytes());
    h[0x2C..0x30].copy_from_slice(&1u32.to_le_bytes());
    h[0x30..0x34].copy_from_slice(&1u32.to_le_bytes());
    h[0x38..0x3C].copy_from_slice(&0u32.to_le_bytes());
    h[0x3C..0x40].copy_from_slice(&END.to_le_bytes());
    h[0x44..0x48].copy_from_slice(&END.to_le_bytes());
    for i in 0..109 {
        let sid = if i == 0 { 0 } else { NONE };
        h[0x4C + 4 * i..0x50 + 4 * i].copy_from_slice(&sid.to_le_bytes());
    }
    let entry = |name: &str, typ: u8, child: u32, start: u32, size: u32| {
        let mut e = [0u8; 128];
        for (i, u) in name.encode_utf16().enumerate() {
            e[2 * i..2 * i + 2].copy_from_slice(&u.to_le_bytes());
        }
        e[0x40..0x42].copy_from_slice(&((name.len() as u16 + 1) * 2).to_le_bytes());
        e[0x42] = typ;
        e[0x44..0x48].copy_from_slice(&NONE.to_le_bytes());
        e[0x48..0x4C].copy_from_slice(&NONE.to_le_bytes());
        e[0x4C..0x50].copy_from_slice(&child.to_le_bytes());
        e[0x74..0x78].copy_from_slice(&start.to_le_bytes());
        e[0x78..0x7C].copy_from_slice(&size.to_le_bytes());
        e
    };
    let mut fat = vec![NONE; 128];
    fat[0] = 0xFFFF_FFFD;
    fat[1] = END;
    for k in 0..sectors {
        fat[2 + k] = if k + 1 == sectors { END } else { 3 + k as u32 };
    }
    let mut dir = entry("Root Entry", 5, 1, END, 0).to_vec();
    dir.extend(entry("Dev", 1, 2, 0, 0));
    dir.extend(entry("Text", 2, NONE, 2, body.len() as u32));
    dir.resize(512, 0);
    let mut out = h;
    out.extend(fat.iter().flat_map(|v| v.to_le_bytes()));
    out.extend(dir);
    out.extend(&body);
    out.resize(512 * (3 + sectors), 0);
    out
}

#[test]
fn a_meth_gives_the_method_document_of_its_texts() {
    let doc = from_meth(meth(TSQ), "x.meth", None).unwrap();
    assert!(doc.contains("\"schema\":\"method/1\""), "{doc}");
    assert!(doc.contains("\"format\":\"thermo-meth\""), "{doc}");
    assert!(doc.contains("\"q1\":200.1"), "{doc}");
    assert!(doc.contains("\"q3\":90.2"), "{doc}");
    // what only a `.raw` holds is not there, and nothing stands in for it
    assert!(!doc.contains("\"instrument\"") && !doc.contains("\"log_series\""));
    assert!(!doc.contains("left out"), "{doc}");
}

#[test]
fn the_same_text_gives_the_same_experiments_as_in_a_raw() {
    let doc = from_meth(meth(TSQ), "x.meth", None).unwrap();
    let blocks = vec![TSQ.to_string()];
    let (mut warn, items) = (Vec::new(), Vec::new());
    let (exps, _) = experiments_of(&blocks, &items, &mut warn);
    let want = obj(vec![("experiments", Some(V::Arr(exps)))])
        .unwrap()
        .json();
    assert!(doc.contains(&want[1..want.len() - 1]), "{doc}\n{want}");
}

#[test]
fn a_file_that_is_not_a_method_is_refused_with_its_own_key() {
    for bytes in [
        b"not a container".to_vec(),
        vec![0xD0; 4],
        meth("short")[..200].to_vec(),
    ] {
        let e = from_meth(bytes, "x.meth", None).unwrap_err();
        assert_eq!(e.key, "err.file.notMeth");
    }
    assert!(!is_container(b"MZ"));
}

/// The real methods of the reference library (`MZLAB_METH_FILES`, a comma list of paths; skipped when unset): a document with experiments and no error.
#[test]
fn real_meth_files_open_with_their_lc_program() {
    let Ok(list) = std::env::var("MZLAB_METH_FILES") else {
        return;
    };
    for p in list.split(',').filter(|p| !p.is_empty()) {
        let bytes = std::fs::read(p).unwrap();
        let doc = from_meth(bytes, "m.meth", None).unwrap();
        let at = doc.find("\"warnings\"").unwrap_or(doc.len());
        eprintln!(
            "meth: {} B, head {} warnings {}",
            doc.len(),
            doc.chars().take(900).collect::<String>(),
            &doc[at.min(doc.len())..]
        );
        let n = doc.matches("\"type\":\"").count();
        eprintln!("meth: {n} experiments");
        assert!(n > 0, "{p}: no experiment");
        // counts only: the settings of the Global Settings block come with the experiments
        let sets = doc.matches("\"label\":\"").count();
        eprintln!("meth: {sets} labelled settings");
        assert!(sets > 0, "{p}: no settings");
        for key in ["\"lc\"", "\"gradient\""] {
            assert!(doc.contains(key), "{p}: no {key}");
        }
    }
}

/// The container embedded in a library `.raw` (`MZLAB_METH_RAW`, skipped when unset) opened as a `.meth` gives the sections of the `.raw` method.
#[test]
fn the_container_of_a_raw_opened_as_a_meth_gives_the_raw_sections() {
    let Ok(p) = std::env::var("MZLAB_METH_RAW") else {
        return;
    };
    let bytes = std::fs::read(&p).unwrap();
    let at = bytes[..ole_raw::SEARCH]
        .windows(8)
        .position(|w| w == ole_raw::SIGNATURE)
        .unwrap();
    let raw_doc = crate::raw::method(std::io::Cursor::new(&bytes), "r.raw").unwrap();
    let end = bytes.len().min(at + ole_raw::MAX as usize);
    let meth_doc = from_meth(bytes[at..end].to_vec(), "m.meth", None).unwrap();
    let (a, b) = (
        crate::json::parse(raw_doc.as_bytes()).unwrap(),
        crate::json::parse(meth_doc.as_bytes()).unwrap(),
    );
    // the sections of the texts are the same bytes; `ms` of the `.raw` adds only the ionisation source its scans give
    for k in ["lc", "detectors", "autosampler"] {
        assert_eq!(a.get(k), b.get(k), "{k}");
    }
    let periods = |v: &crate::json::Value| v.get("ms").and_then(|m| m.get("periods")).cloned();
    assert_eq!(periods(&a), periods(&b));
}

const SUMMARY: &str = "Orbitrap Fusion Method Summary\r\n\r\nGlobal Settings\r\n\tMethod Duration (min) = 30\r\n\tUse Lock Masses = Off\r\n\r\nExperiment 1\r\n\tExperiment Name = MS\r\n\r\n\t\tScan MasterScan\r\n\t\t\tMSn Level = 1\r\n\t\t\tOrbitrap Resolution = 60K\r\n\t\t\tScan Range (m/z) = 150-800\r\n";

/// A `.meth` with a Fusion/Exploris summary gives the same experiments and settings as the same text in a `.raw` (one core path for site, app and CLI).
#[test]
fn a_fusion_summary_gives_experiments_and_settings_like_in_a_raw() {
    let doc = from_meth(meth(SUMMARY), "x.meth", None).unwrap();
    let blocks = vec![SUMMARY.to_string()];
    let (mut warn, items) = (Vec::new(), Vec::new());
    let (exps, settings) = experiments_of(&blocks, &items, &mut warn);
    let ms = ms_of(None, exps, None, settings::section(&settings))
        .unwrap()
        .json();
    assert!(doc.contains(&ms[1..ms.len() - 1]), "{doc}\n{ms}");
    assert!(doc.contains("\"id\":\"method_duration\""), "{doc}");
    assert!(doc.contains("\"label\":\"Method Duration (min)\""), "{doc}");
    assert!(doc.contains("\"resolution\":60000"), "{doc}");
    assert!(!doc.contains("meta.notDecoded"), "{doc}");
}
