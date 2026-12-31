//! Links, lists and picks on invented records.
use super::*;

fn of(t: &str) -> (Archive, String, Option<String>, Option<u32>) {
    let l = read(t).unwrap_or_else(|e| panic!("{t}: {}", e.to_json()));
    (l.archive, l.id, l.file, l.scan)
}

#[test]
fn every_form_of_a_link_names_its_record() {
    let f = |s: &str| Some(s.to_string());
    for (t, a, id, file) in [
        ("https://zenodo.org/records/123456", Archive::Zenodo, "123456", None),
        (" <https://zenodo.org/record/123456#.Yabc> ", Archive::Zenodo, "123456", None),
        ("https://zenodo.org/records/123456/files/run%20A.mzML?download=1", Archive::Zenodo, "123456", f("run A.mzML")),
        ("https://zenodo.org/api/records/123456/files/A.raw/content", Archive::Zenodo, "123456", f("A.raw")),
        ("https://doi.org/10.5281/zenodo.123456", Archive::Zenodo, "123456", None),
        ("10.5281/ZENODO.123456", Archive::Zenodo, "123456", None),
        ("zenodo:123456", Archive::Zenodo, "123456", None),
        ("zenodo.org/records/123456", Archive::Zenodo, "123456", None),
        ("pxd999999", Archive::Pride, "PXD999999", None),
        ("https://www.ebi.ac.uk/pride/archive/projects/PXD999999", Archive::Pride, "PXD999999", None),
        ("https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD999999", Archive::Pride, "PXD999999", None),
        ("doi:10.6019/PXD999999", Archive::Pride, "PXD999999", None),
        ("ST999999", Archive::Workbench, "ST999999", None),
        ("https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST999999&StudyType=MS", Archive::Workbench, "ST999999", None),
        ("MSV000999999", Archive::Massive, "MSV000999999", None),
        ("https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000999999", Archive::Massive, "MSV000999999", None),
        ("ftp://massive-ftp.ucsd.edu/v01/MSV000999999/raw/A.raw", Archive::Massive, "MSV000999999", f("raw/A.raw")),
        ("mzspec:MSV000999999:raw/A.mzML", Archive::Massive, "MSV000999999", f("raw/A.mzML")),
        ("mtbls99999", Archive::MetaboLights, "MTBLS99999", None),
        ("https://www.ebi.ac.uk/metabolights/editor/MTBLS99999/files", Archive::MetaboLights, "MTBLS99999", None),
        ("https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS99999/FILES/A%201.mzML", Archive::MetaboLights, "MTBLS99999", f("FILES/A 1.mzML")),
        ("https://doi.org/10.6084/m9.figshare.99999999.v2", Archive::Figshare, "99999999", None),
        ("https://figshare.com/articles/dataset/Runs_of_2024/99999999/2", Archive::Figshare, "99999999", None),
        ("https://example.figshare.com/articles/dataset/2024/99999999", Archive::Figshare, "99999999", None),
        ("mzspec:ZENODO-123456:A.mzML", Archive::Zenodo, "123456", f("A.mzML")),
    ] {
        assert_eq!(of(t), (a, id.into(), file, None), "{t}");
    }
    assert_eq!(
        of("mzspec:PXD999999:A.raw:scan:42:PEPTIDEK/2"),
        (
            Archive::Pride,
            "PXD999999".into(),
            Some("A.raw".into()),
            Some(42)
        )
    );
}

#[test]
fn what_is_not_a_known_record_is_refused_with_its_reason() {
    for (t, key) in [
        ("", "err.publink.unread"),
        ("aspirin", "err.publink.unread"),
        ("PXD12", "err.publink.unread"),
        ("https://zenodo.org/communities/x", "err.publink.unread"),
        ("https://example.org/a.mzML", "err.publink.host"),
        (
            "https://zenodo.org.example.org/records/1",
            "err.publink.host",
        ),
        ("https://notebi.ac.uk/PXD999999", "err.publink.host"),
        ("RMSV000999999", "err.publink.archive"),
        ("10.6084/m9.figshare.c.99999999", "err.publink.archive"),
        (
            "https://figshare.com/authors/x/99999999",
            "err.publink.unread",
        ),
        (
            "mzspec:GNPS:GNPS-LIBRARY:accession:X1",
            "err.publink.archive",
        ),
        ("è/ù", "err.publink.unread"),
    ] {
        assert_eq!(read(t).unwrap_err().key, key, "{t}");
    }
}

#[test]
fn only_the_archives_are_asked() {
    for u in [
        "https://zenodo.org/api/records/1",
        "https://ftp.pride.ebi.ac.uk/x",
        "https://s3-eu-west-1.amazonaws.com/pstorage-x/5/a.mzML?X-Amz-Date=1",
    ] {
        assert!(allowed(u), "{u}");
    }
    for u in [
        "http://zenodo.org/x",
        "https://zenodo.org:8443/x",
        "https://zenodo.org@example.org/x",
        "https://example.org\\zenodo.org/",
        "https://127.0.0.1/",
        "https://s3-eu-west-1.amazonaws.com/other/a.mzML",
        "file:///etc/passwd",
    ] {
        assert!(!allowed(u), "{u}");
    }
}

fn record(link: &str, bodies: &[&str]) -> Record {
    let mut r = Record::new(read(link).unwrap());
    for b in bodies {
        assert!(allowed(&r.ask().unwrap()));
        r.take(b.as_bytes()).unwrap();
    }
    assert_eq!(r.ask(), None);
    r
}

#[path = "inside_tests.rs"]
mod inside_tests;

#[test]
fn a_zenodo_record_gives_its_files_with_size_and_checksum() {
    let r = record(
        "zenodo:11",
        &[
            r#"{"id":12,"metadata":{"title":"Invented","license":{"id":"cc-zero"},"access_right":"open"},"files":[
            {"key":"notes.pdf","size":10,"checksum":"md5:AA"},{"key":"b c.wiff","size":5,"checksum":"md5:bb"},{"key":"b c.wiff.scan","size":7},{"key":"../x.mzML","size":1}]}"#,
        ],
    );
    assert_eq!(r.link.id, "12", "the newest version of the record");
    let runs = r.runs();
    assert_eq!(
        runs.iter()
            .map(|x| (x.name.as_str(), x.known, x.bytes()))
            .collect::<Vec<_>>(),
        [("b c.wiff", true, Some(12)), ("notes.pdf", false, Some(10))]
    );
    assert_eq!(
        runs[0].files[0].url,
        "https://zenodo.org/api/records/12/files/b%20c.wiff/content"
    );
    assert_eq!(runs[1].files[0].md5.as_deref(), Some("aa"));
    let v = json::parse(r.json(&runs, false).as_bytes()).unwrap();
    assert_eq!(v.get("license").and_then(Value::str), Some("cc-zero"));
}

#[test]
fn a_closed_or_empty_record_says_so() {
    let err = |link: &str, body: &str| {
        Record::new(read(link).unwrap())
            .take(body.as_bytes())
            .unwrap_err()
            .key
    };
    assert_eq!(
        err(
            "zenodo:1",
            r#"{"id":1,"metadata":{"access_right":"restricted"},"files":[]}"#
        ),
        "err.publink.closed"
    );
    assert_eq!(
        err(
            "zenodo:1",
            r#"{"id":1,"metadata":{"access_right":"open"},"files":[]}"#
        ),
        "err.publink.empty"
    );
    assert_eq!(err("PXD999999", "[]"), "err.publink.empty");
    assert_eq!(err("PXD999999", "<html>"), "err.publink.answer");
}

#[test]
fn a_pride_list_is_read_page_after_page() {
    let one = |i: usize| {
        format!(
            r#"{{"fileName":"{i}.raw","fileSizeBytes":{i},"publicFileLocations":[{{"value":"prd_ascp@fasp.ebi.ac.uk:pride/data/archive/2099/01/PXD999999/{i}.raw"}},{{"value":"ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2099/01/PXD999999/{i} #a.raw"}}]}}"#
        )
    };
    let page = |a: usize, b: usize| format!("[{}]", (a..b).map(one).collect::<Vec<_>>().join(","));
    let r = record("PXD999999", &[&page(0, 100), &page(100, 130)]);
    assert_eq!(r.runs().len(), 130);
    assert_eq!(
        r.pick(&["7 #a.raw".into()]).unwrap()[0].files[0].url,
        "https://ftp.pride.ebi.ac.uk/pride/data/archive/2099/01/PXD999999/7%20%23a.raw"
    );
}

#[test]
fn the_address_of_one_pride_file_needs_no_list() {
    let r = record(
        "https://ftp.pride.ebi.ac.uk/pride/data/archive/2099/01/PXD999999/a%20b.mzML",
        &[],
    );
    let runs = r.runs();
    assert_eq!(
        (runs[0].name.as_str(), runs[0].files[0].url.as_str()),
        (
            "a b.mzML",
            "https://ftp.pride.ebi.ac.uk/pride/data/archive/2099/01/PXD999999/a%20b.mzML"
        )
    );
    let folder = Record::new(
        read("https://ftp.pride.ebi.ac.uk/pride/data/archive/2099/01/PXD999999/").unwrap(),
    );
    assert!(folder.ask().is_some(), "a folder is listed");
}

#[test]
fn a_vendor_folder_is_one_run_and_is_picked_by_name() {
    let r = record(
        "MSV000999999",
        &[
            r#"[{"filepath":"raw/x/S1.raw/_FUNC001.DAT","size":5},{"filepath":"raw/x/S1.raw/_HEADER.TXT","size":2},{"filepath":"raw/y/S2.d/AcqData/MSScan.bin","size":3},
            {"filepath":"raw/y/S1.mzML","size":0},{"filepath":"other/S1.mzML","size":4},{"filepath":"ccms/params.xml","size":4}]"#,
        ],
    );
    let names: Vec<String> = r.runs().into_iter().map(|x| x.name).collect();
    assert_eq!(
        names,
        [
            "other/S1.mzML",
            "raw/x/S1.raw",
            "raw/y/S1.mzML",
            "raw/y/S2.d",
            "ccms/params.xml"
        ]
    );
    let p = r
        .pick(&[
            "S1.raw".into(),
            "raw/x/S1.raw/_FUNC001.DAT".into(),
            "S2.d".into(),
        ])
        .unwrap();
    assert_eq!(
        p.iter()
            .map(|x| (x.files.len(), x.bytes()))
            .collect::<Vec<_>>(),
        [(2, Some(7)), (1, Some(3))]
    );
    // two runs have this last name: the whole one is asked for
    assert_eq!(
        r.pick(&["S1.mzML".into()]).unwrap_err().key,
        "err.publink.file"
    );
    assert_eq!(
        r.pick(&["other/S1.mzML".into()]).unwrap()[0].bytes(),
        Some(4)
    );
    assert_eq!(
        r.pick(&["raw/y/S1.mzML".into()]).unwrap()[0].bytes(),
        None,
        "a size the archive does not know"
    );
}

#[test]
fn a_workbench_study_gives_its_archives() {
    let r = record(
        "ST999999",
        &[
            r#"[{"ARCHIVE":"ST999999.zip","FILENAME":"a/1.mzML","FILESIZE":"5"},{"ARCHIVE":"ST999999.zip","FILENAME":"a/2.mzML","FILESIZE":"5"},{"ARCHIVE":"ST999999_b.7z","FILENAME":"b","FILESIZE":"5"}]"#,
        ],
    );
    let runs = r.runs();
    assert_eq!(
        runs.iter()
            .map(|x| (x.name.as_str(), x.known))
            .collect::<Vec<_>>(),
        [("ST999999.zip", true), ("ST999999_b.7z", false)]
    );
    assert_eq!(
        runs[0].files[0].url,
        "https://www.metabolomicsworkbench.org/studydownload/ST999999.zip"
    );
}

fn checked(f: &Remote, bytes: &[u8]) -> Option<&'static str> {
    let mut c = Check::new(f);
    for part in bytes.chunks(7) {
        if let Err(e) = c.add(part) {
            return Some(e.key);
        }
    }
    c.end().err().map(|e| e.key)
}

#[test]
fn a_download_is_kept_only_when_it_is_the_file_of_the_list() {
    let f = |url: &str, bytes, md5: Option<&str>| Remote {
        path: "a.mzML".into(),
        url: url.into(),
        bytes,
        md5: md5.map(Into::into),
        entry: None,
    };
    let z = "https://zenodo.org/x";
    // RFC 1321, and a text longer than one block
    let long = "12345678901234567890123456789012345678901234567890123456789012345678901234567890";
    for (text, md5) in [
        ("", "d41d8cd98f00b204e9800998ecf8427e"),
        ("message digest", "f96b697d7cb7938d525a2f31aaf161d0"),
        (long, "57edf4a22be3c955ac49da2e2107b67a"),
    ] {
        assert_eq!(
            checked(&f(z, Some(text.len() as u64), Some(md5)), text.as_bytes()),
            None,
            "{text}"
        );
    }
    let bad = Some("err.publink.damaged");
    assert_eq!(
        checked(&f(z, None, Some("d41d8cd98f00b204e9800998ecf8427e")), b"x"),
        bad,
        "another checksum"
    );
    assert_eq!(checked(&f(z, Some(3), None), b"ab"), bad, "cut short");
    assert_eq!(
        checked(&f(z, Some(3), None), b"abcd"),
        bad,
        "longer than the list says"
    );
    assert_eq!(checked(&f(z, None, None), b""), bad, "nothing came");
    assert_eq!(checked(&f(z, None, None), b"a"), None);
    // MassIVE writes text files again with other line ends
    let m = |path: &str| Remote {
        path: path.into(),
        ..f("https://massive.ucsd.edu/x", Some(3), None)
    };
    assert_eq!(checked(&m("S1.raw/_HEADER.TXT"), b"abcd"), None);
    assert_eq!(checked(&m("S1.raw/_FUNC001.DAT"), b"abcd"), bad);
}

#[test]
fn a_web_page_reads_what_the_archives_open_to_it() {
    let web = |t: &str| Record::in_browser(read(t).unwrap());
    for t in ["MSV000999999", "10.6084/m9.figshare.99999999"] {
        assert_eq!(web(t).unwrap_err().key, "err.publink.browser", "{t}");
    }
    for t in ["zenodo:123456", "PXD999999", "ST999999", "MTBLS99999"] {
        assert!(web(t).unwrap().ask().is_some(), "{t}");
    }
    // a folder of the file server is the whole record
    let base = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2099/01/PXD999999";
    let asked = web(base).unwrap().ask().unwrap();
    assert!(asked.contains("/projects/PXD999999/files"));
}

#[test]
fn a_metabolights_study_and_a_figshare_article_give_their_files() {
    let r = record(
        "MTBLS99999",
        &[
            r#"{"files":[{"name":"FILES/A 1.mzML"},{"name":"FILES/S1.raw/_FUNC001.DAT"},{"name":"FILES/S1.raw/_HEADER.TXT"},{"name":"FILES/../x.mzML"}]}"#,
        ],
    );
    let runs = r.runs();
    assert_eq!(
        runs.iter()
            .map(|x| (x.name.as_str(), x.files.len()))
            .collect::<Vec<_>>(),
        [("FILES/A 1.mzML", 1), ("FILES/S1.raw", 2)]
    );
    assert_eq!(
        runs[0].files[0].url,
        "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS99999/FILES/A%201.mzML"
    );
    let r = record(
        "10.6084/m9.figshare.99999999.v2",
        &[
            r#"{"id":99999999,"title":"Invented","license":{"name":"CC0"},"files":[{"id":5,"name":"a.mzML","size":9,"is_link_only":false,"computed_md5":"aa"},
            {"id":6,"name":"b.mzML","size":0,"is_link_only":true}]}"#,
        ],
    );
    let runs = r.runs();
    assert_eq!((runs.len(), runs[0].bytes()), (1, Some(9)));
    let f = &runs[0].files[0];
    assert_eq!(f.url, "https://ndownloader.figshare.com/files/5");
    assert_eq!(f.md5.as_deref(), Some("aa"));
    assert!(r.check(&f.url).is_some() && r.check("https://zenodo.org/x").is_none());
}

/// The invented answers of `tests/data/public_link` give the documents beside them; `tests/test_parity_public_link.py` asks the same of the `.wasm` of the site.
/// `MZLAB_WRITE=1` writes them again.
#[test]
fn the_documents_are_the_ones_the_site_gives() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/public_link");
    let file = |n: &str| std::fs::read(dir.join(n)).unwrap();
    for c in json::parse(&file("cases.json")).unwrap().arr() {
        let r = read(&text(c, "link")).and_then(Record::in_browser);
        let error = text(c, "error");
        if !error.is_empty() {
            assert!(r.unwrap_err().to_json().contains(&format!("\"{error}\"")));
            continue;
        }
        let mut r = r.unwrap();
        for want in c.get("asks").map_or(&[][..], Value::arr) {
            assert_eq!(r.ask().as_deref(), want.str());
            r.take(&file(&text(c, "answer"))).unwrap();
        }
        assert_eq!(r.ask(), None);
        let (doc, to) = (r.json(&r.runs(), false), text(c, "doc"));
        if std::env::var_os("MZLAB_WRITE").is_some() {
            std::fs::write(dir.join(&to), &doc).unwrap();
        }
        assert_eq!(doc.as_bytes(), file(&to), "{to}");
    }
}
