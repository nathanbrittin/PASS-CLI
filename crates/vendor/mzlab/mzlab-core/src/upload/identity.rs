//! The SHA-256 (and probe) that names a dataset of several files. A folder is listed in another order by each browser and disk, and the page takes only the
//! members a reader can use, while the CLI lists them all: the members that make the run are chosen here and put in order, so that one folder has one
//! identity in the site, the app and the CLI. Up to 1.2 the members counted as they came: `is_same` still knows a file by that identity.

use sha1::Sha1;
use sha2::{Digest, Sha256};

use super::{hex, Fingerprint};
use crate::json::Value;
use crate::runfolder::{container, nu, renamed_baf, CONTAINERS, NU};

/// The members of each kind of Bruker run, as the page takes them (`BrukerD.MEMBERS` of agilent-d.js).
const TIMS: [&str; 6] = [
    "analysis.tdf",
    "analysis.tdf_bin",
    "analysis.tdf-wal",
    "analysis.tsf",
    "analysis.tsf_bin",
    "analysis.tsf-wal",
];
const BAF: [&str; 2] = ["analysis.baf", "calibrator.ami"];
const YEP: [&str; 1] = ["analysis.yep"];
/// The signal of an FT-ICR run without `analysis.baf`; the settings that give its masses are in a folder with a name of its own (`BrukerD.APEX`).
const FTMS: [&str; 2] = ["ser", "fid"];
const APEX: &str = ".m/apexacquisition.method";

/// The files of an Agilent run the page sends under a spelling of its own, whatever the one on the disk (`NEED` of agilent-d.js): the spelling that puts
/// them in order.
const NAMED: [&str; 20] = [
    "AcqData/MSScan.bin",
    "AcqData/MSPeak.bin",
    "AcqData/MSScan.xsd",
    "AcqData/MSTS.xml",
    "AcqData/Devices.xml",
    "AcqData/Contents.xml",
    "AcqData/MSTree2.bin",
    "acqmeth.txt",
    "data.ms",
    "dataSim.ms",
    "MSD1.MS",
    "MSD2.MS",
    "MSD3.MS",
    "MSD4.MS",
    "AcqData/MSProfile.bin",
    "AcqData/MSMassCal.bin",
    "AcqData/DefaultMassCal.xml",
    "AcqData/AcqMethod.xml",
    "AcqData/sample_info.xml",
    "AcqData/sequence.xml",
];

/// What else it has beside the files of `AcqData` (`OTHER` of agilent-d.js), in lower case.
const BESIDE: [&str; 9] = [
    "acqdata-cumulativeaudittrail.xml",
    "checksum.xml",
    "gc.ini",
    "pre_post.ini",
    "runstart.txt",
    "indexeddataconverter.log",
    "acq.m/acq.ms",
    "msacqinf.reg",
    "msts_xaddition.xml",
];

/// `path` (in lower case) as the page spells it.
fn named(path: &str) -> Option<&'static str> {
    NAMED.into_iter().find(|n| n.eq_ignore_ascii_case(path))
}

/// A member as a path inside its folder, in lower case; `None` for a file that is in no folder.
fn inside(name: &str) -> Option<String> {
    let at = name.find(['/', '\\'])?;
    Some(name[at + 1..].replace('\\', "/").to_lowercase())
}

/// The members of `names` that make the run, in the order of their paths; every member, as it comes, when they are not the files of a folder.
fn members_of(names: &[&str]) -> Vec<usize> {
    let all: Vec<usize> = (0..names.len()).collect();
    let paths: Option<Vec<String>> = names.iter().map(|n| inside(n)).collect();
    let Some(paths) = paths else { return all };
    let top = names.first().and_then(|n| n.split(['/', '\\']).next());
    let top = top.unwrap_or("").to_lowercase();
    let has = |n: &str| paths.iter().any(|p| p == n);
    let hidden = |p: &str| p.rsplit('/').next().is_some_and(|f| f.starts_with('.'));
    let settings = |p: &&String| p.ends_with(APEX) && p.matches('/').count() == 1;
    let apex = paths.iter().filter(settings).min();
    let other_baf = renamed_baf(&paths).map(|i| paths[i].as_str());
    let bruker: Option<&[&str]> = if has(TIMS[0]) || has(TIMS[3]) {
        Some(&TIMS)
    } else if has(BAF[0]) || other_baf.is_some() {
        Some(&BAF)
    } else if has(YEP[0]) {
        Some(&YEP)
    } else if apex.is_some() && FTMS.iter().any(|f| has(f)) {
        Some(&FTMS)
    } else {
        None
    };
    let containers = bruker.is_none() && has(CONTAINERS);
    let of_nu = has(NU);
    let takes = |p: &str| {
        if hidden(p) {
            false
        } else if top.ends_with(".raw") {
            !p.contains('/')
        } else if !top.ends_with(".d") {
            true
        } else if let Some(run) = bruker {
            run.contains(&p)
                || (*run == BAF && other_baf == Some(p))
                || (*run == FTMS && apex.is_some_and(|a| a == p))
        } else if containers {
            !p.contains('/') && container(p)
        } else if of_nu {
            !p.contains('/') && nu(p)
        } else {
            let (dir, file) = p.rsplit_once('/').unwrap_or(("", p));
            dir == "acqdata"
                || named(p).is_some()
                || BESIDE.contains(&p)
                || (dir.is_empty() && (file.ends_with(".uv") || file.ends_with(".ch")))
        }
    };
    let mut kept: Vec<usize> = all.iter().copied().filter(|&i| takes(&paths[i])).collect();
    if kept.is_empty() {
        kept = all;
    }
    // a Bruker run in the order of its list, any other folder walked name by name: the orders the app has always had
    let place = |i: usize| bruker.and_then(|run| run.iter().position(|n| *n == paths[i]));
    let agilent = top.ends_with(".d") && bruker.is_none();
    let own = |i: usize| names[i].split_once(['/', '\\']).map_or("", |(_, p)| p);
    let spelt = |i: usize| named(&paths[i]).filter(|_| agilent).unwrap_or(own(i));
    let parts = |i: usize| spelt(i).split(['/', '\\']);
    crate::sortc::slice_by(&mut kept, |&a, &b| {
        place(a).cmp(&place(b)).then(parts(a).cmp(parts(b)))
    });
    kept
}

/// SHA-256 of the SHA-256 of the members and SHA-1 of their probes, each followed by a newline, then the id of the sample.
fn digest<'a>(prints: impl Iterator<Item = (&'a str, &'a str)>, sample: u32) -> (String, String) {
    let (mut sha, mut probe) = (Sha256::new(), Sha1::new());
    for (s, p) in prints {
        sha.update(format!("{s}\n").as_bytes());
        probe.update(format!("{p}\n").as_bytes());
    }
    sha.update(sample.to_string().as_bytes());
    probe.update(sample.to_string().as_bytes());
    (hex(&sha.finalize()), hex(&probe.finalize()))
}

/// `sha256` and `probe` of sample `sample` of a set: those of its member when one makes the run (`analysis.yep`: the page sends it alone, the CLI with
/// the rest of the folder), otherwise `digest` of the members that make it.
pub(super) fn set_print(members: &[Fingerprint], sample: u32) -> (String, String) {
    let names: Vec<&str> = members.iter().map(|m| m.name.as_str()).collect();
    let kept = members_of(&names);
    if let [one] = kept[..] {
        return (members[one].sha256.clone(), members[one].probe.clone());
    }
    let prints = kept
        .iter()
        .map(|&i| (members[i].sha256.as_str(), members[i].probe.as_str()));
    digest(prints, sample)
}

/// Did the page of 1.2 send the member `name`? Of an Agilent run it left the small files beside `AcqData`, of a Bruker one the recalibration and the LC.
fn sent_by_1_2(name: &str) -> bool {
    let top = name.split(['/', '\\']).next().unwrap_or("");
    let Some(p) = inside(name).filter(|_| top.to_lowercase().ends_with(".d")) else {
        return true;
    };
    let agilent = ["acqmeth.txt", "data.ms", "datasim.ms", "msd1.ms"];
    p.strip_prefix("acqdata/")
        .is_some_and(|f| !f.contains('/') && !f.starts_with('.'))
        || agilent.contains(&p.as_str())
        || TIMS.contains(&p.as_str())
        || p == BAF[0]
        || p == YEP[0]
}

/// Is `sha256`, kept by a saved work, the file whose index has this `source`? The one it records, or the one its members give now or gave up to 1.2,
/// when they counted in the order they came and the page sent fewer of them: a work saved in the app is then known by the site, and one saved before by
/// a new index.
pub fn is_same(source: &Value, sha256: &str) -> bool {
    let text = |v: &'_ Value, k: &str| v.get(k).and_then(Value::str).map(String::from);
    if sha256.is_empty() || text(source, "sha256").as_deref() == Some(sha256) {
        return !sha256.is_empty();
    }
    let rows = source.get("members").map_or(&[][..], Value::arr);
    let id = source.get("sample").and_then(|s| s.get("id")?.f64());
    let (Some(id), true) = (id, rows.len() > 1) else {
        return false;
    };
    let read: Option<Vec<Fingerprint>> = rows
        .iter()
        .map(|m| {
            Some(Fingerprint {
                name: text(m, "name")?,
                dim: 0,
                sha256: text(m, "sha256")?,
                sha1: String::new(),
                probe: String::new(),
            })
        })
        .collect();
    let Some(mut read) = read else { return false };
    let known = |m: &[Fingerprint]| {
        let came = m.iter().map(|m| (m.sha256.as_str(), ""));
        set_print(m, id as u32).0 == sha256 || digest(came, id as u32).0 == sha256
    };
    if known(&read) {
        return true;
    }
    read.retain(|m| sent_by_1_2(&m.name));
    !read.is_empty() && known(&read)
}

#[cfg(test)]
#[path = "identity_tests.rs"]
mod tests;
