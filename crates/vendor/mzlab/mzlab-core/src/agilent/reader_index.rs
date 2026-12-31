//! The scans of the Agilent reader before their points are read: the index, the fields of a record, and the second data file of a run that has two.

use super::*;

/// `MSProfile.bin` of a run that has both data files.
pub(super) struct Second {
    pub member: u16,
    pub len: u64,
    /// Its SHA-1 when the caller has it (`Member::sha1`).
    pub sha1: Option<String>,
    pub data: Box<dyn ReadAt>,
}

impl Second {
    /// A run of MRM visits and scans keeps the visits in `MSPeak.bin` and the profiles of the scans in `MSProfile.bin`: the latter, taken out of the folder.
    pub(super) fn take(fs: &mut FileSet, data_file: &str) -> Option<Self> {
        let i = find(fs, PROFILE).filter(|&i| data_file == PEAK && fs.members[i].dim > 0)?;
        Some(Second {
            member: i as u16,
            len: fs.members[i].dim,
            sha1: fs.members[i].sha1.take(),
            data: std::mem::replace(&mut fs.members[i].data, Box::new(Vec::<u8>::new())),
        })
    }
}

/// Every field of the record of a scan, the extra ones of the xsd included.
pub(super) fn header_fields(d: &AgilentD, r: &ScanRec) -> Vec<Field> {
    let stated = d.all_ions_of(r).map_or(r.level, |_| 1);
    let mut v = vec![
        field("ScanID", r.id, None, None),
        field("ScanMethodID", r.method_id, None, None),
        field("TimeSegmentID", r.segment, None, None),
        field("MSLevel", stated, None, Some("MS:1000511")),
        field("ScanType", r.scan_type, None, None),
        field("TIC", r.tic, None, Some("MS:1000285")),
        field("BasePeakMZ", r.base_mz, None, Some("MS:1000504")),
        field("BasePeakValue", r.base_value, None, Some("MS:1000505")),
        field("CycleNumber", r.cycle, None, None),
        field("IonMode", r.ion_mode, None, None),
        field("IonPolarity", r.polarity, None, None),
        field("Fragmentor", r.fragmentor, None, None),
        field(
            "CollisionEnergy",
            r.collision_energy.unwrap_or(0.0),
            Some("electron volt"),
            Some("MS:1000045"),
        ),
        field("MzOfInterest", r.mz_of_interest, Some("m/z"), None),
        field("SpectrumFormatID", r.format, None, None),
        field("SpectrumOffset", r.offset, None, None),
        field("ByteCount", r.bytes, None, None),
        field("PointCount", r.points, None, None),
        field("MaxY", r.max_y, None, None),
    ];
    if r.collision_energy.is_none() {
        // a layout without the field: no energy was decoded, none is shown
        v.retain(|f| f.name != "CollisionEnergy");
    }
    if let Some(u) = r.uncompressed {
        v.push(field("UncompressedByteCount", u, None, None));
    }
    let extra = d.extra_names.iter().zip(&r.extra);
    v.extend(extra.map(|(n, x)| field(n, x, None, None)));
    v
}

/// The index of the scans that have points: what is known of each before its peaks are read.
pub(super) fn build_index(
    d: &AgilentD,
    scans: &[usize],
    peak_member: u16,
    profile_member: Option<u16>,
) -> Vec<ScanEntry> {
    scans
        .iter()
        .map(|&i| {
            let r = &d.records[i];
            ScanEntry {
                id: format!("scan={}", r.id),
                rt: r.time_min,
                livello: r.level.clamp(1, 255) as u8,
                polarita: d.polarity_of(r),
                tic: r.tic,
                base_peak: Some(r.base_mz).filter(|m| *m > 0.0),
                // a SIM scan says its ions only in its spectrum (`readers::filter_with_ions`)
                filtro: d.filter_of(r.scan_type, &[]).trim_end().to_string(),
                precursore: d.target_of(r),
                position: d.inline.is_none().then_some(Position {
                    membro: profile_member
                        .filter(|_| AgilentD::is_profile(r))
                        .unwrap_or(peak_member),
                    offset: r.offset,
                    length: r.bytes,
                }),
            }
        })
        .collect()
}

/// The `method/1` document; `MSPeak.bin` is listed without a SHA-1 (hashing it would read the whole file).
pub(super) fn document(l: &AgilentReader) -> String {
    let mut files: Vec<SrcFile> =
        l.d.file_sha1
            .iter()
            .map(|(name, sha1)| SrcFile {
                name: name.clone(),
                sha1: Some(sha1.clone()),
                bytes: 0,
            })
            .collect();
    if l.d.inline.is_none() {
        let member = l.d.data_file;
        files.push(SrcFile {
            name: member.into(),
            sha1: None,
            bytes: l.peak_len,
        });
        files.extend(l.profile.as_ref().map(|p| SrcFile {
            name: PROFILE.into(),
            sha1: None,
            bytes: p.len,
        }));
    }
    l.d.method(&Source {
        format: "agilent-d",
        files,
        sample: None,
    })
}

fn field(name: &str, value: impl ToString, unit: Option<&str>, cv: Option<&str>) -> Field {
    Field {
        name: name.into(),
        valore: value.to_string(),
        unita: unit.map(str::to_string),
        cv: cv.map(str::to_string),
    }
}
