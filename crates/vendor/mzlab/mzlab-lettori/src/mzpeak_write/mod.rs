//! Writes an mzML as an mzPeak archive (HUPO-PSI, draft 0.9.0; `docs/agenti/readers-mzpeak.md`): the site, the app and the CLI call `write` and get the same bytes.
//! One pass over the XML makes the metadata tables, in memory and compressed, and notes where each binary array is; then the signal members are written from
//! those places, one spectrum at a time. The archive goes out as a stream: nothing in it is written twice.
mod arrays;
mod columns;
mod decode;
mod dom;
mod head;
mod param;
mod rows;
mod zip_out;

use std::io::Write;

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::json::Out;

use arrays::{Array, Signal};
use decode::Decoder;
use dom::{walk, El, Part};
use head::Head;
use param::params;
use rows::{File, Rows, Signals, Source};
use zip_out::Archive;

pub use head::VERSION;

/// What an archive holds.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Summary {
    pub spectra: u64,
    pub wavelength_spectra: u64,
    pub chromatograms: u64,
    pub points: u64,
    pub bytes: u64,
}

/// The signal members and the tables, in the order of the archive.
struct Parts {
    profile: Signal,
    peaks: Signal,
    light: Signal,
    traces: Signal,
    spectra: Rows,
    lights: Rows,
    chroms: Rows,
}

impl Parts {
    fn new() -> Parts {
        let (scan, light, trace) = ("spectrum", "wavelength_spectrum", "chromatogram");
        let (mz, nm, time) = ("MS:1000514", "MS:1000617", "MS:1000595");
        let data = "data_arrays";
        Parts {
            profile: Signal::new("spectra_data.parquet", scan, data, mz),
            peaks: Signal::new("spectra_peaks.parquet", scan, "peaks", mz),
            light: Signal::new("wavelength_spectra_data.parquet", light, data, nm),
            traces: Signal::new("chromatograms_data.parquet", trace, data, time),
            spectra: Rows::new(scan),
            lights: Rows::new(light),
            chroms: Rows::new(trace),
        }
    }

    /// Takes a spectrum or a chromatogram; `list` is its list.
    fn add(
        &mut self,
        e: &El,
        list: &El,
        head: &Head,
        f: &mut File,
        mzml: Source,
        dec: &mut Decoder,
    ) -> Result<()> {
        let id = e.attr("id").unwrap_or_default();
        if e.kid("spectrumDescription").is_some() {
            return Err(Error::new("err.file.mzpeakDraft"));
        }
        let len = e.num("defaultArrayLength").unwrap_or(0);
        let p = params(e, &f.groups, &mut f.seen);
        let arrays = e.items("binaryDataArrayList").iter();
        let arrays: Vec<Array> = arrays
            .map(|a| Array::of(a, id, len, &f.groups, &mut f.seen))
            .collect::<Result<_>>()?;
        let dp = e
            .attr("dataProcessingRef")
            .or(list.attr("defaultDataProcessingRef"));
        let dp = dp.filter(|d| *d != head.processing()).unwrap_or_default();
        let is = |acc: &str| p.iter().any(|p| p.acc == acc);
        let light = is("MS:1000804") || arrays.iter().any(|a| a.is("MS:1000617"));
        let (signal, rows) = match (e.name.as_str(), light, is("MS:1000127")) {
            ("chromatogram", ..) => (&mut self.traces, &mut self.chroms),
            (_, true, _) => (&mut self.light, &mut self.lights),
            (_, _, true) => (&mut self.peaks, &mut self.spectra),
            _ => (&mut self.profile, &mut self.spectra),
        };
        let (n, aux) = signal.add(rows.next(), id, arrays, mzml.src, dec)?;
        let peaks = signal.kind == "peaks";
        let s = Signals {
            points: (!peaks).then_some(n),
            peaks: peaks.then_some(n),
            aux,
        };
        if signal.entity == "spectrum" {
            f.spectra.insert(id.into(), rows.next() as i64);
        }
        rows.add(e, p, s, dp, f, mzml)
    }
}

/// Adds a member to the `files` of the index: its name, entity and kind of data.
fn listed(files: &mut Out, [name, entity, kind]: [&str; 3], mapping: &str, sha: &str) {
    files.raw(if files.0.is_empty() {
        "{\"name\":"
    } else {
        ",{\"name\":"
    });
    files.str(name).raw(",\"entity_type\":").str(entity);
    files.raw(",\"data_kind\":").str(kind);
    files.raw(",\"column_mapping\":").raw(mapping);
    files.raw(",\"parameters\":[],\"checksum\":").str(sha);
    files.raw("}");
}

/// The text of `mzpeak_index.json`.
fn index(files: &Out, head: &Head, f: &File) -> String {
    let mut o = Out::default();
    o.raw("{\"files\":[").raw(&files.0);
    o.raw("],\"metadata\":{\"version\":").str(VERSION);
    o.raw(",\"cv_list\":").raw(&head.cv_list(&f.seen));
    for (k, v) in &head.parts {
        o.raw(",").str(k).raw(":").raw(v);
    }
    o.raw("}}");
    o.0
}

/// Converts the mzML `src` of `size` bytes, called `name`. `step` hears the part done, from 0 to 1.
pub fn write(
    src: &mut dyn ReadAt,
    size: u64,
    name: &str,
    out: &mut dyn Write,
    step: &mut dyn FnMut(f64),
) -> Result<Summary> {
    let (mut parts, mut dec) = (Parts::new(), Decoder::default());
    let (mut head, mut f) = (Head::default(), File::default());
    let sha = walk(src, size, &mut |part, at, src| {
        step(at as f64 / size.max(1) as f64 / 2.0);
        match part {
            Part::Head(e) => head = Head::new(e, name, &mut f),
            Part::Run(r, list) => head.run(r, list, &mut f),
            Part::Item(e, list) => {
                parts.add(e, list, &head, &mut f, Source { src, size }, &mut dec)?
            }
        }
        Ok(())
    })?;
    head.described(&sha, &mut f);
    let failed = |e: std::io::Error| Error::io("err.file.mzpeakWrite", e);
    let mut sum = Summary {
        spectra: parts.spectra.next(),
        wavelength_spectra: parts.lights.next(),
        chromatograms: parts.chroms.next(),
        ..Default::default()
    };
    let mut zip = Archive::new(out);
    let mut files = Out::default();
    let kv: Vec<(&str, &str)> = head.parts.iter().map(|(k, v)| (*k, v.as_str())).collect();
    let mut tables = parts.spectra.finish(&kv, &mut f.seen)?;
    tables.extend(parts.lights.finish(&kv, &mut f.seen)?);
    tables.extend(parts.chroms.finish(&kv, &mut f.seen)?);
    let signals = [
        &mut parts.profile,
        &mut parts.peaks,
        &mut parts.light,
        &mut parts.traces,
    ];
    let total: u64 = signals.iter().map(|s| s.points).sum();
    for s in signals {
        if s.is_empty() {
            continue;
        }
        zip.begin(s.name, None).map_err(failed)?;
        let before = sum.points;
        s.write(src, &mut dec, &mut zip, &mut |n| {
            step(0.5 + (before + n) as f64 / total.max(1) as f64 / 2.0);
        })?;
        sum.points += s.points;
        let sha = zip.end().map_err(failed)?;
        listed(&mut files, [s.name, s.entity, s.kind], "[]", &sha);
    }
    for t in tables {
        let sha = zip.member(&t.name, &t.bytes).map_err(failed)?;
        listed(&mut files, [&t.name, t.entity, t.kind], &t.mapping, &sha);
    }
    let index = index(&files, &head, &f);
    zip.member("mzpeak_index.json", index.as_bytes())
        .map_err(failed)?;
    sum.bytes = zip.finish().map_err(failed)?;
    Ok(sum)
}
