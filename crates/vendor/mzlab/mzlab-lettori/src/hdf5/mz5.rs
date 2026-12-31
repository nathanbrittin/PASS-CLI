//! mz5 (ProteoWizard's HDF5 layout of mzML): the tables of `File` (compound rows with variable-length strings and lists) become an mzML text, and the arrays of
//! `SpectrumMZ`/`SpectrumIntensity` (and the chromatogram twins) are named in it as external datasets, exactly as in an mzMLb: `mzmlb::Fill` reads them back one
//! spectrum at a time. The m/z values stored as differences (`FileInformation.deltaMZ`) are summed back there. Tables, parameters and run: this file; spectra: `mz5_run.rs`.
pub(super) use mzlab_core::xmltree::markup as esc;
use std::fmt::Write;

use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

use super::mzmlb::Fill;
use super::value::Val;
use super::{bad, named, File, MAGIC};
use crate::open::mzml_numpress::open_data;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mz5",
    contratto: CONTRATTO,
    estensioni: &[".mz5"],
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(".mz5") {
        Some(i) if fs.testa(i, 8) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let (name, size) = fs
        .members
        .first()
        .map(|m| (m.name.clone(), m.dim))
        .unwrap_or_default();
    read(fs, limits).map_err(|e| named(e, &name, size, "mz5"))
}

fn read(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(".mz5").ok_or_else(|| fs.not_accepted())?;
    let refused = fs.not_accepted();
    let m = fs.members.get_mut(i).ok_or(refused)?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.mz5")
        .to_string();
    let data: Box<dyn ReadAt> = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
    let mut file = File::open(data, m.dim, limits)?;
    let t = Tables::read(&mut file)?;
    let xml = t.mzml(&mut file, limits)?.into_bytes();
    let dim = xml.len() as u64;
    let cut = file.cut;
    let mut fill = Fill::new(file);
    if t.delta_mz {
        fill.deltas(["SpectrumMZ"]);
    }
    open_data(
        name,
        Box::new(xml),
        dim,
        limits,
        Some((Box::new(fill), "mz5", cut)),
    )
}

/// The tables every mz5 file has, read once.
pub(super) struct Tables {
    pub terms: Vec<Val>,
    pub cv: Vec<Val>,
    pub users: Vec<Val>,
    pub refs: Vec<Val>,
    pub groups: Vec<Val>,
    pub delta_mz: bool,
}

impl Tables {
    /// The rows of the table `name`; a table the file lacks is empty (the ones that matter are checked by the caller).
    pub fn rows(file: &mut File, name: &str) -> Result<Vec<Val>> {
        match file.dataset(name)? {
            Some(mut ds) => file.table(&mut ds),
            None => Ok(Vec::new()),
        }
    }

    fn read(file: &mut File) -> Result<Tables> {
        let info = Self::rows(file, "FileInformation")?;
        if file.dataset("SpectrumMetaData")?.is_none() {
            return Err(bad("no table SpectrumMetaData: this is not an mz5 file"));
        }
        // without it nobody knows whether the m/z are stored as differences
        if info.is_empty() && file.cut {
            return Err(bad("the table FileInformation was not written"));
        }
        let flag = |n: &str| info.first().is_some_and(|r| r.num(n) != 0);
        Ok(Tables {
            terms: Self::rows(file, "CVReference")?,
            cv: Self::rows(file, "CVParam")?,
            users: Self::rows(file, "UserParam")?,
            refs: Self::rows(file, "RefParam")?,
            groups: Self::rows(file, "ParamGroups")?,
            delta_mz: flag("deltaMZ"),
        })
    }

    /// The text of the term `r` (index into `CVReference`): prefix, accession, name.
    fn term(&self, r: u64) -> Option<(String, String, String)> {
        let t = self.terms.get(r as usize)?;
        let (p, a) = (t.text("prefix"), t.num("accession"));
        (r != 0 && p != "??").then(|| {
            (
                p.to_string(),
                format!("{p}:{a:07}"),
                t.text("name").to_string(),
            )
        })
    }

    /// The parameters of a `Params` record (`cvstart..cvend`, `usrstart..usrend`, `refstart..refend`) as mzML elements.
    pub fn params(&self, p: &Val) -> String {
        let mut o = String::new();
        for r in part(&self.refs, p, "refstart", "refend") {
            if let Some(g) = self.groups.get(r.num("refID") as usize) {
                let _ = write!(
                    o,
                    "<referenceableParamGroupRef ref=\"{}\"/>",
                    esc(g.text("id"))
                );
            }
        }
        for c in part(&self.cv, p, "cvstart", "cvend") {
            let Some((pre, acc, name)) = self.term(c.num("cvRefID")) else {
                continue;
            };
            let _ = write!(
                o,
                "<cvParam cvRef=\"{}\" accession=\"{acc}\" name=\"{}\" value=\"{}\"",
                esc(&pre),
                esc(&name),
                esc(c.text("value"))
            );
            if let Some((upre, uacc, uname)) = self.term(c.num("uRefID")) {
                let _ = write!(
                    o,
                    " unitCvRef=\"{}\" unitAccession=\"{uacc}\" unitName=\"{}\"",
                    esc(&upre),
                    esc(&uname)
                );
            }
            o.push_str("/>");
        }
        for u in part(&self.users, p, "usrstart", "usrend") {
            let _ = write!(
                o,
                "<userParam name=\"{}\" value=\"{}\"",
                esc(u.text("name")),
                esc(u.text("value"))
            );
            if !u.text("type").is_empty() {
                let _ = write!(o, " type=\"{}\"", esc(u.text("type")));
            }
            o.push_str("/>");
        }
        o
    }

    /// The `id` of row `r` of a table (a reference of 0xFFFFFFFF, or past the table, is none).
    pub fn id_of(rows: &[Val], r: &Val) -> Option<String> {
        rows.get(r.num("refID") as usize)
            .map(|x| x.text("id").to_string())
    }
}

/// The rows from `p.a` to `p.b` of a table; a damaged file can name an end billions of rows past the table, so the range stops where the table does.
pub(super) fn part<'a>(rows: &'a [Val], p: &Val, a: &str, b: &str) -> &'a [Val] {
    let end = (p.num(b) as usize).min(rows.len());
    rows.get(p.num(a) as usize..end).unwrap_or_default()
}

impl Tables {
    /// The whole mzML: header, then spectra and chromatograms (`mz5_run`).
    fn mzml(&self, file: &mut File, limits: &Limits) -> Result<String> {
        let mut o = String::from("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">");
        let cvs = Self::rows(file, "ControlledVocabulary")?;
        let _ = write!(o, "<cvList count=\"{}\">", cvs.len());
        for c in &cvs {
            let _ = write!(
                o,
                "<cv id=\"{}\" fullName=\"{}\" version=\"{}\" URI=\"{}\"/>",
                esc(c.text("id")),
                esc(c.text("fullname")),
                esc(c.text("version")),
                esc(c.text("uri"))
            );
        }
        o.push_str("</cvList><fileDescription><fileContent>");
        for r in Self::rows(file, "FileContent")? {
            o.push_str(&self.params(&r));
        }
        o.push_str("</fileContent>");
        let files = Self::rows(file, "SourceFiles")?;
        if !files.is_empty() {
            let _ = write!(o, "<sourceFileList count=\"{}\">", files.len());
            for f in &files {
                let _ = write!(
                    o,
                    "<sourceFile id=\"{}\" name=\"{}\" location=\"{}\">{}</sourceFile>",
                    esc(f.text("id")),
                    esc(f.text("name")),
                    esc(f.text("location")),
                    self.params(f.get("params").unwrap_or(f))
                );
            }
            o.push_str("</sourceFileList>");
        }
        o.push_str("</fileDescription>");
        if !self.groups.is_empty() {
            let _ = write!(
                o,
                "<referenceableParamGroupList count=\"{}\">",
                self.groups.len()
            );
            for g in &self.groups {
                let _ = write!(
                    o,
                    "<referenceableParamGroup id=\"{}\">{}</referenceableParamGroup>",
                    esc(g.text("id")),
                    g.get("params").map(|p| self.params(p)).unwrap_or_default()
                );
            }
            o.push_str("</referenceableParamGroupList>");
        }
        self.header_lists(file, &mut o)?;
        self.run(file, &mut o, limits)?;
        o.push_str("</mzML>");
        Ok(o)
    }
}
