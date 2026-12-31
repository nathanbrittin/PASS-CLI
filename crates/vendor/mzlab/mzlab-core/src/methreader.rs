//! A Thermo instrument method (`.meth`) as a `Reader` with no scans: one sample that holds the method of the file, so the Method window, `file method` and the
//! document routes read it like the method inside a `.raw` (`method_raw/meth.rs`). The file is read whole (it is an OLE2 container of a few hundred KB).

use crate::error::{Error, Result};
use crate::method;
use crate::mzml::{Chromatogram, Spectrum};
use crate::mzmlwrite::Header;
use crate::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Reader, ReaderEntry, Sample,
    ScanEntry, CONTRATTO,
};

fn riconosci(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(".meth") else {
        return Fiducia::No;
    };
    if crate::method_raw::meth::is_container(&fs.testa(i, 8)) {
        Fiducia::Si
    } else {
        Fiducia::No
    }
}

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "thermo-meth",
    contratto: CONTRATTO,
    estensioni: &[".meth"],
    riconosci,
    open,
};

pub struct MethReader {
    doc: String,
    name: String,
    campioni: Vec<Sample>,
    indice: Vec<ScanEntry>,
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs
        .find(".meth")
        .ok_or_else(|| Error::new("err.file.notMeth").with("name", ""))?;
    let m = fs
        .members
        .get_mut(i)
        .ok_or_else(|| Error::new("err.file.notMeth").with("name", ""))?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.meth")
        .to_string();
    if m.dim > limits.byte {
        return Err(Error::memory_budget());
    }
    let len = usize::try_from(m.dim).map_err(|_| Error::memory_budget())?;
    let mut bytes = Vec::new();
    bytes
        .try_reserve_exact(len)
        .map_err(|_| Error::memory_budget())?;
    bytes.resize(len, 0);
    m.data
        .read_at(0, &mut bytes)
        .map_err(|_| Error::new("err.file.notMeth").with("name", &name))?;
    // the file is in memory: its SHA-1 is taken here when the surface did not bring one, so the site, the app and the CLI write the same `method/1`
    let sha1 = m
        .sha1
        .take()
        .filter(|h| !h.is_empty())
        .unwrap_or_else(|| method::sha1_hex_bytes(&bytes));
    let doc = crate::method_raw::meth::from_meth(bytes, &name, Some(sha1))?;
    Ok(Box::new(MethReader {
        doc,
        name: name.clone(),
        campioni: vec![Sample {
            id: 1,
            name: name.trim_end_matches(".meth").to_string(),
            scansioni: 0,
            size: None,
        }],
        indice: Vec::new(),
    }))
}

impl Reader for MethReader {
    fn format(&self) -> Format {
        Format::Altro("thermo-meth")
    }
    fn samples(&self) -> &[Sample] {
        &self.campioni
    }
    fn index(&mut self, _: usize) -> Result<&[ScanEntry]> {
        Ok(&self.indice)
    }
    fn scan(&mut self, _: usize, k: usize) -> Result<Spectrum> {
        Err(Error::new("error.badIndex").with("k", k))
    }
    fn scan_header(&mut self, _: usize, _: usize) -> Result<Vec<Field>> {
        Ok(Vec::new())
    }
    fn chromatograms(&mut self, _: usize) -> Result<Vec<ChromatogramEntry>> {
        Ok(Vec::new())
    }
    fn chromatogram(&mut self, _: usize, _: &str) -> Result<Chromatogram> {
        Err(Error::new("error.badIndex"))
    }
    fn method(&mut self, _: usize) -> Result<String> {
        Ok(self.doc.clone())
    }
    /// The mzML of a method keeps it: no spectra, the `method/1` document in the run, so the download of a `.meth` loses nothing.
    fn mzml_header(&mut self, _: usize) -> Result<Option<Header>> {
        Ok(Some(Header {
            run: self
                .campioni
                .first()
                .map(|c| c.name.clone())
                .unwrap_or_default(),
            sources: vec![self.name.clone()],
            run_params: vec![(method::USERPARAM.to_string(), self.doc.clone())],
            no_ms1: true,
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            ..Header::default()
        }))
    }
    fn table_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.mzml_header(c)
    }
}

#[cfg(test)]
#[path = "methreader_tests.rs"]
mod tests;
