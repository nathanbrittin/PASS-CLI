//! One function of a folder as the reader keeps it (`Fun`): its index, its DAT and its side tables. A function whose index cannot be trusted, or whose
//! calibration line a cut `_HEADER.TXT` lost, is left out whole and counted (`warn.waters.damaged`): its records are never read by rows that do not fit,
//! nor its m/z uncalibrated. The first such part keeps the refusal of the folder, given only when nothing else in it can be read.

use super::cuts::{cuts, in_file};
use super::dat::{Calibration, Encoding};
use super::drift::Drift;
use super::folder::Folder;
use super::functions::Function;
use super::idx::{self, Row};
use super::inf::{Extern, FunctionExt, WatersHeader};
use super::sides::{compound_names, Table};
use mzlab_core::error::{Error, Result};

/// One function with everything read of it when the folder is opened (the DAT is read by position).
pub(super) struct Fun {
    pub(super) f: Function,
    pub(super) ext: FunctionExt,
    pub(super) righe: Vec<Row>,
    /// Index of `_FUNCnnn.DAT` among the members.
    pub(super) dat: Option<usize>,
    pub(super) dat_len: u64,
    /// Bytes per record, from the index.
    pub(super) larg: Option<u64>,
    pub(super) cod: Option<Encoding>,
    pub(super) tar: Calibration,
    pub(super) sts: Option<Table>,
    pub(super) ee: Option<Table>,
    pub(super) names: Vec<String>,
    /// One of its side tables (`EE`, `CMP`, the stage in `STS`) lost its end.
    pub(super) side_lost: bool,
    pub(super) livello: u8,
    pub(super) polarita: i8,
    /// Scans of the index past the end of a DAT cut short (emptied in `righe`).
    pub(super) cut: usize,
    /// The IDX is cut short (inside a row, or at a whole row with DAT records past it): its whole rows are read, the scans past them are lost.
    pub(super) idx_cut: bool,
    /// Rows of the index of a function left out whole as damaged (an index that does not match its DAT, a calibration line lost): no data is read from it.
    pub(super) left_out: Option<usize>,
    /// Scans of a SIR/MRM function left out of its channels as damaged (`chroms::channels`).
    pub(super) bad_visits: usize,
    /// Its drift times, found by `ready`.
    pub(super) drift: Option<Drift>,
}

impl Fun {
    /// Whether the record width of the DAT is one the reader decodes: channels of 2 or 4 bytes, or an encoding of a scanning function.
    pub(super) fn decoded(&self) -> bool {
        if self.f.mirato() {
            matches!(self.larg, Some(2 | 4)) || self.righe.iter().all(|r| r.count == 0)
        } else if self.f.optical() {
            self.larg == Some(super::uv::WIDTH) || self.righe.iter().all(|r| r.count == 0)
        } else {
            self.cod.is_some()
        }
    }
}

/// What the functions of a folder are read with: the folder-wide sources, the index rows so far, and the refusal of the first part left out.
pub(super) struct Loading<'a> {
    pub(super) ext: &'a Extern,
    pub(super) tars: &'a WatersHeader,
    /// `_HEADER.TXT` emptied or cut inside a calibration line.
    pub(super) header_cut: bool,
    pub(super) spent: u64,
    pub(super) refusal: Option<Error>,
}

/// The index and DAT of a function that fit each other.
struct Parts {
    rows: Vec<Row>,
    ha_idx: bool,
    dat: Option<usize>,
    dat_len: u64,
    larg: Option<u64>,
    cod: Option<Encoding>,
    cut: usize,
    idx_cut: bool,
}

impl Loading<'_> {
    /// Function `f` with its index, or left out whole (`left_out`) with the notice that says why.
    pub(super) fn load(&mut self, c: &mut Folder, f: Function) -> Result<(Fun, Option<String>)> {
        let n = f.indice;
        let name = |e: &str| format!("_FUNC{n:03}.{e}");
        let idx_b = c.read_run(&name("IDX"))?;
        let ha_idx = idx_b.is_some();
        let cut_idx = in_file(c, "err.file.indexCut", &name("IDX"));
        let dat = c.search(&name("DAT"));
        let dat_len = dat.map_or(0, |i| c.fs.members[i].dim);
        // an index cut inside a row is read up to its last whole row; with none whole the function is left out
        let mut inside = false;
        let mut rows = match &idx_b {
            Some(b) => match idx::read_cut(b, &c.limits, dat_len)? {
                Some((r, cut)) => {
                    inside = cut;
                    r
                }
                None => {
                    let why = format!("{} cut inside a row", name("IDX"));
                    return Ok(self.left_out(f, 0, why, cut_idx));
                }
            },
            None => Vec::new(),
        };
        self.spent += rows.len() as u64;
        c.limits.ok_entries(self.spent)?;
        let larg = idx::width(&rows, dat_len);
        let cod = larg.filter(|_| f.scanning()).and_then(Encoding::from_width);
        if !ha_idx && dat_len > 0 {
            let why = format!("{} missing next to {}", name("IDX"), name("DAT"));
            let e = in_file(c, "err.file.folderIncomplete", &name("IDX"));
            return Ok(self.left_out(f, 0, why, e));
        }
        let Some((cut, tail)) = cuts(&mut rows, larg, dat.is_some(), dat_len, ha_idx) else {
            let why = format!("{} does not match {}", name("IDX"), name("DAT"));
            return Ok(self.left_out(f, rows.len(), why, cut_idx));
        };
        let k = cut + rows.iter().filter(|r| r.count > 0).count();
        let changed = self.tars.unread.contains(&n);
        let lost = (self.header_cut || changed) && f.scanning() && dat.is_some();
        // the scans stored already calibrated need no line: the polynomial is never applied to them
        let needs = rows.iter().any(|r| r.count > 0 && !r.calibrated());
        if lost && needs && !self.tars.tarature.contains_key(&n) {
            let line = ["Cal Function", "Cal Modification"][usize::from(changed)];
            let why = format!("no whole {line} line in _HEADER.TXT");
            let e = in_file(c, "err.file.headerCut", "_HEADER.TXT");
            return Ok(self.left_out(f, k, why, e));
        }
        let p = Parts {
            rows,
            ha_idx,
            dat,
            dat_len,
            larg,
            cod,
            cut,
            idx_cut: inside || tail,
        };
        self.whole(c, f, p)
    }

    /// Function `f` whose index and DAT fit: its side tables and the notice of a member that is not there.
    fn whole(&self, c: &mut Folder, f: Function, p: Parts) -> Result<(Fun, Option<String>)> {
        let n = f.indice;
        let name = |e: &str| format!("_FUNC{n:03}.{e}");
        let lim = c.limits;
        let tab = |c: &mut Folder, e: &str| -> Result<_> {
            Ok(c.read_run(&name(e))?.and_then(|b| Table::read(&b, &lim)))
        };
        let (sts, ee) = (tab(c, "STS")?, tab(c, "EE")?.map(Table::written));
        let names = c
            .read(&name("CMP"))?
            .map_or(Vec::new(), |b| compound_names(&b, &lim));
        // the member that is not there is named: a function with an index and no DAT is not the same loss as a function without scans
        let mut side_lost = false;
        let warning = if p.dat.is_some() != p.ha_idx {
            Some(format!(
                "function {n}: {} missing",
                name(if p.ha_idx { "DAT" } else { "IDX" })
            ))
        } else if p.dat.is_none() || p.rows.is_empty() {
            Some(format!("function {n}: no scans"))
        } else if (f.scanning() && p.cod.is_none())
            || (f.optical() && p.larg != Some(super::uv::WIDTH))
        {
            Some(format!("function {n}: record width"))
        } else {
            let stage = sts.as_ref().is_some_and(|t| t.stage_cut(p.rows.len()));
            let sides = side_cut(c, &f, &p, &ee, names.len());
            let sides = sides.or(stage.then(|| "#STS lacks the last places of the stage".into()));
            side_lost = sides.is_some();
            sides.map(|e| format!("function {n}: {}", e.replace('#', &name(""))))
        };
        let (ext, polarita) = self.ext_of(&f);
        let fun = Fun {
            f,
            ext,
            righe: p.rows,
            dat: p.dat,
            dat_len: p.dat_len,
            larg: p.larg,
            cod: p.cod,
            tar: self.tars.tarature.get(&n).cloned().unwrap_or_default(),
            sts,
            ee,
            names,
            side_lost,
            livello: 1,
            polarita,
            cut: p.cut,
            idx_cut: p.idx_cut,
            left_out: None,
            bad_visits: 0,
            drift: None,
        };
        Ok((fun, warning))
    }

    /// The `_extern.inf` section of function `f` and its polarity: the text's, else the one of the function record (UNIFI writes no polarity line).
    fn ext_of(&self, f: &Function) -> (FunctionExt, i8) {
        let mut x = self
            .ext
            .funzioni
            .get(&f.indice)
            .cloned()
            .unwrap_or_default();
        f.complete(&mut x);
        let text = x.polarita.or(self.ext.polarita);
        let polarity = text.or_else(|| f.polarity()).unwrap_or(0);
        (x, polarity)
    }

    /// Function `f` left out whole as damaged: no rows and no DAT are kept, its `rows` index rows are counted and `why` is named in the notice; `rows` 0 is
    /// an index that cannot be counted, told as «at least 1». `e` is the refusal of the folder when nothing else in it can be read, kept if it is the first.
    fn left_out(
        &mut self,
        f: Function,
        rows: usize,
        why: String,
        e: Error,
    ) -> (Fun, Option<String>) {
        self.refusal.get_or_insert(e);
        let told = if rows == 0 {
            "at least 1".to_string()
        } else {
            rows.to_string()
        };
        let note = format!("function {}: {why}, {told} scans left out", f.indice);
        let (ext, polarita) = self.ext_of(&f);
        let fun = Fun {
            f,
            ext,
            righe: Vec::new(),
            dat: None,
            dat_len: 0,
            larg: None,
            cod: None,
            tar: Calibration::default(),
            sts: None,
            ee: None,
            names: Vec::new(),
            side_lost: false,
            livello: 1,
            polarita,
            cut: 0,
            idx_cut: false,
            left_out: Some(rows.max(1)),
            bad_visits: 0,
            drift: None,
        };
        (fun, Some(note))
    }
}

/// What a side member of a SIR/MRM function no longer says of its channels, when a copy cut or damaged it: the collision energies of `_FUNCnnn.EE` or the
/// compound names of `_FUNCnnn.CMP` (`#` stands for the file name without its extension). A member that is not there is not told: many folders have none.
fn side_cut(
    c: &Folder,
    f: &Function,
    p: &Parts,
    ee: &Option<Table>,
    names: usize,
) -> Option<String> {
    let n = p.rows.iter().map(|r| r.count as usize).max().unwrap_or(0);
    if !f.mirato() || n == 0 {
        return None;
    }
    let has = |e: &str| c.search(&format!("_FUNC{:03}.{e}", f.indice)).is_some();
    let energies = ee
        .as_ref()
        .map_or(0, |t| (0..n).filter(|&k| t.energy(k).is_some()).count());
    let mut v = Vec::new();
    if has("EE") && energies < n {
        v.push(format!(
            "#EE holds the energies of {energies} of {n} channels"
        ));
    }
    if has("CMP") && names < n {
        v.push(format!("#CMP holds the names of {names} of {n} channels"));
    }
    (!v.is_empty()).then(|| v.join(", "))
}
