//! `impl Lettore` of the Shimadzu reader (the struct is in `mod.rs`).

use mzlab_core::error::{Error, Result};
use mzlab_core::mzml::{Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Field, Format, Losses, Reader, Sample, ScanEntry, NO_ROOM, SHIMADZU_PROFILE,
    SPECTRUM_DAMAGED, TRUNCATED,
};

use super::load::Fam;
use super::product::Kind;
use mzlab_core::wiff::dad::DadData;

use super::{meta, mrm, rec, refusal, with_streams, ShimadzuReader};

impl Reader for ShimadzuReader {
    fn format(&self) -> Format {
        Format::Altro("shimadzu")
    }

    // records that do not decode are left out and counted (MRM cycles when the file has no scans), never only a note among the undecoded parts
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let (bad, n, all) = (self.d.unreadable, self.d.indice.len(), self.d.records);
        let unlike = self.d.unlike;
        let cause = if self.cut {
            TRUNCATED
        } else if bad == 0 {
            SPECTRUM_DAMAGED
        } else if self.d.profiles == bad && self.d.left {
            NO_ROOM
        } else if self.d.profiles == bad {
            SHIMADZU_PROFILE
        } else {
            SPECTRUM_DAMAGED
        };
        let l = match (bad + unlike, n) {
            (0, _) => Losses::complete(n),
            // the records of a triple quadrupole are MRM cycles, some of them scans
            (_, n) if (n == 0 && self.d.profiles == 0) || self.fam == Fam::Tlm => {
                Losses::of(all, all.saturating_sub(bad + unlike), cause).in_cycles()
            }
            _ => Losses::of(n + bad, n.saturating_sub(unlike), cause),
        };
        Ok(self.lss.told(with_streams(l, self.streams), self.cut))
    }

    fn leave_profiles(&mut self) -> usize {
        let n = self.d.leave_profiles();
        self.samples[0].scansioni = self.d.indice.len();
        n
    }

    /// The records of a copy cut short that lie past its end (they are the unreadable ones: the directory and the streams the index needs are whole).
    fn missing(&mut self, _c: usize) -> usize {
        if self.cut {
            self.d.unreadable
        } else {
            0
        }
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        use mzlab_core::conv::{IDENTITY, NOT_DECODED};
        &[
            ("oven and injector programs, GCMS Configuration, embedded .qgm method, Status curves, MS Status Data, Mass Parameters", NOT_DECODED),
            ("operator, computer, paths and file names", IDENTITY),
        ]
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.d.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let (v, &(a, n, f)) = self
            .d
            .indice
            .get(k)
            .zip(self.d.pos.get(k))
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let r = self
            .d
            .raw
            .get(a..a + n)
            .ok_or_else(|| refusal("scan outside the raw stream"))?;
        let product = self.d.products.get(k);
        let axis = self.d.axis.filter(|a| a.covers(r));
        let pts = match (&axis, product) {
            (Some(a), _) => a.points(r),
            (None, Some(p)) => {
                let r = mrm::record(&self.d.raw, a);
                p.points(&r.ok_or_else(|| refusal("scan outside the raw stream"))?)
            }
            (None, None) => ascending(
                // an unused channel of a `.qgd` SIM record is a point of zeros; zeros in any other scan are damage, kept so that the scan is told as damaged
                (0..f.npk)
                    .map(|j| rec::point(r, &f, j))
                    .filter(|p| !(f.sim && p.0 == 0 && p.2 == 0))
                    .map(|(mz, _, y)| (f64::from(mz) / 20.0, y))
                    .collect(),
            ),
        };
        let wide = super::wide(pts.iter().map(|p| p.1));
        Ok(Spectrum {
            index: k,
            id: v.id.clone(),
            level: v.livello,
            rt: v.rt,
            polarity: v.polarita,
            profile: product.is_some() || axis.is_some(),
            filter: v.filtro.clone(),
            precursor: v.precursore,
            mz: pts.iter().map(|p| p.0).collect(),
            intensity: pts.iter().map(|p| p.1 as f32).collect(),
            wide,
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let (v, &(a, _, f)) = self
            .d
            .indice
            .get(k)
            .zip(self.d.pos.get(k))
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let field = |name: &str, value: String| Field {
            name: name.into(),
            valore: value,
            unita: None,
            cv: None,
        };
        let mut out = vec![
            field("record", (k + 1).to_string()),
            field("offset", a.to_string()),
            field("TIC", v.tic.to_string()),
        ];
        if self.fam == Fam::Lc {
            out.push(field("event", (usize::from(f.ev) + 1).to_string()));
        }
        if let Some(p) = self.d.products.get(k) {
            out.push(field("event", p.event.to_string()));
        }
        Ok(out)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        Ok(self
            .d
            .cromat
            .iter()
            .map(|h| ChromatogramEntry {
                id: h.id.clone(),
                tipo: h.kind,
                unita: h.unit.clone(),
                terms: Default::default(),
            })
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        self.d
            .cromat
            .iter()
            .find(|h| h.id == id)
            .cloned()
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        self.one(c)?;
        Ok(self.lss.matrix())
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(meta::document(
            self.id(),
            self.fam,
            &self.d,
            &self.meta,
            true,
        ))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        Ok(Some(meta::header(self.id(), self.fam, &self.d, &self.meta)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        let scan = self.d.products.get(s.index);
        let mut extra = SpectrumExtra {
            sim: s.filter.contains("SIM"),
            window: match self.d.axis.filter(|_| s.profile) {
                Some(a) => Some((a.low, a.high)),
                None => scan.map(|p| p.window()),
            },
            product: scan.and_then(|p| p.product()),
            ..SpectrumExtra::default()
        };
        if let Some((acc, name)) = scan.and_then(|p| p.term()) {
            extra.params.push((format!("cv:{acc}"), name.into()));
        }
        // a neutral loss isolates no ion: its mass has no window
        if let Some((Kind::Neutral(_), Some(loss))) = scan.map(|p| (p.kind, p.precursor())) {
            extra.no_window = true;
            extra
                .params
                .push(("constant neutral loss (Da)".into(), loss.to_string()));
        }
        extra
    }
}

/// The points of a scan in ascending m/z (`order`): a scan stored out of order is sorted, any other is returned as it is.
fn ascending(pts: Vec<(f64, u64)>) -> Vec<(f64, u64)> {
    match crate::order::ascending(pts.len(), &|i| pts[i].0) {
        Some(ix) => ix.into_iter().map(|i| pts[i]).collect(),
        None => pts,
    }
}

#[cfg(test)]
mod tests {
    use super::ascending;

    #[test]
    fn a_scan_stored_out_of_order_comes_out_ascending_with_its_intensities() {
        let got = ascending(vec![(75.0, 20), (50.0, 10), (75.0, 21), (100.0, 30)]);
        assert_eq!(got, vec![(50.0, 10), (75.0, 20), (75.0, 21), (100.0, 30)]);
        let ordered = vec![(50.0, 1), (50.0, 2), (60.0, 3)];
        assert_eq!(ascending(ordered.clone()), ordered);
        // a longer scan in a scrambled order, equal m/z included: the same as the stable sort of the standard library
        let scrambled: Vec<(f64, u64)> =
            (0..500u64).map(|k| (((k * 7919) % 97) as f64, k)).collect();
        let mut want = scrambled.clone();
        mzlab_core::sortc::slice_by(&mut want, |a, b| a.0.total_cmp(&b.0));
        assert_eq!(ascending(scrambled), want);
    }
}
