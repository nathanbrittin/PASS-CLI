//! The chromatograms of an Agilent run by id: those of the scans, of the SIM and MRM ions and of the LC modules.

use super::*;

#[inline(never)] // called three times: once in the module
fn entries(to: &mut Vec<ChromatogramEntry>, of: &[Chromatogram]) {
    to.extend(of.iter().map(|h| ChromatogramEntry {
        id: h.id.clone(),
        tipo: h.kind,
        unita: h.unit.clone(),
        terms: Default::default(),
    }));
}

/// The chromatograms of the run without their points: the TIC, the BPC, one SIC per ion of the SIM groups, the SRM ones and the traces of the LC modules.
pub(super) fn listed(l: &mut AgilentReader) -> Result<Vec<ChromatogramEntry>> {
    let mut v = Vec::new();
    entries(&mut v, &l.d.survey_chromatograms());
    v.extend(l.sim_ions().into_iter().map(|key| ChromatogramEntry {
        id: format!("SIC {:.2}", key as f64 / 100.0),
        tipo: ChromKind::Sic,
        unita: "number of detector counts".into(),
        terms: Default::default(),
    }));
    entries(&mut v, l.srm()?);
    entries(&mut v, &l.d.traces);
    Ok(v)
}

/// The chromatogram `id`: the TIC and the BPC from the records, a trace of an LC module as read, a SIC by reading the SIM scans.
pub(super) fn trace(l: &mut AgilentReader, id: &str) -> Result<Chromatogram> {
    let bad = || Error::new("err.channel.unknown").with("id", id);
    if let Some(h) = l.d.survey_chromatograms().into_iter().find(|h| h.id == id) {
        return Ok(h);
    }
    if let Some(k) = l.d.traces.iter().position(|h| h.id == id) {
        let index = l.survey() + l.sim_ions().len() + l.srm()?.len() + k;
        return l.d.module_trace(k, index).ok_or_else(bad);
    }
    if id.starts_with("SRM SIC ") || id.starts_with("SIM SIC ") {
        return l
            .srm()?
            .iter()
            .find(|c| c.id == id)
            .cloned()
            .ok_or_else(bad);
    }
    let mz: f64 = id
        .strip_prefix("SIC ")
        .and_then(|t| t.parse().ok())
        .ok_or_else(bad)?;
    let key = (mz * 100.0).round() as i64;
    let index = l.survey()
        + l.sim_ions()
            .iter()
            .position(|&k| k == key)
            .ok_or_else(bad)?;
    if l.sic.is_none() {
        let mut sic = SicTraces::new();
        for i in l.scans.clone() {
            let r = l.d.records[i].clone();
            // a SIM scan whose points do not decode adds nothing: its spectrum is counted where it is read (`readers::Skips`)
            match (r.scan_type == SCAN_SIM).then(|| l.points(&r)) {
                Some(Ok((m, y))) => crate::agilent::run::add_sic(&mut sic, r.time_min, &m, &y),
                Some(Err(e)) if !crate::readers::damages_one(&e) => return Err(e),
                _ => {}
            }
        }
        l.sic = Some(sic);
    }
    // an ion of the method that no scan carries (truncated run) is an empty trace
    let (time, intensity) = l
        .sic
        .as_ref()
        .and_then(|s| s.get(&key))
        .cloned()
        .unwrap_or_default();
    Ok(crate::agilent::run::sic_chromatogram(
        index, key, time, intensity,
    ))
}
