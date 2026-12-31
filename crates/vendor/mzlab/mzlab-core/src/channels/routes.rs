//! The routes of the channels: `api/channels` and the `channel=<id>` parameter of `chrom`, `xic`, `scanlist`, `spectrum` and `nearest_scan`.
//! `channel=ms:<key>` is `filt=<key>` of the same level; the old parameters (`level`, `prec`, `filt`) answer as before.

use std::sync::Arc;

use super::{Channels, Famiglia};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::iteminfo::Facts;
use crate::json::Out;
use crate::msnroute::Filter;
use crate::mzmlhead::Chrom;
use crate::routes::{trace, Query, Routes};

/// The routes that take `channel=`.
const WITH_CHANNEL: [&str; 5] = [
    "/api/chrom",
    "/api/xic",
    "/api/scanlist",
    "/api/spectrum",
    "/api/nearest_scan",
];

impl<R: ReadAt> Routes<R> {
    /// The headers of the chromatograms of the mzML (SRM, SIC) and its facts. The page asks for the channels of a file from
    /// several places as it opens, each time with these: the channels already built stay unless one of them changed.
    pub fn pon_cromatogrammi(&mut self, name: &str, chroms: &[Chrom], facts: &Facts) {
        let s = &self.msn.channels;
        if s.cache.is_some() && s.name == name && s.chroms == chroms && s.facts == *facts {
            return;
        }
        self.msn.channels = State {
            name: name.into(),
            chroms: chroms.to_vec(),
            facts: facts.clone(),
            cache: None,
        };
    }

    /// The channels of the file, built on first use.
    pub fn canali(&mut self) -> Arc<Channels> {
        if let Some(c) = &self.msn.channels.cache {
            return c.clone();
        }
        let s = &self.msn.channels;
        let mut c = Channels::da(&self.idx.scans, &s.chroms, &s.facts, &s.name);
        c.no_times = self.idx.no_times();
        let c = Arc::new(c);
        self.msn.channels.cache = Some(c.clone());
        c
    }

    /// `filt=channel:<id>`: the scans of the channel as a mask over the scan table.
    pub(crate) fn channel_filter(&mut self, id: &str) -> Result<Filter<'static>> {
        let c = self.canali();
        let i = c.find(id).ok_or_else(|| c.unknown(id))?;
        let mut mask = vec![false; self.idx.scans.len()];
        c.scansioni(i)
            .into_iter()
            .for_each(|k| mask[k as usize] = true);
        Ok(Filter::Node(Arc::new(mask)))
    }

    /// `/api/channel_scans?channel=<id>[&...]`: the scans of an `ms:` or `dd:` channel as ranges of the scan table (`scans`), and `query`: the rest of the
    /// request with the channel resolved (its level unless `level` is given, and `scans=`), the request `/api/specsum` takes, so that the lazy `raw`
    /// `.wasm` carries no channel code. `tic` and `bpc` keep the request as it is (every scan, `scans` null), as `with_channel` does for a spectrum;
    /// `None` for a channel with no scans here (a transition, a UV trace) or a request with no channel.
    pub(crate) fn channel_scans(&mut self, q: &Query) -> Result<Option<String>> {
        let Some(id) = q.some("channel") else {
            return Ok(None);
        };
        let channels = self.canali();
        let i = channels.find(id).ok_or_else(|| channels.unknown(id))?;
        let c = &channels.v[i];
        let mut r: Vec<(String, String)> =
            q.0.iter()
                .filter(|(k, _)| k != "channel" && k != "scans")
                .cloned()
                .collect();
        let mut o = Out::default();
        o.raw("{\"channel\":").str(id).raw(",\"family\":");
        o.str(c.famiglia.name()).raw(",\"ms_level\":");
        o.int(i64::from(c.livello)).raw(",\"n_scans\":");
        match c.famiglia {
            Famiglia::Ms | Famiglia::Dd => {
                if !r.iter().any(|(k, _)| k == "level") {
                    r.push(("level".into(), c.livello.to_string()));
                }
                let ids = channels.scansioni(i);
                let ranges = ranges_of(&ids);
                o.int(ids.len() as i64).raw(",\"scans\":").str(&ranges);
                r.push(("scans".into(), ranges));
            }
            Famiglia::Tic | Famiglia::Bpc => {
                o.raw("null,\"scans\":null");
            }
            _ => return Ok(None),
        }
        o.raw(",\"query\":").str(&query_text(&r)).raw("}");
        Ok(Some(o.0))
    }

    /// The request `path` with `channel=<id>`: the same request with the level and the filter of the channel; `None` for a channel with no scans here
    /// (a transition, a UV trace): the readers of the chromatograms answer it.
    pub(crate) fn with_channel(
        &mut self,
        path: &str,
        q: &Query,
        id: &str,
    ) -> Result<Option<String>> {
        let channels = self.canali();
        let i = channels.find(id).ok_or_else(|| channels.unknown(id))?;
        let c = &channels.v[i];
        let mut r: Vec<(String, String)> =
            q.0.iter()
                .filter(|(k, _)| k != "channel")
                .cloned()
                .collect();
        let ha = |r: &[(String, String)], k: &str| r.iter().any(|(n, _)| n == k);
        match c.famiglia {
            Famiglia::Srm | Famiglia::Sim | Famiglia::Uv | Famiglia::Analog => return Ok(None),
            Famiglia::Tic | Famiglia::Bpc => {
                if path == "/api/chrom" && !ha(&r, "kind") {
                    r.push(("kind".into(), c.famiglia.name().into()));
                }
                if matches!(path, "/api/chrom" | "/api/xic") && !ha(&r, "level") {
                    return self.all_levels(path, &Query(r));
                }
            }
            Famiglia::Ms | Famiglia::Dd => {
                if !ha(&r, "level") {
                    r.push(("level".into(), c.livello.to_string()));
                }
                let f = if path == "/api/nearest_scan" {
                    "filter"
                } else {
                    "filt"
                };
                if !ha(&r, f) {
                    r.push((f.into(), format!("channel:{id}")));
                }
            }
        }
        self.handle(path, &Query(r))
    }

    /// The trace of `tic` / `bpc` over every level: the traces of the levels joined in time order.
    fn all_levels(&mut self, path: &str, q: &Query) -> Result<Option<String>> {
        let mut levels: Vec<u8> = self.idx.sections.iter().map(|s| s.level).collect();
        crate::sortc::slice_ord(&mut levels);
        levels.dedup();
        // `withmz=1` on a base peak trace: the m/z of each point's base peak travels with it
        let with_mz =
            path == "/api/chrom" && q.some("withmz").is_some() && q.get("kind") == Some("bpc");
        let mut points: Vec<(f64, f64, f64)> = Vec::new();
        for l in levels {
            let (rt, y, mz) = if path == "/api/xic" {
                let Some(mz) = q.num("mz")? else {
                    return Ok(None);
                };
                let (rt, y) = self.xic_raw(mz, q.num("tol")?.unwrap_or(0.35), l)?;
                (rt, y, Vec::new())
            } else {
                let mut r = q.0.clone();
                r.push(("level".into(), l.to_string()));
                match self.chrom_pairs(&Query(r), with_mz)? {
                    Some(t) => t,
                    None => return Ok(None),
                }
            };
            let n = rt.len();
            points.extend((0..n).map(|i| (rt[i], y[i], mz.get(i).copied().unwrap_or(f64::NAN))));
        }
        crate::sortc::slice_by(&mut points, |a, b| a.0.total_cmp(&b.0));
        let rt: Vec<f64> = points.iter().map(|p| p.0).collect();
        let y: Vec<f64> = points.iter().map(|p| p.1).collect();
        if with_mz {
            let mz: Vec<f64> = points.iter().map(|p| p.2).collect();
            return Ok(Some(crate::routes::chrom::trace_mz(&rt, &y, &mz)));
        }
        Ok(Some(trace(&rt, &y)))
    }

    /// `/api/xic?mz&tol&level[&filt][&smooth=3|5][&mzoff=DA|auto:MZ[@RT]]`: the XIC inside the scans that pass `filt` (a scan key, `msn:<id>` or `channel:<id>`), then smoothed
    /// by `smooth` points (`peak1d::smooth`); with neither it is not this route's.
    pub(crate) fn xic_route_in(
        &mut self,
        q: &Query,
        off: Option<&crate::mzcal::Offset>,
    ) -> Result<Option<String>> {
        if let Some(sp) = q.some("sweep") {
            return if q.some("filt").is_some() {
                Ok(None)
            } else {
                self.sweep_route(sp, q, off)
            };
        }
        let Some(mz) = q.num("mz")? else {
            return Ok(None);
        };
        let smooth = match q.some("smooth") {
            None => None,
            Some("3") => Some(3),
            Some("5") => Some(5),
            Some(_) => return Ok(None),
        };
        let filt = q.some("filt");
        if filt.is_none() && smooth.is_none() && off.is_none() {
            return Ok(None);
        }
        let (tol, level) = (q.num("tol")?.unwrap_or(0.35), q.level());
        // a filter chooses its scans among all of the level
        let (mut rt, mut y) = match filt {
            Some(_) => self.xic_whole(mz, tol, level)?,
            None => self.xic_raw(mz, tol, level)?,
        };
        if let (Some(f), Some(si)) = (filt, self.idx.section_of(level, self.pol)) {
            let ids = self.idx.arrays(si)?.scan_ids.clone();
            let Some(fl) = self.filtro(Some(f))? else {
                return Ok(None);
            };
            let keep: Vec<bool> = ids
                .iter()
                .map(|&id| fl.passes(id as usize, &self.idx.scans[id as usize]))
                .collect();
            let pick = |v: &[f64]| -> Vec<f64> {
                v.iter()
                    .zip(&keep)
                    .filter(|(_, k)| **k)
                    .map(|(x, _)| *x)
                    .collect()
            };
            (rt, y) = (pick(&rt), pick(&y));
        }
        if let Some(k) = smooth {
            y = crate::peak1d::smooth(&y, k);
        }
        let t = trace(&rt, &y);
        // the offset in force rides on the trace, which keeps the m/z asked
        let m = off.map(|f| f.members()).unwrap_or_default();
        Ok(Some(match t.strip_suffix('}') {
            Some(head) if !m.is_empty() => format!("{head},{m}}}"),
            _ => t,
        }))
    }

    /// `/api/channels` and the routes that take `channel=`; `None` = not a channel request.
    pub(crate) fn route_channels(
        &mut self,
        path: &str,
        q: &Query,
    ) -> Option<Result<Option<String>>> {
        if path == "/api/channels" {
            return Some(Ok(Some(self.canali().json())));
        }
        if path == "/api/channel_scans" {
            return Some(self.channel_scans(q));
        }
        let id = q.some("channel").filter(|_| WITH_CHANNEL.contains(&path))?;
        Some(self.with_channel(path, q, id))
    }
}

/// Scan-table indices as runs `A-B` (or `A` alone) joined by commas, in the order given.
fn ranges_of(ids: &[u32]) -> String {
    let mut o = String::new();
    let mut k = 0;
    while k < ids.len() {
        let mut e = k;
        while e + 1 < ids.len() && ids[e + 1] == ids[e] + 1 {
            e += 1;
        }
        if !o.is_empty() {
            o.push(',');
        }
        o.push_str(&ids[k].to_string());
        if e > k {
            o.push('-');
            o.push_str(&ids[e].to_string());
        }
        k = e + 1;
    }
    o
}

/// Pairs as a query `k=v&...`, every byte but letters, digits and `-._~,:` percent-encoded (`Query::parse` reads it back).
fn query_text(r: &[(String, String)]) -> String {
    let enc = |s: &str| {
        s.bytes()
            .map(|b| match b {
                b'A'..=b'Z'
                | b'a'..=b'z'
                | b'0'..=b'9'
                | b'-'
                | b'.'
                | b'_'
                | b'~'
                | b','
                | b':' => (b as char).to_string(),
                _ => format!("%{b:02X}"),
            })
            .collect::<String>()
    };
    r.iter()
        .map(|(k, v)| format!("{}={}", enc(k), enc(v)))
        .collect::<Vec<_>>()
        .join("&")
}

/// What a file keeps for its channels: the chromatogram headers the page read from the mzML, and the channels built from them (once).
#[derive(Default)]
pub(crate) struct State {
    name: String,
    chroms: Vec<Chrom>,
    facts: Facts,
    cache: Option<Arc<Channels>>,
}
