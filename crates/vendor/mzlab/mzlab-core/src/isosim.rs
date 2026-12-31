//! Synthetic isotope spectra for Replace. The caller supplies a scale, never an observed spectrum.
use crate::error::{Error, Result};
use crate::isofit::{ion_of, Width};
use crate::isoscore::{fine_pattern_cut, resolve, Peak};
use crate::json::{Out, Value};

/// Relative contribution of one adduct (100 is full weight).
pub struct Adduct<'a> {
    pub name: &'a str,
    pub percent: f64,
}

/// Charge magnitude and full width at half height, in charge units.
#[derive(Clone, Copy)]
pub struct Charges {
    pub center: f64,
    pub width: f64,
}

pub struct Simulation<'a> {
    pub formula: &'a str,
    pub adducts: &'a [Adduct<'a>],
    pub charges: Option<Charges>,
    pub width: Width,
    /// Points per FWHM. None requests centroids only.
    pub profile: Option<u32>,
    pub scale: f64,
}

/// Both series use absolute intensities, normalized independently to the requested scale.
#[derive(Debug)]
pub struct Spectrum {
    pub centroids: Vec<Peak>,
    pub profile: Option<Vec<Peak>>,
}

fn invalid(name: &str) -> Error {
    Error::new("err.iso.fit.value").with("name", name)
}

fn normalize(lines: &mut [Peak], scale: f64) -> Result<()> {
    if lines
        .iter()
        .any(|p| !p.mz.is_finite() || !p.rel.is_finite())
    {
        return Err(invalid("width"));
    }
    let max = lines.iter().map(|p| p.rel).fold(0.0, f64::max);
    if !max.is_finite() || max <= 0.0 {
        return Err(invalid("intensity"));
    }
    for line in lines {
        line.rel = scale * (line.rel / max);
    }
    Ok(())
}

/// Sample the unresolved sticks. The page pads each end by five standard deviations.
fn curve(lines: &[Peak], width: Width, points: u32, scale: f64) -> Result<Vec<Peak>> {
    let fw = |m| width.at(m).unwrap_or_default();
    let sigma = |m| fw(m) / 2.3548;
    let first = lines.first().ok_or_else(|| invalid("profile"))?.mz;
    let last = lines.last().ok_or_else(|| invalid("profile"))?.mz;
    let a = first - 5.0 * sigma(first);
    let b = last + 5.0 * sigma(last);
    let step = lines.iter().map(|p| fw(p.mz)).fold(f64::INFINITY, f64::min)
        / f64::from(if points == 0 { 10 } else { points.max(3) });
    if !step.is_finite() || step <= 0.0 || !((b - a) * 6000.0).is_finite() {
        return Err(invalid("width"));
    }
    let n = ((b - a) / step).ceil().clamp(20.0, 6000.0) as u32;
    let mut out = Vec::with_capacity(n as usize + 1);
    for i in 0..=n {
        let mz = a + (b - a) * f64::from(i) / f64::from(n);
        let mut rel = 0.0;
        for p in lines {
            let d = (mz - p.mz) / sigma(p.mz);
            if d.abs() < 6.0 {
                rel += p.rel * libm::exp(-0.5 * d * d);
            }
        }
        out.push(Peak { mz, rel });
    }
    normalize(&mut out, scale)?;
    Ok(out)
}

fn sticks(
    formula: &str,
    extra: &str,
    mut counts: std::collections::BTreeMap<String, i64>,
    charge: i32,
) -> Result<Vec<Peak>> {
    // Convolution prunes at each step. Match the page's insertion order,
    // first the formula, then elements introduced by the adduct.
    let mut ordered = Vec::new();
    for text in [formula, extra] {
        let bytes = text.as_bytes();
        for (i, b) in bytes.iter().enumerate() {
            if b.is_ascii_uppercase() {
                let end = i + 1 + usize::from(bytes.get(i + 1).is_some_and(u8::is_ascii_lowercase));
                if let Some(pair) = counts.remove_entry(&text[i..end]) {
                    ordered.push(pair);
                }
            }
        }
    }
    ordered.extend(counts);
    ordered.retain(|(_, count)| *count > 0);
    if charge == 0 || ordered.is_empty() {
        return Err(invalid("formula"));
    }
    fine_pattern_cut(&ordered, charge, 0.1, f64::INFINITY)
}

impl Simulation<'_> {
    fn series(
        &self,
        ad: &Adduct<'_>,
        mut add: impl FnMut(Vec<Peak>, f64) -> Result<()>,
    ) -> Result<()> {
        if !(0.0..=1000.0).contains(&ad.percent) {
            return Err(invalid("percent"));
        }
        if ad.percent == 0.0 {
            return Ok(());
        }
        let (base, z) = ion_of(self.formula, ad.name)?;
        let weight = ad.percent / 100.0;
        let Some(cd) = self.charges.filter(|c| c.center > 1.0 || c.width > 0.0) else {
            let extra =
                crate::adduct_table::composition(ad.name).map_or("H", |(_, extra, _, _)| extra);
            return add(sticks(self.formula, extra, base, z)?, weight);
        };
        let sign = if z < 0 { -1 } else { 1 };
        let (neutral, _) = ion_of(self.formula, if sign > 0 { "[M]+" } else { "[M]-" })?;
        let lo = (cd.center - 1.5 * cd.width).floor().max(1.0) as i32;
        let hi = (cd.center + 1.5 * cd.width).ceil() as i32;
        for charge in lo..=hi {
            let w = if cd.width > 0.0 {
                libm::pow(
                    2.0,
                    -4.0 * ((f64::from(charge) - cd.center) / cd.width).powi(2),
                )
            } else if f64::from(charge) == cd.center.round() {
                1.0
            } else {
                0.0
            };
            if w < 0.02 {
                continue;
            }
            let mut counts = neutral.clone();
            let h = counts.entry("H".into()).or_default();
            *h = h
                .checked_add(i64::from(sign * charge))
                .ok_or_else(|| invalid("charge"))?;
            if *h < 0 {
                continue;
            }
            if *h == 0 {
                counts.remove("H");
            }
            add(
                sticks(self.formula, "H", counts, sign * charge)?,
                w * weight,
            )?;
        }
        Ok(())
    }

    /// Resolve each charge and adduct separately, then combine in ascending mass order.
    pub fn simulate(&self) -> Result<Spectrum> {
        if !self.scale.is_finite() || self.scale <= 0.0 {
            return Err(invalid("scale"));
        }
        if self.adducts.is_empty() || self.adducts.len() > 64 {
            return Err(invalid("adducts"));
        }
        if self.charges.is_some_and(|c| {
            !(1.0..=999.0).contains(&c.center) || !(0.0..=999.0).contains(&c.width)
        }) {
            return Err(invalid("charge"));
        }
        if self
            .width
            .at(200.0)
            .is_some_and(|w| !w.is_finite() || w <= 0.0)
        {
            return Err(invalid("width"));
        }
        let points = self.profile.filter(|_| self.width != Width::None);
        let mut fine = Vec::new();
        let mut centroids = Vec::new();
        let mut series = 0;
        let mut total = 0;
        for ad in self.adducts {
            self.series(ad, |lines, weight| {
                series += 1;
                total += lines.len();
                if series > 256 || total > 32000 {
                    return Err(invalid("series"));
                }
                if lines
                    .iter()
                    .any(|p| !p.mz.is_finite() || p.mz <= 0.0 || !p.rel.is_finite())
                {
                    return Err(invalid("formula"));
                }
                if lines
                    .iter()
                    .any(|p| self.width.at(p.mz).is_some_and(|w| !(w * w).is_normal()))
                {
                    return Err(invalid("width"));
                }
                let weighted = |p: &Peak| Peak {
                    mz: p.mz,
                    rel: p.rel * weight,
                };
                if points.is_some() {
                    fine.extend(lines.iter().map(weighted));
                }
                let mut peaks = match self.width {
                    Width::None => lines,
                    w => resolve(&lines, |m| w.at(m).unwrap_or_default()),
                };
                // Resolution rescales by multiplication, so a base peak can end
                // one ULP away from 100. Preserve exact adduct weight ratios.
                normalize(&mut peaks, 100.0)?;
                centroids.extend(peaks.iter().map(weighted));
                Ok(())
            })?;
        }
        crate::sortc::any_by(&mut centroids, |a, b| a.mz.total_cmp(&b.mz));
        normalize(&mut centroids, self.scale)?;
        let profile = if let Some(n) = points {
            crate::sortc::any_by(&mut fine, |a, b| a.mz.total_cmp(&b.mz));
            Some(curve(&fine, self.width, n, self.scale)?)
        } else {
            None
        };
        Ok(Spectrum { centroids, profile })
    }
}

fn fields(v: &Value, allowed: &[&str]) -> Result<()> {
    let Value::Obj(entries) = v else {
        return Err(invalid("request"));
    };
    for (i, (key, _)) in entries.iter().enumerate() {
        if !allowed.contains(&key.as_str()) || entries[..i].iter().any(|(k, _)| k == key) {
            return Err(invalid("request"));
        }
    }
    Ok(())
}

fn number(v: &Value, name: &str) -> Result<f64> {
    v.get(name)
        .and_then(Value::f64)
        .filter(|x| x.is_finite())
        .ok_or_else(|| invalid(name))
}

fn text<'a>(v: &'a Value, name: &str) -> Result<&'a str> {
    v.get(name)
        .and_then(Value::str)
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(|| invalid(name))
}

fn read_width(v: &Value) -> Result<Width> {
    let mut width = Width::None;
    for key in ["width_da", "width_ppm", "r200"] {
        if v.get(key).is_none() {
            continue;
        }
        if width != Width::None {
            return Err(invalid("width"));
        }
        let w = number(v, key)?;
        width = match key {
            "width_da" => Width::Da(w),
            "width_ppm" => Width::Ppm(w),
            _ => Width::R200(w),
        };
    }
    Ok(width)
}

fn arrays(o: &mut Out, lines: &[Peak], x: &str, y: &str) {
    for (key, first) in [(x, true), (y, false)] {
        o.raw(",").str(key).raw(":[");
        for (i, p) in lines.iter().enumerate() {
            if i != 0 {
                o.raw(",");
            }
            o.num(if first { p.mz } else { p.rel });
        }
        o.raw("]");
    }
}

/// Replace input is a formula, weighted adducts and an explicit positive scale.
/// Set profile_points to request a profile alongside the resolved centroids.
/// No observed spectrum, file references or extra request members are accepted.
pub fn simulate_text(request: &str) -> Result<String> {
    let v = crate::json::parse(request.as_bytes()).map_err(|_| invalid("request"))?;
    fields(
        &v,
        &[
            "formula",
            "adducts",
            "scale",
            "charges",
            "profile_points",
            "width_da",
            "width_ppm",
            "r200",
        ],
    )?;
    let list = v
        .get("adducts")
        .map(Value::arr)
        .ok_or_else(|| invalid("adducts"))?;
    if list.is_empty() || list.len() > 64 {
        return Err(invalid("adducts"));
    }
    let mut adducts = Vec::new();
    for a in list {
        fields(a, &["name", "percent"])?;
        let percent = if a.get("percent").is_some() {
            number(a, "percent")?
        } else {
            100.0
        };
        adducts.push(Adduct {
            name: text(a, "name")?,
            percent,
        });
    }
    let charges = if let Some(c) = v.get("charges") {
        fields(c, &["center", "width"])?;
        Some(Charges {
            center: number(c, "center")?,
            width: number(c, "width")?,
        })
    } else {
        None
    };
    let profile = if v.get("profile_points").is_some() {
        let n = number(&v, "profile_points")?;
        if n.fract() != 0.0 || !(0.0..=f64::from(u32::MAX)).contains(&n) {
            return Err(invalid("profile_points"));
        }
        Some(n as u32)
    } else {
        None
    };
    let s = Simulation {
        formula: text(&v, "formula")?,
        adducts: &adducts,
        scale: number(&v, "scale")?,
        charges,
        width: read_width(&v)?,
        profile,
    }
    .simulate()?;
    let mut o = Out::default();
    o.raw(r#"{"schema":"isotope-simulation/1","mode":"#)
        .str(if s.profile.is_some() {
            "profile"
        } else {
            "centroid"
        });
    arrays(&mut o, &s.centroids, "mz", "y");
    if let Some(p) = s.profile {
        arrays(&mut o, &p, "pmz", "py");
    }
    o.raw("}");
    Ok(o.0)
}

#[cfg(test)]
#[path = "isosim_tests.rs"]
mod tests;
