//! `/api/peptide` and `mzlab-cli ion peptide`: everything the engine knows about one peptide text, as `peptide/1` or as the CSV of its fragments. The
//! site, the app and the CLI answer with these bytes.

use super::atoms::Atoms;
use super::{
    Form, Fragment, FragmentOpts, Peptide, Place, Placed, Series, Site, Spot, MODEL, NOTATION,
};
use crate::error::{Error, Result};
use crate::json::{round, Out};
use crate::routes::Query;

/// The ions of the whole molecule are listed up to this charge, or to the charge asked when it is higher.
const CHARGES: i32 = 4;
const MAX_CHARGE: i32 = 100;
/// Forms times residues: over this the fragments of one text take minutes.
const MAX_WORK: usize = 400_000;
/// The series each way of breaking the ion gives most.
const WAYS: [(&str, &[Series]); 5] = [
    ("cid", &[Series::B, Series::Y]),
    ("hcd", &[Series::A, Series::B, Series::Y]),
    ("etd", &[Series::C, Series::Y, Series::ZDot, Series::ZPrime]),
    (
        "ethcd",
        &[
            Series::B,
            Series::C,
            Series::Y,
            Series::ZDot,
            Series::ZPrime,
        ],
    ),
    ("all", &Series::ALL),
];

fn bad(name: &str, value: impl ToString) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", value)
}

/// A whole number in `low..=high`; none when the request does not give it.
fn whole(q: &Query, name: &str, low: i32, high: i32) -> Result<Option<i32>> {
    let Some(v) = q.num(name)? else {
        return Ok(None);
    };
    if v.fract() != 0.0 || v < f64::from(low) || v > f64::from(high) {
        return Err(bad(name, v));
    }
    #[allow(clippy::cast_possible_truncation)] // whole and inside the limits
    Ok(Some(v as i32))
}

/// `hcd`, or a list such as `b,y,z.`; the order of the answer is always that of `Series::ALL`.
fn series(text: &str) -> Result<Vec<Series>> {
    let text = text.trim().to_ascii_lowercase();
    if let Some((_, list)) = WAYS.iter().find(|(name, _)| *name == text) {
        return Ok(list.to_vec());
    }
    let asked: Vec<&str> = text.split(',').map(str::trim).collect();
    if let Some(odd) = asked
        .iter()
        .find(|a| !Series::ALL.iter().any(|s| s.name() == **a))
    {
        return Err(bad("frag", *odd));
    }
    let named = |s: &Series| asked.contains(&s.name());
    Ok(Series::ALL.into_iter().filter(named).collect())
}

struct Asked {
    peptide: Peptide,
    charge: i32,
    opts: FragmentOpts,
    min_rel: f64,
}

impl Asked {
    fn of(q: &Query) -> Result<Self> {
        let peptide = Peptide::parse(q.get("seq").unwrap_or("").trim())?;
        let charge = whole(q, "z", 1, MAX_CHARGE)?
            .or(peptide.charge)
            .unwrap_or(1);
        if !(1..=MAX_CHARGE).contains(&charge) {
            return Err(Error::new("err.peptide.charge").with("charge", charge));
        }
        // a fragment seldom keeps every charge of the ion it comes from
        let most = whole(q, "fz", 1, MAX_CHARGE)?.unwrap_or((charge - 1).max(1));
        let min_rel = q.num("iso")?.unwrap_or(0.1);
        if !(0.001..=100.0).contains(&min_rel) {
            return Err(bad("iso", min_rel));
        }
        let losses = match q.some("loss") {
            None | Some("0") => false,
            Some("1") => true,
            Some(v) => return Err(bad("loss", v)),
        };
        let opts = FragmentOpts {
            series: series(q.some("frag").unwrap_or("hcd"))?,
            max_charge: u8::try_from(most).unwrap_or(u8::MAX),
            losses,
        };
        Ok(Asked {
            peptide,
            charge,
            opts,
            min_rel,
        })
    }

    fn fragments(&self, forms: &[Form]) -> Result<Vec<Fragment>> {
        if forms.len() * self.peptide.residues.len() > MAX_WORK {
            return Err(Error::new("err.peptide.forms")
                .with("limit", MAX_WORK / self.peptide.residues.len()));
        }
        self.peptide.fragments(forms, &self.opts)
    }
}

impl Peptide {
    /// The form as a peptide with nothing left open, without the charge.
    pub fn settled(&self, form: &Form) -> Peptide {
        let mut placed: Vec<Placed> = vec![];
        for (k, p) in self.placed.iter().enumerate() {
            if matches!(p.place, Place::Fixed(_) | Place::Labile) {
                placed.push(p.clone());
            }
            for (_, spot) in form.spots.iter().filter(|(i, _)| *i == k) {
                placed.push(Placed {
                    modification: p.modification.clone(),
                    place: match *spot {
                        Spot::Site(s) => Place::Fixed(s),
                        Spot::Within(a, b) => Place::Range(a, b),
                    },
                    count: 1,
                });
            }
        }
        Peptide {
            residues: form.residues.clone(),
            placed,
            charge: None,
            ..self.clone()
        }
    }
}

fn list<T>(o: &mut Out, items: impl IntoIterator<Item = T>, mut one: impl FnMut(&mut Out, T)) {
    o.raw("[");
    for (i, item) in items.into_iter().enumerate() {
        if i > 0 {
            o.raw(",");
        }
        one(o, item);
    }
    o.raw("]");
}

/// First and last residue a site stands for, from 1; 0 is the start of the chain and one more than the last residue its end.
fn place(spot: Spot, residues: usize) -> (usize, usize) {
    let one = |n| (n, n);
    match spot {
        Spot::Site(Site::NTerm) => one(0),
        Spot::Site(Site::Residue(i)) => one(i + 1),
        Spot::Site(Site::CTerm) => one(residues + 1),
        Spot::Within(a, b) => (a + 1, b),
    }
}

fn count(n: usize) -> i64 {
    i64::try_from(n).unwrap_or(i64::MAX)
}

fn molecule_json(o: &mut Out, a: &Asked, m: &Atoms) -> Result<()> {
    o.raw("{\"formula\":");
    // a mass written as a number has no atoms: no formula and no pattern
    let pattern = match m.formula() {
        Some(f) => {
            o.str(&f);
            Some(m.isotopes(a.charge, a.min_rel)?)
        }
        None => {
            o.raw("null");
            None
        }
    };
    o.raw(",\"mass\":")
        .num(round(m.mass(), 6))
        .raw(",\"ions\":");
    list(o, 1..=a.charge.max(CHARGES), |o, z| {
        o.raw("{\"z\":").int(i64::from(z));
        o.raw(",\"mz\":").num(round(m.mz(z), 6)).raw("}");
    });
    o.raw(",\"isotopes\":");
    match pattern {
        None => {
            o.raw("null");
        }
        Some(peaks) => list(o, peaks, |o, peak| {
            o.raw("{\"mz\":").num(round(peak.mz, 6));
            o.raw(",\"rel\":").num(round(peak.rel, 3)).raw("}");
        }),
    }
    o.raw("}");
    Ok(())
}

fn form_json(o: &mut Out, p: &Peptide, f: &Form) {
    o.raw("{\"text\":").str(&p.settled(f).to_string());
    o.raw(",\"sites\":");
    let mut sites: Vec<(usize, usize, String)> = p
        .carried(f)
        .iter()
        .map(|(spot, m)| {
            let (from, to) = place(*spot, f.residues.len());
            (from, to, m.text())
        })
        .collect();
    crate::sortc::slice_ord(&mut sites);
    list(o, sites, |o, (from, to, name)| {
        o.raw("{\"from\":").int(count(from));
        o.raw(",\"to\":").int(count(to));
        o.raw(",\"mod\":").str(&name).raw("}");
    });
    o.raw("}");
}

/// `forms` is null when every form gives the fragment.
fn fragment_json(o: &mut Out, f: &Fragment, forms: usize) {
    o.raw("{\"series\":").str(f.series.name());
    o.raw(",\"number\":").int(count(f.number));
    o.raw(",\"z\":").int(i64::from(f.charge)).raw(",\"loss\":");
    match f.loss {
        Some(l) => o.str(l),
        None => o.raw("null"),
    };
    o.raw(",\"mz\":").num(round(f.mz, 6)).raw(",\"forms\":");
    if f.forms.len() == forms {
        o.raw("null");
    } else {
        list(o, &f.forms, |o, k| {
            o.int(count(*k));
        });
    }
    o.raw("}");
}

/// `peptide/1`.
fn json(a: &Asked) -> Result<String> {
    let p = &a.peptide;
    let forms = p.forms()?;
    let fragments = a.fragments(&forms)?;
    let mut o = Out::default();
    o.raw("{\"schema\":\"peptide/1\",\"model\":").str(MODEL);
    o.raw(",\"notation\":").str(NOTATION);
    o.raw(",\"text\":").str(&p.to_string());
    o.raw(",\"sequence\":")
        .str(&String::from_utf8_lossy(&p.residues));
    o.raw(",\"residues\":").int(count(p.residues.len()));
    o.raw(",\"charge\":").int(i64::from(a.charge));
    o.raw(",\"molecules\":");
    let mut done = Ok(());
    list(&mut o, &p.molecules()?, |o, m| {
        if done.is_ok() {
            done = molecule_json(o, a, m);
        }
    });
    done?;
    o.raw(",\"forms\":");
    list(&mut o, &forms, |o, f| form_json(o, p, f));
    o.raw(",\"fragments\":{\"series\":");
    list(&mut o, &a.opts.series, |o, s| {
        o.str(s.name());
    });
    o.raw(",\"max_charge\":")
        .int(i64::from(a.opts.max_charge))
        .raw(",\"losses\":")
        .raw(if a.opts.losses { "true" } else { "false" })
        .raw(",\"ions\":");
    list(&mut o, &fragments, |o, f| fragment_json(o, f, forms.len()));
    o.raw("}}");
    Ok(o.0)
}

/// One row for each fragment; `forms` counts from 1 and is empty when every form gives the fragment.
fn csv(a: &Asked) -> Result<String> {
    let forms = a.peptide.forms()?;
    let mut out = String::from("series,number,charge,loss,mz,forms\n");
    for f in a.fragments(&forms)? {
        let some = f.forms.len() < forms.len();
        let which: Vec<String> = f
            .forms
            .iter()
            .filter(|_| some)
            .map(|k| (k + 1).to_string())
            .collect();
        let row = [
            f.series.name().to_string(),
            f.number.to_string(),
            f.charge.to_string(),
            f.loss.unwrap_or("").to_string(),
            format!("{:.6}", f.mz),
            which.join(" "),
        ];
        out.push_str(&row.join(","));
        out.push('\n');
    }
    Ok(out)
}

/// `seq` (ProForma) with `z` (charge of the ion), `frag` (`cid`, `hcd`, `etd`, `ethcd`, `all` or a list of series), `fz` (highest charge of a
/// fragment), `loss` (1 = with neutral losses), `iso` (lowest isotope peak, % of the tallest) and `format` (`json` or `csv`).
pub fn route(q: &Query) -> Result<String> {
    let asked = Asked::of(q)?;
    match q.some("format") {
        None | Some("json") => json(&asked),
        Some("csv") => csv(&asked),
        Some(v) => Err(bad("format", v)),
    }
}

/// The body of a POST of the page: `{"seq", "z"?, "frag"?, "fz"?, "loss"?, "iso"?, "format"?}`, each a text or a number.
pub fn route_body(body: &str) -> Result<String> {
    let doc = crate::json::parse(body.as_bytes())?;
    let mut q = vec![];
    for (name, v) in doc.entries() {
        let text = match (v.str(), v.f64()) {
            (Some(s), _) => s.to_string(),
            (None, Some(n)) => n.to_string(),
            _ if v.is_null() => continue,
            _ => return Err(bad(name, "")),
        };
        q.push((name.clone(), text));
    }
    route(&Query(q))
}
