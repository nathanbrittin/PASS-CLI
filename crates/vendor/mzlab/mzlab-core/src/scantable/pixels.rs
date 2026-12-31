//! Where each scan of an imaging run lies on the sample (`docs/agenti/ion-image.md`): the pixel an imzML or a Bruker folder states, or the place of the
//! stage in mm. The index keeps them in `run.pixels`, and only of a file that has them: the index of any other file keeps its bytes.

use crate::idxread::{Index, ReadAt};
use crate::json::{decode_f32, encode_f32, Value};
use crate::spechead::Terms;

/// The parameters of a scan that say its pixel: the names the reader of the open formats gives to `IMS:1000050` and `IMS:1000051`.
pub const PIXEL: [&str; 2] = ["IMS:1000050 position x", "IMS:1000051 position y"];
/// The parameters of a scan that say where the stage was, in mm.
pub const STAGE: [&str; 2] = ["stage position x (mm)", "stage position y (mm)"];

/// The parameter of a scan that says its section, in an image of several (3D): the name the reader of the open formats gives to `IMS:1000052`.
pub const SECTION: &str = "IMS:1000052 position z";
/// The parameters of a run that say how large a pixel is, in micrometres.
pub const SIZE: [&str; 2] = ["pixel size x (um)", "pixel size y (um)"];

/// The places of the scans, in the order of the scan table.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Pixels {
    /// In mm (`STAGE`), else in pixels.
    pub mm: bool,
    /// x and y of each scan, `NaN` for a scan without a place; shorter than the table when the last scans have none.
    pub xy: Vec<f32>,
    /// The section of each scan, as long as half of `xy`; `NaN` for a scan that says none.
    pub z: Vec<f32>,
    /// Width and height of a pixel in micrometres, when the file states them.
    pub size: Option<[f64; 2]>,
}

/// A place read: x, y, in mm, section.
type At = (f32, f32, bool, f32);

/// What `found` looks for.
const NAMES: [&str; 5] = [PIXEL[0], PIXEL[1], STAGE[0], STAGE[1], SECTION];

/// The parameters of a reader that say the place `x`, `y` of a scan.
pub fn place(names: [&str; 2], x: f64, y: f64) -> [(String, String); 2] {
    [
        (names[0].into(), x.to_string()),
        (names[1].into(), y.to_string()),
    ]
}

/// The size of a pixel among the parameters of a run.
pub(super) fn size_of<'a>(value: impl Fn(&str) -> Option<&'a str>) -> Option<[f64; 2]> {
    let one = |n: &str| {
        let v = value(n)?.trim().parse::<f64>().ok()?;
        (v.is_finite() && v > 0.0).then_some(v)
    };
    Some([one(SIZE[0])?, one(SIZE[1])?])
}

/// The place among the named values of a scan.
fn found<'a>(all: impl Iterator<Item = (&'a str, &'a str)>) -> Option<At> {
    let mut v = [None::<f32>; 5];
    for (name, value) in all {
        // a plain mzML gives the accession alone
        let is = |n: &str| name == n || (name.len() == 11 && n.starts_with(name));
        if let Some(i) = NAMES.iter().position(|n| is(n)) {
            // through `f64`: a parser of `f32` is one more in every module of a reader
            #[allow(clippy::cast_possible_truncation)]
            let x = value.trim().parse::<f64>().map(|x| x as f32);
            v[i] = x.ok().filter(|x| x.is_finite());
        }
    }
    let z = v[4].unwrap_or(f32::NAN);
    match v {
        [Some(x), Some(y), ..] => Some((x, y, false, z)),
        [_, _, Some(x), Some(y), _] => Some((x, y, true, z)),
        _ => None,
    }
}

impl Pixels {
    fn note(&mut self, row: usize, at: Option<At>) {
        let Some((x, y, mm, z)) = at else { return };
        if self.xy.is_empty() {
            self.mm = mm;
        }
        // one file has one unit
        if self.mm == mm {
            self.xy.resize(2 * row, f32::NAN);
            self.xy.extend([x, y]);
            self.z.resize(row, f32::NAN);
            self.z.push(z);
        }
    }

    /// The place of scan `row` from the parameters its reader gives.
    pub(super) fn of_params(&mut self, row: usize, params: &[(String, String)]) {
        if !params.is_empty() {
            self.note(row, found(params.iter().map(|(k, v)| (&**k, &**v))));
        }
    }

    /// The place of scan `row` from its header.
    pub(super) fn of_terms(&mut self, row: usize, t: &Terms) {
        let all = t.0.iter().map(|t| match t.acc.as_str() {
            "" => (t.name.as_str(), t.value.as_str()),
            acc => (acc, t.value.as_str()),
        });
        self.note(row, found(all));
    }

    /// The member of `run` in the index, with its comma; empty for a file without places.
    pub(super) fn run_part(&self) -> String {
        if self.xy.is_empty() {
            return String::new();
        }
        let unit = if self.mm { "mm" } else { "px" };
        let mut s = format!(",\"pixels\":{{\"unit\":\"{unit}\",\"xy\":\"");
        encode_f32(&self.xy, &mut s);
        s.push('"');
        // one section is no choice: the index of a flat image keeps its bytes
        if self.sections().len() > 1 {
            s.push_str(",\"z\":\"");
            encode_f32(&self.z, &mut s);
            s.push('"');
        }
        if let Some([x, y]) = self.size {
            s += &format!(",\"size\":[{x},{y}]");
        }
        s + "}"
    }

    /// The sections of the image, in order.
    pub fn sections(&self) -> Vec<f64> {
        let mut all: Vec<f64> = Vec::new();
        for z in self.z.iter().filter(|z| z.is_finite()) {
            let z = f64::from(*z);
            if all.last() != Some(&z) {
                all.push(z);
            }
        }
        crate::sortc::slice_by(&mut all, f64::total_cmp);
        all.dedup();
        all
    }
}

impl<R: ReadAt> Index<R> {
    /// The places of the scans of an imaging run; `None` for any other file.
    pub fn pixels(&self) -> Option<Pixels> {
        let p = self.run.get("pixels")?;
        Some(Pixels {
            mm: p.get("unit")?.str()? == "mm",
            xy: decode_f32(p.get("xy")?.str()?)?,
            z: match p.get("z").and_then(Value::str) {
                Some(z) => decode_f32(z)?,
                None => Vec::new(),
            },
            size: p.get("size").and_then(|s| match s.arr() {
                [x, y] => Some([x.f64()?, y.f64()?]),
                _ => None,
            }),
        })
    }
}
