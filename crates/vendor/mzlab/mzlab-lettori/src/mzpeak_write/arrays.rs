//! The binary arrays: what the first pass keeps of each one, and the signal members (point layout) written from the file at the end, one entity at a time.
//! Every value keeps the number type of its array; a column wide enough for all of them is used when the type changes along the run.
use mzlab_core::sortc::SortC as _;
use std::io::Write;

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::json::Out;
use mzlab_core::mzml_validate::{is_term, Class};
use mzlab_core::numarray::{Num, ZSTD_ACCESSIONS};
use mzlab_core::numpress;
use mzlab_parquet::write::{Coding, Kind, Node, TableWriter, Val};

use super::columns::{per_minute, MINUTE};
use super::decode::{Codec, Decoder, Place};
use super::dom::{El, Groups};
use super::param::{self, opt, text, Param, Seen};
use crate::zstd_array;

const NAMED: &str = "MS:1000786";
const TIME: &str = "MS:1000595";
/// The data type of an array of names, one null-terminated text per item.
const STRING: &str = "MS:1001479";
/// Columns a member can have: past them an array goes with the metadata of its entity.
const MAX_COLS: usize = 32;
/// The column names the specification recommends (not the names of the vocabulary) and their terms.
const NAMES: [(&str, &str); 18] = [
    ("mz", "MS:1000514"),
    ("intensity", "MS:1000515"),
    ("charge", "MS:1000516"),
    ("signal_to_noise", "MS:1000517"),
    ("time", TIME),
    ("wavelength", "MS:1000617"),
    ("baseline", "MS:1002530"),
    ("resolution", "MS:1002529"),
    ("ion_mobility", "MS:1002893"),
    ("raw_ion_mobility", "MS:1003007"),
    ("mean_ion_mobility", "MS:1002816"),
    ("deconvoluted_ion_mobility", "MS:1003154"),
    ("raw_inverse_reduced_ion_mobility", "MS:1003008"),
    ("mean_inverse_reduced_ion_mobility", "MS:1003006"),
    ("deconvoluted_inverse_reduced_ion_mobility", "MS:1003155"),
    ("raw_drift_time", "MS:1003153"),
    ("mean_drift_time", "MS:1002477"),
    ("deconvoluted_drift_time", "MS:1003156"),
];

/// A `<binaryDataArray>` as the first pass sees it.
pub struct Array {
    acc: String,
    name: String,
    unit: String,
    len: usize,
    place: Place,
    /// Its values are texts (`STRING`), not numbers: `place.num` says nothing.
    string: bool,
    dp: String,
    /// The terms that say nothing of the above.
    more: Vec<Param>,
}

impl Array {
    /// The array `e` of the entity `id`, which has `len` values unless it says otherwise.
    pub fn of(e: &El, id: &str, len: usize, groups: &Groups, seen: &mut Seen) -> Result<Array> {
        let (mut num, mut codec, mut kind, mut more) = (None, Codec::Plain, None, Vec::new());
        let mut string = false;
        for p in param::params(e, groups, seen) {
            if let Some(n) = Num::of_accession(&p.acc) {
                num = Some(n);
            } else if p.acc == STRING {
                string = true;
            } else if let Some((np, z)) = numpress::of_accession(&p.acc) {
                codec = Codec::Numpress(np, z);
            } else if p.acc == "MS:1000574" {
                codec = Codec::Zlib;
            } else if ZSTD_ACCESSIONS.contains(&p.acc.as_str()) {
                codec = Codec::Zstd(zstd_array::term(&p.acc)?);
            } else if kind.is_none() && is_term(&p.acc, Class::ArrayType) {
                kind = Some(p);
            } else if p.acc != "MS:1000576" {
                more.push(p);
            }
        }
        let k = kind.unwrap_or_else(|| Param::new(NAMED, "non-standard data array", ""));
        let own = k.acc == NAMED && !k.value.is_empty();
        let (at, bytes) = e.kid("binary").map_or((0, 0), |b| b.text);
        let len = e.num("arrayLength").unwrap_or(len);
        let num = match num {
            Some(n) => n,
            None if len == 0 || string => Num::F64,
            None => return Err(Error::new("err.file.mzmlPrecision").with("scan", id)),
        };
        seen.term(if string { STRING } else { num_term(num) });
        Ok(Array {
            name: if own { k.value } else { k.name },
            acc: k.acc,
            unit: k.unit,
            len,
            string,
            place: Place {
                at,
                bytes,
                num,
                codec,
                per: 1.0,
            },
            dp: e.attr("dataProcessingRef").unwrap_or_default().into(),
            more,
        })
    }

    pub fn is(&self, acc: &str) -> bool {
        self.acc == acc
    }

    /// The array as an item of `auxiliary_arrays`: its plain bytes with their description.
    fn aux(&self, src: &mut dyn ReadAt, dec: &mut Decoder, id: &str) -> Result<Val> {
        let raw = match self.len {
            0 => Vec::new(),
            _ if self.string => dec.text(src, &self.place)?,
            n => dec.read(src, &self.place, self.place.num, n, id)?,
        };
        let named = self.acc == NAMED && self.name != "non-standard data array";
        let name = match named {
            true => Param::new(NAMED, "non-standard data array", &self.name),
            false => Param::new(&self.acc, &self.name, ""),
        };
        Ok(Val::Group(vec![
            Val::Bytes(raw),
            name.val(),
            text(if self.string {
                STRING
            } else {
                num_term(self.place.num)
            }),
            text("MS:1000576"),
            Val::Int(self.len as i64),
            text(&self.unit),
            param::list(&self.more),
            text(&self.dp),
        ]))
    }
}

pub fn aux_node() -> Node {
    let item = Node::group(
        "item",
        vec![
            Node::list("data", Node::leaf("item", Kind::U8).required()),
            param::node("name"),
            Node::leaf("data_type", Kind::Text),
            Node::leaf("compression", Kind::Text),
            Node::leaf("items", Kind::U64),
            Node::leaf("unit", Kind::Text),
            param::list_node(),
            Node::leaf("data_processing_id", Kind::Text),
        ],
    );
    Node::list("auxiliary_arrays", item)
}

fn num_term(n: Num) -> &'static str {
    match n {
        Num::F32 => "MS:1000521",
        Num::F64 => "MS:1000523",
        Num::I32 => "MS:1000519",
        Num::I64 => "MS:1000522",
    }
}

fn kind(n: Num) -> Kind {
    match n {
        Num::F32 => Kind::F32,
        Num::F64 => Kind::F64,
        Num::I32 => Kind::I32,
        Num::I64 => Kind::I64,
    }
}

/// A type that holds the values of both.
fn wider(a: Num, b: Num) -> Num {
    match (a, b) {
        (a, b) if a == b => a,
        (Num::I32 | Num::I64, Num::I32 | Num::I64) => Num::I64,
        _ => Num::F64,
    }
}

/// A column of a signal member.
struct ACol {
    acc: String,
    name: String,
    unit: String,
    num: Num,
    /// The entities that have it.
    used: u64,
    path: String,
    primary: bool,
}

/// The points of one entity.
struct Entity {
    index: u64,
    n: usize,
    /// Its arrays in `Signal::places`.
    arrays: std::ops::Range<usize>,
}

/// A signal member in the making.
pub struct Signal {
    pub name: &'static str,
    pub entity: &'static str,
    pub kind: &'static str,
    /// The array the points are sorted by.
    axis: &'static str,
    cols: Vec<ACol>,
    places: Vec<(usize, Place)>,
    entities: Vec<Entity>,
    pub points: u64,
}

impl Signal {
    pub fn new(
        name: &'static str,
        entity: &'static str,
        kind: &'static str,
        axis: &'static str,
    ) -> Signal {
        Signal {
            name,
            entity,
            kind,
            axis,
            cols: Vec::new(),
            places: Vec::new(),
            entities: Vec::new(),
            points: 0,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.entities.is_empty()
    }

    /// Takes the arrays of an entity. Gives its points and the arrays that cannot be columns, as `auxiliary_arrays`.
    pub fn add(
        &mut self,
        index: u64,
        id: &str,
        mut arrays: Vec<Array>,
        src: &mut dyn ReadAt,
        dec: &mut Decoder,
    ) -> Result<(u64, Vec<Val>)> {
        let mut aux = Vec::new();
        let at = arrays.iter().position(|a| a.acc == self.axis && a.len > 0);
        let axis = at.map(|i| arrays.remove(i));
        let axis = axis.and_then(|a| self.minutes(a, &mut arrays));
        let Some(axis) = axis else {
            for a in arrays.iter().filter(|a| a.len > 0) {
                aux.push(a.aux(src, dec, id)?);
            }
            return Ok((0, aux));
        };
        let (n, from) = (axis.len, self.places.len());
        for a in std::iter::once(axis).chain(arrays) {
            let c = (a.len == n && !a.string && a.more.is_empty() && a.dp.is_empty())
                .then(|| self.column(&a))
                .flatten()
                .filter(|c| self.places[from..].iter().all(|p| p.0 != *c));
            match c {
                Some(c) => {
                    let num = if a.place.per == 1.0 {
                        a.place.num
                    } else {
                        Num::F64
                    };
                    let col = &mut self.cols[c];
                    col.num = if col.used == 0 {
                        num
                    } else {
                        wider(col.num, num)
                    };
                    col.used += 1;
                    self.places.push((c, a.place));
                }
                None => aux.push(a.aux(src, dec, id)?),
            }
        }
        self.entities.push(Entity {
            index,
            n,
            arrays: from..self.places.len(),
        });
        self.points += n as u64;
        Ok((n as u64, aux))
    }

    /// The axis ready to be one: a time in minutes, with nothing that a column cannot say. Otherwise it goes back to `rest`.
    fn minutes(&self, mut a: Array, rest: &mut Vec<Array>) -> Option<Array> {
        a.more.clear();
        a.dp.clear();
        if self.axis == TIME {
            let Some(per) = per_minute(&a.unit) else {
                rest.insert(0, a);
                return None;
            };
            a.place.per = per;
            a.unit = MINUTE.into();
        }
        Some(a)
    }

    /// The column of an array of this kind and unit, a new one if there is room.
    fn column(&mut self, a: &Array) -> Option<usize> {
        let same = |c: &ACol| c.acc == a.acc && c.name == a.name && c.unit == a.unit;
        // the axis has one column only: the order of the points is the order of its values
        let same = |c: &ACol| same(c) || c.acc == self.axis && a.acc == self.axis;
        if let Some(i) = self.cols.iter().position(same) {
            return Some(i);
        }
        if self.cols.len() == MAX_COLS {
            return None;
        }
        self.cols.push(ACol {
            acc: a.acc.clone(),
            name: a.name.clone(),
            unit: a.unit.clone(),
            num: a.place.num,
            used: 0,
            path: String::new(),
            primary: false,
        });
        Some(self.cols.len() - 1)
    }

    /// Gives each column its name: the short one to the array of its kind that most entities have.
    fn names(&mut self) {
        let mut taken: Vec<String> = Vec::new();
        let mut order: Vec<usize> = (0..self.cols.len()).collect();
        order.sortc_by_key(|&i| std::cmp::Reverse(self.cols[i].used));
        for (k, &i) in order.iter().enumerate() {
            let c = &self.cols[i];
            let short = NAMES.iter().find(|n| n.1 == c.acc).map(|n| n.0);
            let short = short.map_or_else(|| clean(&c.name), String::from);
            let first = !order[..k].iter().any(|&j| {
                let d = &self.cols[j];
                d.acc == c.acc && (d.name == c.name || c.acc != NAMED)
            });
            let mut path = match first {
                true => short,
                false => format!("{short}_{}", clean(&c.unit)),
            };
            while taken.contains(&path) || path == format!("{}_index", self.entity) {
                path.push('_');
            }
            taken.push(path.clone());
            let c = &mut self.cols[i];
            (c.path, c.primary) = (path, first);
        }
    }

    /// The array index of the member.
    fn index(&self) -> String {
        let mut o = Out::default();
        o.raw("{\"prefix\":\"point\",\"entries\":[");
        let index = format!("{}_index", self.entity);
        let mut one =
            |path: &str, num: &str, c: [&str; 3], format: &str, first: bool, rank: &str| {
                o.raw("{\"context\":").str(self.entity);
                o.raw(",\"path\":").str(&format!("point.{path}"));
                o.raw(",\"data_type\":").str(num);
                o.raw(",\"array_type\":").str(c[0]);
                o.raw(",\"array_name\":").str(c[1]).raw(",\"unit\":");
                opt(&mut o, c[2]);
                o.raw(",\"buffer_format\":").str(format);
                o.raw(",\"transform\":null,\"data_processing_id\":null,\"buffer_priority\":");
                o.str(if first { "primary" } else { "secondary" });
                o.raw(",\"sorting_rank\":").raw(rank).raw("},");
            };
        let head = ["MS:1003870", "index array", ""];
        one(&index, num_term(Num::I64), head, "index", true, "0");
        for c in &self.cols {
            let rank = if c.acc == self.axis { "1" } else { "null" };
            let terms = [c.acc.as_str(), &c.name, &c.unit];
            one(&c.path, num_term(c.num), terms, "point", c.primary, rank);
        }
        o.0.pop();
        o.raw("]}");
        o.0
    }

    /// Writes the member from the arrays in the file; `step` hears of the points written so far.
    pub fn write(
        &mut self,
        src: &mut dyn ReadAt,
        dec: &mut Decoder,
        out: &mut dyn Write,
        step: &mut dyn FnMut(u64),
    ) -> Result<()> {
        self.names();
        let failed = |e: std::io::Error| Error::io("err.file.mzpeakWrite", e);
        let axis = self.cols.iter().position(|c| c.acc == self.axis);
        let index = Node::coded(&format!("{}_index", self.entity), Kind::U64, Coding::Delta);
        let cols = self.cols.iter().map(|c| {
            let coding = match c.num {
                Num::F32 | Num::F64 => Coding::Split,
                _ => Coding::Plain,
            };
            Node::coded(&c.path, kind(c.num), coding)
        });
        let nodes = std::iter::once(index).chain(cols).collect();
        let mut t = TableWriter::new(vec![Node::group("point", nodes)]);
        let mut done = 0;
        for e in &self.entities {
            let mut arrays: Vec<Option<Vec<u8>>> = vec![None; self.cols.len()];
            let id = format!("{} {}", self.entity, e.index);
            for (c, p) in &self.places[e.arrays.clone()] {
                arrays[*c] = Some(dec.read(src, p, self.cols[*c].num, e.n, &id)?);
            }
            if let Some(a) = axis {
                self.sort(a, &mut arrays);
            }
            let views: Vec<Option<&[u8]>> = arrays.iter().map(Option::as_deref).collect();
            t.points(out, e.index, e.n, &views).map_err(failed)?;
            done += e.n as u64;
            step(done);
        }
        let (key, points) = (
            format!("{}_array_index", self.entity),
            self.points.to_string(),
        );
        let (json, count) = (self.index(), self.entities.len().to_string());
        let kv = [
            (key.as_str(), json.as_str()),
            (&format!("{}_count", self.entity), &count),
            (&format!("{}_data_point_count", self.entity), &points),
        ];
        t.finish(out, &kv).map_err(failed)
    }

    /// Puts the points in the order of the axis, which the format requires: the frames of an ion mobility run are not.
    fn sort(&self, axis: usize, arrays: &mut [Option<Vec<u8>>]) {
        let num = self.cols[axis].num;
        let values: Vec<f64> = match &arrays[axis] {
            Some(b) => b.chunks_exact(num.width()).map(|c| num.value(c)).collect(),
            None => return,
        };
        if values.is_sorted() {
            return;
        }
        let mut order: Vec<usize> = (0..values.len()).collect();
        order.sortc_by(|a, b| values[*a].total_cmp(&values[*b]));
        for (c, a) in self.cols.iter().zip(arrays) {
            let (w, Some(b)) = (c.num.width(), a) else {
                continue;
            };
            *b = order
                .iter()
                .flat_map(|i| &b[i * w..(i + 1) * w])
                .copied()
                .collect();
        }
    }
}

/// A name that a column can have.
fn clean(s: &str) -> String {
    let mut o = String::new();
    for c in s.chars() {
        match c {
            c if c.is_ascii_alphanumeric() => o.push(c.to_ascii_lowercase()),
            _ if !o.is_empty() && !o.ends_with('_') => o.push('_'),
            _ => {}
        }
    }
    match o.trim_end_matches('_') {
        "" => "array".into(),
        o => o.into(),
    }
}
