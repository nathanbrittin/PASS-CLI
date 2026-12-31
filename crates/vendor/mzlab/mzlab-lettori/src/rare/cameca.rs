//! `.im` of the CAMECA NanoSIMS: a header with the list of the masses, then the images, one for each mass of each plane. A spectrum is a plane: the ions of each mass over the whole image.

use super::plain::{Channel, File, Part, Peaks, PlainReader, Points};
use super::{broken, latin1};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const FORMAT: &str = "CAMECA";
const EXTENSIONS: [&str; 1] = [".im"];
/// Release, kind of analysis, size of the header.
const START: usize = 12;
const HEADER_MAX: u32 = 1 << 24;
/// The part of the header with the size of the images is its end.
const IMAGE: usize = 84;
/// The number of masses; after it a word for each place of the table, then the table.
const MASSES: usize = 408;
const MASS: usize = 192;
/// Since this release the table has 60 places, before it had 10.
const LONG_TABLE: u32 = 4108;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "cameca",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

/// The numbers of the file: the old computers of these instruments wrote the high byte first.
#[derive(Clone, Copy)]
struct Order(bool);

impl Order {
    fn of(start: &[u8]) -> Option<Order> {
        [Order(false), Order(true)].into_iter().find(|o| {
            let word = |at| o.u32(start, at);
            word(4) < 100 && (400..HEADER_MAX).contains(&word(8)) && word(0) > 0
        })
    }

    /// 0 past the end.
    fn u32(self, b: &[u8], at: usize) -> u32 {
        let w = b.get(at..at + 4).and_then(|w| w.try_into().ok());
        match self.0 {
            true => u32::from_be_bytes(w.unwrap_or_default()),
            false => u32::from_le_bytes(w.unwrap_or_default()),
        }
    }

    fn u16(self, b: &[u8], at: usize) -> u16 {
        let w = b.get(at..at + 2).and_then(|w| w.try_into().ok());
        match self.0 {
            true => u16::from_be_bytes(w.unwrap_or_default()),
            false => u16::from_le_bytes(w.unwrap_or_default()),
        }
    }

    fn f64(self, b: &[u8], at: usize) -> f64 {
        let w = b.get(at..at + 8).and_then(|w| w.try_into().ok());
        match self.0 {
            true => f64::from_be_bytes(w.unwrap_or_default()),
            false => f64::from_le_bytes(w.unwrap_or_default()),
        }
    }
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(EXTENSIONS[0]) else {
        return Fiducia::No;
    };
    match Order::of(&fs.testa(i, START)) {
        Some(_) => Fiducia::Si,
        None => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSIONS[0]).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::CAMECA, m, |file, name| {
        let (part, points) = find(file, name, limits)?;
        Ok((vec![part], Box::new(points) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

/// `DD.MM.YY` and `hh:mm`, on the clock of the laboratory.
fn date(day: &str, hour: &str) -> Option<String> {
    let mut n = day.split('.').map(|p| p.trim().parse::<u32>().ok());
    let (d, m, y) = (n.next()??, n.next()??, n.next()??);
    let (h, min) = hour.split_once(':')?;
    let (h, min): (u32, u32) = (h.trim().parse().ok()?, min.trim().parse().ok()?);
    // two digits: these instruments started in the nineties
    let year = if y < 80 { 2000 + y } else { 1900 + y };
    let valid = (1..=31).contains(&d) && (1..=12).contains(&m) && h < 24 && min < 60 && y < 100;
    valid.then(|| format!("{year}-{m:02}-{d:02}T{h:02}:{min:02}:00"))
}

fn find(file: &mut File, name: &str, limits: &Limits) -> Result<(Part, Planes)> {
    let cut = || broken(FORMAT, "cut before the images");
    let order = file.bytes(0, START)?.and_then(Order::of);
    let order = order.ok_or_else(|| broken(FORMAT, "header"))?;
    let size = file.bytes(0, START)?.map_or(0, |b| order.u32(b, 8)) as usize;
    let b = file.bytes(0, size)?.ok_or_else(cut)?.to_vec();
    let image = size - IMAGE;
    let side = |k: usize| usize::from(order.u16(&b, image + 6 + 2 * k));
    let (width, height, deep, masses, planes) = (side(0), side(1), side(2), side(3), side(4));
    let pixels = width * height;
    let known = order.u32(&b, image) as usize == IMAGE && matches!(deep, 1 | 2 | 4);
    if !known || pixels * masses * planes == 0 {
        return Err(broken(FORMAT, "size of the images"));
    }
    let places = if order.u32(&b, 0) >= LONG_TABLE {
        60
    } else {
        10
    };
    let table = MASSES + 4 + 4 * places;
    if order.u32(&b, MASSES) as usize != masses || table + MASS * masses > image {
        return Err(broken(FORMAT, "list of the masses"));
    }
    let each = (pixels * deep) as u64;
    limits.fits(each)?;
    // a plane that is not whole is left out
    let whole = (file.len - size as u64) / (each * masses as u64);
    let mut p = Part::new(name.to_string(), planes.min(whole as usize), limits)?;
    p.declared = planes;
    let mut fields = vec![
        Field::new("cameca", "stage position x", order.u32(&b, 20) as i32).unit("um"),
        Field::new("cameca", "stage position y", order.u32(&b, 24) as i32).unit("um"),
        Field::new("cameca", "analysis", latin1(&b[28..60])),
        Field::new("cameca", "user", latin1(&b[60..76])).id(),
        Field::new("cameca", "image, pixels", format!("{width} x {height}")),
        Field::new("cameca", "raster", order.u32(&b, image + 16)).unit("nm"),
    ];
    for m in 0..masses {
        let e = &b[table + MASS * m..][..MASS];
        let mz = order.f64(e, 8);
        let species = latin1(&e[65..129]);
        let name = format!("mass {}", m + 1);
        fields.push(Field::new("cameca", &name, &species));
        let seconds = order.f64(e, 32);
        fields.push(Field::new("cameca", &format!("{name}, counting time"), seconds).unit("s"));
        p.channels.push(Channel {
            mz: (mz > 0.0 && mz.is_finite()).then_some(mz),
        });
    }
    if p.channels.iter().all(|c| c.mz.is_none()) {
        return Err(broken(FORMAT, "no masses"));
    }
    p.about.maker = FORMAT;
    p.about.model = "NanoSIMS".into();
    p.about.sample = latin1(&b[image + 20..]);
    p.about.acquired = date(&latin1(&b[92..108]), &latin1(&b[108..124]));
    p.about.fields = fields;
    p.about.components = vec![
        ("source", "MS:1000402", "secondary ionization"),
        ("analyzer", "MS:1000080", "magnetic sector"),
    ];
    let planes = Planes {
        order,
        start: size as u64,
        each,
        deep,
        masses,
    };
    Ok((p, planes))
}

struct Planes {
    order: Order,
    start: u64,
    /// Bytes of an image.
    each: u64,
    /// Bytes of a pixel.
    deep: usize,
    masses: usize,
}

impl Points for Planes {
    fn points(&mut self, file: &mut File, _c: usize, k: usize) -> Result<Peaks> {
        let mut y = Vec::with_capacity(self.masses);
        for m in 0..self.masses {
            let at = self.start + (k * self.masses + m) as u64 * self.each;
            let b = file.bytes(at, self.each as usize)?;
            let b = b.ok_or_else(|| broken(FORMAT, "a plane that is not whole"))?;
            let sum: u64 = match self.deep {
                1 => b.iter().map(|&v| u64::from(v)).sum(),
                2 => (b.chunks_exact(2).map(|c| u64::from(self.order.u16(c, 0)))).sum(),
                _ => (b.chunks_exact(4).map(|c| u64::from(self.order.u32(c, 0)))).sum(),
            };
            y.push(sum as f64);
        }
        Ok((Vec::new(), y))
    }
}
