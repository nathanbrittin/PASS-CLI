//! Which files are ANDI ones and how one is opened: netCDF as it is, netCDF-4 through its netCDF view (`netcdf/hdf.rs`).

use super::AndiReader;
use crate::andi::chromato;
use crate::andi::header::AndiHeader;
use crate::andi::netcdf::{classic, Cdf};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::sha1_hex;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, Sample};

/// The bytes of the start of the file that `riconosci` looks at: the names of the variables are in the header.
const HEAD: usize = 1 << 18;

pub(super) fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(".cdf").or_else(|| fs.find(".nc")) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, HEAD);
    let ha = |n: &[u8]| head.windows(n.len()).any(|w| w == n);
    if head.starts_with(b"\x89HDF") {
        Fiducia::Forse
    } else if !head.starts_with(b"CDF") {
        Fiducia::No
    } else if ha(b"mass_values") {
        Fiducia::Si
    } else if ha(b"ordinate_values") || (ha(b"raw_data") && ha(b"actual_sampling_interval")) {
        Fiducia::Forse
    } else {
        Fiducia::No
    }
}

pub(super) fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs
        .find(".cdf")
        .or_else(|| fs.find(".nc"))
        .ok_or_else(|| fs.not_accepted())?;
    let refused = fs.not_accepted();
    let m = fs.members.get_mut(i).ok_or(refused)?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.cdf")
        .to_string();
    let dim = m.dim;
    let mut sha1 = m.sha1.take().map(Some);
    let mut data: Box<dyn ReadAt> = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
    let mut held = dim;
    let mut magic = [0u8; 8];
    if dim >= 8 {
        data.read_at(0, &mut magic)?;
    }
    if magic == crate::hdf5::MAGIC {
        // netCDF-4: the digest is of the file on disk, the reader sees it as netCDF-3
        sha1 = sha1.or_else(|| Some(sha1_hex(&mut data, dim).ok()));
        (data, held) = classic(data, dim, limits).map_err(|e| {
            match e.key == crate::hdf5::NOT_THIS_FORMAT {
                true => Error::new("err.file.netcdf4"),
                false => e,
            }
        })?;
    }
    let cdf = Cdf::open(&mut data, held, limits)?;
    let testata = AndiHeader::read(&cdf, &mut data, limits)?;
    let mut l = AndiReader {
        data,
        dim,
        name,
        limits: *limits,
        cdf,
        header: testata,
        samples: Vec::new(),
        indice: Vec::new(),
        inizi: Vec::new(),
        counts: Vec::new(),
        windows: Vec::new(),
        known_tic: false,
        bpc: Vec::new(),
        bpc_seen: 0,
        cut: 0,
        cut_trace: false,
        timed: true,
        profilo: false,
        sim: false,
        sha1,
    };
    l.cut_trace = l.cdf.unfinished;
    let scans = if l.cdf.find("mass_values").is_some() {
        l.scans()?
    } else if chromato::values(&l.cdf).is_some() {
        l.cut_trace |= chromato::check(&l.cdf, &mut l.data, &l.limits)?;
        0
    } else {
        return Err(Error::new("err.file.notAccepted").with("name", l.name));
    };
    let stem = l
        .name
        .rsplit_once('.')
        .map_or(l.name.as_str(), |(s, _)| s)
        .to_string();
    l.samples = vec![Sample {
        id: 1,
        name: l.header.title.clone().unwrap_or(stem),
        scansioni: scans,
        size: None,
    }];
    Ok(Box::new(l))
}
