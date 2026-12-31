use crate::bytes::{read_f32_le, read_f64_le, read_u32_le};
use crate::error::{Error, Result};
use crate::reader::BinaryReader;
use std::cell::RefCell;
use std::io::{Read, Seek, SeekFrom};

thread_local! {
    /// The bytes of the block being decoded: one buffer for every scan, so a scan costs no allocation for it.
    static BLOCCO: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Above this a block does not stay in `BLOCCO` (a profile of an unusually big scan).
const BLOCCO_MAX: usize = 1 << 20;

/// Reads the next `n` bytes with ONE read and gives them to `f` as a slice: the fields are decoded from memory, not one read each (a read of the module is a call across the
/// WASM boundary). The cursor ends where the block ends, as after `n` bytes read field by field.
fn con_blocco<R: Read + Seek, T>(r: &mut BinaryReader<R>, n: usize, f: impl FnOnce(&[u8]) -> T) -> Result<T> {
    BLOCCO.with(|b| {
        let mut b = b.borrow_mut();
        // the read overwrites the bytes: only a longer block is zeroed (by the growth), not every block
        if b.len() < n {
            b.resize(n, 0);
        }
        let letto = r.read_bytes_into(&mut b[..n]);
        let esito = letto.map(|()| f(&b[..n]));
        if b.capacity() > BLOCCO_MAX {
            *b = Vec::new();
        }
        esito
    })
}

/// The next `n` words of a label stream.
fn words<R: Read + Seek>(r: &mut BinaryReader<R>, n: usize) -> Result<Vec<u32>> {
    let len = r.block_len(n as u64, 4)?;
    con_blocco(r, len, |b| {
        let (list, _) = b.as_chunks::<4>();
        list.iter().map(|w| u32::from_le_bytes(*w)).collect()
    })
}

/// The centroid peaks of one window (`f32` or `f64` m/z, then the `f32` abundance, little endian) appended to `mz` and `int`; a trailing partial item is ignored.
/// The words of the peak list must be one count per window plus 2 (f32 m/z) or 3 (f64 m/z) per peak: a second rule for the width that the layout bit gives.
/// A mismatch means a damaged packet; the scan is then reported as damaged instead of read with wrong m/z.
fn check_word_count(header: &PacketHeader, wide_mz: bool, peaks: u64) -> Result<()> {
    let windows = header.windows.max(1);
    let expected = u64::from(windows) + peaks * if wide_mz { 3 } else { 2 };
    if expected == u64::from(header.peak_list_size) {
        return Ok(());
    }
    Err(Error::PeakWordCount {
        declared: header.peak_list_size,
        windows,
        peaks,
        expected,
    })
}

fn decode_peaks_into(b: &[u8], wide_mz: bool, mz: &mut Vec<f64>, int: &mut Vec<f32>) {
    if wide_mz {
        let (items, _) = b.as_chunks::<12>();
        make_room(mz, items.len());
        make_room(int, items.len());
        for &[m0, m1, m2, m3, m4, m5, m6, m7, a0, a1, a2, a3] in items {
            mz.push(f64::from_le_bytes([m0, m1, m2, m3, m4, m5, m6, m7]));
            int.push(f32::from_le_bytes([a0, a1, a2, a3]));
        }
    } else {
        let (items, _) = b.as_chunks::<8>();
        make_room(mz, items.len());
        make_room(int, items.len());
        for &[m0, m1, m2, m3, a0, a1, a2, a3] in items {
            mz.push(f64::from(f32::from_le_bytes([m0, m1, m2, m3])));
            int.push(f32::from_le_bytes([a0, a1, a2, a3]));
        }
    }
}

/// The stable order that puts `mz` ascending, `None` when it already is (the file's order is kept as it is). An Orbitrap Astral run stores a
/// few centroids a few mDa apart in falling order (16 of 82,673 scans of a public DDA run); mzML wants the m/z of a spectrum ascending, so
/// those peaks are put in order, each with its own intensity and label.
fn ascending_order(mz: &dyn Fn(usize) -> f64, n: usize) -> Option<Vec<usize>> {
    if (1..n).all(|i| !(mz(i) < mz(i - 1))) {
        return None;
    }
    Some(sorted_order(&(0..n).map(mz).collect::<Vec<f64>>()))
}

/// The stable order of `mz`; apart from `ascending_order`, so that the sort is compiled once for every kind of peak list (size of the `.wasm`).
fn sorted_order(mz: &[f64]) -> Vec<usize> {
    let mut p: Vec<usize> = (0..mz.len()).collect();
    p.sort_by(|&a, &b| mz[a].total_cmp(&mz[b]));
    p
}

/// `v` rearranged as `p` says (`v[i]` becomes the old `v[p[i]]`).
fn permute<T: Clone>(v: &mut [T], p: &[usize]) {
    let old = v.to_vec();
    for (x, &i) in v.iter_mut().zip(p) {
        *x = old[i].clone();
    }
}

/// The peaks of a packet (and their resolutions, charges and flags, when there is one per peak) in ascending m/z: see `ascending_order`.
fn peaks_ascending(peaks: &mut [Peak], labels: [&mut [f32]; 3]) {
    if let Some(p) = ascending_order(&|i| peaks[i].mz, peaks.len()) {
        permute(peaks, &p);
        for v in labels {
            if v.len() == p.len() {
                permute(v, &p);
            }
        }
    }
}

/// Room for `n` more items in `v`; an empty vector gets exactly `n` (the common case of one array per scan), which is cheaper than the amortized growth of `reserve`.
pub(crate) fn make_room<T>(v: &mut Vec<T>, n: usize) {
    if v.capacity() == 0 {
        *v = Vec::with_capacity(n);
    } else {
        v.reserve(n);
    }
}

/// The `(f32 m/z, f32 abundance)` pairs of `b` as peaks; a trailing partial pair is ignored.
fn peaks_f32_pairs(b: &[u8]) -> Vec<Peak> {
    let (items, _) = b.as_chunks::<8>();
    items
        .iter()
        .map(|&[m0, m1, m2, m3, a0, a1, a2, a3]| Peak {
            mz: f64::from(f32::from_le_bytes([m0, m1, m2, m3])),
            abundance: f32::from_le_bytes([a0, a1, a2, a3]),
        })
        .collect()
}

/// The `(u32 channel, f32 m/z, f32 abundance)` triplets of `b` as peaks; a trailing partial triplet is ignored.
fn peaks_f32_triplets(b: &[u8]) -> Vec<Peak> {
    let (items, _) = b.as_chunks::<12>();
    items
        .iter()
        .map(|&[_, _, _, _, m0, m1, m2, m3, a0, a1, a2, a3]| Peak {
            mz: f64::from(f32::from_le_bytes([m0, m1, m2, m3])),
            abundance: f32::from_le_bytes([a0, a1, a2, a3]),
        })
        .collect()
}

/// A single centroid peak (m/z + abundance).
#[derive(Debug, Clone)]
pub struct Peak {
    pub mz: f64,
    pub abundance: f32,
}

/// A node in the per-scan noise-vs-m/z function carried by FT scans.
///
/// Thermo stores noise and baseline as a piecewise-linear function of m/z
/// (a few dozen nodes), not per peak. Per-peak noise/baseline are recovered
/// by interpolating this function at each peak's m/z (see
/// [`ScanDataPacket::noise_at`]).
#[derive(Debug, Clone, Copy)]
pub struct NoiseNode {
    pub mz: f32,
    pub noise: f32,
    pub baseline: f32,
}

/// Bits of [`ScanDataPacket::flags`], named as in the vendor's own reader. Exception: documented as a peak of the reference compound left out of the calibration; in the files checked nearly always a side lobe of a strong peak, a harmonic or an electronic line.
pub const FLAG_EXCEPTION: u8 = 0x10;
/// A lock mass or a reference peak.
pub const FLAG_REFERENCE: u8 = 0x20;
/// Close peaks the centroider combined.
pub const FLAG_MERGED: u8 = 0x40;
/// A peak the centroider split in pieces.
pub const FLAG_FRAGMENTED: u8 = 0x80;
/// The four of them where a word of the descriptor stream holds them.
const FLAGS: u32 = 0xF0_0000;

/// Charges, flags, resolutions and noise nodes of a packet.
type Labels = (Vec<f32>, Vec<f32>, Vec<f32>, Vec<NoiseNode>);

/// A contiguous chunk of profile signal data.
#[derive(Debug)]
pub struct ProfileChunk {
    pub first_bin: u32,
    pub signal: Vec<f32>,
    pub fudge: Option<f32>,
}

/// Profile spectrum data.
#[derive(Debug)]
pub struct Profile {
    pub first_value: f64,
    pub step: f64,
    pub peak_count: u32,
    pub nbins: u32,
    pub chunks: Vec<ProfileChunk>,
}

/// The header of a scan data packet (40 bytes).
#[derive(Debug)]
pub struct PacketHeader {
    /// Number of m/z windows of the scan (several in a multi-range SIM scan); each window after the first adds a low/high pair to the header and a count to the peak list.
    pub windows: u32,
    pub profile_size: u32,
    pub peak_list_size: u32,
    pub layout: u32,
    pub descriptor_list_size: u32,
    pub unknown_stream_size: u32,
    pub triplet_stream_size: u32,
    pub low_mz: f32,
    pub high_mz: f32,
}

/// A complete scan data packet.
#[derive(Debug)]
pub struct ScanDataPacket {
    pub header: PacketHeader,
    pub profile: Option<Profile>,
    pub peaks: Vec<Peak>,
    /// The charge the instrument assigned to each peak (0: none), aligned 1:1 with `peaks`. Empty when the packet has no descriptor stream or one that does
    /// not list the peaks in order.
    pub charges: Vec<f32>,
    /// What the instrument says of each peak beside its charge (the `FLAG_*` bits, 0: nothing), aligned 1:1 with `peaks`. Empty when no peak has a flag.
    pub flags: Vec<f32>,
    /// Per-peak resolution, aligned 1:1 with `peaks`. Empty when the scan
    /// carries no FT label data (e.g. ion-trap scans) or its layout did not
    /// match the expected encoding.
    pub resolutions: Vec<f32>,
    /// Nodes of the scan's noise-vs-m/z function. Empty when absent. Use
    /// [`Self::noise_at`] to evaluate per-peak noise/baseline.
    pub noise_nodes: Vec<NoiseNode>,
}

impl ScanDataPacket {
    pub(crate) fn read<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Self> {
        let header = PacketHeader::read(r)?;

        // Profile data
        let profile = if header.profile_size > 0 {
            Some(Profile::read(r, header.layout)?)
        } else {
            None
        };

        let mut peaks = Self::read_peaks(r, &header)?;
        let (mut charges, mut flags, mut resolutions, noise_nodes) = Self::read_labels(r, &header, peaks.len())?;
        peaks_ascending(&mut peaks, [&mut resolutions, &mut charges, &mut flags]);

        Ok(Self {
            header,
            profile,
            peaks,
            charges,
            flags,
            resolutions,
            noise_nodes,
        })
    }

    /// The profile of the packet appended to `mz` and `int` as [`Profile::to_mz_intensity_into`] gives it from [`Self::read`] (`Ok(false)`: the packet has no profile,
    /// nothing appended); the centroid list and the labels are still read, so a packet that [`Self::read`] refuses this refuses too.
    pub(crate) fn read_profile_into<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        coefficients: &[f64],
        mz: &mut Vec<f64>,
        int: &mut Vec<f32>,
    ) -> Result<bool> {
        let header = PacketHeader::read(r)?;
        if header.profile_size == 0 {
            return Ok(false);
        }
        Profile::read_into(r, header.layout, coefficients, mz, int)?;
        let peaks = Self::read_peaks(r, &header)?;
        Self::read_labels(r, &header, peaks.len())?;
        Ok(true)
    }

    /// Read peaks and FT label data while skipping the (potentially large)
    /// profile signal. This is the fast path when only centroids and their
    /// labels (resolution / noise / baseline) are needed.
    pub(crate) fn read_skip_profile<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Self> {
        let header = PacketHeader::read(r)?;

        if header.profile_size > 0 {
            r.skip((header.profile_size as usize) * 4)?;
        }

        let mut peaks = Self::read_peaks(r, &header)?;
        let (mut charges, mut flags, mut resolutions, noise_nodes) = Self::read_labels(r, &header, peaks.len())?;
        peaks_ascending(&mut peaks, [&mut resolutions, &mut charges, &mut flags]);

        Ok(Self {
            header,
            profile: None,
            peaks,
            charges,
            flags,
            resolutions,
            noise_nodes,
        })
    }

    /// Read only the centroided peak list, skipping the profile data and the
    /// trailing label streams. This is 2-10× faster than [`Self::read`] for
    /// high-resolution Orbitrap scans where profile_size can be tens of
    /// thousands of 4-byte words.
    pub(crate) fn read_peaks_only<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Vec<Peak>> {
        let header = PacketHeader::read(r)?;

        // Skip profile data instead of decoding it.
        if header.profile_size > 0 {
            r.skip((header.profile_size as usize) * 4)?;
        }

        let mut peaks = Self::read_peaks(r, &header)?;
        peaks_ascending(&mut peaks, [&mut [], &mut [], &mut []]);
        Ok(peaks)
    }

    /// Decode the centroid peak list. Assumes the cursor sits at the start of
    /// the peak list (i.e. profile data has already been read or skipped).
    fn read_peaks<R: Read + Seek>(r: &mut BinaryReader<R>, header: &PacketHeader) -> Result<Vec<Peak>> {
        let wide_mz = header.wide_mz();
        if header.peak_list_size == 0 {
            return Ok(Vec::new());
        }
        let item_size: usize = if wide_mz { 12 } else { 8 };
        // one count and one run of peaks per window
        let mut peaks = Vec::new();
        for _ in 0..header.windows.max(1) {
            let count = r.read_u32()?;
            let n = r.block_len(count as u64, item_size as u64)?;
            peaks.extend(Self::read_window_peaks(r, n, item_size, wide_mz)?);
        }
        check_word_count(header, wide_mz, peaks.len() as u64)?;
        Ok(peaks)
    }

    /// The `n` bytes of one window's peaks in one read, decoded from the slice.
    fn read_window_peaks<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        n: usize,
        item_size: usize,
        wide_mz: bool,
    ) -> Result<Vec<Peak>> {
        con_blocco(r, n, |b| {
            b.chunks_exact(item_size)
                .map(|c| {
                    if wide_mz {
                        Ok(Peak {
                            mz: read_f64_le(c, 0)?,
                            abundance: read_f32_le(c, 8)?,
                        })
                    } else {
                        Ok(Peak {
                            mz: read_f32_le(c, 0)? as f64,
                            abundance: read_f32_le(c, 4)?,
                        })
                    }
                })
                .collect::<Result<Vec<Peak>>>()
        })?
    }

    /// [`Self::read_peaks_only`] with the peaks appended to `mz` and `int` (one vector each) instead of returned as `Peak`s.
    pub(crate) fn read_peaks_only_into<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        mz: &mut Vec<f64>,
        int: &mut Vec<f32>,
    ) -> Result<()> {
        let header = PacketHeader::read(r)?;
        if header.profile_size > 0 {
            r.skip((header.profile_size as usize) * 4)?;
        }
        let wide_mz = header.wide_mz();
        if header.peak_list_size == 0 {
            return Ok(());
        }
        let item_size: usize = if wide_mz { 12 } else { 8 };
        let start = mz.len();
        for _ in 0..header.windows.max(1) {
            let count = r.read_u32()?;
            let n = r.block_len(count as u64, item_size as u64)?;
            con_blocco(r, n, |b| decode_peaks_into(b, wide_mz, mz, int))?;
        }
        check_word_count(&header, wide_mz, (mz.len() - start) as u64)?;
        // only the peaks of this packet: the vectors may already hold others
        let (m, i) = (&mut mz[start..], &mut int[start..]);
        if let Some(p) = ascending_order(&|k| m[k], m.len()) {
            permute(m, &p);
            permute(i, &p);
        }
        Ok(())
    }

    /// Decode the per-peak label streams that follow the centroid peak list:
    /// descriptor (peak index and charge), unknown (per-peak resolution), and
    /// triplet (noise-vs-m/z function). Assumes the cursor sits immediately
    /// after the peak list.
    fn read_labels<R: Read + Seek>(r: &mut BinaryReader<R>, header: &PacketHeader, n_peaks: usize) -> Result<Labels> {
        // Descriptor stream: one u32 per peak, its position in the low 20 bits, flags above them and its charge in the top byte. Another count or order is
        // not that layout and gives no charge.
        //
        // Cast to usize *before* multiplying: `descriptor_list_size` is an
        // untrusted u32 read straight from the file, and multiplying by 4 in
        // u32 arithmetic first can overflow (and panic, in a debug/fuzz
        // build) for values above ~1.07 billion. Widening first is safe
        // because `usize` is 64-bit on every platform this crate targets.
        let (mut charges, mut flags) = (Vec::new(), Vec::new());
        if n_peaks > 0 && header.descriptor_list_size as usize == n_peaks {
            let list = words(r, n_peaks)?;
            if (0..).zip(&list).all(|(i, w)| w & 0xF_FFFF == i) {
                charges = list.iter().map(|w| (w >> 24) as f32).collect();
                if list.iter().any(|w| w & FLAGS != 0) {
                    flags = list.iter().map(|w| ((w & FLAGS) >> 16) as f32).collect();
                }
            }
        } else if header.descriptor_list_size > 0 {
            r.skip(header.descriptor_list_size as usize * 4)?;
        }

        // Unknown stream: for FT scans this is `[count_word, resolution...]`
        // with one f32 resolution per centroid peak. Decode it only when the
        // size matches that layout; otherwise skip it so other encodings are
        // left untouched.
        let resolutions = if n_peaks > 0 && header.unknown_stream_size as usize == n_peaks + 1 {
            // the count word and the n resolutions in one read
            let list = words(r, n_peaks + 1)?;
            list[1..].iter().map(|w| f32::from_bits(*w)).collect()
        } else {
            // Same overflow hazard as the descriptor stream above: widen
            // before multiplying.
            if header.unknown_stream_size > 0 {
                r.skip(header.unknown_stream_size as usize * 4)?;
            }
            Vec::new()
        };

        // Triplet stream: the noise-vs-m/z function as (m/z, noise, baseline)
        // f32 nodes. Per-peak noise/baseline come from interpolating this at
        // the peak m/z (see `noise_at`).
        let node_count = header.triplet_stream_size / 3;
        let n = r.block_len(node_count as u64, 12)?;
        let noise_nodes = con_blocco(r, n, |b| {
            b.chunks_exact(12)
                .map(|c| {
                    Ok(NoiseNode {
                        mz: read_f32_le(c, 0)?,
                        noise: read_f32_le(c, 4)?,
                        baseline: read_f32_le(c, 8)?,
                    })
                })
                .collect::<Result<Vec<NoiseNode>>>()
        })??;
        // Skip any trailing words if the stream size is not a multiple of 3.
        // The remainder here is always < 3 (by construction of `node_count`
        // as a floor division), so widening before multiplying isn't
        // strictly required for overflow safety, but it matches the pattern
        // used everywhere else in this function for consistency.
        let consumed = node_count * 3;
        if header.triplet_stream_size > consumed {
            r.skip((header.triplet_stream_size - consumed) as usize * 4)?;
        }

        Ok((charges, flags, resolutions, noise_nodes))
    }

    /// Linearly interpolate `(noise, baseline)` at `mz` from the scan's
    /// noise-vs-m/z function. Returns `None` when the scan carries no noise
    /// nodes. Queries outside the node range clamp to the nearest endpoint.
    pub fn noise_at(&self, mz: f64) -> Option<(f32, f32)> {
        let nodes = &self.noise_nodes;
        if nodes.is_empty() {
            return None;
        }
        let x = mz as f32;
        if x <= nodes[0].mz {
            return Some((nodes[0].noise, nodes[0].baseline));
        }
        for w in nodes.windows(2) {
            let (lo, hi) = (&w[0], &w[1]);
            if x <= hi.mz {
                let span = hi.mz - lo.mz;
                let f = if span > 0.0 { (x - lo.mz) / span } else { 0.0 };
                let noise = lo.noise + f * (hi.noise - lo.noise);
                let baseline = lo.baseline + f * (hi.baseline - lo.baseline);
                return Some((noise, baseline));
            }
        }
        let last = nodes[nodes.len() - 1];
        Some((last.noise, last.baseline))
    }
}

impl PacketHeader {
    /// Whether the m/z of the peaks are `f64`: layout bit 16. The first LTQs (a run of 2004, version 57) set every bit of the word and write `f32`.
    fn wide_mz(&self) -> bool {
        self.layout & 0x10000 != 0 && self.layout != 0x3ffff
    }

    fn read<R: Read + Seek>(r: &mut BinaryReader<R>) -> Result<Self> {
        // 40 bytes: windows, profile_size, peak_list_size, layout, descriptor_list_size, unknown_stream_size, triplet_stream_size, _unk2 (u32), low_mz, high_mz (f32)
        let header = con_blocco(r, 40, |b| {
            Ok::<_, Error>(Self {
                windows: read_u32_le(b, 0)?,
                profile_size: read_u32_le(b, 4)?,
                peak_list_size: read_u32_le(b, 8)?,
                layout: read_u32_le(b, 12)?,
                descriptor_list_size: read_u32_le(b, 16)?,
                unknown_stream_size: read_u32_le(b, 20)?,
                triplet_stream_size: read_u32_le(b, 24)?,
                low_mz: read_f32_le(b, 32)?,
                high_mz: read_f32_le(b, 36)?,
            })
        })??;
        // the low/high pairs of the other windows
        if header.windows > 1 {
            let extra = r.block_len(header.windows as u64 - 1, 8)?;
            r.skip(extra)?;
        }
        Ok(header)
    }
}

impl Profile {
    fn read<R: Read + Seek>(r: &mut BinaryReader<R>, layout: u32) -> Result<Self> {
        let (first_value, step, peak_count, nbins) = con_blocco(r, 24, |b| {
            Ok::<_, Error>((
                read_f64_le(b, 0)?,
                read_f64_le(b, 8)?,
                read_u32_le(b, 16)?,
                read_u32_le(b, 20)?,
            ))
        })??;

        let has_fudge = layout & 0xFF != 0;
        // Minimum on-disk size of one chunk: first_bin(4) + chunk_nbins(4).
        r.check_count(peak_count as u64, 8)?;
        let mut chunks = Vec::with_capacity(peak_count as usize);
        for _ in 0..peak_count {
            let (first_bin, chunk_nbins, fudge) = con_blocco(r, if has_fudge { 12 } else { 8 }, |b| {
                Ok::<_, Error>((
                    read_u32_le(b, 0)?,
                    read_u32_le(b, 4)?,
                    if has_fudge { Some(read_f32_le(b, 8)?) } else { None },
                ))
            })??;
            let n = r.block_len(chunk_nbins as u64, 4)?;
            let signal = con_blocco(r, n, |b| {
                b.chunks_exact(4)
                    .map(|c| read_f32_le(c, 0))
                    .collect::<Result<Vec<f32>>>()
            })??;
            chunks.push(ProfileChunk {
                first_bin,
                signal,
                fudge,
            });
        }

        Ok(Self {
            first_value,
            step,
            peak_count,
            nbins,
            chunks,
        })
    }
}

/// `freq_to_mz` with the count of the coefficients resolved once per scan, not once per point: the same arithmetic in the same order.
#[derive(Clone, Copy)]
enum Conversione {
    Nessuna,
    Ft(f64, f64, f64),
    Orbitrap(f64, f64, f64),
}

impl Conversione {
    /// `None`: a count of coefficients no known conversion uses (its points would stay in frequency units).
    fn di(c: &[f64]) -> Option<Self> {
        match c.len() {
            0 => Some(Conversione::Nessuna),
            4 => Some(Conversione::Ft(c[1], c[2], c[3])),
            5 | 7 => Some(Conversione::Orbitrap(c[2], c[3], c[4])),
            _ => None,
        }
    }
}

/// Whether a profile with these calibration coefficients converts to m/z: none (already m/z), 4 (FT-ICR), 5 or 7 (Orbitrap).
pub fn calibration_known(coefficients: &[f64]) -> bool {
    Conversione::di(coefficients).is_some()
}

/// The points of one chunk (the `f32` signal in `b`, bins from `first_bin`) appended to `mz` and `int`, keeping m/z > 0, as [`Profile::to_mz_intensity_into`]:
/// every m/z is computed first (a loop the compiler can vectorise) and the rare points at or below zero are dropped after.
#[inline(always)]
fn punti_del_blocco(
    b: &[u8],
    first_bin: u32,
    fudge: f64,
    (first_value, step, origin): (f64, f64, f64),
    conv: Conversione,
    mz: &mut Vec<f64>,
    int: &mut Vec<f32>,
) {
    let start = mz.len();
    let base = first_bin as f64;
    let freq = |i: usize| first_value + (base + i as f64 + origin) * step;
    let n = b.len() / 4;
    // one loop per conversion: the match is out of the loop over the points
    match conv {
        Conversione::Nessuna => mz.extend((0..n).map(|i| {
            let f = freq(i);
            (if f == 0.0 { 0.0 } else { f }) + fudge
        })),
        Conversione::Ft(a, bb, c) => mz.extend((0..n).map(|i| {
            let f = freq(i);
            (if f == 0.0 { 0.0 } else { a + bb / f + c / (f * f) }) + fudge
        })),
        Conversione::Orbitrap(a, bb, c) => mz.extend((0..n).map(|i| {
            let f = freq(i);
            let f2 = f * f;
            (if f == 0.0 { 0.0 } else { a + bb / f2 + c / (f2 * f2) }) + fudge
        })),
    }
    let ints = b.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]));
    let tutti = mz[start..].iter().all(|m| *m > 0.0);
    if tutti {
        int.extend(ints);
        return;
    }
    // a point at or below zero (or NaN) is not kept: the chunk is compacted in place
    let mut w = start;
    for (i, v) in ints.enumerate() {
        let m = mz[start + i];
        if m > 0.0 {
            mz[w] = m;
            int.push(v);
            w += 1;
        }
    }
    mz.truncate(w);
}

impl Profile {
    /// [`Self::read`] and [`Self::to_mz_intensity_into`] in one pass: each chunk is decoded from the block it was read into and appended to `mz` and `int`,
    /// without a `Vec` per chunk; the reads and their checks are those of [`Self::read`], so a profile that one refuses this one refuses too.
    fn read_into<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        layout: u32,
        coefficients: &[f64],
        mz: &mut Vec<f64>,
        int: &mut Vec<f32>,
    ) -> Result<()> {
        let (first_value, step, peak_count, _nbins) = con_blocco(r, 24, |b| {
            Ok::<_, Error>((
                read_f64_le(b, 0)?,
                read_f64_le(b, 8)?,
                read_u32_le(b, 16)?,
                read_u32_le(b, 20)?,
            ))
        })??;
        let has_fudge = layout & 0xFF != 0;
        r.check_count(peak_count as u64, 8)?;
        // A profile already in the m/z domain (ion trap) starts one step after its first value, as the vendor library gives it.
        let origin = if coefficients.is_empty() { 1.0 } else { 0.0 };
        let conv = Conversione::di(coefficients).ok_or(Error::UnsupportedOperation(
            "profile calibration with a count of coefficients no known conversion uses",
        ))?;
        for _ in 0..peak_count {
            let (first_bin, chunk_nbins, fudge) = con_blocco(r, if has_fudge { 12 } else { 8 }, |b| {
                Ok::<_, Error>((
                    read_u32_le(b, 0)?,
                    read_u32_le(b, 4)?,
                    if has_fudge { Some(read_f32_le(b, 8)?) } else { None },
                ))
            })??;
            let n = r.block_len(chunk_nbins as u64, 4)?;
            let fudge = fudge.unwrap_or(0.0) as f64;
            con_blocco(r, n, |b| {
                punti_del_blocco(b, first_bin, fudge, (first_value, step, origin), conv, mz, int)
            })?;
        }
        Ok(())
    }
}

impl Profile {
    /// Convert profile bins to (mz, intensity) pairs using the conversion coefficients.
    pub fn to_mz_intensity(&self, coefficients: &[f64]) -> Vec<(f64, f64)> {
        // Size the allocation from the actually-parsed (and therefore already
        // bounded) chunk signal lengths, not from `self.nbins`: that field is
        // an untrusted file-provided value not otherwise validated against
        // the real signal data, so using it directly here would reopen the
        // same unbounded-allocation issue the read-path checks close off.
        let cap: usize = self.chunks.iter().map(|c| c.signal.len()).sum();
        let mut result = Vec::with_capacity(cap);
        for chunk in &self.chunks {
            for (i, &intensity) in chunk.signal.iter().enumerate() {
                let bin_global = chunk.first_bin as f64 + i as f64;
                // A profile already in the m/z domain (ion trap) starts one step after its first value, as the vendor library gives it.
                let origin = if coefficients.is_empty() { 1.0 } else { 0.0 };
                let freq = self.first_value + (bin_global + origin) * self.step;
                // The per-chunk fudge is an additive m/z correction applied
                // after frequency-to-m/z conversion, not a frequency offset.
                // Applying it in the frequency domain shifts Orbitrap profile
                // bins by ~1e-3 m/z relative to the centroid list (verified
                // against centroids across Q Exactive / Exploris / Eclipse).
                let mz = freq_to_mz(freq, coefficients) + chunk.fudge.unwrap_or(0.0) as f64;
                result.push((mz, intensity as f64));
            }
        }
        result
    }
}

impl Profile {
    /// [`Self::to_mz_intensity`] keeping only the points with m/z > 0, appended to `mz` and `int` as the arrays of a spectrum; the same arithmetic in the same order.
    pub fn to_mz_intensity_into(&self, coefficients: &[f64], mz: &mut Vec<f64>, int: &mut Vec<f32>) {
        let cap: usize = self.chunks.iter().map(|c| c.signal.len()).sum();
        make_room(mz, cap);
        make_room(int, cap);
        // A profile already in the m/z domain (ion trap) starts one step after its first value, as the vendor library gives it.
        let origin = if coefficients.is_empty() { 1.0 } else { 0.0 };
        for chunk in &self.chunks {
            let fudge = chunk.fudge.unwrap_or(0.0) as f64;
            for (i, &intensity) in chunk.signal.iter().enumerate() {
                let bin_global = chunk.first_bin as f64 + i as f64;
                let freq = self.first_value + (bin_global + origin) * self.step;
                let m = freq_to_mz(freq, coefficients) + fudge;
                if m > 0.0 {
                    mz.push(m);
                    // the f32 of the file as it is: through an f64 a signalling NaN comes back quieted or not by build profile
                    int.push(intensity);
                }
            }
        }
    }
}

/// Convert frequency to m/z using the conversion coefficients from the scan event.
///
/// The coefficient array includes metadata prefix values:
/// - nparam=4 (LTQ-FT/ICR): [unknown, A, B, C] → Mz = A + B/f + C/f²
/// - nparam=5 (Orbitrap v66): [unk0, unk1, A, B, C] → Mz = A + B/f² + C/f⁴
/// - nparam=7 (Orbitrap): [unknown, I, A, B, C, D, E] → Mz = A + B/f² + C/f⁴
pub fn freq_to_mz(freq: f64, coefficients: &[f64]) -> f64 {
    if freq == 0.0 {
        return 0.0;
    }
    match coefficients.len() {
        0 => freq, // No conversion (already m/z domain, e.g. ITMS)
        4 => {
            // LTQ-FT / ICR: Mz = A + B/f + C/f²
            let (a, b, c) = (coefficients[1], coefficients[2], coefficients[3]);
            a + b / freq + c / (freq * freq)
        }
        5 => {
            // Orbitrap v66: Mz = A + B/f² + C/f⁴
            let (a, b, c) = (coefficients[2], coefficients[3], coefficients[4]);
            let f2 = freq * freq;
            a + b / f2 + c / (f2 * f2)
        }
        7 => {
            // Orbitrap: Mz = A + B/f² + C/f⁴
            let (a, b, c) = (coefficients[2], coefficients[3], coefficients[4]);
            let f2 = freq * freq;
            a + b / f2 + c / (f2 * f2)
        }
        _ => freq,
    }
}

/// Read a flat-peak scan (TSQ/SRM format).
///
/// In this format, the scan data stream at `data_addr` contains variable-length records.
/// Each scan index entry's `offset` field holds the **cumulative end byte offset** within
/// the data stream. Peaks are stored as contiguous (f32 mz, f32 intensity) pairs at the
/// end of each record, followed by `peak_count` flag bytes (1 byte per peak).
///
/// The footer that follows the record states `peak_count` (`footer_count`); without one it is `data_size - 1`, one peak per product window. A window 1 m/z
/// wide holds two peaks in some scans and none in others.
pub fn read_flat_peaks<R: Read + Seek>(
    source: &mut R,
    data_addr: u64,
    cum_end: u64,
    data_size: u32,
) -> Result<Vec<Peak>> {
    if data_size <= 1 {
        return Ok(Vec::new());
    }

    let data_size = footer_count(source, data_addr, cum_end)?.map_or(data_size, |n| n + 1);
    if data_size == 1 {
        return Ok(Vec::new());
    }

    // Try peak_count = data_size - 1 first, then data_size - 2 as fallback.
    // Each peak occupies 9 bytes total: 8 bytes (f32 mz + f32 int) + 1 flag byte.
    // The peaks section is at the end of the record.
    for subtract in [1u32, 2] {
        if data_size <= subtract {
            continue;
        }
        let peak_count = (data_size - subtract) as usize;
        let peak_section_bytes = peak_count as u64 * 9;
        if peak_section_bytes > cum_end {
            continue;
        }
        // `data_addr` and `cum_end` are both untrusted u64 values read
        // straight from the file (a RawFileInfo address and a ScanIndexEntry
        // offset respectively); saturate instead of panicking on overflow
        // for a corrupt/crafted combination of the two.
        let peaks_start = data_addr.saturating_add(cum_end).saturating_sub(peak_section_bytes);
        source.seek(SeekFrom::Start(peaks_start))?;
        let mut r = BinaryReader::new(&mut *source);

        let n = r.block_len(peak_count as u64, 8)?;
        let peaks = con_blocco(&mut r, n, peaks_f32_pairs)?;

        // Validate: first peak mz should be a plausible mass value (or zero for empty transitions)
        let looks_valid = if let Some(first) = peaks.first() {
            first.mz == 0.0 || (first.mz > 10.0 && first.mz < 10_000.0)
        } else {
            true
        };

        if looks_valid {
            return Ok(peaks);
        }
    }

    // Neither worked; return empty
    Err(Error::UnexpectedEof {
        offset: data_addr.saturating_add(cum_end),
        needed: 0,
    })
}

/// The peaks of the flat record that ends at `end`, from the footer after it: the start of the record (u32 at byte 20, from `data_addr`) and the bytes of its
/// `(m/z, intensity)` pairs (u32 at byte 48). `None` when the two do not fill the record, 9 bytes a peak.
fn footer_count<R: Read + Seek>(source: &mut R, data_addr: u64, end: u64) -> Result<Option<u32>> {
    source.seek(SeekFrom::Start(data_addr.saturating_add(end)))?;
    let Ok(footer) = BinaryReader::new(source).read_bytes(52) else {
        return Ok(None);
    };
    let (start, bytes) = (read_u32_le(&footer, 20)?, read_u32_le(&footer, 48)?);
    let n = bytes / 8;
    let whole = bytes % 8 == 0 && u64::from(start) + u64::from(n) * 9 == end;
    Ok(whole.then_some(n))
}

/// Read a flat-peak scan in v66 (TSQ Quantiva / TSQ Altis) SRM format.
///
/// In this format, the scan data stream contains fixed-size records.
/// Each scan index entry's `offset` field holds the **start byte offset** within
/// the stream (not cumulative end), and `record_size` is the number of bytes per record.
///
/// Record layout:
/// - bytes 0-3: u32 `n_peaks` (number of active SRM transitions in this window)
/// - bytes 4-31: other header fields (skipped)
/// - bytes 32..32+n_peaks*8: m/z window table, one (lo_mz: f32, hi_mz: f32) pair per peak
/// - bytes 32+n_peaks*8..: peak data, one (channel_idx: u32, mz: f32, intensity: f32) per peak
pub fn read_scan_srm_v66<R: Read + Seek>(
    source: &mut R,
    data_addr: u64,
    start_offset: u64,
    _record_size: u32,
) -> Result<Vec<Peak>> {
    // Both are untrusted u64 values read from the file; saturate
    // instead of panicking on overflow for a corrupt combination.
    let abs_start = data_addr.saturating_add(start_offset);
    source.seek(SeekFrom::Start(abs_start))?;
    let mut r = BinaryReader::new(source);

    // n_peaks at byte 0
    let n_peaks = r.read_u32()? as usize;
    if n_peaks == 0 {
        return Ok(Vec::new());
    }

    // Skip remaining header: bytes 4-31 (28 bytes)
    r.skip(28)?;

    // Skip m/z window table: n_peaks × 8 bytes (lo_mz f32 + hi_mz f32 per channel)
    r.skip(n_peaks * 8)?;

    // Read peak records: (u32 channel_idx, f32 mz, f32 intensity) × n_peaks
    let n = r.block_len(n_peaks as u64, 12)?;
    con_blocco(&mut r, n, peaks_f32_triplets)
}

/// Read the peaks of a v66 full-scan record that ends in a 56-byte footer (TSQ GC full scan).
///
/// `footer_offset` is the scan index offset: the footer holds `0` (u32), the scan window
/// (`low_mz`, `high_mz` as f32), the start of the scan's data (u32 at byte 20, from `data_addr`)
/// and its peak bytes (u32 at byte 48). The peaks are `(mz: f32, intensity: f32)` pairs at the start.
/// Returns an empty list when the bytes are not such a footer, so an empty SRM record stays empty.
pub fn read_scan_footer_v66<R: Read + Seek>(
    source: &mut R,
    data_addr: u64,
    footer_offset: u64,
    low_mz: f64,
    high_mz: f64,
) -> Result<Vec<Peak>> {
    let abs_footer = data_addr.saturating_add(footer_offset);
    source.seek(SeekFrom::Start(abs_footer))?;
    let mut r = BinaryReader::new(source);
    let footer = r.read_bytes(56)?;
    let close = |a: f32, b: f64| (a as f64 - b).abs() < 1e-3 * b.abs().max(1.0);
    let n_bytes = read_u32_le(&footer, 48)? as u64;
    let start = read_u32_le(&footer, 20)? as u64;
    if read_u32_le(&footer, 0)? != 0
        || !close(read_f32_le(&footer, 4)?, low_mz)
        || !close(read_f32_le(&footer, 8)?, high_mz)
        || n_bytes == 0
        || n_bytes % 8 != 0
        || start.saturating_add(n_bytes) > footer_offset
    {
        return Ok(Vec::new());
    }
    r.seek_to(data_addr.saturating_add(start))?;
    let n = r.block_len(n_bytes / 8, 8)?;
    let mut peaks = con_blocco(&mut r, n, peaks_f32_pairs)?;
    // an ISQ stores a few neighbours a few mDa apart in falling order
    peaks_ascending(&mut peaks, [&mut [], &mut [], &mut []]);
    Ok(peaks)
}

/// Read the Q3 isolation window table from an SRM v66 scan record.
///
/// Returns one `(lo_mz, hi_mz)` pair per active transition channel,
/// in channel order.
pub fn read_scan_srm_v66_windows<R: Read + Seek>(
    source: &mut R,
    data_addr: u64,
    start_offset: u64,
) -> Result<Vec<(f32, f32)>> {
    // Both are untrusted u64 values read from the file; saturate
    // instead of panicking on overflow for a corrupt combination.
    let abs_start = data_addr.saturating_add(start_offset);
    source.seek(SeekFrom::Start(abs_start))?;
    let mut r = BinaryReader::new(source);

    // n_peaks at byte 0
    let n_peaks = r.read_u32()? as usize;
    if n_peaks == 0 {
        return Ok(Vec::new());
    }

    // Skip remaining header: bytes 4-31 (28 bytes)
    r.skip(28)?;

    // Read m/z window table: n_peaks × 8 bytes (lo_mz f32, hi_mz f32)
    r.check_count(n_peaks as u64, 8)?;
    let mut windows = Vec::with_capacity(n_peaks);
    for _ in 0..n_peaks {
        let lo = r.read_f32()?;
        let hi = r.read_f32()?;
        windows.push((lo, hi));
    }

    Ok(windows)
}

/// Search the pre-data method/transition table for a v63 SRM transition record
/// matching the given Q3 center mass.
///
/// v63 (TSQ Quantum/Vantage) transition table layout: 72 bytes per channel record.
/// Relevant fields (all f64 little-endian):
///   - [+ 0] active-channel flag (1.0 for first channel of each precursor)
///   - [+ 8] unknown
///   - [+16] Q1 precursor mass (m/z)   ← returned
///   - [+24] Q3 center mass (m/z)      ← anchor for search
///   - [+32] Q3 window width (Da)      ← returned
///   - [+40] dwell time (s)
///   - [+48] collision energy (eV)     ← returned
///
/// Returns `(Q1, Q3_width, CE_eV)` if a plausible match is found.
pub fn search_v63_transition(data: &[u8], q3_center_target: f64) -> Option<(f64, f64, f64)> {
    let end = data.len().saturating_sub(32);
    for j in 8..end {
        if j + 8 > data.len() {
            break;
        }
        let v = f64::from_le_bytes(data[j..j + 8].try_into().ok()?);
        if (v - q3_center_target).abs() > 0.002 {
            continue;
        }
        // Candidate Q3_center at position j. Q1 is 8 bytes before.
        let q1 = f64::from_le_bytes(data[j - 8..j].try_into().ok()?);
        if !q1.is_finite() || !(50.0..=3000.0).contains(&q1) {
            continue;
        }
        // Q3_width is 8 bytes after Q3_center.
        if j + 16 > data.len() {
            continue;
        }
        let q3w = f64::from_le_bytes(data[j + 8..j + 16].try_into().ok()?);
        if !q3w.is_finite() || !(0.01..=10.0).contains(&q3w) {
            continue;
        }
        // CE is 24 bytes after Q3_center.
        if j + 32 > data.len() {
            continue;
        }
        let ce = f64::from_le_bytes(data[j + 24..j + 32].try_into().ok()?);
        if !ce.is_finite() || !(0.1..=300.0).contains(&ce) {
            continue;
        }
        return Some((q1, q3w, ce));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    /// The bytes of `n` peaks of `item` bytes each from a deterministic generator, with NaN payloads, signed zeros, infinities and subnormals among the floats.
    fn peak_bytes(n: usize, item: usize, seed: u64) -> Vec<u8> {
        let mut state = seed;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let odd = [
            0x7fc0_0001u32,
            0x7f80_0001,
            0xffc0_0000,
            0x8000_0000,
            0x0000_0000,
            0x7f80_0000,
            0xff80_0000,
            0x0000_0001,
            0x7f7f_ffff,
        ];
        let mut b = Vec::new();
        for _ in 0..n * item / 4 {
            let v = next();
            b.extend(
                if v % 3 == 0 {
                    odd[(v >> 8) as usize % odd.len()]
                } else {
                    v as u32
                }
                .to_le_bytes(),
            );
        }
        b
    }

    #[test]
    fn only_the_known_counts_of_coefficients_calibrate_a_profile() {
        assert!([0usize, 4, 5, 7].iter().all(|&n| calibration_known(&vec![1.0; n])));
        assert!([1usize, 2, 3, 6, 8].iter().all(|&n| !calibration_known(&vec![1.0; n])));
    }

    #[test]
    fn decode_peaks_into_matches_the_peak_by_peak_decoding() {
        for wide in [false, true] {
            let item = if wide { 12 } else { 8 };
            for n in [0usize, 1, 2, 3, 7, 64, 1025] {
                let mut b = peak_bytes(n, item, 0x9e37_79b9 + n as u64);
                // a trailing partial item is ignored by both
                b.extend([1u8, 2, 3]);
                let old: Vec<Peak> = b
                    .chunks_exact(item)
                    .map(|c| {
                        if wide {
                            Peak {
                                mz: read_f64_le(c, 0).unwrap(),
                                abundance: read_f32_le(c, 8).unwrap(),
                            }
                        } else {
                            Peak {
                                mz: read_f32_le(c, 0).unwrap() as f64,
                                abundance: read_f32_le(c, 4).unwrap(),
                            }
                        }
                    })
                    .collect();
                // two windows appended to vectors that already hold a window
                let (mut mz, mut int) = (vec![1.5f64], vec![2.5f32]);
                decode_peaks_into(&b, wide, &mut mz, &mut int);
                decode_peaks_into(&b, wide, &mut mz, &mut int);
                assert_eq!(mz.len(), 1 + 2 * old.len());
                for (i, p) in old.iter().chain(old.iter()).enumerate() {
                    assert_eq!(mz[1 + i].to_bits(), p.mz.to_bits());
                    assert_eq!(int[1 + i].to_bits(), p.abundance.to_bits());
                }
            }
        }
    }

    #[test]
    fn the_flat_decoders_match_the_peak_by_peak_decoding() {
        let b = peak_bytes(129, 12, 7);
        let pairs = peaks_f32_pairs(&b);
        assert_eq!(pairs.len(), b.len() / 8);
        for (c, p) in b.chunks_exact(8).zip(&pairs) {
            assert_eq!(p.mz.to_bits(), (read_f32_le(c, 0).unwrap() as f64).to_bits());
            assert_eq!(p.abundance.to_bits(), read_f32_le(c, 4).unwrap().to_bits());
        }
        let triplets = peaks_f32_triplets(&b);
        assert_eq!(triplets.len(), b.len() / 12);
        for (c, p) in b.chunks_exact(12).zip(&triplets) {
            assert_eq!(p.mz.to_bits(), (read_f32_le(c, 4).unwrap() as f64).to_bits());
            assert_eq!(p.abundance.to_bits(), read_f32_le(c, 8).unwrap().to_bits());
        }
    }

    #[test]
    fn profile_points_into_arrays_match_the_pairs() {
        let signal = |n: usize, seed: u64| -> Vec<f32> {
            peak_bytes(n, 4, seed)
                .chunks_exact(4)
                .map(|c| read_f32_le(c, 0).unwrap())
                .collect()
        };
        let profile = Profile {
            first_value: 100.0,
            step: 0.25,
            peak_count: 0,
            nbins: 0,
            chunks: vec![
                ProfileChunk {
                    first_bin: 0,
                    signal: signal(33, 1),
                    fudge: Some(0.001),
                },
                ProfileChunk {
                    first_bin: 4000,
                    signal: signal(17, 2),
                    fudge: None,
                },
                ProfileChunk {
                    first_bin: 9,
                    signal: Vec::new(),
                    fudge: Some(-0.5),
                },
            ],
        };
        let sets: [&[f64]; 5] = [
            &[],
            &[0.0, 1.0, 2.0, 3.0],
            &[0.0, 0.0, 1.0e6, -2.0e12, 3.0e18],
            &[0.0, 0.0, 1.0e6, -2.0e12, 3.0e18, 0.0, 0.0],
            &[1.0, 2.0],
        ];
        for coefficients in sets {
            let pairs = profile.to_mz_intensity(coefficients);
            let om: Vec<f64> = pairs.iter().filter(|(m, _)| *m > 0.0).map(|(m, _)| *m).collect();
            // the intensities straight from the chunks: through the f64 of the pairs a signalling NaN may come back quieted
            let oi: Vec<f32> = pairs
                .iter()
                .zip(profile.chunks.iter().flat_map(|c| &c.signal))
                .filter(|((m, _), _)| *m > 0.0)
                .map(|(_, i)| *i)
                .collect();
            let (mut mz, mut int) = (Vec::new(), Vec::new());
            profile.to_mz_intensity_into(coefficients, &mut mz, &mut int);
            assert_eq!((mz.len(), int.len()), (om.len(), oi.len()));
            assert!(mz.iter().zip(&om).all(|(a, b)| a.to_bits() == b.to_bits()));
            assert!(int.iter().zip(&oi).all(|(a, b)| a.to_bits() == b.to_bits()));
        }
    }

    /// Peaks, then a footer (56 bytes) that describes them, as a TSQ GC full-scan record.
    fn footer_record(peaks: &[(f32, f32)], start: u32) -> Vec<u8> {
        let mut b = vec![0u8; start as usize];
        for (mz, i) in peaks {
            b.extend(mz.to_le_bytes());
            b.extend(i.to_le_bytes());
        }
        let footer_at = b.len();
        let mut f = vec![0u8; 56];
        f[4..8].copy_from_slice(&50.0f32.to_le_bytes());
        f[8..12].copy_from_slice(&500.0f32.to_le_bytes());
        f[20..24].copy_from_slice(&start.to_le_bytes());
        f[48..52].copy_from_slice(&((peaks.len() * 8) as u32).to_le_bytes());
        b.extend(f);
        assert_eq!(b.len(), footer_at + 56);
        b
    }

    #[test]
    fn footer_record_gives_its_peaks() {
        let data = footer_record(&[(53.5, 10.0), (60.25, 20.0)], 12);
        let at = (data.len() - 56) as u64;
        let p = read_scan_footer_v66(&mut Cursor::new(data), 0, at, 50.0, 500.0).unwrap();
        assert_eq!(p.len(), 2);
        assert_eq!((p[1].mz, p[1].abundance), (60.25, 20.0));
    }

    #[test]
    fn footer_record_peaks_out_of_order_come_back_ascending() {
        let data = footer_record(&[(53.5, 10.0), (60.25, 20.0), (60.24, 5.0), (71.0, 1.0)], 0);
        let at = (data.len() - 56) as u64;
        let p = read_scan_footer_v66(&mut Cursor::new(data), 0, at, 50.0, 500.0).unwrap();
        let got: Vec<_> = p.iter().map(|x| (x.mz as f32, x.abundance)).collect();
        assert_eq!(got, [(53.5, 10.0), (60.24, 5.0), (60.25, 20.0), (71.0, 1.0)]);
    }

    #[test]
    fn footer_with_another_window_or_no_room_is_empty() {
        let data = footer_record(&[(53.5, 10.0)], 0);
        let at = (data.len() - 56) as u64;
        let other = read_scan_footer_v66(&mut Cursor::new(data.clone()), 0, at, 70.0, 500.0);
        assert!(other.unwrap().is_empty());
        // The peaks would overlap the footer.
        let short = read_scan_footer_v66(&mut Cursor::new(data), 0, at - 4, 50.0, 500.0);
        assert!(short.map(|p| p.is_empty()).unwrap_or(true));
    }

    fn header_with(descriptor_list_size: u32, unknown_stream_size: u32, triplet_stream_size: u32) -> PacketHeader {
        PacketHeader {
            windows: 1,
            profile_size: 0,
            peak_list_size: 0,
            layout: 0,
            descriptor_list_size,
            unknown_stream_size,
            triplet_stream_size,
            low_mz: 0.0,
            high_mz: 0.0,
        }
    }

    /// Regression test for a fuzzer-found crash: `descriptor_list_size` and
    /// `unknown_stream_size` are untrusted u32 values read straight from the
    /// file. Multiplying by 4 in u32 arithmetic (rather than widening first)
    /// overflows - and panics under debug assertions - for values at or
    /// above `u32::MAX / 4 + 1`. `read_labels` must reject or skip past
    /// these cleanly instead of panicking.
    #[test]
    fn huge_descriptor_list_size_does_not_overflow() {
        let header = header_with(u32::MAX / 4 + 1, 0, 0);
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 8]));
        // Skipping past EOF is allowed (only a subsequent read would fail);
        // the point of this test is that it must not panic.
        let _ = ScanDataPacket::read_labels(&mut r, &header, 0);
    }

    #[test]
    fn huge_unknown_stream_size_does_not_overflow() {
        // n_peaks = 0 so the `unknown_stream_size == n_peaks + 1` decode
        // branch is not taken and the plain skip path (the one that
        // crashed) runs instead.
        let header = header_with(0, u32::MAX / 4 + 1, 0);
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 8]));
        let _ = ScanDataPacket::read_labels(&mut r, &header, 0);
    }

    #[test]
    fn read_labels_with_no_streams_returns_empty() {
        let header = header_with(0, 0, 0);
        let mut r = BinaryReader::new(Cursor::new(Vec::new()));
        let (_, _, resolutions, noise_nodes) = ScanDataPacket::read_labels(&mut r, &header, 0).unwrap();
        assert!(resolutions.is_empty());
        assert!(noise_nodes.is_empty());
    }

    #[test]
    fn read_labels_decodes_resolutions_when_size_matches() {
        // unknown_stream_size == n_peaks + 1 selects the resolution-decoding
        // branch: a leading count word followed by one f32 per peak.
        let header = header_with(0, 3, 0);
        let mut bytes = 2u32.to_le_bytes().to_vec(); // count word
        bytes.extend_from_slice(&1.5f32.to_le_bytes());
        bytes.extend_from_slice(&2.5f32.to_le_bytes());
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let (_, _, resolutions, _) = ScanDataPacket::read_labels(&mut r, &header, 2).unwrap();
        assert_eq!(resolutions, vec![1.5, 2.5]);
    }

    #[test]
    fn read_labels_decodes_noise_nodes() {
        let header = header_with(0, 0, 3); // one (mz, noise, baseline) node
        let mut bytes = 100.0f32.to_le_bytes().to_vec();
        bytes.extend_from_slice(&5.0f32.to_le_bytes());
        bytes.extend_from_slice(&1.0f32.to_le_bytes());
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let (_, _, _, noise_nodes) = ScanDataPacket::read_labels(&mut r, &header, 0).unwrap();
        assert_eq!(noise_nodes.len(), 1);
        assert_eq!(noise_nodes[0].mz, 100.0);
        assert_eq!(noise_nodes[0].noise, 5.0);
        assert_eq!(noise_nodes[0].baseline, 1.0);
    }

    #[test]
    fn read_peaks_rejects_implausible_count_before_allocating() {
        // peak_list_size must be nonzero or read_peaks short-circuits to an
        // empty Vec before ever reading a count.
        let mut header = header_with(0, 0, 0);
        header.peak_list_size = 1;
        let mut bytes = u32::MAX.to_le_bytes().to_vec(); // declared peak count
        bytes.extend_from_slice(&[0u8; 4]); // far short of what's needed
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let err = ScanDataPacket::read_peaks(&mut r, &header).unwrap_err();
        assert!(matches!(err, Error::AllocationTooLarge { .. }));
    }

    /// A centroid packet: the header words are not read by `read_peaks`; `words` is the peak_list_size, `windows` lists the peaks of each window.
    fn peak_packet(wide: bool, windows: &[usize], words: u32) -> (PacketHeader, Vec<u8>) {
        let mut h = header_with(0, 0, 0);
        h.windows = windows.len() as u32;
        h.peak_list_size = words;
        h.layout = if wide { 0x10000 } else { 0 };
        let mut b = Vec::new();
        for &n in windows {
            b.extend((n as u32).to_le_bytes());
            for k in 0..n {
                if wide {
                    b.extend((100.0 + k as f64).to_le_bytes());
                } else {
                    b.extend((100.0 + k as f32).to_le_bytes());
                }
                b.extend(1.0f32.to_le_bytes());
            }
        }
        (h, b)
    }

    #[test]
    fn word_count_passes_for_narrow_wide_and_two_window_packets() {
        for (wide, wins, words) in [
            (false, vec![3], 1 + 2 * 3),
            (true, vec![3], 1 + 3 * 3),
            (false, vec![2, 2], 2 + 2 * 4),
        ] {
            let (h, b) = peak_packet(wide, &wins, words);
            let mut r = BinaryReader::new(Cursor::new(b));
            let peaks = ScanDataPacket::read_peaks(&mut r, &h).unwrap();
            assert_eq!(peaks.len(), wins.iter().sum::<usize>());
            let (h, _) = peak_packet(wide, &wins, words);
            // `read_peaks_only_into` calls the same check with its own peak count
            assert!(check_word_count(&h, wide, peaks.len() as u64).is_ok());
        }
    }

    /// The first LTQs: a layout word with every bit set, over peaks of eight bytes.
    #[test]
    fn a_layout_word_of_all_ones_says_nothing_of_the_peaks() {
        let (mut h, b) = peak_packet(false, &[3], 1 + 2 * 3);
        h.layout = 0x3ffff;
        let peaks = ScanDataPacket::read_peaks(&mut BinaryReader::new(Cursor::new(b)), &h);
        let mz: Vec<f64> = peaks.unwrap().iter().map(|p| p.mz).collect();
        assert_eq!(mz, [100.0, 101.0, 102.0]);
        h.layout = 0x10000;
        assert!(h.wide_mz());
    }

    #[test]
    fn word_count_off_by_one_is_an_error() {
        let (h, b) = peak_packet(false, &[3], 1 + 2 * 3 + 1);
        let mut r = BinaryReader::new(Cursor::new(b));
        let err = ScanDataPacket::read_peaks(&mut r, &h).unwrap_err();
        assert!(matches!(err, Error::PeakWordCount { expected: 7, .. }));
    }

    #[test]
    fn read_peaks_empty_when_peak_list_size_zero() {
        let header = header_with(0, 0, 0);
        let mut r = BinaryReader::new(Cursor::new(Vec::new()));
        assert_eq!(ScanDataPacket::read_peaks(&mut r, &header).unwrap().len(), 0);
    }

    #[test]
    fn read_flat_peaks_decodes_valid_record() {
        // data_addr=0, cum_end = end offset of this scan's record. One peak
        // (mz=500.0, abundance=10.0) plus one trailing flag byte, so
        // data_size = peak_count(1) + 1 = 2.
        let mut bytes = vec![0u8; 100]; // leading padding
        let peak_start = bytes.len();
        bytes.extend_from_slice(&500.0f32.to_le_bytes());
        bytes.extend_from_slice(&10.0f32.to_le_bytes());
        bytes.push(0); // flag byte accounted for by `data_size - 1`
        let cum_end = (bytes.len()) as u64;
        let mut cursor = Cursor::new(bytes);
        let peaks = read_flat_peaks(&mut cursor, 0, cum_end, 2).unwrap();
        assert_eq!(peaks.len(), 1);
        assert_eq!(peaks[0].mz, 500.0);
        assert_eq!(peaks[0].abundance, 10.0);
        let _ = peak_start; // silence unused-var warning if layout changes
    }

    #[test]
    fn read_flat_peaks_takes_the_count_of_the_footer() {
        // three records of one product window: two peaks, none, one
        let read = |peaks: &[(f32, f32)]| {
            let mut b = vec![0u8; 12];
            for v in peaks.iter().flat_map(|p| [p.0, p.1]) {
                b.extend(v.to_le_bytes());
            }
            b.extend(vec![6u8; peaks.len()]);
            let end = b.len() as u64;
            let mut f = vec![0u8; 56];
            f[20..24].copy_from_slice(&12u32.to_le_bytes());
            f[48..52].copy_from_slice(&((peaks.len() * 8) as u32).to_le_bytes());
            b.extend(f);
            let got = read_flat_peaks(&mut Cursor::new(b), 0, end, 2).unwrap();
            got.iter().map(|p| (p.mz as f32, p.abundance)).collect::<Vec<_>>()
        };
        for peaks in [&[(99.625, 10.0), (100.25, 0.5)][..], &[], &[(99.75, 3.0)]] {
            assert_eq!(read(peaks), peaks);
        }
    }

    #[test]
    fn read_flat_peaks_rejects_implausible_peak_count() {
        // data_size implies a peak_count that could never fit in the file.
        let bytes = vec![0u8; 16];
        let mut cursor = Cursor::new(bytes);
        let err = read_flat_peaks(&mut cursor, 0, 16, u32::MAX).unwrap_err();
        // Either our new allocation guard or the pre-existing
        // "peak_section_bytes > cum_end" guard is an acceptable rejection
        // reason; a panic or successful huge allocation is not.
        match err {
            Error::AllocationTooLarge { .. } | Error::UnexpectedEof { .. } => {}
            other => panic!("unexpected error variant: {other:?}"),
        }
    }

    #[test]
    fn read_scan_srm_v66_decodes_valid_record() {
        // n_peaks=1, 28 bytes of skipped header, one (lo,hi) window pair,
        // then one (channel, mz, intensity) peak record.
        let mut bytes = 1u32.to_le_bytes().to_vec();
        bytes.extend_from_slice(&[0u8; 28]);
        bytes.extend_from_slice(&100.0f32.to_le_bytes()); // window lo
        bytes.extend_from_slice(&110.0f32.to_le_bytes()); // window hi
        bytes.extend_from_slice(&7u32.to_le_bytes()); // channel idx
        bytes.extend_from_slice(&105.0f32.to_le_bytes()); // mz
        bytes.extend_from_slice(&42.0f32.to_le_bytes()); // intensity
        let mut cursor = Cursor::new(bytes);
        let peaks = read_scan_srm_v66(&mut cursor, 0, 0, 0).unwrap();
        assert_eq!(peaks.len(), 1);
        assert_eq!(peaks[0].mz, 105.0);
        assert_eq!(peaks[0].abundance, 42.0);
    }

    #[test]
    fn read_scan_srm_v66_zero_peaks_is_empty() {
        let bytes = 0u32.to_le_bytes().to_vec();
        let mut cursor = Cursor::new(bytes);
        assert!(read_scan_srm_v66(&mut cursor, 0, 0, 0).unwrap().is_empty());
    }

    #[test]
    fn read_scan_srm_v66_windows_decodes_pairs() {
        let mut bytes = 2u32.to_le_bytes().to_vec();
        bytes.extend_from_slice(&[0u8; 28]);
        bytes.extend_from_slice(&1.0f32.to_le_bytes());
        bytes.extend_from_slice(&2.0f32.to_le_bytes());
        bytes.extend_from_slice(&3.0f32.to_le_bytes());
        bytes.extend_from_slice(&4.0f32.to_le_bytes());
        let mut cursor = Cursor::new(bytes);
        let windows = read_scan_srm_v66_windows(&mut cursor, 0, 0).unwrap();
        assert_eq!(windows, vec![(1.0, 2.0), (3.0, 4.0)]);
    }

    #[test]
    fn search_v63_transition_finds_matching_record() {
        // 72-byte-per-channel table: [flag][unk][Q1][Q3_center][Q3_width][dwell][CE]...
        let mut data = vec![0u8; 8]; // leading offset so `j - 8` is in range
        data.extend_from_slice(&1.0f64.to_le_bytes()); // flag
        data.extend_from_slice(&0.0f64.to_le_bytes()); // unknown
        data.extend_from_slice(&500.0f64.to_le_bytes()); // Q1
        data.extend_from_slice(&300.0f64.to_le_bytes()); // Q3 center
        data.extend_from_slice(&1.0f64.to_le_bytes()); // Q3 width
        data.extend_from_slice(&0.02f64.to_le_bytes()); // dwell
        data.extend_from_slice(&25.0f64.to_le_bytes()); // CE
                                                        // Trailing padding: the scan only considers positions `j` with
                                                        // `j < data.len() - 32`, so there must be slack past the CE field
                                                        // for the Q3-center position (at offset 32) to be in range.
        data.extend_from_slice(&[0u8; 16]);
        let (q1, q3w, ce) = search_v63_transition(&data, 300.0).unwrap();
        assert_eq!(q1, 500.0);
        assert_eq!(q3w, 1.0);
        assert_eq!(ce, 25.0);
    }

    #[test]
    fn search_v63_transition_no_match_returns_none() {
        let data = vec![0u8; 128];
        assert!(search_v63_transition(&data, 300.0).is_none());
    }

    #[test]
    fn to_mz_intensity_capacity_uses_actual_signal_length_not_untrusted_nbins() {
        // `nbins` deliberately does not match the real chunk data below; the
        // conversion must not use it to size an allocation (see the fix in
        // `Profile::to_mz_intensity`), and the result must reflect the real
        // (small) amount of signal data actually present.
        let profile = Profile {
            first_value: 100.0,
            step: 0.01,
            peak_count: 1,
            nbins: u32::MAX,
            chunks: vec![ProfileChunk {
                first_bin: 0,
                signal: vec![1.0, 2.0, 3.0],
                fudge: None,
            }],
        };
        let result = profile.to_mz_intensity(&[]);
        assert_eq!(result.len(), 3);
    }

    #[test]
    fn to_mz_intensity_without_coefficients_starts_one_step_after_the_first_value() {
        let profile = Profile {
            first_value: 300.0,
            step: 0.5,
            peak_count: 1,
            nbins: 2,
            chunks: vec![ProfileChunk {
                first_bin: 0,
                signal: vec![1.0, 2.0],
                fudge: None,
            }],
        };
        let mz: Vec<f64> = profile.to_mz_intensity(&[]).iter().map(|p| p.0).collect();
        assert_eq!(mz, vec![300.5, 301.0]);
    }

    #[test]
    fn to_mz_intensity_applies_fudge_in_mz_domain_after_conversion() {
        // Orbitrap-style 7-coefficient conversion: mz = A + B/f^2 + C/f^4.
        // With A = 0, C = 0 and B = 1e6, f = 1000 gives mz = 1.0 exactly.
        let coeffs = [0.0, 0.0, 0.0, 1.0e6, 0.0, 0.0, 0.0];
        let fudge = 0.25_f32;
        let profile = Profile {
            first_value: 1000.0,
            step: 0.0,
            peak_count: 1,
            nbins: 1,
            chunks: vec![ProfileChunk {
                first_bin: 0,
                signal: vec![1.0],
                fudge: Some(fudge),
            }],
        };
        let (mz, _) = profile.to_mz_intensity(&coeffs)[0];
        // Correct: 1.0 + 0.25. Frequency-domain application would instead
        // give 1e6 / 1000.25^2 = 0.99950..., a shift in the wrong direction.
        assert!((mz - 1.25).abs() < 1e-12, "got {mz}");
    }

    /// A `Cursor` that counts the reads it serves.
    struct Contato {
        c: Cursor<Vec<u8>>,
        letture: std::rc::Rc<std::cell::Cell<usize>>,
    }

    impl Read for Contato {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            self.letture.set(self.letture.get() + 1);
            self.c.read(buf)
        }
    }

    impl Seek for Contato {
        fn seek(&mut self, p: SeekFrom) -> std::io::Result<u64> {
            self.c.seek(p)
        }
    }

    fn u32s(v: &mut Vec<u8>, x: &[u32]) {
        x.iter().for_each(|x| v.extend_from_slice(&x.to_le_bytes()));
    }

    fn f32s(v: &mut Vec<u8>, x: &[f32]) {
        x.iter().for_each(|x| v.extend_from_slice(&x.to_le_bytes()));
    }

    /// A whole packet: profile of two chunks (with fudge), `n` centroids, resolutions, descriptors and noise nodes.
    fn pacchetto(n: usize, wide: bool) -> (Vec<u8>, Vec<(f64, f32)>) {
        let layout = if wide { 0x10001u32 } else { 1 };
        let chunk = |bin: u32, sig: &[f32]| {
            let mut v = Vec::new();
            u32s(&mut v, &[bin, sig.len() as u32]);
            f32s(&mut v, &[0.25]);
            f32s(&mut v, sig);
            v
        };
        let mut profilo = Vec::new();
        profilo.extend_from_slice(&1000.5f64.to_le_bytes());
        profilo.extend_from_slice(&0.125f64.to_le_bytes());
        u32s(&mut profilo, &[2, 7]);
        profilo.extend(chunk(3, &[1.0, 2.0, 3.0]));
        profilo.extend(chunk(9, &[4.5, 5.5]));
        let peaks: Vec<(f64, f32)> = (0..n).map(|i| (100.0 + i as f64 * 0.5, 10.0 + i as f32)).collect();
        let mut lista = Vec::new();
        u32s(&mut lista, &[n as u32]);
        for (mz, a) in &peaks {
            if wide {
                lista.extend_from_slice(&mz.to_le_bytes());
            } else {
                lista.extend_from_slice(&(*mz as f32).to_le_bytes());
            }
            lista.extend_from_slice(&a.to_le_bytes());
        }
        let size = |b: &Vec<u8>| (b.len() / 4) as u32;
        let mut v = Vec::new();
        let peak_words = size(&lista);
        let descr = n as u32;
        let unk = n as u32 + 1;
        u32s(&mut v, &[0, size(&profilo), peak_words, layout, descr, unk, 6, 0]);
        f32s(&mut v, &[100.0, 900.0]);
        v.extend(&profilo);
        v.extend(&lista);
        u32s(&mut v, &(0..n as u32).collect::<Vec<_>>());
        u32s(&mut v, &[n as u32]);
        f32s(&mut v, &(0..n).map(|i| 1000.0 + i as f32).collect::<Vec<_>>());
        f32s(&mut v, &[100.0, 5.0, 1.0, 900.0, 6.0, 2.0]);
        let esatti = if wide {
            peaks.clone()
        } else {
            peaks.iter().map(|(m, a)| (*m as f32 as f64, *a)).collect()
        };
        (v, esatti)
    }

    #[test]
    fn il_pacchetto_letto_a_blocchi_ha_gli_stessi_valori() {
        for wide in [false, true] {
            let (bytes, attesi) = pacchetto(40, wide);
            let tutto = ScanDataPacket::read(&mut BinaryReader::new(Cursor::new(bytes.clone()))).unwrap();
            assert_eq!(tutto.header.profile_size, 17);
            let p = tutto.profile.as_ref().unwrap();
            assert_eq!((p.first_value, p.step, p.peak_count, p.nbins), (1000.5, 0.125, 2, 7));
            assert_eq!(p.chunks[0].first_bin, 3);
            assert_eq!(p.chunks[0].signal, vec![1.0, 2.0, 3.0]);
            assert_eq!(p.chunks[1].fudge, Some(0.25));
            assert_eq!(p.chunks[1].signal, vec![4.5, 5.5]);
            let got: Vec<(f64, f32)> = tutto.peaks.iter().map(|p| (p.mz, p.abundance)).collect();
            assert_eq!(got, attesi);
            assert_eq!(
                tutto.resolutions,
                (0..40).map(|i| 1000.0 + i as f32).collect::<Vec<_>>()
            );
            assert_eq!(tutto.noise_nodes.len(), 2);
            assert_eq!(tutto.noise_nodes[1].baseline, 2.0);
            assert_eq!(tutto.header.low_mz, 100.0);
            // the other two entry points give the same peaks and labels
            let senza = ScanDataPacket::read_skip_profile(&mut BinaryReader::new(Cursor::new(bytes.clone()))).unwrap();
            assert_eq!(senza.resolutions, tutto.resolutions);
            let solo = ScanDataPacket::read_peaks_only(&mut BinaryReader::new(Cursor::new(bytes))).unwrap();
            assert_eq!(solo.iter().map(|p| (p.mz, p.abundance)).collect::<Vec<_>>(), attesi);
        }
    }

    /// A packet that stores two centroids a few mDa apart in falling order (as an Orbitrap Astral run does) comes out in ascending m/z from every
    /// entry point, each peak with its own intensity and resolution; a packet already in order is left as it is.
    #[test]
    fn falling_centroids_come_out_ascending_with_their_labels() {
        for wide in [false, true] {
            let (mut bytes, attesi) = pacchetto(12, wide);
            // the fifth peak (102.0) moved 3 mDa below the fourth (101.5): invented values
            let (old, new): (Vec<u8>, Vec<u8>) = if wide {
                (102.0f64.to_le_bytes().to_vec(), 101.497f64.to_le_bytes().to_vec())
            } else {
                (102.0f32.to_le_bytes().to_vec(), 101.497f32.to_le_bytes().to_vec())
            };
            let at = bytes.windows(old.len()).position(|w| w == old).unwrap();
            bytes[at..at + new.len()].copy_from_slice(&new);
            let moved = if wide { 101.497 } else { f64::from(101.497f32) };
            let mut want = attesi.clone();
            want[4].0 = moved;
            want.swap(3, 4);
            let mut res: Vec<f32> = (0..12).map(|i| 1000.0 + i as f32).collect();
            res.swap(3, 4);
            let rd = || BinaryReader::new(Cursor::new(bytes.clone()));
            let tutto = ScanDataPacket::read(&mut rd()).unwrap();
            let got: Vec<(f64, f32)> = tutto.peaks.iter().map(|p| (p.mz, p.abundance)).collect();
            assert_eq!(got, want);
            assert_eq!(tutto.resolutions, res);
            let senza = ScanDataPacket::read_skip_profile(&mut rd()).unwrap();
            assert_eq!(senza.resolutions, res);
            let solo = ScanDataPacket::read_peaks_only(&mut rd()).unwrap();
            assert_eq!(solo.iter().map(|p| (p.mz, p.abundance)).collect::<Vec<_>>(), want);
            // appended after a peak already in the vectors, which stays first
            let (mut mz, mut int) = (vec![2000.0f64], vec![1.0f32]);
            ScanDataPacket::read_peaks_only_into(&mut rd(), &mut mz, &mut int).unwrap();
            assert_eq!(mz[0], 2000.0);
            assert!(mz[1..].windows(2).all(|w| w[0] <= w[1]));
            assert_eq!(
                mz[1..]
                    .iter()
                    .copied()
                    .zip(int[1..].iter().copied())
                    .collect::<Vec<_>>(),
                want
            );
        }
        assert_eq!(ascending_order(&|i| [1.0, 2.0, 2.0, 3.0][i], 4), None);
    }

    #[test]
    fn sorting_several_falling_pairs_keeps_ties_and_all_peak_labels_together() {
        let mut peaks = [500.003, 500.0, 500.0, 600.002, 600.0].map(|mz| Peak { mz, abundance: 0.0 });
        for (i, peak) in peaks.iter_mut().enumerate() {
            peak.abundance = i as f32 + 10.0;
        }
        let mut resolutions = [100., 101., 102., 103., 104.];
        let mut charges = [1., 2., 3., 4., 5.];
        let mut flags = [0., 1., 2., 4., 8.];
        peaks_ascending(&mut peaks, [&mut resolutions, &mut charges, &mut flags]);
        assert_eq!(peaks.each_ref().map(|p| p.mz), [500., 500., 500.003, 600., 600.002]);
        assert_eq!(peaks.map(|p| p.abundance), [11., 12., 10., 14., 13.]);
        assert_eq!(resolutions, [101., 102., 100., 104., 103.]);
        assert_eq!(charges, [2., 3., 1., 5., 4.]);
        assert_eq!(flags, [1., 2., 0., 8., 4.]);
    }

    /// The reads a scan costs do not depend on its peaks: before, every field was a read of its own (2 per peak).
    #[test]
    fn le_letture_non_dipendono_dal_numero_di_picchi() {
        let conta = |n: usize| {
            let (bytes, _) = pacchetto(n, false);
            let letture = std::rc::Rc::new(std::cell::Cell::new(0));
            let mut r = BinaryReader::new(Contato {
                c: Cursor::new(bytes),
                letture: letture.clone(),
            });
            ScanDataPacket::read_peaks_only(&mut r).unwrap();
            letture.get()
        };
        assert_eq!(conta(10), conta(1000));
        assert!(conta(1000) <= 3, "{}", conta(1000));
    }

    #[test]
    fn un_pacchetto_troncato_da_errore() {
        let (bytes, _) = pacchetto(40, false);
        for n in [0, 20, 39, 60, bytes.len() / 2, bytes.len() - 1] {
            let r = ScanDataPacket::read(&mut BinaryReader::new(Cursor::new(bytes[..n].to_vec())));
            assert!(r.is_err(), "{n}");
        }
    }

    /// A multi-window SIM scan: the header carries one low/high pair per window and the peak list one count per window.
    #[test]
    fn un_pacchetto_a_piu_finestre_da_tutti_i_picchi() {
        let finestre: [&[(f32, f32)]; 3] = [
            &[(428.5, 10.0), (429.5, 20.0)],
            &[(646.75, 30.0)],
            &[(670.0, 40.0), (671.0, 50.0), (672.0, 60.0)],
        ];
        let mut lista = Vec::new();
        for f in finestre {
            u32s(&mut lista, &[f.len() as u32]);
            for (mz, a) in f {
                f32s(&mut lista, &[*mz, *a]);
            }
        }
        let mut v = Vec::new();
        u32s(&mut v, &[3, 0, (lista.len() / 4) as u32, 1, 0, 0, 0, 0]);
        f32s(&mut v, &[428.0, 438.0, 646.5, 651.5, 669.5, 684.5]);
        v.extend(&lista);
        let attesi: Vec<(f64, f32)> = finestre
            .iter()
            .flat_map(|f| f.iter().map(|(m, a)| (*m as f64, *a)))
            .collect();
        let solo = ScanDataPacket::read_peaks_only(&mut BinaryReader::new(Cursor::new(v))).unwrap();
        assert_eq!(solo.iter().map(|p| (p.mz, p.abundance)).collect::<Vec<_>>(), attesi);
    }

    #[test]
    fn un_numero_di_finestre_assurdo_non_alloca() {
        let mut v = Vec::new();
        u32s(&mut v, &[u32::MAX, 0, 0, 1, 0, 0, 0, 0]);
        f32s(&mut v, &[1.0, 2.0]);
        let err = ScanDataPacket::read_peaks_only(&mut BinaryReader::new(Cursor::new(v))).unwrap_err();
        assert!(matches!(err, Error::AllocationTooLarge { .. }));
    }
}
