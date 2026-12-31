//! Decoding of the arrays of an mzML on spare cores: the parser thread cuts the file into spectra and hands each one to a helper, then gives the
//! results to the caller in file order (a reorder queue), so `parse` calls its callback with the same items in the same order as without helpers.

use super::{finish_chromatogram, finish_spectrum, Chrom, Item, Spec};
use crate::error::Result;
use crate::mzmlarray::Inflate;
use std::io::Read;

/// How `parse` turns the pieces of the file into items.
pub(super) trait Decode {
    fn spectrum(&mut self, s: Spec, f: &mut dyn FnMut(Item)) -> Result<()>;
    fn chromatogram(&mut self, c: Chrom, f: &mut dyn FnMut(Item)) -> Result<()>;
    /// An item that needs no decoding, kept in its place in the order.
    fn item(&mut self, it: Item, f: &mut dyn FnMut(Item)) -> Result<()>;
    /// Everything handed so far has gone to `f`.
    fn finish(&mut self, f: &mut dyn FnMut(Item)) -> Result<()>;
}

/// One thread: the spectrum is decoded where it is cut.
pub(super) struct Plain(pub(super) Inflate);

/// The items of a finished chromatogram: the damage marker first when its data were damaged.
pub(super) fn chromatogram_items((c, damaged): (super::Chromatogram, bool)) -> Vec<Item> {
    let mut out = Vec::with_capacity(2);
    if damaged {
        out.push(Item::Damaged { chromatogram: true });
    }
    out.push(Item::Chromatogram(c));
    out
}

impl Decode for Plain {
    fn spectrum(&mut self, s: Spec, f: &mut dyn FnMut(Item)) -> Result<()> {
        finish_spectrum(s, &mut self.0)?
            .items()
            .into_iter()
            .for_each(f);
        Ok(())
    }

    fn chromatogram(&mut self, c: Chrom, f: &mut dyn FnMut(Item)) -> Result<()> {
        chromatogram_items(finish_chromatogram(c, &mut self.0)?)
            .into_iter()
            .for_each(f);
        Ok(())
    }

    fn item(&mut self, it: Item, f: &mut dyn FnMut(Item)) -> Result<()> {
        f(it);
        Ok(())
    }

    fn finish(&mut self, _: &mut dyn FnMut(Item)) -> Result<()> {
        Ok(())
    }
}

pub(crate) mod courier;
#[cfg(not(target_family = "wasm"))]
pub(crate) mod pool;

/// `parse` with the decoding done by `out`; `whole`: `Item::Header` too.
pub(super) fn parse_with<R: Read, D: Decode>(
    reader: R,
    f: &mut dyn FnMut(Item),
    out: &mut D,
    whole: bool,
) -> Result<crate::readers::Losses> {
    // the damage markers are counted here and never reach `f`
    let (mut spectra, mut traces, mut rewidth) = (0usize, 0usize, 0usize);
    let mut g = |it: Item| match it {
        Item::Damaged { chromatogram } => {
            if chromatogram {
                traces += 1
            } else {
                spectra += 1
            }
        }
        Item::Rewidth => rewidth += 1,
        it => f(it),
    };
    let r = super::events::parse_loop(reader, &mut g, out, whole);
    // what is in flight goes to `f` before an error is told, as without helpers
    let r = out.finish(&mut g).and(r);
    r.map(|l| l.with_damaged(spectra, traces).with_rewidth(rewidth))
}
