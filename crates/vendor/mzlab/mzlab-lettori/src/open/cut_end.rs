//! A text file cut after its last scan: every scan is there, the closing tag of its root is not. The reader reads it and says it.

use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;

/// The bytes of the start of the file where the root opens, and those of the end where it closes (comments may follow it).
const START: u64 = 4096;
const END: u64 = 1 << 16;

/// What the `n` bytes at `from` (at most `END`) hold from `tag` on.
fn after(data: &mut dyn ReadAt, from: u64, n: u64, tag: &str) -> Result<Option<Vec<u8>>> {
    let mut b = vec![0u8; n as usize];
    data.read_at(from, &mut b)?;
    let at = b.windows(tag.len()).position(|w| w == tag.as_bytes());
    Ok(at.map(|i| b.split_off(i)))
}

/// Whether the file opens the element `root`; a copy can end inside its tag.
fn opens(data: &mut dyn ReadAt, dim: u64, root: &str) -> Result<bool> {
    Ok(after(data, 0, dim.min(START), &format!("<{root}"))?.is_some())
}

/// Whether the file opens the element `root` and ends without closing it.
pub(super) fn unclosed(data: &mut dyn ReadAt, dim: u64, root: &str) -> Result<bool> {
    let from = dim.saturating_sub(END);
    let end = after(data, from, dim.min(END), &format!("</{root}"))?;
    Ok(opens(data, dim, root)? && !end.is_some_and(|b| b.contains(&b'>')))
}

/// `unclosed` of an mzML. The outer root alone tells: in an indexed file the index stands between `</mzML>` and the end, and that of a long run is
/// longer than `END`.
pub(super) fn cut_mzml(data: &mut dyn ReadAt, dim: u64) -> Result<bool> {
    let indexed = opens(data, dim, "indexedmzML")?;
    unclosed(data, dim, if indexed { "indexedmzML" } else { "mzML" })
}

#[cfg(test)]
mod tests {
    use super::{cut_mzml, unclosed};

    fn cut(text: &str) -> bool {
        let mut b = text.as_bytes().to_vec();
        let n = b.len() as u64;
        unclosed(&mut b, n, "mzData").unwrap()
    }

    #[test]
    fn only_a_root_that_opens_and_never_closes_is_cut() {
        assert!(!cut("<mzData version=\"1.05\"></mzData>\n"));
        assert!(!cut(&format!("<mzData>{}</mzData >", " ".repeat(9000))));
        assert!(!cut(
            "<mzData></mzData>\n<!-- a note > after the root -->\n"
        ));
        assert!(cut("<mzData version=\"1.05\"><spectrumList/></mzDat"));
        assert!(cut("<mzData version=\"1.05\"><spectrumList/></mzData"));
        assert!(cut(&format!("<mzData>{}", " ".repeat(9000))));
        assert!(cut("<mzData versi"));
        assert!(!cut("<other>"));
        assert!(!cut(""));
    }

    #[test]
    fn an_index_longer_than_the_end_read_is_not_a_cut() {
        let cut = |text: String| {
            let mut b = text.into_bytes();
            let n = b.len() as u64;
            cut_mzml(&mut b, n).unwrap()
        };
        let index = "<offset idRef=\"scan=1\">100</offset>".repeat(4000);
        let run = format!("<indexedmzML><mzML></mzML><indexList>{index}</indexList>");
        assert!(run.len() as u64 > super::END);
        assert!(!cut(format!("{run}</indexedmzML>\n")));
        assert!(cut(run));
        assert!(cut("<indexedmzML><mzML><run>".into()));
        assert!(cut("<mzML><run>".into()));
        assert!(!cut("<mzML></mzML>".into()));
    }
}
