//! Searches of `mzmlhead` that must not depend on how the writer spaces its XML: tag names.

use super::find;

/// Start of the next element named `tag` (`b"<run"`): the name must be followed by XML white space or `>`, so `<runX` and `<binaryDataArrayList` do not count.
pub(crate) fn find_tag(h: &[u8], tag: &[u8], from: usize) -> Option<usize> {
    let mut at = from;
    while let Some(p) = find(h, tag, at) {
        if h.get(p + tag.len())
            .is_some_and(|c| c.is_ascii_whitespace() || *c == b'>')
        {
            return Some(p);
        }
        at = p + 1;
    }
    None
}
