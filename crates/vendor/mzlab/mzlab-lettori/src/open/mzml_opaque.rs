//! The `contact` and `scanSettingsList` blocks of the header of an mzML, taken as text for `mzml_header::header_from` and written back unchanged
//! (`mzlab_core::mzmlwrite::opaque`) but for the terms whose name changed. Each block is checked as XML before it is kept; one that is not well formed, is too large, uses a prefix
//! or a vocabulary the writer does not declare, or points at a group or a source the writer does not have, is left out whole.

use crate::term_today::current_name;
use mzlab_core::mzmlwrite::opaque::Opaque;

/// The most bytes of one block.
const BLOCK_MAX: usize = 64 * 1024;

/// `head` without its comments (a comment is not an element, whatever it says).
fn without_comments(head: &str) -> String {
    let mut out = String::with_capacity(head.len());
    let mut rest = head;
    while let Some(a) = rest.find("<!--") {
        out.push_str(&rest[..a]);
        match rest[a..].find("-->") {
            Some(e) => rest = &rest[a + e + 3..],
            None => return out,
        }
    }
    out + rest
}

/// The text of every `<name …>…</name>` of `head`, in order.
fn blocks<'a>(head: &'a str, name: &str) -> Vec<&'a str> {
    let (open, close) = (format!("<{name}"), format!("</{name}>"));
    let mut out = Vec::new();
    let mut at = 0;
    while let Some(p) = head[at..].find(&open) {
        let a = at + p;
        at = a + open.len();
        if !matches!(
            head[at..].chars().next(),
            Some('>' | ' ' | '\n' | '\t' | '\r')
        ) {
            continue;
        }
        let Some(e) = head[a..].find(&close) else {
            break;
        };
        at = a + e + close.len();
        out.push(&head[a..at]);
    }
    out
}

/// True when every `&` of `s` starts one of the five entities or a character reference.
fn entities_ok(s: &str) -> bool {
    let mut rest = s;
    while let Some(p) = rest.find('&') {
        let Some(e) = rest[p..].find(';') else {
            return false;
        };
        let name = &rest[p + 1..p + e];
        let ok = matches!(name, "amp" | "lt" | "gt" | "quot" | "apos")
            || name
                .strip_prefix("#x")
                .is_some_and(|h| !h.is_empty() && h.bytes().all(|b| b.is_ascii_hexdigit()))
            || name
                .strip_prefix('#')
                .is_some_and(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()));
        if !ok {
            return false;
        }
        rest = &rest[p + e + 1..];
    }
    true
}

fn name_ok(n: &str) -> bool {
    n.chars()
        .next()
        .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
        && n.bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'))
}

/// A start tag `<name a="v" …>` or `<name …/>` at the start of `s`: (name, attributes with their raw values, empty, bytes used).
type Start<'a> = (&'a str, Vec<(&'a str, &'a str)>, bool, usize);

fn start_tag(s: &str) -> Option<Start<'_>> {
    let b = s.as_bytes();
    let mut i = 1;
    while i < b.len() && !b[i].is_ascii_whitespace() && !matches!(b[i], b'>' | b'/') {
        i += 1;
    }
    let name = &s[1..i];
    if !name_ok(name) {
        return None;
    }
    let mut attr = Vec::new();
    loop {
        let before = i;
        while i < b.len() && b[i].is_ascii_whitespace() {
            i += 1;
        }
        match b.get(i)? {
            b'>' => return Some((name, attr, false, i + 1)),
            b'/' if b.get(i + 1) == Some(&b'>') => return Some((name, attr, true, i + 2)),
            _ if i == before => return None,
            _ => {}
        }
        let k = i;
        while i < b.len() && !b[i].is_ascii_whitespace() && b[i] != b'=' {
            i += 1;
        }
        let key = &s[k..i];
        while i < b.len() && b[i].is_ascii_whitespace() {
            i += 1;
        }
        if !name_ok(key) || b.get(i) != Some(&b'=') {
            return None;
        }
        i += 1;
        while i < b.len() && b[i].is_ascii_whitespace() {
            i += 1;
        }
        let q = *b.get(i).filter(|q| matches!(q, b'"' | b'\''))?;
        let v = i + 1;
        i = v + s[v..].find(q as char)?;
        let val = &s[v..i];
        if val.contains('<') || !entities_ok(val) || attr.iter().any(|(n, _)| *n == key) {
            return None;
        }
        attr.push((key, val));
        i += 1;
    }
}

fn unescape(v: &str) -> String {
    v.replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&amp;", "&")
}

/// The block checked as one well-formed element and written as it is, but for the `sourceFileRef` ids: the writer names its sources `SRC1…` in the order of the original, so the refs follow.
fn checked(block: &str, sources: &[String]) -> Option<String> {
    if block.len() > BLOCK_MAX {
        return None;
    }
    let (mut out, mut rest) = (String::with_capacity(block.len()), block);
    let (mut stack, mut roots): (Vec<&str>, usize) = (Vec::new(), 0);
    while !rest.is_empty() {
        let Some(p) = rest.find('<') else {
            // text after the last tag
            return (stack.is_empty() && roots == 1 && entities_ok(rest) && rest.trim().is_empty())
                .then_some(out + rest);
        };
        if !entities_ok(&rest[..p]) {
            return None;
        }
        out.push_str(&rest[..p]);
        rest = &rest[p..];
        if let Some(end) = rest.strip_prefix("</") {
            let e = end.find('>')?;
            if stack.pop()? != end[..e].trim_end() {
                return None;
            }
            out.push_str(&rest[..e + 3]);
            rest = &rest[e + 3..];
            continue;
        }
        let (name, attr, empty, used) = start_tag(rest)?;
        let get = |k: &str| attr.iter().find(|(n, _)| *n == k).map(|(_, v)| *v);
        if name == "referenceableParamGroupRef"
            || attr
                .iter()
                .any(|(n, v)| matches!(*n, "cvRef" | "unitCvRef") && !matches!(*v, "MS" | "UO"))
        {
            return None;
        }
        if stack.is_empty() {
            roots += 1;
        }
        if name == "sourceFileRef" {
            let id = unescape(get("ref")?);
            let k = sources.iter().position(|s| *s == id)?;
            out.push_str(&format!("<sourceFileRef ref=\"SRC{}\"/>", k + 1));
            rest = &rest[used..];
            if !empty {
                let t = rest
                    .trim_start()
                    .strip_prefix("</sourceFileRef")?
                    .trim_start()
                    .strip_prefix('>')?;
                rest = t;
            }
            continue;
        }
        push_tag(&mut out, &rest[..used], &attr);
        rest = &rest[used..];
        if !empty {
            stack.push(name);
        }
    }
    (stack.is_empty() && roots == 1).then_some(out)
}

/// `tag` appended to `out`, its term with the name of today (`current_name`): the check of the written file refuses an older one.
fn push_tag(out: &mut String, tag: &str, attr: &[(&str, &str)]) {
    let get = |k: &str| attr.iter().find(|(n, _)| *n == k).map(|(_, v)| *v);
    let (Some(acc), Some(name)) = (get("accession"), get("name")) else {
        return out.push_str(tag);
    };
    // the value is a slice of the tag: its place is the distance between the two
    let at = name.as_ptr() as usize - tag.as_ptr() as usize;
    out.push_str(&tag[..at]);
    out.push_str(current_name(acc, name));
    out.push_str(&tag[at + name.len()..]);
}

/// The blocks of `head`; `sources` are the ids of its `sourceFile` elements.
pub(super) fn opaque_of(head: &str, sources: &[String]) -> Opaque {
    let head = without_comments(head);
    Opaque {
        contacts: blocks(&head, "contact")
            .into_iter()
            .filter_map(|b| checked(b, sources))
            .collect(),
        scan_settings: blocks(&head, "scanSettingsList")
            .into_iter()
            .find_map(|b| checked(b, sources)),
    }
}
