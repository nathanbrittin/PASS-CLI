//! The reader of the ProForma text. It goes left to right once; every refusal says where it stopped, or which feature is not covered.

use super::bracket::{isotope, parse_targets, read_body, Bracket};
use super::mods::Modification;
use super::{Choice, Peptide, Place, Placed, Rule, Site};
use crate::error::{Error, Result};

/// Longer chains are refused: the fragments and the isotopes of a whole protein are another job.
pub const MAX_RESIDUES: usize = 2000;
const MAX_CHARGE: i32 = 100;

/// `feature` is a stable word of docs/agenti/peptide.md, not a text for the user.
pub(super) fn unsupported(feature: &'static str) -> Error {
    Error::new("err.peptide.unsupported").with("feature", feature)
}

/// The part of the sequence between two round brackets that is still open.
struct Open {
    start: usize,
    unordered: bool,
}

struct Reader<'a> {
    text: &'a str,
    at: usize,
    out: Peptide,
}

impl Peptide {
    /// Read one linear peptide written in ProForma 2.1.
    pub fn parse(text: &str) -> Result<Peptide> {
        let mut r = Reader {
            text: text.trim(),
            at: 0,
            out: Peptide::default(),
        };
        r.globals()?;
        r.before()?;
        r.sequence()?;
        r.after()?;
        r.finish()
    }
}

impl<'a> Reader<'a> {
    fn rest(&self) -> &'a str {
        &self.text[self.at..]
    }

    fn peek(&self) -> Option<u8> {
        self.rest().bytes().next()
    }

    fn eat(&mut self, token: &str) -> bool {
        let yes = self.rest().starts_with(token);
        if yes {
            self.at += token.len();
        }
        yes
    }

    /// The error of a character that cannot stand here (counted from 1).
    fn stop(&self) -> Error {
        let found = self.rest().chars().next().map(String::from);
        Error::new("err.peptide.syntax")
            .with("at", self.text[..self.at].chars().count() + 1)
            .with("found", found.unwrap_or_default())
    }

    fn need(&mut self, token: &str) -> Result<()> {
        if self.eat(token) {
            Ok(())
        } else {
            Err(self.stop())
        }
    }

    /// The text up to the bracket that closes the one here; brackets inside must pair.
    fn between(&mut self, open: char, close: char) -> Result<&'a str> {
        let (mut depth, body) = (0usize, self.rest());
        for (i, c) in body.char_indices() {
            if c == open {
                depth += 1;
            } else if c == close {
                depth -= 1;
                if depth == 0 {
                    self.at += i + 1;
                    return Ok(&body[1..i]);
                }
            }
        }
        Err(self.stop())
    }

    fn bracket(&mut self) -> Result<Bracket> {
        let from = self.at;
        let body = self.between('[', ']')?;
        read_body(body)?.ok_or_else(|| {
            self.at = from;
            self.stop()
        })
    }

    /// A bracket that must hold a modification with no label.
    fn plain(&mut self) -> Result<Modification> {
        let from = self.at;
        let b = self.bracket()?;
        match (b.modification, b.label) {
            (Some(m), None) => Ok(m),
            _ => {
                self.at = from;
                Err(self.stop())
            }
        }
    }

    fn globals(&mut self) -> Result<()> {
        while self.peek() == Some(b'<') {
            self.at += 1;
            if self.peek() == Some(b'[') {
                let modification = self.plain()?;
                self.need("@")?;
                let end = self.rest().find('>').ok_or_else(|| self.stop())?;
                let targets = parse_targets(&self.rest()[..end]).ok_or_else(|| self.stop())?;
                self.at += end + 1;
                self.out.rules.push(Rule {
                    modification,
                    targets,
                });
                continue;
            }
            let end = self.rest().find('>').ok_or_else(|| self.stop())?;
            let iso = isotope(&self.rest()[..end]).ok_or_else(|| self.stop())?;
            let el = super::atoms::element(&iso);
            if self
                .out
                .isotopes
                .iter()
                .any(|x| super::atoms::element(x) == el)
            {
                return Err(self.stop());
            }
            self.at += end + 1;
            self.out.isotopes.push(iso);
        }
        Ok(())
    }

    /// What stands before the sequence: `[Phospho]^2?`, `{Hex}`, `[Acetyl]-`, in this order.
    fn before(&mut self) -> Result<()> {
        if self.rest().starts_with("(>") {
            return Err(unsupported("name"));
        }
        let from = self.at;
        if self.peek() == Some(b'[') && !self.unknowns()? {
            self.at = from;
        }
        while self.peek() == Some(b'{') {
            let from = self.at;
            let body = self.between('{', '}')?;
            match read_body(body)? {
                Some(Bracket {
                    modification: Some(m),
                    label: None,
                }) => self.push(m, Place::Labile, 1),
                Some(Bracket { label: Some(_), .. }) => return Err(unsupported("labileSites")),
                _ => {
                    self.at = from;
                    return Err(self.stop());
                }
            }
        }
        if self.peek() == Some(b'[') {
            while self.peek() == Some(b'[') {
                let b = self.bracket()?;
                self.on_site(b, Site::NTerm)?;
            }
            self.need("-")?;
        }
        Ok(())
    }

    /// The modifications before a `?`; false, with nothing kept, when the run of brackets ends with something else.
    fn unknowns(&mut self) -> Result<bool> {
        let mut found = vec![];
        while self.peek() == Some(b'[') {
            let b = self.bracket()?;
            let mut count = 1;
            if self.eat("^") {
                let n = self.rest().bytes().take_while(u8::is_ascii_digit).count();
                count = self.rest()[..n]
                    .parse()
                    .ok()
                    .filter(|c| (1..=MAX_RESIDUES).contains(c))
                    .ok_or_else(|| self.stop())?;
                self.at += n;
            }
            found.push((b, count));
        }
        if !self.eat("?") {
            return if found.iter().any(|(_, n)| *n > 1) {
                Err(self.stop())
            } else {
                Ok(false)
            };
        }
        for (b, count) in found {
            match (b.modification, b.label) {
                (Some(m), None) => self.push(m, Place::Unknown, count),
                (Some(m), Some((label, None))) if count == 1 => self.group(label, Some(m), None)?,
                _ => {
                    self.at -= 1;
                    return Err(self.stop());
                }
            }
        }
        Ok(true)
    }

    fn sequence(&mut self) -> Result<()> {
        let mut open: Option<Open> = None;
        while let Some(c) = self.peek() {
            let here = self.out.residues.len();
            match c {
                b'A'..=b'Z' | b'a'..=b'z' => {
                    if here == MAX_RESIDUES {
                        return Err(unsupported("length"));
                    }
                    self.at += 1;
                    self.out.residues.push(c.to_ascii_uppercase());
                    while self.peek() == Some(b'[') {
                        let b = self.bracket()?;
                        self.on_site(b, Site::Residue(here))?;
                    }
                }
                b'(' if open.is_none() => {
                    self.at += 1;
                    let unordered = self.eat("?");
                    open = Some(Open {
                        start: here,
                        unordered,
                    });
                }
                b')' => match open.take() {
                    Some(o) if o.start < here => self.close(&o)?,
                    _ => return Err(self.stop()),
                },
                _ => break,
            }
        }
        if open.is_some() || self.out.residues.is_empty() {
            return Err(self.stop());
        }
        Ok(())
    }

    /// The end of `(...)`: the modifications that follow sit somewhere inside.
    fn close(&mut self, o: &Open) -> Result<()> {
        self.at += 1;
        let end = self.out.residues.len();
        if o.unordered {
            self.out.unordered.push((o.start, end));
        } else if self.peek() != Some(b'[') {
            return Err(self.stop());
        }
        while self.peek() == Some(b'[') {
            let b = self.bracket()?;
            if b.label.is_some() {
                return Err(unsupported("rangeScore"));
            }
            if let Some(m) = b.modification {
                self.push(m, Place::Range(o.start, end), 1);
            }
        }
        Ok(())
    }

    /// The end of the text: `-[Amidated]`, `/2`.
    fn after(&mut self) -> Result<()> {
        if self.eat("-") {
            if self.peek() != Some(b'[') {
                return Err(self.stop());
            }
            while self.peek() == Some(b'[') {
                let b = self.bracket()?;
                self.on_site(b, Site::CTerm)?;
            }
        }
        if self.rest().starts_with("//") {
            return Err(unsupported("crosslink"));
        }
        if self.eat("/") {
            if self.peek() == Some(b'[') {
                return Err(unsupported("adduct"));
            }
            // the standard takes a negative charge as added electrons, most programs as lost protons: two different masses
            if self.peek() == Some(b'-') {
                return Err(unsupported("negativeCharge"));
            }
            self.eat("+");
            let n = self.rest().bytes().take_while(u8::is_ascii_digit).count();
            let z: Option<i32> = self.rest()[..n].parse().ok();
            let z = z.filter(|z| (1..=MAX_CHARGE).contains(z));
            self.out.charge = Some(z.ok_or_else(|| self.stop())?);
            self.at += n;
        }
        match self.peek() {
            None => Ok(()),
            Some(b'+') => Err(unsupported("chimeric")),
            Some(b'/') => Err(unsupported("crosslink")),
            Some(_) => Err(self.stop()),
        }
    }

    fn on_site(&mut self, b: Bracket, site: Site) -> Result<()> {
        match (b.modification, b.label) {
            (Some(m), None) => self.push(m, Place::Fixed(site), 1),
            (m, Some((label, score))) => {
                self.group(label, m, Some(Choice { site, score }))?;
            }
            (None, None) => {}
        }
        Ok(())
    }

    /// Add what one bracket says of the group `label`: its modification, a site, or both.
    fn group(&mut self, name: String, m: Option<Modification>, c: Option<Choice>) -> Result<()> {
        let bad = |l: &str| Error::new("err.peptide.group").with("label", l);
        let here = self.out.placed.iter_mut().find_map(|p| match &mut p.place {
            Place::Group {
                label,
                choices,
                preferred,
            } if label.eq_ignore_ascii_case(&name) => {
                Some((&mut p.modification, label, choices, preferred))
            }
            _ => None,
        });
        let Some((modification, label, choices, preferred)) = here else {
            let preferred = (m.is_some() && c.is_some()).then_some(0);
            // no descriptor at all marks a group whose modification is still to come (`finish` refuses what stays so)
            let modification = match m {
                Some(m) => m,
                None => Modification::new(vec![])?,
            };
            let place = Place::Group {
                label: name,
                choices: c.into_iter().collect(),
                preferred,
            };
            self.push(modification, place, 1);
            return Ok(());
        };
        if *label != name
            || choices
                .iter()
                .any(|x| Some(x.site) == c.as_ref().map(|c| c.site))
        {
            return Err(bad(&name));
        }
        if let Some(m) = m {
            if !modification.tags.is_empty() {
                return Err(bad(&name));
            }
            *modification = m;
            *preferred = Some(choices.len());
        }
        choices.extend(c);
        Ok(())
    }

    fn push(&mut self, modification: Modification, place: Place, count: usize) {
        if matches!(place, Place::Unknown | Place::Range(..)) {
            let same = |p: &&mut Placed| p.place == place && p.modification == modification;
            if let Some(p) = self.out.placed.iter_mut().find(same) {
                p.count += count;
                return;
            }
        }
        self.out.placed.push(Placed {
            modification,
            place,
            count,
        });
    }

    fn finish(self) -> Result<Peptide> {
        for p in &self.out.placed {
            if let Place::Group { label, choices, .. } = &p.place
                && (p.modification.tags.is_empty() || choices.is_empty())
            {
                return Err(Error::new("err.peptide.group").with("label", label));
            }
        }
        Ok(self.out)
    }
}
