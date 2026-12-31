//! The model written back in ProForma: reading the text again gives the same model.

use std::fmt::{self, Write};

use super::{Peptide, Place, Placed, Site, Target};

impl fmt::Display for Target {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (end, residue) = match self {
            Target::Residue(r) => return f.write_char(char::from(*r)),
            Target::NTerm(r) => ("N-term", r),
            Target::CTerm(r) => ("C-term", r),
        };
        f.write_str(end)?;
        match residue {
            Some(r) => write!(f, ":{}", char::from(*r)),
            None => Ok(()),
        }
    }
}

impl fmt::Display for Peptide {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for i in &self.isotopes {
            write!(f, "<{i}>")?;
        }
        for r in &self.rules {
            let targets: Vec<String> = r.targets.iter().map(Target::to_string).collect();
            write!(f, "<[{}]@{}>", r.modification.text(), targets.join(","))?;
        }
        self.write_before(f)?;
        for (i, r) in self.residues.iter().enumerate() {
            if self.unordered.iter().any(|(a, _)| *a == i) {
                f.write_str("(?")?;
            } else if self.ranges().any(|(a, _, _)| a == i) {
                f.write_char('(')?;
            }
            f.write_char(char::from(*r))?;
            self.write_site(f, Site::Residue(i))?;
            self.write_close(f, i + 1)?;
        }
        if self.at(Site::CTerm).next().is_some() {
            f.write_char('-')?;
            self.write_site(f, Site::CTerm)?;
        }
        match self.charge {
            Some(z) => write!(f, "/{z}"),
            None => Ok(()),
        }
    }
}

impl Peptide {
    fn ranges(&self) -> impl Iterator<Item = (usize, usize, &Placed)> {
        self.placed.iter().filter_map(|p| match p.place {
            Place::Range(a, b) => Some((a, b, p)),
            _ => None,
        })
    }

    /// What stands before the sequence.
    fn write_before(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut any = false;
        for p in &self.placed {
            let text = p.modification.text();
            let hash = hash(p);
            match &p.place {
                Place::Unknown if p.count > 1 => write!(f, "[{text}]^{}", p.count)?,
                Place::Unknown => write!(f, "[{text}]")?,
                Place::Group {
                    label,
                    preferred: None,
                    ..
                } => write!(f, "[{text}{hash}{label}]")?,
                _ => continue,
            }
            any = true;
        }
        if any {
            f.write_char('?')?;
        }
        for p in self.placed.iter().filter(|p| p.place == Place::Labile) {
            write!(f, "{{{}}}", p.modification.text())?;
        }
        if self.at(Site::NTerm).next().is_some() {
            self.write_site(f, Site::NTerm)?;
            f.write_char('-')?;
        }
        Ok(())
    }

    /// The bracket and the modifications of a part of the sequence that ends before residue `end`.
    fn write_close(&self, f: &mut fmt::Formatter<'_>, end: usize) -> fmt::Result {
        let unordered = self.unordered.iter().any(|(_, b)| *b == end);
        if !unordered && !self.ranges().any(|(_, b, _)| b == end) {
            return Ok(());
        }
        f.write_char(')')?;
        for (_, _, p) in self.ranges().filter(|(_, b, _)| *b == end) {
            for _ in 0..p.count {
                write!(f, "[{}]", p.modification.text())?;
            }
        }
        Ok(())
    }

    /// The brackets of one site, in the order of `placed`.
    fn at(&self, site: Site) -> impl Iterator<Item = String> + '_ {
        self.placed.iter().filter_map(move |p| match &p.place {
            Place::Fixed(s) if *s == site => Some(format!("[{}]", p.modification.text())),
            Place::Group {
                label,
                choices,
                preferred,
            } => {
                let k = choices.iter().position(|c| c.site == site)?;
                let name = match *preferred == Some(k) {
                    true => p.modification.text() + hash(p),
                    false => "#".to_string(),
                };
                let score = match &choices[k].score {
                    Some(s) => format!("({s})"),
                    None => String::new(),
                };
                Some(format!("[{name}{label}{score}]"))
            }
            _ => None,
        })
    }

    fn write_site(&self, f: &mut fmt::Formatter<'_>, site: Site) -> fmt::Result {
        self.at(site).try_for_each(|t| f.write_str(&t))
    }
}

/// The mark before a label: after a comment it needs its own descriptor, or it would be read as part of the comment.
fn hash(p: &Placed) -> &'static str {
    let note = |t: &String| t.get(..5).is_some_and(|h| h.eq_ignore_ascii_case("INFO:"));
    if p.modification.tags.last().is_some_and(note) {
        "|#"
    } else {
        "#"
    }
}
