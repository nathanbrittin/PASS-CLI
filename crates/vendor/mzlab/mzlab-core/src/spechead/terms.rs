//! The terms of an mzML header: one cvParam (`Term`), the list of them (`Terms`) and one precursor or product stage (`Stage`).

use std::borrow::Cow;

/// One cvParam (or userParam: `acc` empty, the user name in `name`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Term {
    pub acc: String,
    pub name: String,
    pub value: String,
    pub unit_acc: String,
    pub unit_name: String,
}

impl Term {
    /// One pass over the attributes; of a repeated one (malformed XML) the first non-empty value wins.
    pub(super) fn of(t: &[(&str, Cow<str>)], user: bool) -> Term {
        let mut out = Term::default();
        for (k, v) in t {
            let to = match *k {
                "accession" if !user => &mut out.acc,
                "name" => &mut out.name,
                "value" => &mut out.value,
                "unitAccession" => &mut out.unit_acc,
                "unitName" => &mut out.unit_name,
                _ => continue,
            };
            if to.is_empty() {
                to.push_str(v);
            }
        }
        out
    }
    #[inline(never)]
    pub fn float(&self) -> Option<f64> {
        self.value.trim().parse().ok()
    }
}

/// Terms in file order with lookups by accession (the first occurrence wins).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Terms(pub Vec<Term>);

impl Terms {
    #[inline(never)]
    pub fn get(&self, acc: &str) -> Option<&Term> {
        self.0.iter().find(|t| t.acc == acc)
    }
    pub fn has(&self, acc: &str) -> bool {
        self.get(acc).is_some()
    }
    #[inline(never)]
    pub fn float(&self, acc: &str) -> Option<f64> {
        self.get(acc).and_then(Term::float)
    }
    /// The value of the first userParam named `name`.
    #[inline(never)]
    pub fn user(&self, name: &str) -> Option<&str> {
        self.0
            .iter()
            .find(|t| t.acc.is_empty() && t.name == name)
            .map(|t| t.value.as_str())
    }
}

/// One `<precursor>` (or `<product>`): its `spectrumRef`, the terms of its isolation window, of its first selected ion and of its activation.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stage {
    pub refer: Option<String>,
    pub window: Terms,
    pub ion: Terms,
    pub activation: Terms,
    pub(super) ions: usize,
}

impl Stage {
    /// A stage read from loose terms (a selected ion or target written outside a `<precursor>`).
    #[inline(never)]
    pub fn loose(t: &Terms) -> Stage {
        Stage {
            window: t.clone(),
            ion: t.clone(),
            activation: t.clone(),
            ..Stage::default()
        }
    }
    #[inline(never)]
    pub fn target(&self) -> Option<f64> {
        self.window.float("MS:1000827")
    }
    /// The low and high edges of the isolation window (target minus and plus its offsets).
    #[inline(never)]
    pub fn edges(&self) -> (Option<f64>, Option<f64>) {
        let t = self.target();
        (
            t.zip(self.window.float("MS:1000828")).map(|(t, o)| t - o),
            t.zip(self.window.float("MS:1000829")).map(|(t, o)| t + o),
        )
    }
    #[inline(never)]
    pub fn selected(&self) -> Option<f64> {
        // `MS:1000040` is the selected m/z of the 0.9x drafts
        self.ion
            .float("MS:1000744")
            .or_else(|| self.ion.float("MS:1000040"))
    }
    pub fn charge(&self) -> Option<f64> {
        self.ion.float("MS:1000041")
    }
    pub fn intensity(&self) -> Option<f64> {
        self.ion.float("MS:1000042")
    }
    pub fn energy(&self) -> Option<f64> {
        // msconvert writes the time of an electron transfer as its energy, and the energy of the collision added to it apart
        let added = self.activation.float("MS:1002680").filter(|&v| v > 0.0);
        // OpenMS keeps the energy it was given as a userParam
        added.or(self.activation.float("MS:1000045")).or_else(|| {
            let v = self.activation.user("collision energy")?;
            v.trim().parse().ok().filter(|v: &f64| v.is_finite())
        })
    }
    /// The short name of the dissociation method (`activations::ACTIVATIONS` order).
    pub fn method(&self) -> Option<&'static str> {
        // an electron transfer with a collision added to it lists the terms of both
        if self.activation.has("MS:1002678") {
            return Some("EThcD");
        }
        if self.activation.has("MS:1002679") {
            return Some("ETciD");
        }
        crate::activations::ACTIVATIONS
            .iter()
            .find(|a| self.activation.has(a.1))
            .map(|a| a.0)
    }
}
