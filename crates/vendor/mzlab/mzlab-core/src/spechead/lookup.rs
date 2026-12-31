//! Lookups over every list of terms of a `Head` (its own, its arrays', the stages'): whether a term of a set of accessions is there, a named number.

use super::{Head, Stage, Term, Terms};

impl Head {
    /// Every list of terms of the item: its own, its arrays', and the window, ion and activation of each precursor and product.
    fn lists(&self) -> Vec<&[Term]> {
        let mut lists: Vec<&[Term]> = vec![&self.terms.0];
        lists.extend(self.arrays.iter().map(|a| &a.terms.0[..]));
        for s in self.precursors.iter().chain(&self.products) {
            lists.extend([&s.window.0[..], &s.ion.0, &s.activation.0]);
        }
        lists
    }
    /// Whether any term of the item (any list) is one of `accs`.
    #[inline(never)]
    pub fn any(&self, accs: &[&str]) -> bool {
        self.lists()
            .iter()
            .any(|l| l.iter().any(|t| accs.contains(&t.acc.as_str())))
    }
    /// The number of the first term (cvParam or userParam, any list) named `name`.
    #[inline(never)]
    pub fn named(&self, name: &str) -> Option<f64> {
        self.lists()
            .iter()
            .flat_map(|l| l.iter())
            .find(|t| t.name == name)
            .and_then(Term::float)
    }
}

impl Stage {
    /// A precursor as the reader builds it from an element with these terms (`ion`: of its one selected ion, empty for none).
    pub(crate) fn built(
        refer: Option<String>,
        window: Vec<Term>,
        ion: Vec<Term>,
        activation: Vec<Term>,
    ) -> Stage {
        Stage {
            refer,
            ions: usize::from(!ion.is_empty()),
            window: Terms(window),
            ion: Terms(ion),
            activation: Terms(activation),
        }
    }
}
