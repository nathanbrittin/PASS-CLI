//! The precursors, selected ions and products of the entities. An mzML gives a spectrum its own precursor; mzPeak wants under it those of its parents
//! too, up to MS1, so the parents of an MS3 or higher are read again from the mzML.
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::sortc::SortC as _;
use mzlab_parquet::write::Val;

use super::super::columns::{dissociation, marker, mobility, Cols};
use super::super::dom::{element, El};
use super::super::param::{list, params, text};
use super::{whole, File, Rows};

/// The spectrum a precursor comes from: its index, when it is in the archive, and its MS level.
type Parent = (Option<i64>, Option<i64>);

impl File {
    /// The parent that the `<precursor>` `e` names, in the spectrum `k` of level `level` (`alone`: it is its one precursor).
    fn parent(&self, e: &El, k: i64, level: Option<i64>, alone: bool) -> Parent {
        let i = e.attr("spectrumRef").and_then(|r| self.spectra.get(r));
        match i.filter(|i| **i < k) {
            Some(i) => (Some(*i), self.spots.get(*i as usize).and_then(|s| s.0)),
            // of several precursors above MS2, which stage is which is not said
            None => (
                None,
                level
                    .filter(|l| *l == 2 || (*l > 2 && alone))
                    .map(|l| l - 1),
            ),
        }
    }
}

/// Where the mzML can be read again.
pub struct Source<'a> {
    pub src: &'a mut dyn ReadAt,
    pub size: u64,
}

/// The `<precursor>`s of a spectrum, or of a chromatogram, which has its one without a list.
fn precursors(e: &El) -> Vec<&El> {
    let one = e.kids.iter().filter(|x| x.name == "precursor");
    e.items("precursorList").iter().chain(one).collect()
}

impl Rows {
    /// The rows of the precursors and products of the entity `k`, `e`, of MS level `level`.
    pub fn stages(
        &mut self,
        k: i64,
        e: &El,
        level: Option<i64>,
        f: &mut File,
        mzml: Source,
    ) -> Result<()> {
        let up = precursors(e);
        let spectrum = self.entity == "spectrum";
        let before = if spectrum { k } else { i64::MAX };
        let one = up.len() == 1;
        let mut own: Vec<(Parent, &El)> = up
            .into_iter()
            .map(|x| (f.parent(x, before, level, one), x))
            .collect();
        if own.iter().all(|(p, _)| p.1.is_some()) {
            // the last stage first
            own.sortc_by_key(|(p, _)| std::cmp::Reverse(p.1));
        }
        for (parent, x) in &own {
            self.precursor(k, x, *parent, f)?;
        }
        let parents: Vec<Parent> = own.iter().map(|o| o.0).collect();
        let one = e.kids.iter().filter(|x| x.name == "product");
        for x in e.items("productList").iter().chain(one) {
            // the product of a reaction belongs to its one precursor
            let parent = if let [one] = &parents[..] {
                one.0
            } else {
                None
            };
            self.product(k, x, parent, f)?;
        }
        if spectrum {
            f.spots.push((level, (!parents.is_empty()).then_some(e.at)));
            self.chain(k, parents, f, mzml)?;
        }
        Ok(())
    }

    /// The precursors of the parents `links` of spectrum `k`, and of theirs: the format wants all the stages before it in its own rows.
    fn chain(&mut self, k: i64, mut links: Vec<Parent>, f: &mut File, mzml: Source) -> Result<()> {
        let mut i = 0;
        while let Some(&(parent, _)) = links.get(i) {
            i += 1;
            let spot = parent.and_then(|p| Some((p, *f.spots.get(p as usize)?)));
            let Some((p, (level, Some(at)))) = spot else {
                continue;
            };
            let e = element(mzml.src, mzml.size, at)?;
            let (up, known) = (precursors(&e), links.len());
            for x in &up {
                let link = f.parent(x, p, level, up.len() == 1);
                // the mzML may list the stages itself
                let there = |l: &Parent| {
                    let same = l.1 == link.1 || l.1.is_none() || link.1.is_none();
                    l.0 == link.0 && (l.0.is_some() || same)
                };
                if !links[..known].iter().any(there) {
                    self.precursor(k, x, link, f)?;
                    links.push(link);
                }
            }
        }
        Ok(())
    }

    fn precursor(&mut self, k: i64, e: &El, up: Parent, f: &mut File) -> Result<()> {
        let id = e.attr("spectrumRef").or(e.attr("externalSpectrumID"));
        let (parent, level) = (whole(up.0), whole(up.1));
        let window = window(e, &mut self.terms.isolation, f);
        let mut p = e
            .kid("activation")
            .map_or(Vec::new(), |a| params(a, &f.groups, &mut f.seen));
        let method = marker(&mut p, dissociation).unwrap_or_default();
        let mut act = vec![text(&method)];
        act.extend(self.terms.activation.take(&mut p));
        act.push(list(&p));
        let mut row = vec![
            Val::Int(k),
            parent.clone(),
            text(id.unwrap_or_default()),
            window,
            Val::Group(act),
        ];
        row.extend((self.entity == "spectrum").then_some(level));
        self.precursors.row(&row)?;

        for i in e.items("selectedIonList") {
            let mut p = params(i, &f.groups, &mut f.seen);
            let mut v = vec![Val::Int(k), parent.clone(), Val::Int(self.ions.rows)];
            v.extend(self.terms.ion.take(&mut p));
            v.extend(mobility(&mut p));
            v.push(list(&p));
            self.ions.row(&v)?;
        }
        Ok(())
    }

    fn product(&mut self, k: i64, e: &El, parent: Option<i64>, f: &mut File) -> Result<()> {
        let window = window(e, &mut self.terms.product, f);
        let n = Val::Int(self.products.rows);
        self.products
            .row(&[Val::Int(k), whole(parent), n, window, Val::List(Vec::new())])
    }
}

/// The `isolation_window` group of a precursor or of a product.
fn window(e: &El, cols: &mut Cols, f: &mut File) -> Val {
    let Some(w) = e.kid("isolationWindow") else {
        return Val::Null;
    };
    let mut p = params(w, &f.groups, &mut f.seen);
    let mut v = cols.take(&mut p);
    v.push(list(&p));
    Val::Group(v)
}
