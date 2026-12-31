//! Which variable modifications a peptide can carry, and on which sites.

use super::settings::ModRule;
use crate::peptide::Site;

/// One variable modification on a site: its index in `Settings::variable`, and where.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Spot {
    pub rule: usize,
    pub site: Site,
}

/// Some variable modifications together, each as often as it is on the peptide, and the mass they add.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Load {
    /// Indices of the rules, rising; the same index twice is two copies.
    pub rules: Vec<usize>,
    pub mass: f64,
}

/// Every set of up to `most` modifications, the empty one first, then by number.
pub(super) fn loads(variable: &[ModRule], most: usize) -> Vec<Load> {
    let mut out = vec![Load {
        rules: vec![],
        mass: 0.0,
    }];
    let mut from = 0;
    for _ in 0..most {
        let to = out.len();
        for k in from..to {
            let first = out[k].rules.last().copied().unwrap_or(0);
            for (r, rule) in variable.iter().enumerate().skip(first) {
                let mut rules = out[k].rules.clone();
                rules.push(r);
                let mass = out[k].mass + rule.modification.atoms.mass();
                out.push(Load { rules, mass });
            }
        }
        from = to;
    }
    out
}

/// Every way to put `rules` on the peptide: `sites[r]` are the sites of rule `r`, rising. Two modifications never share a site.
pub(crate) fn placements(rules: &[usize], sites: &[Vec<Site>], mut each: impl FnMut(&[Spot])) {
    fn go(
        rules: &[usize],
        sites: &[Vec<Site>],
        now: &mut Vec<Spot>,
        each: &mut impl FnMut(&[Spot]),
    ) {
        let Some(rule) = rules.get(now.len()).copied() else {
            return each(now);
        };
        // copies of one modification only in rising order, or each set of sites would come more than once
        let last = now.last().filter(|s| s.rule == rule).map(|s| s.site);
        for site in &sites[rule] {
            if last.is_some_and(|l| *site <= l) || now.iter().any(|s| s.site == *site) {
                continue;
            }
            now.push(Spot { rule, site: *site });
            go(rules, sites, now, each);
            now.pop();
        }
    }
    go(
        rules,
        sites,
        &mut Vec::with_capacity(rules.len()),
        &mut each,
    );
}
