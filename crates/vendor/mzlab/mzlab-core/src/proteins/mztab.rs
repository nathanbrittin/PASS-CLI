//! The study as mzTab 1.0 for proteomics (Griss et al. 2014, 10.1074/mcp.O113.036681): proteins, peptide ions and spectra with their amounts. It is another format
//! than the mzTab-M of the feature tables. Each run, or each sample of a label, is an assay and a study variable of its own: mzLab does not know which ones are replicates.

use std::collections::BTreeMap;

use super::terms::{enzyme, location, place, unimod, Match, Term};
use super::terms::{AREA, CHANCE, LABEL_FREE, NO_LABEL, PEPTIDE_Q, PROTEIN_Q, SHA, SPECTRUM_Q};
use super::Results;
use crate::pepsearch::{ModRule, SiteChance};
use crate::peptide::Target;

const NULL: &str = "null";
/// Sites with less than this chance are not written.
const UNLIKELY: f64 = 0.01;

/// Bytes of the table of spectra told at once.
const PIECE: usize = 1 << 20;

fn param(t: Term, value: &str) -> String {
    format!("[MS, {}, {}, {value}]", t.0, t.1)
}

fn engine() -> String {
    format!("[, , mzLab, {}]", crate::cite::VERSION)
}

/// A field without the characters that split the lines and the fields.
fn clean(s: &str) -> String {
    s.replace(['\t', '\r', '\n'], " ")
}

fn line(out: &mut String, cells: &[String]) {
    let cells: Vec<String> = cells.iter().map(|c| clean(c)).collect();
    out.push_str(&cells.join("\t"));
    out.push('\n');
}

fn amount(v: Option<f64>) -> String {
    v.map_or(NULL.into(), |v| format!("{v:.1}"))
}

fn or_null(s: &str) -> String {
    if s.is_empty() { NULL } else { s }.to_string()
}

/// `UNIMOD:21`, or `CHEMMOD:+42.0106` for a modification without an entry.
fn code(r: &ModRule) -> String {
    match unimod(r) {
        Some(k) => format!("UNIMOD:{}", k.id),
        None => format!("CHEMMOD:{:+.4}", r.modification.atoms.mass()),
    }
}

/// The sites one modification may be on, each with its chance: `3[MS, MS:1001876, modification probability, 0.5]|4[...]-UNIMOD:21`.
fn sites(r: &ModRule, chances: &[&SiteChance], length: usize) -> String {
    let one = |s: &&SiteChance| {
        let chance = param(CHANCE, &format!("{:.3}", s.chance));
        format!("{}{chance}", place(s.site, length))
    };
    let all: Vec<String> = chances.iter().map(one).collect();
    format!("{}-{}", all.join("|"), code(r))
}

fn heads(name: &str, runs: usize) -> Vec<String> {
    (1..=runs)
        .map(|k| name.replace('#', &k.to_string()))
        .collect()
}

impl Results {
    /// The study as mzTab 1.0.
    pub fn mztab(&self) -> String {
        let mut all = String::new();
        self.mztab_to(&mut |piece| all.push_str(piece));
        all
    }

    /// The same, a piece at a time.
    pub fn mztab_to(&self, to: &mut dyn FnMut(&str)) {
        let mut out = String::new();
        let matches = self.all_matches();
        self.metadata(&mut out);
        self.proteins_part(&mut out);
        self.ions_part(&mut out, &matches);
        self.spectra_part(&mut out, &matches, to);
        to(&out);
    }

    fn metadata(&self, out: &mut String) {
        let study = &self.study;
        let mut m = |k: &str, v: String| line(out, &["MTD".into(), k.into(), v]);
        m("mzTab-version", "1.0.0".into());
        m("mzTab-mode", "Complete".into());
        m("mzTab-type", "Quantification".into());
        let sha = &study.facts.sha256;
        m(
            "description",
            format!(
                "Proteins of {} run(s), {}. FASTA file {} (SHA-256 {sha})",
                study.runs.len(),
                study.label.as_ref().map_or("label-free", |l| &l.name),
                study.facts.name
            ),
        );
        m("protein_search_engine_score[1]", param(PROTEIN_Q, ""));
        m("peptide_search_engine_score[1]", param(PEPTIDE_Q, ""));
        m("psm_search_engine_score[1]", param(SPECTRUM_Q, ""));
        m("psm_search_engine_score[2]", "[, , mzLab score, ]".into());
        let first = &study.runs[0].asked;
        m(
            "sample_processing[1]",
            param(enzyme(first.settings.enzyme), ""),
        );
        m("software[1]", engine());
        let (c, mut more) = (&study.choices, vec![]);
        if let Some(text) = &c.reference {
            more.push(("normalized on", text.clone()));
        }
        if let Some(l) = &study.label {
            let known = study.shares.is_some().to_string();
            more.push(("label", l.name.clone()));
            more.push(("isotope impurities corrected", known));
            more.push(("lowest purity", c.purity.to_string()));
        }
        for (i, (k, v)) in [
            ("search model", crate::pepsearch::MODEL.to_string()),
            ("protein model", super::MODEL.to_string()),
            ("missed cleavages", first.settings.missed.to_string()),
            ("normalized", c.normalize.to_string()),
        ]
        .into_iter()
        .chain(more)
        .enumerate()
        {
            m(
                &format!("software[1]-setting[{}]", i + 1),
                format!("{k}: {v}"),
            );
        }
        let q = |v: f64| v.to_string();
        let limits = [
            param(("MS:1002350", "PSM-level global FDR"), &q(first.q)),
            param(
                ("MS:1001364", "peptide sequence-level global FDR"),
                &q(first.q),
            ),
            param(
                ("MS:1002369", "protein group-level global FDR"),
                &q(study.choices.protein_q),
            ),
        ];
        m("false_discovery_rate", limits.join("|"));
        self.rules(out);
        self.runs(out);
    }

    /// The modifications asked, one line for each residue or end they name.
    fn rules(&self, out: &mut String) {
        let first = &self.study.runs[0].asked;
        // the heavy residues of a label: a peptide has them all or none
        let s = &first.settings;
        let variable: Vec<ModRule> = s
            .variable
            .iter()
            .chain(s.labels.iter().flatten())
            .cloned()
            .collect();
        let mut m = |k: &str, v: String| line(out, &["MTD".into(), k.into(), v]);
        for (name, rules, none) in [
            (
                "fixed_mod",
                &s.fixed,
                ("MS:1002453", "No fixed modifications searched"),
            ),
            (
                "variable_mod",
                &variable,
                ("MS:1002454", "No variable modifications searched"),
            ),
        ] {
            let mut n = 0;
            for (r, t) in rules
                .iter()
                .flat_map(|r| r.targets.iter().map(move |t| (r, t)))
            {
                n += 1;
                let what = match unimod(r) {
                    Some(k) => format!("[UNIMOD, UNIMOD:{}, {}, ]", k.id, k.name),
                    None => format!("[CHEMMOD, {}, , ]", code(r)),
                };
                m(&format!("{name}[{n}]"), what);
                let end = |c: &Option<u8>, side: &str| {
                    c.map_or(side.to_string(), |c| format!("{side} {}", char::from(c)))
                };
                let (site, position) = match t {
                    Target::Residue(c) => (char::from(*c).to_string(), "Anywhere"),
                    Target::NTerm(c) if r.protein_start => (end(c, "N-term"), "Protein N-term"),
                    Target::NTerm(c) => (end(c, "N-term"), "Any N-term"),
                    Target::CTerm(c) => (end(c, "C-term"), "Any C-term"),
                };
                m(&format!("{name}[{n}]-site"), site);
                m(&format!("{name}[{n}]-position"), position.into());
            }
            if n == 0 {
                m(&format!("{name}[1]"), param(none, ""));
            }
        }
    }

    /// The runs and the assays: each run, or each sample of a label. Each assay is a study variable of its own.
    fn runs(&self, out: &mut String) {
        let study = &self.study;
        let mut m = |k: &str, v: String| line(out, &["MTD".into(), k.into(), v]);
        let (method, unit) = match &study.label {
            Some(l) => l.terms(),
            None => (LABEL_FREE, AREA),
        };
        m("quantification_method", param(method, ""));
        m("protein-quantification_unit", param(unit, ""));
        m("peptide-quantification_unit", param(unit, ""));
        for (k, run) in study.runs.iter().enumerate() {
            let n = k + 1;
            m(&format!("ms_run[{n}]-format"), param(run.file_format(), ""));
            m(&format!("ms_run[{n}]-location"), location(&run.name));
            m(&format!("ms_run[{n}]-id_format"), param(run.ids, ""));
            if let Some(sha) = &run.sha256 {
                m(&format!("ms_run[{n}]-hash"), sha.clone());
                m(&format!("ms_run[{n}]-hash_method"), param(SHA, ""));
            }
        }
        for (k, name) in self.names().iter().enumerate() {
            let n = k + 1;
            let mut reagent = param(NO_LABEL, "");
            let mut runs = format!("ms_run[{n}]");
            if let (Some(l), Some(d)) = (&study.label, &self.design) {
                let s = &d.samples[k];
                let (term, value) = l.reagent(s.channel);
                reagent = param(term, value);
                let of = d.of.iter().enumerate().filter(|(_, p)| **p == s.plex);
                let of: Vec<String> = of.map(|(r, _)| format!("ms_run[{}]", r + 1)).collect();
                runs = of.join(",");
            }
            m(&format!("assay[{n}]-quantification_reagent"), reagent);
            m(&format!("assay[{n}]-ms_run_ref"), runs);
            let variable = format!("study_variable[{n}]");
            m(&format!("{variable}-assay_refs"), format!("assay[{n}]"));
            m(&format!("{variable}-description"), name.to_string());
        }
    }

    /// The columns of the amounts: the assays, then each as a study variable of one assay, which has no spread.
    fn amount_heads(&self, of: &str) -> Vec<String> {
        let n = self.columns();
        let mut out = heads(&format!("{of}_abundance_assay[#]"), n);
        for k in 1..=n {
            for what in ["", "_stdev", "_std_error"] {
                out.push(format!("{of}_abundance{what}_study_variable[{k}]"));
            }
        }
        out
    }

    fn amounts(v: &[Option<f64>]) -> Vec<String> {
        let mut out: Vec<String> = v.iter().map(|x| amount(*x)).collect();
        out.extend(
            v.iter()
                .flat_map(|x| [amount(*x), NULL.into(), NULL.into()]),
        );
        out
    }

    fn proteins_part(&self, out: &mut String) {
        let (db, runs) = (&self.study.db, self.study.runs.len());
        let mut head: Vec<String> = "PRH accession description taxid species database database_version search_engine best_search_engine_score[1]"
            .split(' ')
            .map(String::from)
            .collect();
        head.extend(heads("search_engine_score[1]_ms_run[#]", runs));
        head.extend(heads("num_psms_ms_run[#]", runs));
        head.extend(heads("num_peptides_distinct_ms_run[#]", runs));
        head.extend(heads("num_peptides_unique_ms_run[#]", runs));
        head.extend(["ambiguity_members", "modifications", "protein_coverage"].map(String::from));
        head.extend(self.amount_heads("protein"));
        head.extend(["opt_global_subset_members", "opt_global_peptides_own"].map(String::from));
        out.push('\n');
        line(out, &head);
        for g in self.listed() {
            let group = &self.found.groups[g];
            let first = group.members[0];
            let names = |of: &[u32], sep: &str| -> String {
                let all: Vec<&str> = of.iter().map(|m| self.accession(*m)).collect();
                or_null(&all.join(sep))
            };
            let mut row = vec![
                "PRT".into(),
                self.accession(first).to_string(),
                or_null(&db.all_proteins()[first as usize].description),
                NULL.into(),
                NULL.into(),
                self.study.facts.name.clone(),
                NULL.into(),
                engine(),
                format!("{:.6}", group.q.unwrap_or(1.0)),
            ];
            // the error rate is one for all the runs
            row.extend(vec![NULL.to_string(); runs]);
            let [_, spectra] = self.spectra(g);
            row.extend(spectra.iter().map(ToString::to_string));
            for own in [false, true] {
                for r in 0..runs {
                    let mine = self.ions_of[g].iter().map(|k| &self.ions[*k]);
                    let mine = mine
                        .filter(|i| i.spectra[r] > 0)
                        .filter(|i| !own || self.groups_of[i.peptide].len() == 1);
                    let mut seen: Vec<usize> = mine.map(|i| i.peptide).collect();
                    seen.dedup();
                    row.push(seen.len().to_string());
                }
            }
            row.push(names(&group.members[1..], ","));
            row.push(NULL.into());
            row.push(format!("{:.4}", self.coverage(first, &group.peptides)));
            row.extend(Self::amounts(&self.profiles[g].abundance));
            let part = self.found.explained.iter().filter(|e| e.by.contains(&g));
            let part: Vec<u32> = part.flat_map(|e| e.members.clone()).collect();
            row.push(names(&part, ";"));
            row.push(group.own.len().to_string());
            line(out, &row);
        }
    }

    /// The proteins to name with a peptide: the first of each listed group that has it, else the first that holds it.
    fn holders(&self, peptide: usize) -> (String, usize) {
        let of = &self.groups_of[peptide];
        let most = self.study.choices.protein_q;
        let first = of
            .iter()
            .find(|g| self.found.groups[**g].q.is_some_and(|q| q <= most));
        let first = first.or(of.first());
        let name = first.map_or(NULL, |g| self.accession(self.found.groups[*g].members[0]));
        (name.to_string(), usize::from(of.len() == 1))
    }

    fn ions_part(&self, out: &mut String, matches: &[Match]) {
        let (db, runs) = (&self.study.db, self.study.runs.len());
        let mut head: Vec<String> = "PEH sequence accession unique database database_version search_engine best_search_engine_score[1]"
            .split(' ')
            .map(String::from)
            .collect();
        head.extend(heads("search_engine_score[1]_ms_run[#]", runs));
        head.extend(
            "modifications retention_time retention_time_window charge mass_to_charge spectra_ref"
                .split(' ')
                .map(String::from),
        );
        head.extend(self.amount_heads("peptide"));
        out.push('\n');
        line(out, &head);
        let mut of: BTreeMap<super::study::Ion, Vec<&Match>> = BTreeMap::new();
        for m in matches {
            of.entry(super::study::ion(db, m.hit)).or_default().push(m);
        }
        for i in &self.ions {
            let (peptide, rules, charge) = &i.ion;
            let mine = of.get(&i.ion).map_or(&[][..], Vec::as_slice);
            let Some(best) = mine.iter().min_by(|a, b| a.q.total_cmp(&b.q)) else {
                continue;
            };
            let (accession, unique) = self.holders(i.peptide);
            let mut row = vec![
                "PEP".into(),
                db.sequence(*peptide, false),
                accession,
                unique.to_string(),
                self.study.facts.name.clone(),
                NULL.into(),
                engine(),
                format!("{:.6}", self.rates.peptides[self.peptides[i.peptide]].q),
            ];
            row.extend(vec![NULL.to_string(); runs]);
            row.push(self.written(best));
            let times: Vec<String> = mine
                .iter()
                .map(|m| format!("{:.2}", m.seen.rt * 60.0))
                .collect();
            row.push(times.join("|"));
            row.push(NULL.into());
            row.push(charge.to_string());
            row.push(format!("{:.6}", db.ion_mz(*peptide, rules, *charge)));
            let refs: Vec<String> = mine.iter().map(|m| self.reference(m)).collect();
            row.push(refs.join("|"));
            row.extend(Self::amounts(&i.areas));
            line(out, &row);
        }
    }

    fn reference(&self, m: &Match) -> String {
        let id = self.study.runs[m.run].spectrum_id(m.seen);
        format!("ms_run[{}]:{id}", m.run + 1)
    }

    /// The modifications of a match, with the chances of the sites the spectrum does not tell apart.
    fn written(&self, m: &Match) -> String {
        let db = &self.study.db;
        let length = db.sequence(m.hit.peptide, false).len();
        let variable = &db.settings().variable;
        let on = |rule: &ModRule| variable.iter().position(|v| v == rule);
        let mut all: Vec<String> = vec![];
        for (site, rule, fixed) in self.modifications(m.hit) {
            let copies = m
                .hit
                .spots
                .iter()
                .filter(|s| Some(s.rule) == on(rule))
                .count();
            let chances = m.sites().iter().filter(|s| Some(s.rule) == on(rule));
            let chances: Vec<&SiteChance> = chances.filter(|s| s.chance >= UNLIKELY).collect();
            let own: Vec<&SiteChance> =
                chances.iter().copied().filter(|s| s.site == site).collect();
            all.push(match (fixed, copies) {
                (false, 1) if !chances.is_empty() => sites(rule, &chances, length),
                (false, _) if !own.is_empty() => sites(rule, &own, length),
                _ => format!("{}-{}", place(site, length), code(rule)),
            });
        }
        or_null(&all.join(","))
    }

    fn spectra_part(&self, out: &mut String, matches: &[Match], to: &mut dyn FnMut(&str)) {
        let db = &self.study.db;
        let head = "PSH sequence PSM_ID accession unique database database_version search_engine search_engine_score[1] search_engine_score[2] modifications retention_time charge exp_mass_to_charge calc_mass_to_charge spectra_ref pre post start end opt_global_isotope";
        out.push('\n');
        line(out, &head.split(' ').map(String::from).collect::<Vec<_>>());
        for (k, m) in matches.iter().enumerate() {
            if out.len() > PIECE {
                to(out);
                out.clear();
            }
            let (h, sequence) = (m.hit, db.sequence(m.hit.peptide, false));
            let rules: Vec<usize> = h.spots.iter().map(|s| s.rule).collect();
            let shift = f64::from(h.isotope) * crate::elements::C13_STEP / f64::from(h.charge);
            let unique = usize::from(db.protein_numbers(h.peptide).len() == 1);
            // one line for each protein that holds it, as the format asks
            let mut last = None;
            for (protein, start) in db.starts(h.peptide) {
                if last.replace(protein) == Some(protein) {
                    continue;
                }
                let [pre, post] = self.beside(protein, start, sequence.len());
                line(
                    out,
                    &[
                        "PSM".into(),
                        sequence.clone(),
                        (k + 1).to_string(),
                        self.accession(protein).to_string(),
                        unique.to_string(),
                        self.study.facts.name.clone(),
                        NULL.into(),
                        engine(),
                        format!("{:.6}", m.q),
                        format!("{:.3}", h.score),
                        self.written(m),
                        format!("{:.2}", m.seen.rt * 60.0),
                        h.charge.to_string(),
                        format!("{:.6}", m.seen.mz),
                        format!("{:.6}", db.ion_mz(h.peptide, &rules, h.charge) + shift),
                        self.reference(m),
                        pre.to_string(),
                        post.to_string(),
                        (start + 1).to_string(),
                        (start + sequence.len()).to_string(),
                        h.isotope.to_string(),
                    ],
                );
            }
        }
    }
}
