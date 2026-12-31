//! The identifications as mzIdentML 1.2 (Vizcaino et al. 2017, 10.1074/mcp.M117.068429): the accepted spectra of every run and the protein groups they prove. It has no
//! place for areas: those are in the mzTab. Decoys are not written, only counted.

use std::collections::BTreeMap;
use std::fmt::Write;

use super::terms::{enzyme, location, place, unimod, Match, Term};
use super::terms::{CHANCE, FASTA, PEPTIDE_Q, PROTEIN_Q, SHA, SPECTRUM_Q};
use super::Results;
use crate::mzmlwrite::esc;
use crate::pepsearch::{ModRule, Tolerance};
use crate::peptide::Target;

const HEAD: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<MzIdentML id="mzlab" version="1.2.0" xmlns="http://psidev.info/psi/pi/mzIdentML/1.2" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://psidev.info/psi/pi/mzIdentML/1.2 https://raw.githubusercontent.com/HUPO-PSI/mzIdentML/master/schema/mzIdentML1.2.0.xsd">
<cvList>
<cv id="PSI-MS" fullName="Proteomics Standards Initiative Mass Spectrometry Vocabularies" uri="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/>
<cv id="UNIMOD" fullName="UNIMOD" uri="http://www.unimod.org/obo/unimod.obo"/>
<cv id="UO" fullName="UNIT-ONTOLOGY" uri="https://raw.githubusercontent.com/bio-ontology-research-group/unit-ontology/master/unit.obo"/>
</cvList>
"#;

fn term(t: Term) -> String {
    format!(
        r#"<cvParam cvRef="PSI-MS" accession="{}" name="{}"/>"#,
        t.0, t.1
    )
}

fn valued(t: Term, value: impl std::fmt::Display) -> String {
    let (a, n) = t;
    format!(r#"<cvParam cvRef="PSI-MS" accession="{a}" name="{n}" value="{value}"/>"#)
}

fn user(name: &str, value: impl std::fmt::Display) -> String {
    let value = esc(&value.to_string());
    format!(r#"<userParam name="{name}" value="{value}"/>"#)
}

fn mass(v: f64) -> String {
    format!("{v:.6}")
}

/// What a modification is: its Unimod entry, or its own text.
fn what(r: &ModRule) -> String {
    match unimod(r) {
        Some(k) => format!(
            r#"<cvParam cvRef="UNIMOD" accession="UNIMOD:{}" name="{}"/>"#,
            k.id,
            esc(k.name)
        ),
        None => valued(
            ("MS:1001460", "unknown modification"),
            esc(&r.modification.tags.join("|")),
        ),
    }
}

fn tolerance(name: &str, t: Tolerance) -> String {
    let (v, unit, id) = match t {
        Tolerance::Ppm(v) => (v, "parts per million", "UO:0000169"),
        Tolerance::Da(v) => (v, "dalton", "UO:0000221"),
    };
    let one = |acc: &str, side: &str| {
        format!(
            r#"<cvParam cvRef="PSI-MS" accession="{acc}" name="{side}" value="{v}" unitCvRef="UO" unitAccession="{id}" unitName="{unit}"/>"#
        )
    };
    let (plus, minus) = (
        one("MS:1001412", "search tolerance plus value"),
        one("MS:1001413", "search tolerance minus value"),
    );
    format!("<{name}>{plus}{minus}</{name}>\n")
}

/// The file while it is written, and the numbers the ids are made of.
struct Writer<'a> {
    r: &'a Results,
    /// Written and not yet told.
    out: String,
    to: &'a mut dyn FnMut(&str),
    matches: Vec<Match<'a>>,
    /// The peptides with their modifications, by their text.
    peptides: BTreeMap<String, usize>,
}

impl Results {
    /// The study as mzIdentML 1.2.
    pub fn mzid(&self) -> String {
        let mut all = String::new();
        self.mzid_to(&mut |piece| all.push_str(piece));
        all
    }

    /// The same, a piece at a time: it takes some 13 MB for each run.
    pub fn mzid_to(&self, to: &mut dyn FnMut(&str)) {
        let matches = self.all_matches();
        let mut texts: BTreeMap<String, usize> = BTreeMap::new();
        for (k, m) in matches.iter().enumerate() {
            texts.entry(m.text.clone()).or_insert(k);
        }
        let first: Vec<usize> = texts.values().copied().collect();
        let peptides = texts.into_keys().enumerate().map(|(i, t)| (t, i)).collect();
        let mut w = Writer {
            r: self,
            out: String::from(HEAD),
            to,
            matches,
            peptides,
        };
        w.software();
        w.sequences(&first);
        w.analyses();
        w.protocols();
        w.data();
        w.out.push_str("</MzIdentML>\n");
        w.tell();
    }
}

impl Writer<'_> {
    fn tell(&mut self) {
        (self.to)(&self.out);
        self.out.clear();
    }

    fn software(&mut self) {
        let version = crate::cite::VERSION;
        let _ = write!(
            self.out,
            r#"<AnalysisSoftwareList>
<AnalysisSoftware id="mzLab" name="mzLab" version="{version}" uri="https://github.com/mzCommons/mzlab"><SoftwareName>{}</SoftwareName></AnalysisSoftware>
</AnalysisSoftwareList>
"#,
            user("mzLab", version)
        );
    }

    fn sequences(&mut self, first: &[usize]) {
        let (r, db) = (self.r, &self.r.study.db);
        let mut out = String::from("<SequenceCollection>\n");
        let mut proteins: Vec<u32> = (self.matches.iter())
            .flat_map(|m| db.protein_numbers(m.hit.peptide))
            .collect();
        crate::sortc::slice_ord(&mut proteins);
        proteins.dedup();
        for p in proteins {
            let one = &db.all_proteins()[p as usize];
            let _ = writeln!(
                out,
                r#"<DBSequence id="DB_{p}" accession="{}" searchDatabase_ref="FASTA" length="{}"><cvParam cvRef="PSI-MS" accession="MS:1001088" name="protein description" value="{}"/></DBSequence>"#,
                esc(&one.accession),
                one.sequence.len(),
                esc(&one.description)
            );
        }
        let mut places = String::new();
        for (i, k) in first.iter().enumerate() {
            let h = self.matches[*k].hit;
            let sequence = db.sequence(h.peptide, false);
            let _ = write!(
                out,
                r#"<Peptide id="PEP_{i}"><PeptideSequence>{sequence}</PeptideSequence>"#
            );
            for (site, rule, _) in r.modifications(h) {
                let at = place(site, sequence.len());
                let on = (at.checked_sub(1)).and_then(|k| sequence.get(k..k + 1));
                let on = on.map_or(String::new(), |c| format!(r#" residues="{c}""#));
                let delta = mass(rule.modification.atoms.mass());
                let _ = write!(
                    out,
                    r#"<Modification location="{at}"{on} monoisotopicMassDelta="{delta}">{}</Modification>"#,
                    what(rule)
                );
            }
            out.push_str("</Peptide>\n");
            for (protein, start) in db.starts(h.peptide) {
                let [pre, post] = r.beside(protein, start, sequence.len());
                let _ = writeln!(
                    places,
                    r#"<PeptideEvidence id="PE_{i}_{protein}_{0}" peptide_ref="PEP_{i}" dBSequence_ref="DB_{protein}" start="{0}" end="{1}" pre="{pre}" post="{post}" isDecoy="false"/>"#,
                    start + 1,
                    start + sequence.len(),
                );
            }
        }
        self.out.push_str(&out);
        self.out.push_str(&places);
        self.out.push_str("</SequenceCollection>\n");
    }

    fn analyses(&mut self) {
        let runs = 0..self.r.study.runs.len();
        let mut out = String::from("<AnalysisCollection>\n");
        for k in runs.clone() {
            let _ = writeln!(
                out,
                r#"<SpectrumIdentification id="SI_{k}" spectrumIdentificationProtocol_ref="SIP_{k}" spectrumIdentificationList_ref="SIL_{k}"><InputSpectra spectraData_ref="RUN_{k}"/><SearchDatabaseRef searchDatabase_ref="FASTA"/></SpectrumIdentification>"#
            );
        }
        out.push_str(r#"<ProteinDetection id="PD" proteinDetectionProtocol_ref="PDP" proteinDetectionList_ref="PDL">"#);
        for k in runs {
            let _ = write!(
                out,
                r#"<InputSpectrumIdentifications spectrumIdentificationList_ref="SIL_{k}"/>"#
            );
        }
        out.push_str("</ProteinDetection>\n</AnalysisCollection>\n");
        self.out.push_str(&out);
    }

    /// The rules of a kind, one entry for each residue or end they name.
    fn rules(&self, rules: &[ModRule], fixed: bool) -> String {
        let mut out = String::new();
        for r in rules {
            for t in &r.targets {
                let (residue, end) = match t {
                    Target::Residue(c) => (Some(*c), None),
                    Target::NTerm(c) if r.protein_start => (
                        *c,
                        Some(("MS:1002057", "modification specificity protein N-term")),
                    ),
                    Target::NTerm(c) => (
                        *c,
                        Some(("MS:1001189", "modification specificity peptide N-term")),
                    ),
                    Target::CTerm(c) => (
                        *c,
                        Some(("MS:1001190", "modification specificity peptide C-term")),
                    ),
                };
                let end = end.map_or(String::new(), |t| {
                    format!("<SpecificityRules>{}</SpecificityRules>", term(t))
                });
                let _ = writeln!(
                    out,
                    r#"<SearchModification fixedMod="{fixed}" massDelta="{}" residues="{}">{end}{}</SearchModification>"#,
                    mass(r.modification.atoms.mass()),
                    residue.map_or('.', char::from),
                    what(r)
                );
            }
        }
        out
    }

    fn protocols(&mut self) {
        let mut out = String::from("<AnalysisProtocolCollection>\n");
        for (k, run) in self.r.study.runs.iter().enumerate() {
            let s = &run.asked.settings;
            let kinds = [
                term(("MS:1001211", "parent mass type mono")),
                term(("MS:1001256", "fragment mass type mono")),
                term(("MS:1002491", "modification localization scoring")),
            ];
            let _ = write!(
                out,
                r#"<SpectrumIdentificationProtocol id="SIP_{k}" analysisSoftware_ref="mzLab">
<SearchType>{}</SearchType>
<AdditionalSearchParams>{}{}</AdditionalSearchParams>
"#,
                term(("MS:1001083", "ms-ms search")),
                kinds.concat(),
                user("model", crate::pepsearch::MODEL)
            );
            let mut rules = self.rules(&s.fixed, true) + &self.rules(&s.variable, false);
            for form in &s.labels {
                rules += &self.rules(form, false);
            }
            if !rules.is_empty() {
                let _ = writeln!(out, "<ModificationParams>\n{rules}</ModificationParams>");
            }
            let _ = write!(
                out,
                r#"<Enzymes><Enzyme id="ENZ_{k}" missedCleavages="{}" semiSpecific="false"><EnzymeName>{}</EnzymeName></Enzyme></Enzymes>
{}{}<Threshold>{}{}</Threshold>
</SpectrumIdentificationProtocol>
"#,
                s.missed,
                term(enzyme(s.enzyme)),
                tolerance("FragmentTolerance", s.fragment),
                tolerance("ParentTolerance", s.precursor),
                valued(("MS:1002350", "PSM-level global FDR"), run.asked.q),
                valued(
                    ("MS:1001364", "peptide sequence-level global FDR"),
                    run.asked.q
                ),
            );
        }
        let _ = write!(
            out,
            r#"<ProteinDetectionProtocol id="PDP" analysisSoftware_ref="mzLab"><AnalysisParams>{}</AnalysisParams><Threshold>{}</Threshold></ProteinDetectionProtocol>
</AnalysisProtocolCollection>
"#,
            user("model", super::MODEL),
            valued(
                ("MS:1002369", "protein group-level global FDR"),
                self.r.study.choices.protein_q
            )
        );
        self.out.push_str(&out);
    }

    fn data(&mut self) {
        let study = &self.r.study;
        let _ = write!(
            self.out,
            r#"<DataCollection>
<Inputs>
<SearchDatabase id="FASTA" location="{}" numDatabaseSequences="{}"><FileFormat>{}</FileFormat><DatabaseName>{}</DatabaseName>{}</SearchDatabase>
"#,
            location(&study.facts.name),
            study.facts.proteins,
            term(FASTA),
            user("database", &study.facts.name),
            valued(SHA, &study.facts.sha256)
        );
        for (k, run) in study.runs.iter().enumerate() {
            let _ = writeln!(
                self.out,
                r#"<SpectraData id="RUN_{k}" location="{}" name="{}"><FileFormat>{}</FileFormat><SpectrumIDFormat>{}</SpectrumIDFormat></SpectraData>"#,
                location(&run.name),
                esc(&run.name),
                term(run.file_format()),
                term(run.ids)
            );
        }
        self.out.push_str("</Inputs>\n<AnalysisData>\n");
        for k in 0..study.runs.len() {
            self.tell();
            self.spectra(k);
        }
        self.groups();
        self.out.push_str("</AnalysisData>\n</DataCollection>\n");
    }

    fn spectra(&mut self, run: usize) {
        let (r, db) = (self.r, &self.r.study.db);
        let one = &r.study.runs[run];
        let mut out = String::new();
        let _ = writeln!(
            out,
            r#"<SpectrumIdentificationList id="SIL_{run}" numSequencesSearched="{}">"#,
            db.len()
        );
        for (i, m) in self
            .matches
            .iter()
            .enumerate()
            .filter(|(_, m)| m.run == run)
        {
            let (h, pep) = (m.hit, self.peptides[m.text.as_str()]);
            let rules: Vec<usize> = h.spots.iter().map(|s| s.rule).collect();
            let shift = f64::from(h.isotope) * crate::elements::C13_STEP / f64::from(h.charge);
            let _ = write!(
                out,
                r#"<SpectrumIdentificationResult id="SIR_{i}" spectrumID="{}" spectraData_ref="RUN_{run}"><SpectrumIdentificationItem id="SII_{i}" rank="1" chargeState="{}" peptide_ref="PEP_{pep}" experimentalMassToCharge="{}" calculatedMassToCharge="{}" passThreshold="true">"#,
                esc(&one.spectrum_id(m.seen)),
                h.charge,
                mass(m.seen.mz),
                mass(db.ion_mz(h.peptide, &rules, h.charge) + shift),
            );
            for (protein, start) in db.starts(h.peptide) {
                let _ = write!(
                    out,
                    r#"<PeptideEvidenceRef peptideEvidence_ref="PE_{pep}_{protein}_{}"/>"#,
                    start + 1
                );
            }
            out += &valued(SPECTRUM_Q, format!("{:.6}", m.q));
            let peptide = r.rates.peptides[r.peptides[m.peptide]].q;
            out += &valued(PEPTIDE_Q, format!("{peptide:.6}"));
            out += &user("mzLab score", format!("{:.3}", h.score));
            if h.isotope > 0 {
                out += &user("13C of the selected peak", h.isotope);
            }
            let length = db.sequence(h.peptide, false).len();
            for s in m.sites() {
                let rule = &db.settings().variable[s.rule];
                let name = rule.modification.tags.join("|");
                let at = place(s.site, length);
                out += &user(CHANCE.1, format!("{name}@{at}:{:.3}", s.chance));
            }
            let _ = writeln!(
                out,
                r#"</SpectrumIdentificationItem><cvParam cvRef="PSI-MS" accession="MS:1000894" name="retention time" value="{:.3}" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/></SpectrumIdentificationResult>"#,
                m.seen.rt * 60.0
            );
        }
        out.push_str("</SpectrumIdentificationList>\n");
        self.out.push_str(&out);
    }

    /// The groups under the error rate asked. The proteins a group explains are in the first group that does.
    fn groups(&mut self) {
        let r = self.r;
        let mut spectra: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, m) in self.matches.iter().enumerate() {
            spectra.entry(m.peptide).or_default().push(i);
        }
        let listed = r.listed();
        let mut out = String::from("<ProteinDetectionList id=\"PDL\">\n");
        for (n, g) in listed.iter().enumerate() {
            let group = &r.found.groups[*g];
            let _ = write!(out, r#"<ProteinAmbiguityGroup id="PAG_{n}">"#);
            let same: Vec<String> = group.members.iter().map(|m| format!("PDH_{m}")).collect();
            for m in &group.members {
                let mut terms = term(("MS:1002401", "leading protein"));
                if same.len() > 1 {
                    let own = format!("PDH_{m}");
                    let others: Vec<&str> = same
                        .iter()
                        .filter(|s| **s != own)
                        .map(String::as_str)
                        .collect();
                    terms += &valued(
                        ("MS:1001594", "sequence same-set protein"),
                        others.join(" "),
                    );
                }
                let coverage = 100.0 * r.coverage(*m, &group.peptides);
                terms += &valued(
                    ("MS:1001093", "sequence coverage"),
                    format!("{coverage:.2}"),
                );
                self.hypothesis(&mut out, *m, (&group.peptides, &spectra), &terms);
            }
            let first = |e: &&super::Explained| e.by.iter().find(|k| listed.contains(k)) == Some(g);
            for e in r.found.explained.iter().filter(first) {
                let kind = match e.whole {
                    true => ("MS:1001596", "sequence sub-set protein"),
                    false => ("MS:1001598", "sequence subsumable protein"),
                };
                let by = e.by.iter().filter(|k| listed.contains(k));
                let by: Vec<String> = by
                    .map(|k| format!("PDH_{}", r.found.groups[*k].members[0]))
                    .collect();
                let terms =
                    term(("MS:1002402", "non-leading protein")) + &valued(kind, by.join(" "));
                for m in &e.members {
                    self.hypothesis(&mut out, *m, (&e.peptides, &spectra), &terms);
                }
            }
            out += &valued(("MS:1002415", "protein group passes threshold"), true);
            out += &valued(PROTEIN_Q, format!("{:.6}", group.q.unwrap_or(1.0)));
            out += &user("mzLab score", format!("{:.3}", group.score));
            out.push_str("</ProteinAmbiguityGroup>\n");
        }
        out += &valued(("MS:1002404", "count of identified proteins"), listed.len());
        out.push_str("\n</ProteinDetectionList>\n");
        self.out.push_str(&out);
    }

    fn hypothesis(
        &self,
        out: &mut String,
        protein: u32,
        (peptides, spectra): (&[usize], &BTreeMap<usize, Vec<usize>>),
        terms: &str,
    ) {
        let db = &self.r.study.db;
        let _ = write!(
            out,
            r#"<ProteinDetectionHypothesis id="PDH_{protein}" dBSequence_ref="DB_{protein}" passThreshold="true">"#
        );
        for p in peptides {
            // the forms of a peptide are peptides of their own here
            let mut forms: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
            for i in spectra.get(p).map_or(&[][..], Vec::as_slice) {
                let form = self.peptides[self.matches[*i].text.as_str()];
                forms.entry(form).or_default().push(*i);
            }
            for (form, items) in forms {
                let peptide = self.matches[items[0]].hit.peptide;
                for (_, start) in db.starts(peptide).filter(|(k, _)| *k == protein) {
                    let _ = write!(
                        out,
                        r#"<PeptideHypothesis peptideEvidence_ref="PE_{form}_{protein}_{}">"#,
                        start + 1
                    );
                    for i in &items {
                        let _ = write!(
                            out,
                            r#"<SpectrumIdentificationItemRef spectrumIdentificationItem_ref="SII_{i}"/>"#
                        );
                    }
                    out.push_str("</PeptideHypothesis>");
                }
            }
        }
        out.push_str(terms);
        out.push_str("</ProteinDetectionHypothesis>");
    }
}
