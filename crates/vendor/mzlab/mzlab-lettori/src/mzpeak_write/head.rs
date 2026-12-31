//! The file-level metadata of the archive (`metadata` of `mzpeak_index.json`) from the head of the mzML and its run.
use mzlab_core::json::Out;
use mzlab_core::sortc::SortC as _;

use mzlab_core::mzml_validate::{is_term, term_name, Class};

use super::columns::transformation;
use super::dom::El;
use super::param::{json_list, opt, params, Param, Seen};
use super::rows::File;

/// The draft of the specification this module writes.
pub const VERSION: &str = "0.9.0";
/// The vocabularies whose release is fixed here: the PSI-MS one is the table that gives the terms their kind.
const CVS: [[&str; 4]; 2] = [
    [
        "MS",
        "Proteomics Standards Initiative Mass Spectrometry Ontology",
        "http://purl.obolibrary.org/obo/ms/4.2.6/psi-ms.obo",
        "4.2.6",
    ],
    [
        "UO",
        "Units of measurement ontology",
        "http://purl.obolibrary.org/obo/uo/releases/2026-01-16/uo.obo",
        "2026-01-16",
    ],
];

/// The parameter of the run with a start time whose offset from UTC is not known: the attribute of the mzML.
pub const LOCAL_START: &str = "startTimeStamp";

/// Whether `t` is a date and a time with their offset from UTC (RFC 3339).
fn zoned(t: &str) -> bool {
    let fits = |t: &str, form: &str| {
        t.len() == form.len()
            && t.bytes().zip(form.bytes()).all(|(c, f)| match f {
                b'0' => c.is_ascii_digit(),
                f => c == f,
            })
    };
    let Some((day, rest)) = t.split_at_checked(19) else {
        return false;
    };
    let rest = match rest.strip_prefix('.') {
        Some(r) => r.trim_start_matches(|c: char| c.is_ascii_digit()),
        None => rest,
    };
    fits(day, "0000-00-00T00:00:00")
        && (rest == "Z" || fits(rest, "+00:00") || fits(rest, "-00:00"))
}

/// The parts of the metadata as JSON texts, by key.
#[derive(Default)]
pub struct Head {
    pub parts: Vec<(&'static str, String)>,
    cvs: Vec<[String; 4]>,
    contents: Vec<Param>,
    /// The other parts of the file description, up to its source files (left open) and after them.
    sources: String,
    contacts: String,
    /// The id and the name of the mzML itself.
    mzml: [String; 2],
    /// What the run refers to when it names nothing.
    source: String,
    processing: String,
}

/// `items` as a JSON list, each one written by `one`.
fn array<T>(o: &mut Out, items: impl IntoIterator<Item = T>, mut one: impl FnMut(&mut Out, T)) {
    o.raw("[");
    for (i, x) in items.into_iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        one(o, x);
    }
    o.raw("]");
}

fn text_of(f: impl FnOnce(&mut Out)) -> String {
    let mut o = Out::default();
    f(&mut o);
    o.0
}

fn attr<'a>(e: &'a El, k: &str) -> &'a str {
    e.attr(k).unwrap_or_default()
}

/// An id that `list` does not have.
fn free(list: &[El], id: &str) -> String {
    let mut id = id.to_string();
    while list.iter().any(|e| attr(e, "id") == id) {
        id.push('_');
    }
    id
}

/// `{"id":…` with the parameters of `e`, left open.
fn object(o: &mut Out, e: &El, f: &mut File) {
    o.raw("{\"id\":").str(attr(e, "id")).raw(",\"parameters\":");
    json_list(o, &params(e, &f.groups, &mut f.seen));
}

fn refs(e: &El, list: &str) -> String {
    text_of(|o| array(o, e.items(list), |o, r| _ = o.str(attr(r, "ref"))))
}

/// The programs of the file, then mzLab (`own`) and, when a step names none, one that is not known (`lost`).
fn programs(software: &[El], own: &str, lost: Option<&String>, f: &mut File) -> String {
    f.seen.term("MS:");
    let custom = |name: &str| Param::new("MS:1000799", "custom unreleased software tool", name);
    text_of(|o| {
        array(o, software, |o, s| {
            let id = attr(s, "id");
            let mut p = params(s, &f.groups, &mut f.seen);
            // the format wants a term, and the name of a program that has none of its own
            if !p.iter().any(|p| p.acc.starts_with("MS:")) {
                p.push(custom(id));
            }
            for q in &mut p {
                if q.acc == "MS:1000799" && q.value.is_empty() {
                    q.value = id.into();
                }
            }
            o.raw("{\"id\":").str(id).raw(",\"parameters\":");
            json_list(o, &p);
            o.raw(",\"version\":").str(attr(s, "version")).raw("}");
        });
        o.0.pop();
        let mut add = |id: &str, version: &str, p: &[Param]| {
            o.raw(if o.0.len() > 1 {
                ",{\"id\":"
            } else {
                "{\"id\":"
            })
            .str(id);
            o.raw(",\"version\":").str(version).raw(",\"parameters\":");
            json_list(o, p);
            o.raw("}");
        };
        add(own, env!("CARGO_PKG_VERSION"), &[custom("mzLab")]);
        if let Some(lost) = lost {
            add(lost, "", &[custom("unknown")]);
        }
        o.raw("]");
    })
}

impl Head {
    /// Reads `<mzML>` before its run. `name` is the name of the file.
    pub fn new(e: &El, name: &str, f: &mut File) -> Head {
        let mut e = e.clone();
        e.unique_ids();
        let (e, mut h) = (&e, Head::default());
        for g in e.items("referenceableParamGroupList") {
            f.groups.insert(attr(g, "id").into(), g.kids.clone());
        }
        let cv = |c: &El| ["id", "fullName", "URI", "version"].map(|k| attr(c, k).to_string());
        h.cvs = e.items("cvList").iter().map(cv).collect();
        h.description(e, name, f);
        let software = e.items("softwareList");
        let own = free(software, "mzLab");
        let lost = free(software, "unknown");
        let mut missing = false;
        let mut used = |r: Option<&str>| -> String {
            missing |= r.is_none();
            r.unwrap_or(&lost).to_string()
        };
        let instruments = text_of(|o| {
            array(
                o,
                e.items("instrumentConfigurationList").iter().enumerate(),
                |o, (i, c)| {
                    f.instruments.insert(attr(c, "id").into(), i as i64);
                    o.raw("{\"id\":").int(i as i64).raw(",\"parameters\":");
                    json_list(o, &known(c, "MS:1000031", "instrument model", f));
                    o.raw(",\"components\":");
                    let list = c.items("componentList").iter().zip(1..);
                    array(o, list, |o, (k, order)| component(o, k, order, f));
                    let sw = c.kid("softwareRef").and_then(|r| r.attr("ref"));
                    o.raw(",\"software_id\":")
                        .str(&used(sw))
                        .raw(",\"scan_settings_id\":");
                    opt(o, attr(c, "scanSettingsRef"));
                    o.raw("}");
                },
            );
        });
        h.parts.push(("instrument_configuration_list", instruments));
        let methods = h.methods(e, &own, &mut used, f);
        h.parts.push(("data_processing_method_list", methods));
        let software = programs(software, &own, missing.then_some(&lost), f);
        h.parts.push(("software_list", software));
        h.samples_and_settings(e, f);
        h
    }

    fn samples_and_settings(&mut self, e: &El, f: &mut File) {
        let samples = text_of(|o| {
            array(o, e.items("sampleList"), |o, s| {
                object(o, s, f);
                o.raw(",\"name\":").str(attr(s, "name")).raw("}");
            });
        });
        self.parts.push(("sample_list", samples));
        let settings = text_of(|o| {
            array(o, e.items("scanSettingsList"), |o, s| {
                object(o, s, f);
                o.raw(",\"source_file_ids\":")
                    .raw(&refs(s, "sourceFileRefList"));
                o.raw(",\"targets\":");
                array(o, s.items("targetList"), |o, t| {
                    o.raw("{\"parameters\":");
                    json_list(o, &params(t, &f.groups, &mut f.seen));
                    o.raw("}");
                });
                o.raw("}");
            });
        });
        self.parts.push(("scan_settings_list", settings));
    }

    fn description(&mut self, e: &El, name: &str, f: &mut File) {
        let none = El::default();
        let d = e.kid("fileDescription").unwrap_or(&none);
        let files = d.items("sourceFileList");
        self.mzml = [free(files, "mzML"), name.into()];
        self.source = files
            .first()
            .map_or(&*self.mzml[0], |s| attr(s, "id"))
            .into();
        self.contents = d
            .kid("fileContent")
            .map_or(Vec::new(), |c| params(c, &f.groups, &mut f.seen));
        self.sources = text_of(|o| {
            array(o, files, |o, s| {
                object(o, s, f);
                o.raw(",\"name\":").str(attr(s, "name"));
                o.raw(",\"location\":").str(attr(s, "location")).raw("}");
            });
            o.0.pop();
        });
        let contacts: Vec<&El> = d.kids.iter().filter(|k| k.name == "contact").collect();
        self.contacts = text_of(|o| {
            array(o, contacts, |o, c| {
                o.raw("{\"parameters\":");
                json_list(o, &params(c, &f.groups, &mut f.seen));
                o.raw("}");
            });
        });
    }

    /// The description of the file, once it was read: `kinds` are the types of its spectra and chromatograms and `sha` is its SHA-1.
    pub fn described(&mut self, sha: &str, f: &mut File) {
        let mut contents = std::mem::take(&mut self.contents);
        let told =
            |p: &Param| is_term(&p.acc, Class::SpectrumType) || is_term(&p.acc, Class::ChromType);
        if !contents.iter().any(told) {
            // the format wants what the file holds: when the mzML does not say it, the types met
            let met = f
                .kinds
                .iter()
                .filter_map(|k| Some(Param::new(k, term_name(k)?, "")));
            contents.extend(met);
        }
        let text = text_of(|o| {
            o.raw("{\"contents\":");
            json_list(o, &contents);
            o.raw(",\"source_files\":").raw(&self.sources);
            // a derived file is one of the sources: the mzML comes after those it names
            o.raw(if self.sources.len() > 1 { "," } else { "" });
            o.raw("{\"id\":").str(&self.mzml[0]);
            o.raw(",\"parameters\":");
            let format = Param::new("MS:1000584", "mzML format", "");
            json_list(o, &[format, Param::new("MS:1000569", "SHA-1", sha)]);
            o.raw(",\"name\":").str(&self.mzml[1]);
            o.raw(",\"location\":\"\"}],\"contacts\":")
                .raw(&self.contacts)
                .raw("}");
        });
        self.parts.insert(0, ("file_description", text));
    }

    /// The data processing lists, each one with this conversion as its last step.
    fn methods(
        &mut self,
        e: &El,
        own: &str,
        used: &mut dyn FnMut(Option<&str>) -> String,
        f: &mut File,
    ) -> String {
        let step = |o: &mut Out, order: usize| {
            o.raw("{\"order\":")
                .int(order as i64)
                .raw(",\"software_id\":")
                .str(own);
            o.raw(",\"parameters\":");
            let did = Param::new("MS:1000530", "file format conversion", "");
            json_list(o, &[did, Param::new("", "conversion to mzPeak", "")]);
            o.raw("}");
        };
        let lists = e.items("dataProcessingList");
        self.processing = lists.first().map_or("mzLab", |d| attr(d, "id")).into();
        text_of(|o| {
            if lists.is_empty() {
                o.raw("[{\"id\":\"mzLab\",\"methods\":[");
                step(o, 1);
                o.raw("]}]");
                return;
            }
            array(o, lists, |o, d| {
                o.raw("{\"id\":").str(attr(d, "id")).raw(",\"methods\":[");
                // mzPeak counts the steps from 1; many mzML count them from 0
                let mut steps: Vec<&El> = d.kids.iter().collect();
                steps.retain(|m| m.name == "processingMethod");
                steps.sortc_by_key(|m| m.num("order").unwrap_or(0usize));
                for (k, m) in steps.iter().enumerate() {
                    o.raw("{\"order\":").int(k as i64 + 1);
                    o.raw(",\"software_id\":").str(&used(m.attr("softwareRef")));
                    o.raw(",\"parameters\":");
                    let mut p = params(m, &f.groups, &mut f.seen);
                    if !p.iter().any(|p| transformation(&p.acc)) {
                        // the format wants what a step did: this term says nothing more than the file
                        p.push(Param::new("MS:1000543", "data processing action", ""));
                    }
                    json_list(o, &p);
                    o.raw("},");
                }
                step(o, steps.len() + 1);
                o.raw("]}");
            });
        })
    }

    /// The run; `processing` is the default of its spectra.
    pub fn run(&mut self, r: &El, processing: Option<&str>, f: &mut File) {
        let default = r.attr("defaultInstrumentConfigurationRef");
        f.default_instrument = default
            .and_then(|d| f.instruments.get(d).copied())
            .unwrap_or(0);
        if let Some(p) = processing {
            self.processing = p.into();
        }
        let source = r.attr("defaultSourceFileRef").unwrap_or(&self.source);
        let start = attr(r, "startTimeStamp");
        let mut p = params(r, &f.groups, &mut f.seen);
        if !start.is_empty() && !zoned(start) {
            // the format wants the offset from UTC: without it the time stays as the file gives it
            p.push(Param::new("", LOCAL_START, start));
        }
        let run = text_of(|o| {
            o.raw("{\"id\":").str(attr(r, "id")).raw(",\"parameters\":");
            json_list(o, &p);
            o.raw(",\"default_instrument_configuration_id\":")
                .int(f.default_instrument);
            o.raw(",\"default_data_processing_id\":")
                .str(&self.processing);
            o.raw(",\"default_source_file_id\":").str(source);
            o.raw(",\"start_time\":");
            opt(o, if zoned(start) { start } else { "" });
            o.raw("}");
        });
        self.parts.push(("run", run));
    }

    /// The data processing that an entity need not name.
    pub fn processing(&self) -> &str {
        &self.processing
    }

    /// `cv_list`: every vocabulary with a term in the archive.
    pub fn cv_list(&self, seen: &Seen) -> String {
        text_of(|o| {
            array(o, &seen.0, |o, id| {
                let fixed = CVS.iter().find(|c| c[0] == id).map(|c| c.map(String::from));
                let given = self.cvs.iter().find(|c| c[0] == *id).cloned();
                let [_, name, uri, version] = fixed.or(given).unwrap_or_else(|| {
                    let uri = format!("http://purl.obolibrary.org/obo/{}.obo", id.to_lowercase());
                    [id.clone(), id.clone(), uri, String::new()]
                });
                let version = if version.is_empty() {
                    "unknown"
                } else {
                    &version
                };
                o.raw("{\"id\":").str(id).raw(",\"full_name\":").str(&name);
                o.raw(",\"uri\":")
                    .str(&uri)
                    .raw(",\"version\":")
                    .str(version)
                    .raw("}");
            });
        })
    }
}

fn component(o: &mut Out, k: &El, order: i64, f: &mut File) {
    let (kind, acc, name) = match k.name.as_str() {
        "source" => ("ionsource", "MS:1000008", "ionization type"),
        "analyzer" => ("analyzer", "MS:1000443", "mass analyzer type"),
        _ => ("detector", "MS:1000026", "detector type"),
    };
    o.raw("{\"component_type\":\"")
        .raw(kind)
        .raw("\",\"order\":");
    o.int(order).raw(",\"parameters\":");
    json_list(o, &known(k, acc, name, f));
    o.raw("}");
}

/// The parameters of a part of the instrument; without a term it gets `acc`, which says that the type is not known.
fn known(e: &El, acc: &str, name: &str, f: &mut File) -> Vec<Param> {
    let mut p = params(e, &f.groups, &mut f.seen);
    if !p.iter().any(|p| p.acc.starts_with("MS:")) {
        p.push(Param::new(acc, name, ""));
    }
    p
}
