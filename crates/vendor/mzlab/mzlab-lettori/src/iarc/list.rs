//! The processing list of a sequence: for each gas the masses of the collectors, as the labels of its ratios (`45/44`) name them, and the results the program computed for each sample.

use super::bags::{guid, having, text, value, values};
use mzlab_core::method_fields::Field;
use mzlab_core::xmltree::El;

/// What the list says of one gas.
#[derive(Default)]
pub struct Gas {
    pub name: String,
    id: String,
    /// (collector, m/z).
    pub cups: Vec<(String, f64)>,
    /// The factor of the correction for H3+, when the list applies one.
    pub h3: Option<f64>,
    /// Its results: two gases can use one identifier for different values.
    known: Vec<Known>,
}

/// A value of the results by its identifier: its name and its unit.
struct Known {
    id: String,
    name: String,
    unit: String,
}

#[derive(Default)]
pub struct List {
    pub id: String,
    pub gases: Vec<Gas>,
    /// The results of a sample, by the identifier of its task.
    results: Vec<(String, Vec<Field>)>,
}

/// The identifiers that no list declares: what they are was seen from the points.
const COMMON: [(&str, &str, &str); 3] = [
    (
        "fc86a87b-1609-4d0c-af73-a38ba17d8f6f",
        "scan of the top",
        "",
    ),
    ("f10e77d2-2947-41c1-b26c-3c58d9b42953", "height", "nA"),
    ("a043ca0a-ee0c-41c7-a04d-f6a9b79cfc92", "area", "A s"),
];
const PER_MIL: &str = "per mil";

/// The masses of a ratio, `45/44`.
fn masses(label: &str) -> Option<(f64, f64)> {
    let (a, b) = label.split_once('/')?;
    let mass = |t: &str| {
        t.trim()
            .parse::<f64>()
            .ok()
            .filter(|m| *m > 0.0 && *m < 1e4)
    };
    Some((mass(a)?, mass(b)?))
}

/// The ratios of a gas: its collectors and the names of the values computed from them.
fn ratios(bag: &El, gas: &mut Gas) {
    for r in having(bag, "NumeratorBeamChannel") {
        let label = value(r, "Label").unwrap_or_default();
        let beams = [
            value(r, "NumeratorBeamChannel"),
            value(r, "DenominatorBeamChannel"),
        ];
        if let Some((a, b)) = masses(label) {
            for (beam, m) in beams.into_iter().zip([a, b]) {
                let new = beam.filter(|b| !gas.cups.iter().any(|(c, _)| c == b));
                gas.cups.extend(new.map(|b| (b.to_string(), m)));
            }
        }
        let area = label.split('/').next().unwrap_or(label);
        for (key, name, unit) in [
            ("RatioValueGuid", format!("ratio {label}"), ""),
            ("RawDeltaValueGuid", format!("raw delta {label}"), PER_MIL),
            (
                "ReferenceRatioValueGuid",
                format!("ratio {label} of the reference"),
                "",
            ),
            ("NumeratorBeamAreaValueGuid", format!("area {area}"), "A s"),
        ] {
            gas.known.extend(value(r, key).map(|id| Known {
                id: guid(id),
                name,
                unit: unit.into(),
            }));
        }
    }
}

/// The names of the delta values of a gas: `MeasuredFieldGuid` with `Label` and `Scale`, or `MeasuredCarbonGuid` with `CarbonScale` where a gas gives two.
fn deltas(bag: &El, known: &mut Vec<Known>) {
    let mut all = Vec::new();
    bag.iter("SerialisablePropertyBag", &mut all);
    for b in all {
        for (key, id) in values(b) {
            let Some(key) = key.strip_suffix("Guid") else {
                continue;
            };
            // the longer name first: the other is its start
            let steps = [
                ("MeasuredBlankSubtracted", "blank subtracted"),
                ("Measured", "measured"),
                ("Expected", "expected"),
                ("Corrected", "corrected"),
            ];
            let step = steps
                .iter()
                .find_map(|(k, name)| Some((key.strip_prefix(k)?, *name)));
            let Some((of, step)) = step else {
                continue;
            };
            let (label, scale) = match of {
                "Field" => (value(b, "Label").unwrap_or("delta"), value(b, "Scale")),
                "Carbon" => ("δ13C", value(b, "CarbonScale")),
                "Oxygen" => ("δ18O", value(b, "OxygenScale")),
                _ => continue,
            };
            known.push(Known {
                id: guid(id),
                name: format!("{step} {label}"),
                unit: scale.map_or(PER_MIL.into(), |s| format!("{PER_MIL} vs {s}")),
            });
        }
    }
}

/// The results of one sample: the peaks of each gas, then the amounts of the elemental analyser.
fn results(task: &El, gases: &[Gas]) -> Vec<Field> {
    let mut v = Vec::new();
    let mut seen: Vec<&str> = Vec::new();
    for peak in having(task, "SpeciesIdentifier") {
        let id = guid(value(peak, "SpeciesIdentifier").unwrap_or_default());
        let Some(gas) = gases.iter().find(|g| g.id == id) else {
            continue;
        };
        seen.push(&gas.name);
        let n = seen.iter().filter(|g| **g == gas.name).count();
        let place = format!("iarc:peak {} {n}", gas.name);
        for one in having(peak, "ValueIdentifier") {
            let id = guid(value(one, "ValueIdentifier").unwrap_or_default());
            let Some(number) = value(one, "Value") else {
                continue;
            };
            let common = COMMON.iter().find(|c| c.0 == id).map(|c| (c.1, c.2));
            let own = gas.known.iter().find(|k| k.id == id);
            let named = common.or(own.map(|k| (k.name.as_str(), k.unit.as_str())));
            v.extend(named.map(|(name, unit)| Field::new(&place, name, number).unit(unit)));
        }
    }
    for e in having(task, "Element") {
        let element = value(e, "Element").unwrap_or_default();
        for (key, name, unit) in [("Area", "area", ""), ("Percent", "amount", "%")] {
            let name = format!("{element} {name}");
            v.extend(value(e, key).map(|x| Field::new("iarc:elements", &name, x).unit(unit)));
        }
    }
    v
}

impl List {
    pub fn read(root: &El) -> List {
        let mut gases = Vec::new();
        let bags = root.find("PropertyBag");
        // the bag of a gas has the collector its peaks are found on: others name a gas too
        for bag in bags.map_or(Vec::new(), |b| having(b, "DetectionBeamChannel")) {
            let Some(name) = value(bag, "Species") else {
                continue;
            };
            let on = value(bag, "ApplyH3CorrectionFactor") == Some("True");
            let h3 = value(bag, "H3CorrectionFactor").and_then(|t| t.parse().ok());
            let mut gas = Gas {
                name: name.into(),
                id: guid(value(bag, "UniqueSettingsGuid").unwrap_or_default()),
                h3: h3.filter(|_| on),
                ..Gas::default()
            };
            ratios(bag, &mut gas);
            deltas(bag, &mut gas.known);
            gases.push(gas);
        }
        let tasks = root.find("ProcessingTasks").into_iter();
        let results = tasks
            .flat_map(|t| t.findall("SerialisedProcessingTask"))
            .filter_map(|t| {
                let id = guid(text(t, "GlobalIdentifier")?);
                Some((id, results(t, &gases)))
            })
            .collect();
        List {
            id: guid(text(root, "DefinitionUniqueIdentifier").unwrap_or_default()),
            gases,
            results,
        }
    }

    pub fn gas(&self, name: &str) -> Option<&Gas> {
        self.gases.iter().find(|g| g.name == name)
    }

    /// The results of the task `id`, once: a sample is read again after another.
    pub fn results_of(&self, id: &str) -> impl Iterator<Item = &Field> {
        let mine = self.results.iter().filter(move |(t, _)| t == id);
        mine.flat_map(|(_, f)| f)
    }
}
