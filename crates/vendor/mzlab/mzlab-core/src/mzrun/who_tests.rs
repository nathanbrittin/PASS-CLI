use super::*;
use crate::json::parse;
use crate::samples::Sample;

fn sha(c: char) -> String {
    c.to_string().repeat(64)
}

/// The kinds of the scan inputs `names` (alias, label, hash) in the record built with `roles` (name, hash, kind).
fn kinds(
    names: &[(&str, &str, char)],
    roles: &[(&str, char, &str)],
) -> crate::error::Result<Vec<String>> {
    let join = |f: &dyn Fn(&(&str, &str, char)) -> String| {
        names.iter().map(f).collect::<Vec<_>>().join(",")
    };
    let plan = format!(
        r#"{{"format":"mzflow/2","inputs":[{}],"steps":[]}}"#,
        join(&|(a, _, h)| format!(
            r#"{{"name":"{a}","sha256":"{}","bytes":1,"type":"raw"}}"#,
            sha(*h)
        ))
    );
    let prov = format!(
        r#"{{"schema":"prov/1","agent":{{"commit":"{}"}},"entity":{{{}}},"activity":{{}}}}"#,
        "1".repeat(40),
        join(&|(a, l, h)| format!(
            r#""file:{a}":{{"sha256":"{}","bytes":1,"type":"raw","label":"{l}"}}"#,
            sha(*h)
        ))
    );
    let roles: Vec<Sample> = roles
        .iter()
        .zip(1..)
        .map(|((n, h, kind), k)| {
            let mut s = Sample::new(n, &sha(*h), k);
            s.kind = (*kind).into();
            s
        })
        .collect();
    let text = build(&Parts {
        plan: &parse(plan.as_bytes()).unwrap(),
        prov: &parse(prov.as_bytes()).unwrap(),
        roles: &roles,
        resources: vec![],
        decisions: vec![],
        limits: vec![],
    })?;
    let rec = parse(text.as_bytes()).unwrap();
    let ins = rec.get("inputs").unwrap().arr().iter();
    Ok(ins
        .map(|i| i.get("role").unwrap().str().unwrap().to_string())
        .collect())
}

const TWO: [(&str, &str, char); 2] = [
    ("b.wiff@1", "Control 1.wiff", 'a'),
    ("b.wiff@2", "Wash #2.wiff", 'a'),
];

#[test]
fn the_samples_of_a_container_keep_their_own_role_whatever_the_order() {
    // the names of the page and of `sample table`: another extension, `_` for `#`
    let roles = [
        ("Wash _2.mzML", 'a', "blank"),
        ("Control 1.mzML", 'a', "std"),
    ];
    assert_eq!(kinds(&TWO, &roles).unwrap(), ["std", "blank"]);
    // the names of the plan, and one role for the whole container; a sample's own name wins over the container's
    let roles = [("b.wiff", 'a', "qc"), ("b.wiff@2", 'a', "blank")];
    assert_eq!(kinds(&TWO, &roles).unwrap(), ["qc", "blank"]);
}

#[test]
fn a_sample_never_takes_the_role_of_another_one() {
    let e = kinds(&TWO, &[("Control 1.wiff", 'a', "std")]).unwrap_err();
    assert_eq!(e.key, "err.mzrun.roleMissing");
    assert!(
        e.params.iter().any(|(_, v)| v == "b.wiff@2"),
        "{:?}",
        e.params
    );
}

#[test]
fn the_tie_of_two_samples_of_one_name_says_the_file_and_the_number() {
    let run = [("d/b.wiff@3", "Blank.wiff", 'a')];
    let roles = [
        ("Blank (b _1).mzML", 'a', "std"),
        ("Blank (b #3).wiff", 'a', "blank"),
    ];
    assert_eq!(kinds(&run, &roles).unwrap(), ["blank"]);
}

#[test]
fn a_renamed_file_goes_by_its_hash_and_a_copy_by_its_name() {
    let run = [("x.raw", "x.raw", 'a'), ("y.raw", "y.raw", 'a')];
    assert_eq!(kinds(&run[..1], &[("old.raw", 'a', "qc")]).unwrap(), ["qc"]);
    let roles = [("y.raw", 'a', "blank"), ("x.raw", 'a', "std")];
    assert_eq!(kinds(&run, &roles).unwrap(), ["std", "blank"]);
}

#[test]
fn a_name_with_another_hash_is_refused_with_both_hashes() {
    let e = kinds(&[("x.wiff", "x.wiff", 'a')], &[("x.wiff", 'b', "qc")]).unwrap_err();
    assert_eq!(e.key, "err.mzrun.roleHash");
    for h in ['a', 'b'] {
        assert!(e.params.iter().any(|(_, v)| *v == sha(h)), "{:?}", e.params);
    }
}
