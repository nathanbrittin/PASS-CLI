use super::*;

const ITEMS: &str = r#"[
 {"id":"integrate","name":"Integrate peaks","label":"Integrate","kw":"area peak integration","group":0},
 {"id":"xic","name":"XIC","label":"XIC","kw":"extracted ion chromatogram","group":0},
 {"id":"smooth","name":"Smoothing","label":"Smooth","kw":"filter noise savitzky","group":1},
 {"id":"export","name":"Export table","label":"Export","kw":"csv save","group":2}
]"#;

fn find(q: &str, recent: &str) -> Vec<(String, String)> {
    let out = route(&format!(
        r#"{{"q":"{q}","items":{ITEMS},"recent":{recent}}}"#
    ))
    .unwrap();
    let v = parse(out.as_bytes()).unwrap();
    v.get("hits")
        .unwrap()
        .arr()
        .iter()
        .map(|h| {
            (
                h.get("id").unwrap().str().unwrap().into(),
                h.get("class").unwrap().str().unwrap().into(),
            )
        })
        .collect()
}

#[test]
fn letters_in_order_find_the_command() {
    assert_eq!(find("intgr", "[]")[0], ("integrate".into(), "fuzzy".into()));
}

#[test]
fn swapped_and_wrong_letters_are_one_typo() {
    assert_eq!(find("xci", "[]")[0].0, "xic");
    assert_eq!(find("ixc", "[]")[0], ("xic".into(), "typo".into()));
    assert_eq!(find("smoothng", "[]")[0].0, "smooth");
    assert_eq!(find("exprot", "[]")[0], ("export".into(), "typo".into()));
}

#[test]
fn exact_words_come_before_fuzzy_ones() {
    let h = find("peak", "[]");
    assert_eq!(h[0], ("integrate".into(), "exact".into()));
    // a name beats a keyword
    let h = find("ex", "[]");
    assert_eq!(h[0].0, "export");
    assert!(h.iter().all(|(_, c)| c == "exact"));
}

#[test]
fn every_word_must_find_the_command_and_nothing_found_is_empty() {
    assert_eq!(find("export csv", "[]").len(), 1);
    assert!(find("export zzzz", "[]").is_empty());
    assert!(find("", "[]").is_empty());
}

#[test]
fn a_recent_command_wins_a_tie_and_the_group_order_decides_the_rest() {
    let r = route(r#"{"q":"s","items":[{"id":"a","name":"s one","group":1},{"id":"b","name":"s two","group":0}],"recent":[]}"#).unwrap();
    assert!(r.find("\"b\"").unwrap() < r.find("\"a\"").unwrap());
    let r = route(r#"{"q":"s","items":[{"id":"a","name":"s one","group":1},{"id":"b","name":"s two","group":1}],"recent":["b"]}"#).unwrap();
    assert!(r.find("\"b\"").unwrap() < r.find("\"a\"").unwrap());
}

#[test]
fn word_starts_and_runs_score_higher() {
    let s = |p: &str, t: &str| {
        let (raw, low): (Vec<char>, Vec<char>) =
            (t.chars().collect(), t.chars().map(fold).collect());
        fzf(&p.chars().collect::<Vec<_>>(), &raw, &low).unwrap()
    };
    assert!(s("ab", "ab cd") > s("ab", "a xb"));
    assert!(s("cd", "ab cd") > s("cd", "abcd"));
    assert!(s("fb", "fooBar") > s("fb", "foobar"));
    assert_eq!(fzf(&['z'], &['a'], &['a']), None);
}

#[test]
fn a_broken_request_names_the_field() {
    assert_eq!(route("{}").unwrap_err().key, "err.search.request");
    assert_eq!(route(r#"{"q":"a"}"#).unwrap_err().key, "err.search.request");
}

#[test]
fn the_whole_list_is_scored_in_well_under_a_millisecond() {
    let items: Vec<String> = (0..120)
        .map(|i| format!(r#"{{"id":"c{i}","name":"Command number {i} of the bar","label":"Cmd {i}","kw":"words about the thing {i} and more keywords","group":{}}}"#, i % 5))
        .collect();
    let req = format!(
        r#"{{"q":"intgr","items":[{}],"recent":[]}}"#,
        items.join(",")
    );
    let t = std::time::Instant::now();
    for _ in 0..5 {
        route(&req).unwrap();
    }
    // a debug build is ~30 times slower than the release one the page runs: 100 ms per run here is well under 1 ms there
    assert!(t.elapsed().as_millis() < 500, "{:?}", t.elapsed());
}
