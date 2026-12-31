//! The column names of a `CREATE TABLE` text.

/// Whether every column of a `CREATE TABLE` text has a type: SQLite then writes a zero as a value of no bytes, never as bytes of zero.
pub(super) fn typed(sql: &str) -> bool {
    parts(sql).iter().all(|p| p.split_whitespace().count() > 1)
}

/// The columns and the constraints between the parentheses of a `CREATE TABLE` text.
fn parts(sql: &str) -> Vec<String> {
    let Some(ap) = sql.find('(') else {
        return Vec::new();
    };
    let mut parts: Vec<String> = Vec::new();
    let (mut prof, mut cur) = (0usize, String::new());
    let mut quotes: Option<char> = None;
    for ch in sql[ap + 1..].chars() {
        if let Some(q) = quotes {
            cur.push(ch);
            if ch == q {
                quotes = None;
            }
            continue;
        }
        match ch {
            '"' | '\'' | '`' => {
                quotes = Some(ch);
                cur.push(ch);
            }
            '[' => {
                quotes = Some(']');
                cur.push(ch);
            }
            '(' => {
                prof += 1;
                cur.push(ch);
            }
            ')' if prof == 0 => break,
            ')' => {
                prof -= 1;
                cur.push(ch);
            }
            ',' if prof == 0 => parts.push(std::mem::take(&mut cur)),
            c => cur.push(c),
        }
    }
    parts.push(cur);
    parts
}

/// The names of the columns of a `CREATE TABLE` text, and which one is an `INTEGER PRIMARY KEY` (the alias of the rowid). Table constraints are skipped.
pub(super) fn columns_of(sql: &str) -> (Vec<String>, Option<usize>, Option<Vec<usize>>) {
    let parts = parts(sql);
    if parts.is_empty() {
        return (Vec::new(), None, None);
    }
    let mut names: Vec<String> = Vec::new();
    let mut alias = None;
    let mut key: Vec<String> = Vec::new();
    for p in parts {
        let t = p.trim();
        let first_one = t.split_whitespace().next().unwrap_or("");
        let up = first_one.to_ascii_uppercase();
        let tu = t.to_ascii_uppercase();
        if up == "PRIMARY" {
            if let Some(k) = primary_columns(t) {
                key = k;
            }
            continue;
        }
        if matches!(up.as_str(), "FOREIGN" | "UNIQUE" | "CHECK" | "CONSTRAINT") || t.is_empty() {
            continue;
        }
        if tu.contains("INTEGER PRIMARY KEY") && !tu.contains("DESC") {
            alias = Some(names.len());
        }
        if tu.contains("PRIMARY KEY") {
            key = vec![clean_name(first_one)];
        }
        names.push(clean_name(first_one));
    }
    // a WITHOUT ROWID table stores its primary key first, then the other columns in table order
    let order = sql.to_ascii_uppercase().contains("WITHOUT ROWID").then(|| {
        let mut o: Vec<usize> = key
            .iter()
            .filter_map(|k| names.iter().position(|n| n.eq_ignore_ascii_case(k)))
            .collect();
        o.dedup();
        let remainder: Vec<usize> = (0..names.len()).filter(|i| !o.contains(i)).collect();
        o.extend(remainder);
        o
    });
    (names, alias, order)
}

/// The columns of a table-level `PRIMARY KEY (...)` part; none when the parentheses are missing or `)` comes before `(`.
fn primary_columns(t: &str) -> Option<Vec<String>> {
    let (a, b) = (t.find('(')?, t.rfind(')')?);
    (a < b).then(|| {
        t[a + 1..b]
            .split(',')
            .map(|n| clean_name(n.trim()))
            .collect()
    })
}

fn clean_name(n: &str) -> String {
    n.trim_matches(|c| matches!(c, '"' | '\'' | '`' | '[' | ']'))
        .to_string()
}

#[cfg(test)]
mod prove {
    use super::*;

    #[test]
    fn columns_and_alias() {
        let (c, a, _) = columns_of(
            "CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL NOT NULL, \"Polarity\" CHAR(1) CHECK (Polarity IN ('+', '-')), FOREIGN KEY (Id) REFERENCES X(Id))",
        );
        assert_eq!(c, ["Id", "Time", "Polarity"]);
        assert_eq!(a, Some(0));
        assert!(typed(
            "CREATE TABLE T (Id INTEGER PRIMARY KEY, \"C0\" REAL)"
        ));
        assert!(!typed("CREATE TABLE T (Id INTEGER, C0, C1)"));
    }
}

#[cfg(test)]
mod crafted {
    use super::*;

    #[test]
    fn a_primary_part_closed_before_it_opens_gives_no_key() {
        let (c, _, _) = columns_of("CREATE TABLE T (A INTEGER, PRIMARY ) KEY (");
        assert_eq!(c, ["A"]);
    }
}
