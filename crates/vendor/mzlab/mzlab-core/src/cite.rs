//! The citation of mzLab, written ONCE for every output that carries it: the CLI (`mzlab-cli` `citation.rs` re-exports it) and the pages the engine renders on the
//! site, in the app and from the CLI (the feature card), so the three print the same line. `DOI` here and `doi` in `CITATION.cff` are the same concept DOI.

/// The repository the software is cited by.
pub const URL: &str = "https://github.com/mzCommons/mzlab";
/// The concept DOI on Zenodo: it always resolves to the newest release (never invent a DOI).
pub const DOI: Option<&str> = Some("10.5281/zenodo.24946752");
/// The version of this build (the workspace version, the same in every crate).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// The version a build prints for citation and provenance: a release build `1.2.3`; any other build `1.2.3+abc1234` (SemVer build metadata: the first 7 characters
/// of its commit), or `1.2.3+dev` when it knew no commit. The caller supplies commit and flag (CLI `build.rs`, app, site `version.js`): the engine never reads
/// a commit, so the `.wasm` bytes stay the same at every commit.
pub fn build_version(commit: Option<&str>, release: bool) -> String {
    match (release, commit.filter(|c| !c.is_empty())) {
        (true, _) => VERSION.to_string(),
        (false, Some(c)) => format!("{VERSION}+{}", &c[..7.min(c.len())]),
        (false, None) => format!("{VERSION}+dev"),
    }
}

/// `mzLab 1.2.3, https://github.com/mzCommons/mzlab, DOI: 10.5281/zenodo.24946752` for the plain version of this build.
pub fn text() -> String {
    text_for(VERSION)
}

/// The same line for a display version (`build_version`); an empty one is the plain version.
pub fn text_for(version: &str) -> String {
    let v = if version.is_empty() { VERSION } else { version };
    format!("mzLab {v}, {URL}, DOI: {}", DOI.unwrap_or("none"))
}

/// The `<metadata>` block every SVG of the engine carries (creator, DOI, source), plain text, the same bytes in the site, the app and the CLI. No date, commit or
/// version: the DOI is the concept DOI of every release, so a figure and its saved copies stay byte-stable across releases (the page adds its own fields to the images it writes).
pub fn svg_metadata() -> String {
    let doi = DOI
        .map(|d| format!("<mzlab:doi>{d}</mzlab:doi>"))
        .unwrap_or_default();
    format!(
        "<metadata xmlns:mzlab=\"{URL}\"><mzlab:software>mzLab</mzlab:software>{doi}<mzlab:source-code>{URL}</mzlab:source-code></metadata>"
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dev_builds_name_their_commit_and_releases_do_not() {
        let c = Some("0123456789abcdef0123456789abcdef01234567");
        assert_eq!(build_version(c, true), VERSION);
        assert_eq!(build_version(c, false), format!("{VERSION}+0123456"));
        assert_eq!(build_version(None, false), format!("{VERSION}+dev"));
        assert_eq!(text_for(""), text());
        assert!(text_for("1.2.3+abc1234").starts_with("mzLab 1.2.3+abc1234, "));
    }
}
