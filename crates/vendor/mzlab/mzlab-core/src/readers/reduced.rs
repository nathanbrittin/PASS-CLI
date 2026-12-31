//! The notice of a sample whose profile scans were read as centroids because their index would be too large (`readers_heavy`): the read is complete.

use super::Losses;

/// Key of the notice, and what it says on stderr.
pub const PROFILE_REDUCED: &str = "warn.profile.reduced";
pub(super) const PROFILE_REDUCED_TEXT: &str =
    "read as centroids, an index of every profile point would take too much disk \
     (`file convert --peaks file` writes the profile)";

impl Losses {
    /// The same read of a sample whose profile scans were read as centroids for the size of their index.
    pub fn with_reduced(self, reduced: bool) -> Losses {
        Losses { reduced, ..self }
    }
    /// The stderr lines of a read that lost nothing and still has something to say.
    pub(super) fn notices(&self, file: &std::path::Path) -> [Option<String>; 3] {
        [
            self.width_notice(file),
            self.times_notice(file),
            self.reduced_notice(file),
        ]
    }
    /// Were they? The readers modules of the site (`estesi`) never reduce a run, the engine does: what says it stays out of them.
    pub(super) fn is_reduced(&self) -> bool {
        self.reduced && !cfg!(all(target_os = "unknown", feature = "estesi"))
    }
    /// The stderr line of such a sample, none for any other.
    pub fn reduced_notice(&self, file: &std::path::Path) -> Option<String> {
        self.is_reduced().then(|| {
            format!(
                "{PROFILE_REDUCED}: {}: {PROFILE_REDUCED_TEXT}",
                file.display()
            )
        })
    }
}
