//! Blocks of the header of an mzML that mzLab does not interpret and carries unchanged from the file it read to the one it writes: the `contact`
//! elements of `fileDescription` and the `scanSettingsList` (acquisition targets). Each block is checked well-formed by the reader that takes it.

/// The blocks of the header kept as text, in the order of the original.
#[derive(Debug, Clone, Default)]
pub struct Opaque {
    /// Each `<contact>…</contact>`.
    pub contacts: Vec<String>,
    /// The `<scanSettingsList>…</scanSettingsList>`.
    pub scan_settings: Option<String>,
}

impl Opaque {
    /// The contacts, written after the `sourceFileList` inside `fileDescription`.
    pub(super) fn contact_text(&self) -> String {
        self.contacts.concat()
    }

    /// The `scanSettingsList` with its line end, written after `softwareList`.
    pub(super) fn settings_text(&self) -> String {
        self.scan_settings
            .as_ref()
            .map_or(String::new(), |t| format!("{t}\n"))
    }
}
