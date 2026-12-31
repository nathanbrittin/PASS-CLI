//! What the reader of the oldest `.wiff` files asks of the container: the long headers of their streams, cut to the usual length, the mass spectrometer
//! as the first device of a method, and a stream of its own.
use super::Ole;

/// The two lengths of the header of a stream in a `.wiff` (`Ole::long_heads`).
const SHORT_HEAD: usize = 32;
const LONG_HEAD: usize = 256;

impl Ole {
    /// Adds a stream the file does not have: `has` and `read` give it, `paths_list` does not.
    pub fn add_stream(&mut self, path: String, data: Vec<u8>) {
        self.added = Some((path, data));
    }

    /// True for a `.wiff` of the first Analyst QS programs: every stream of its samples and methods starts with 256 bytes of header instead of 32.
    /// `read` gives those streams with the header cut to 32 bytes, so that every offset is the known one.
    pub fn long_heads(&self) -> bool {
        self.long_heads
    }

    /// Finds what sets this `.wiff` apart from the usual ones, so that the readers see an ordinary file.
    pub(super) fn as_usual_files(&mut self) {
        self.find_long_heads();
        self.put_spectrometer_first();
    }

    /// The table of samples says how long the headers are: its version (u32 at 4) is 0 or 1 in a file with long ones, and nothing but zeros fills them.
    fn find_long_heads(&mut self) {
        self.long_heads = self
            .read_stream("SampleSubtree/SampleTable")
            .is_some_and(|b| {
                b.get(LONG_HEAD..).is_some_and(|rest| !rest.is_empty())
                    && b.get(4).is_some_and(|v| *v < 2)
                    && b.get(SHORT_HEAD..LONG_HEAD)
                        .is_some_and(|z| z.iter().all(|x| *x == 0))
            });
    }

    /// Puts the mass spectrometer of each method at `DeviceMethod0`, where every reader looks for it. A run whose pump was set up first has the pump there and
    /// the spectrometer at `DeviceMethod1`: the two change places, so the pump too is where the usual files have it.
    fn put_spectrometer_first(&mut self) {
        const DEVICE: &str = "/DeviceMethod";
        const MS: &str = "/Period0/Experiment0/ExperimentHeader";
        let methods: Vec<(String, String)> = self
            .streams
            .iter()
            .filter_map(|(p, _)| p.strip_suffix(MS)?.split_once(DEVICE))
            .map(|(method, device)| (method.to_string(), device.to_string()))
            .collect();
        for (k, (method, device)) in methods.iter().enumerate() {
            // the first spectrometer of the method only
            if device == "0" || methods.iter().take(k).any(|(m, _)| m == method) {
                continue;
            }
            let first = format!("{method}{DEVICE}0/");
            let found = format!("{method}{DEVICE}{device}/");
            for (p, _) in &mut self.streams {
                let (from, to) = match () {
                    () if p.starts_with(&first) => (&first, &found),
                    () if p.starts_with(&found) => (&found, &first),
                    () => continue,
                };
                p.replace_range(..from.len(), to);
            }
        }
    }

    /// Cuts the header of the stream `path` to 32 bytes in a file with long ones.
    pub(super) fn trim_head(&self, path: &str, b: &mut Vec<u8>) {
        if self.long_heads
            && (path.starts_with("SampleSubtree/") || path.starts_with("MethodSubtree/"))
            && b.len() >= LONG_HEAD
        {
            b.drain(SHORT_HEAD..LONG_HEAD);
        }
    }
}
