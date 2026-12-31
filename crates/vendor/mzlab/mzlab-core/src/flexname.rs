//! The names of the folders of a Bruker flex (MALDI) sample (docs/agenti/bruker-flex.md): `<sample>/<spot>/<run>/[<parent>.LIFT/]1SRef/fid`, with a spot such as
//! `0_B1` (chip, row, column) or `0_R00X012Y034` (a pixel of an image). They are the only sign of where the sample starts: no file names it.

/// `0_B1`, `1_AB12`, `0_R00X012Y034`: a chip number, `_`, then letters each group followed by digits.
pub fn is_spot(part: &str) -> bool {
    let Some((chip, place)) = part.split_once('_') else {
        return false;
    };
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let ends = |a: fn(&u8) -> bool, b: fn(&u8) -> bool| {
        place.as_bytes().first().is_some_and(a) && place.as_bytes().last().is_some_and(b)
    };
    digits(chip)
        && ends(u8::is_ascii_uppercase, u8::is_ascii_digit)
        && place
            .bytes()
            .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit())
}

/// How many of the leading `parts` of the path of a file name its sample folder: those before `<spot>/<run>/`. A path that starts at the spot has the spot for
/// sample; `None` without a spot.
pub fn sample_len(parts: &[&str]) -> Option<usize> {
    let run = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    (0..parts.len().saturating_sub(2))
        .find(|&i| is_spot(parts[i]) && run(parts[i + 1]))
        .map(|i| i.max(1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_spot_is_a_chip_and_a_place() {
        for yes in ["0_B1", "1_AB12", "0_R00X012Y034"] {
            assert!(is_spot(yes), "{yes}");
        }
        for no in [
            "B1", "0_", "0_b1", "0_B", "x_B1", "0_1", "run_1", "0_B1.d", "0_B-1",
        ] {
            assert!(!is_spot(no), "{no}");
        }
    }

    #[test]
    fn the_sample_is_the_folder_above_the_spot() {
        let of = |p: &str| sample_len(&p.split('/').collect::<Vec<_>>());
        assert_eq!(of("plate/mix/0_B1/1/1SRef/fid"), Some(2));
        assert_eq!(of("mix/0_B1/2/1249.5.LIFT/1SRef/fid"), Some(1));
        assert_eq!(of("0_B1/1/1SRef/fid"), Some(1));
        assert_eq!(of("mix/0_B1/notes.txt"), None);
        assert_eq!(of("mix/1/fid"), None);
    }
}
