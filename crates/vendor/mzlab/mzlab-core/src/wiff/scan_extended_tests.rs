use super::{mrm_cols, Mrm};

fn block(v: &[f32]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

// a skip count that saturates the position, followed by a point, is an error and not an overflow
#[test]
fn sparse_block_with_a_saturating_skip_is_an_error() {
    let mut b = block(&[-4.01, -1.0e30, 5.0, 6.0]);
    let n = b.len();
    assert!(matches!(mrm_cols(&mut b, n as u64, 0, n), Ok(Mrm::Damaged)));
}

fn cols(v: &[f32]) -> Option<(usize, Vec<(usize, f64)>)> {
    let mut b = block(v);
    let n = b.len();
    match mrm_cols(&mut b, n as u64, 0, n).ok()? {
        Mrm::Read(c) => Some((c.width, c.points)),
        _ => None,
    }
}

// 4 transitions: a cps, a run of two zeros, a cps; the zeros only move the position
#[test]
fn sparse_block_keeps_the_place_after_a_zero_run() {
    assert_eq!(
        cols(&[-4.01, 7.0, -2.01, 9.0]),
        Some((4, vec![(0, 7.0), (3, 9.0)]))
    );
    // a block that ends short of its transitions, a width below one and a dense block
    assert_eq!(cols(&[-4.01, 7.0, -1.01]), None);
    assert_eq!(cols(&[-0.01, 7.0]), None);
    assert_eq!(cols(&[3.0, 4.0]), Some((2, vec![(0, 3.0), (1, 4.0)])));
    // a dense block whose first cps is negative noise, not of the `-(N + 0.01)` shape, stays dense
    assert_eq!(cols(&[-0.5, 7.0]), Some((2, vec![(0, -0.5), (1, 7.0)])));
    assert_eq!(cols(&[-4.0, 7.0]), Some((2, vec![(0, -4.0), (1, 7.0)])));
}

// a Triple Quad 7500 opens the block with `-(N + 0.02)`: a measured zero is written (it is a point), only the transitions out of their windows are a run
#[test]
fn a_sparse_block_of_a_triple_quad_7500_is_read_as_one() {
    assert_eq!(
        cols(&[-6.02, 0.0, -2.01, 9.0, -2.01]),
        Some((6, vec![(0, 0.0), (3, 9.0)]))
    );
    for n in [1u16, 37, 213, 1500, 30000] {
        assert_eq!(
            cols(&[-(f32::from(n) + 0.02), -(f32::from(n) + 0.01)]),
            Some((usize::from(n), vec![]))
        );
    }
    // noise near that number is not a head
    assert_eq!(
        cols(&[-6.021, 7.0]),
        Some((2, vec![(0, f64::from(-6.021f32)), (1, 7.0)]))
    );
}
