use super::*;

#[test]
fn weak_transient_wins_over_drift_and_missing_files() {
    for scale in [1. / 1024., 1., 1024.] {
        let time = [0., 1., 2., 3., 4., 5., 6., 7., 8.];
        let local = |centre: [f64; 3]| {
            let mut y = time.map(|x| scale * (2. + x));
            for (sample, extra) in y[3..6].iter_mut().zip(centre) {
                *sample += scale * extra;
            }
            measure(&time, &y, 4., 1.)
        };
        let drift = local([0.; 3]);
        let weak = local([0., 7., 1.]);
        let spike = local([0., 8., 0.]);
        assert_eq!(across_files([drift, drift]), Support::NoProminence);
        assert_eq!(across_files([drift, spike]), Support::Uncertain);
        assert_eq!(across_files([drift, None]), Support::Uncertain);
        assert_eq!(across_files([None, drift, weak]), Support::Coherent);
        assert_eq!(across_files([weak, None, drift]), Support::Coherent);
    }
}

#[test]
fn gaps_and_sparse_windows_cannot_confirm_background() {
    assert_eq!(across_files([]), Support::Uncertain);
    let times = [0., 1., 2., 3., 6., 7., 8., 9.];
    for radius in [0., 2.] {
        let evidence = measure(&times, &[2.; 8], 4., radius);
        assert_eq!(across_files([evidence]), Support::Uncertain);
    }
}
