//! Unit tests for `comproute` query validation and `composizione.js` form boundaries.

use super::composition_try;
use crate::routes::Query;

#[test]
fn malformed_and_extreme_composition_settings_are_rejected() {
    for q in [
        "mz=300.1&n=bogus",
        "mz=300.1&rules=bogus",
        "mz=300.1&rdb=NaN,5",
        "mz=300.1&rdb=10,2",
        "mz=300.1&isotol=NaN",
        "mz=300.1&r200=0",
        "mz=300.1&r200=-10",
        "mz=300.1&sppm=0",
        "mz=300.1&sint=-0.01",
        "mz=300.1&w=NaN,1,1",
        "mz=300.1&w=1,-1,1",
        "mz=300.1&m1=NaN",
        "mz=300.1&m2=inf",
        "mz=300.1&fppm=-1",
        "mz=300.1&minfit=NaN",
        "mz=300.1&elements=C:0-9999999999999999999",
    ] {
        assert!(composition_try(&Query::parse(q)).is_err(), "{q}");
    }
    assert!(crate::elements::parse_formula("C99999999999999999999").is_err());
    assert!(crate::elements::parse_formula("(C10000000000)10000000000").is_err());
}

#[test]
fn site_composition_form_limits_are_accepted() {
    // Exact parameter shapes built by mzlab/web/composizione.js (scoreParams + go):
    // sint, ithr, minfit: 0:100; r200, sppm, ftol, tol: >0; w0/w1/w2, m1/m2: 0:; max: 1:.
    for q in [
        "mz=180.063&ion=%5BM%2BH%5D%2B&tol=0.001&unit=ppm&max=1&n=none&rdb=-1,-1&elements=C:0-10,H:0-20,O:0-10&m1=0&m2=0&r200=1&sppm=0.001&sint=0&isotol=0&imin=0&inoise=0&w=0,0,0",
        "mz=180.063&ion=%5BM%2BH%5D%2B&tol=5&unit=ppm&max=10&n=none&rdb=-1,100&elements=C:0-10,H:0-20,O:0-10&r200=70000&sppm=3&sint=1&isotol=2&imin=100&inoise=100&fppm=0.1&w=0,2,0&minfit=100",
        "mz=180.063&ion=%5BM%2BH%5D%2B&tol=5&unit=ppm&max=10&n=none&rdb=-1,100&elements=C:0-10,H:0-20,O:0-10&r200=70000&sppm=3&sint=0&isotol=0&imin=1&inoise=1&w=1,2,1&obs=180.063:1000;181.066:80",
    ] {
        let res = composition_try(&Query::parse(q));
        assert!(res.is_ok(), "{q}: {res:?}");
    }
}
