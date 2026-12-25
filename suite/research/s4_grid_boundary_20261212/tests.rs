use super::*;

#[test]
fn universal_traces_for_all_leading_monomials() {
    // These are polynomial identities. With fewer than five field elements
    // use a root list with repetitions and make no grid-cardinality claim.
    for p in [2, 3, 7] {
        let d: Vec<_> = (0..6).map(|i| (i * 5 + 1) % p).collect();
        for i in 0..=4 {
            for j in 0..=4 - i {
                let q = P::from([
                    ([i, j, 4 - i - j], p - 1),
                    ([0, 2, 1], 1),
                    ([1, 0, 0], 1),
                    ([0; 3], 1),
                ]);
                let cols = evaluation::columns(d.len(), &external(&q));
                let mut c = Stages::default();
                let a = boundary::solve(&d, &q, p, &cols, &mut c);
                let b = direct::solve(&d, &q, p, &cols, &mut c, true);
                assert_eq!(a, b, "p={p}, i={i}, j={j}");
            }
        }
    }
}
#[test]
fn maximal_grid_matches_scalar_including_r_zero() {
    for p in [5, 7, 11] {
        let d: Vec<_> = (0..p.min(7)).rev().collect();
        for offset in 0..=d.len() - 4 {
            let q = d[offset..offset + 4]
                .iter()
                .fold(con(p - 2), |q, &v| mul(&q, &h(v, p), p));
            let ext = external(&q);
            let pts = evaluation::filter(&d, &ext, p);
            let w = d.len();
            assert_eq!(pts.len(), 2 * w * w - 4 * w + 4);
            let cols = evaluation::columns(w, &ext);
            structured::check_rows(&pts, &q, p, w, &cols);
            let out = boundary::solve(&d, &q, p, &cols, &mut Stages::default());
            check_basis(&out, &pts, w, p, &cols);
        }
    }
}
