use super::*;

fn compare(d: &[u64], q: P, p: u64) {
    let w = d.len();
    let ext = external(&q);
    let pts = evaluation::filter(d, &ext, p);
    let cols = evaluation::columns(w, &ext);
    structured::check_rows(&pts, &q, p, w, &cols);
    let expected = evaluation::eliminate(&cols, evaluation::matrix(&pts, w, &cols, p), p).0;
    gb::read();
    let mut cost = Stages::default();
    let got = structured::solve(&pts, &q, p, w, &cols, &mut cost);
    assert_eq!(got, expected);
    let (_, chosen) = selected(d, &q, p, &pts, &cols, &mut cost);
    assert_eq!(chosen, expected);
    if pts.len() == 2 * w * w - 4 * w + 4 {
        for factored in [false, true] {
            assert_eq!(
                direct::solve(d, &q, p, &cols, &mut cost, factored),
                expected
            );
        }
    }
}
#[test]
fn maximal_sets_and_scaling() {
    for p in [5, 7, 11] {
        let d: Vec<_> = (0..p.min(7)).rev().collect();
        for a in 0..=d.len() - 4 {
            let q = d[a..a + 4]
                .iter()
                .fold(con(p - 2), |f, &x| mul(&f, &h(x, p), p));
            compare(&d, q, p);
        }
    }
}
#[test]
fn every_quartic_head() {
    for p in [5, 7] {
        for i in 0..=4 {
            for j in 0..=4 - i {
                let mut q = P::from([([i, j, 4 - i - j], p - 1)]);
                compare(&[0, 1, 2, 3, 4], q.clone(), p);
                for (m, c) in [([0, 0, 0], 3), ([0, 2, 1], 1), ([3, 0, 0], p - 1)] {
                    q.insert(m, c);
                }
                compare(&[0, 1, 2, 3, 4], q, p);
            }
        }
    }
}
#[test]
fn four_bad_shears_and_a_mixed_tail() {
    let p = 7;
    let mut q = con(1);
    for c in 0..4 {
        q = mul(&q, &sub(&var(0), &scale(&var(1), c, p), p), p);
    }
    compare(&[0, 1, 2, 3, 4, 5], q.clone(), p);
    compare(&[0, 1, 2, 3, 4, 5], sum(&q, &var(2), p), p);
}
#[test]
fn empty_and_single_multiset() {
    let p = 101;
    for a in [0, 33] {
        let q = P::from([([4, 0, 0], 1), ([0, 0, 0], a)])
            .into_iter()
            .filter(|&(_, v)| v != 0)
            .collect();
        let pts = evaluation::filter(&[0, 1, 2, 3, 4], &external(&q), p);
        assert_eq!(pts.len(), usize::from(a == 0));
        compare(&[0, 1, 2, 3, 4], q, p);
    }
}
