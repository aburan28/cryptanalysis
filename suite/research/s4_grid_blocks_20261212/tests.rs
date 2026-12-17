use super::*;
fn check(d: &[u64], q: P, p: u64) {
    let w = d.len();
    let ext = external(&q);
    let pts = evaluation::filter(d, &ext, p);
    let cols = evaluation::columns(w, &ext);
    structured::check_rows(&pts, &q, p, w, &cols);
    blocks::verify(&pts, &q, w, p, &cols);
    gb::read();
    let (method, out) = selected(d, &q, p, &pts, &cols, &mut Stages::default());
    assert!(method.starts_with("selected"));
    check_basis(&out, &pts, w, p, &cols);
}

#[test]
fn arbitrary_heads_zero_rows_and_singular_prefixes() {
    for p in [5, 7] {
        let d: Vec<_> = (0..p).rev().collect();
        for i in 0..=4 {
            for j in 0..=4 - i {
                let mut q = P::from([([i, j, 4 - i - j], p - 1)]);
                check(&d, q.clone(), p);
                q.insert([0, 1, 1], 1);
                q.insert([2, 1, 0], p - 1);
                q.insert([0; 3], 2);
                check(&d, q, p);
            }
        }
    }
}

#[test]
fn four_bad_shears_and_rank_extremes() {
    let p = 7;
    let d = [0, 1, 2, 3, 4, 5];
    let mut q = con(1);
    for a in 0..4 {
        q = mul(&q, &sub(&var(1), &scale(&var(0), a, p), p), p);
    }
    check(&d, q, p);
    check(&d, target("maximal", 0, p), p);
    check(&d, target("interior", 0, p), p);
    check(
        &[0, 1, 2, 3, 4],
        P::from([([4, 0, 0], 1), ([0; 3], 33)]),
        101,
    );
    check(&[0, 1, 2, 3, 4], P::from([([4, 0, 0], 1)]), 101);
}
