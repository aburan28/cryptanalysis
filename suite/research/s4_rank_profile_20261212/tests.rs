use super::*;

// Scalar reference on raw matrices. Recompute from scratch for every prefix.
// The tests use small primes, so a direct search gives independent inverses.
fn rank(a: &Mat, n: usize, p: u64) -> usize {
    let mut b = a.part(0, 0, a.m, n);
    let mut r = 0;
    for j in 0..n {
        let Some(k) = (r..a.m).find(|&i| b[(i, j)] != 0) else {
            continue;
        };
        let inv = (1..p).find(|&v| v * b[(k, j)] % p == 1).unwrap();
        for h in j..n {
            let z = b[(r, h)];
            b[(r, h)] = b[(k, h)] * inv % p;
            if k != r {
                b[(k, h)] = z;
            }
        }
        for i in r + 1..a.m {
            let c = b[(i, j)];
            for h in j..n {
                b[(i, h)] = (b[(i, h)] + p * p - c * b[(r, h)]) % p;
            }
        }
        r += 1;
    }
    r
}

fn check(a: Mat, p: u64) {
    let mut f = Field::new(p, 1);
    let prof = Profile::factor(&a, &mut f);
    for n in 0..=a.n {
        assert_eq!(
            rank(&a, n, p),
            prof.pivots.iter().filter(|&&j| j < n).count()
        );
    }
    let mut rows = prof.rows.clone();
    rows.sort_unstable();
    assert_eq!(rows, (0..a.m).collect::<Vec<_>>());
    let basis = a.select(&rows, &prof.pivots);
    assert_eq!(
        f.product(&prof.lower, &prof.upper),
        a.select(&prof.rows, &prof.pivots)
    );
    let coeff = prof.coefficients(&a, &mut f);
    assert_eq!(f.product(&basis, &coeff), a);
    for (k, &j) in prof.pivots.iter().enumerate() {
        for h in 0..j {
            assert_eq!(coeff[(k, h)], 0);
        }
    }
}

#[test]
fn prefix_rank_and_all_coefficients() {
    for (m, n) in [(0, 0), (0, 5), (4, 0), (1, 6), (3, 4), (4, 3)] {
        for bits in 0u32..(1 << (m * n)) {
            check(
                Mat::from_fn(m, n, |i, j| u64::from((bits >> (i * n + j)) & 1)),
                2,
            );
        }
    }
    for p in [3, 7, 23] {
        for (m, n) in [(9, 5), (6, 12), (8, 8), (7, 17), (17, 7)] {
            for k in 1..=8 {
                check(
                    Mat::from_fn(m, n, |i, j| {
                        if i % 5 == 0 || j % 4 == 0 {
                            0
                        } else {
                            ((i + 1) * (j % 6 + 1) + k * ((i * j + 1) % 7)) as u64 % p
                        }
                    }),
                    p,
                );
            }
        }
    }
}

#[test]
fn odd_and_rectangular_products() {
    for p in [2, 5, 101] {
        for (m, k, n) in [
            (3, 5, 7),
            (4, 7, 4),
            (5, 6, 4),
            (4, 6, 5),
            (0, 5, 4),
            (5, 0, 7),
            (7, 5, 0),
            (33, 39, 35),
            (70, 41, 34),
        ] {
            let a = Mat::from_fn(m, k, |i, j| ((i * 31 + j * 97 + i * j + 1) as u64) % p);
            let b = Mat::from_fn(k, n, |i, j| ((i * 19 + j * 13 + 3 * i * j + 3) as u64) % p);
            let expected = Mat::from_fn(m, n, |i, j| {
                (0..k).map(|l| a[(i, l)] * b[(l, j)]).sum::<u64>() % p
            });
            for cutoff in [2, 32] {
                let mut f = Field::new(p, cutoff);
                assert_eq!(f.product(&a, &b), expected);
                assert_eq!(f.splits > 0, m.min(k).min(n) > cutoff);
            }
        }
    }
}

#[test]
fn heads_at_the_empty_and_repeated_boundaries() {
    let cols = vec![[0, 0, 0], [0, 0, 1], [0, 1, 0], [1, 0, 0], [0, 0, 2]];
    assert_eq!(minimal_heads(&cols, &[]), vec![0]);
    assert_eq!(minimal_heads(&cols, &[0]), vec![1, 2, 3]);
    assert_eq!(minimal_heads(&cols, &[0, 1]), vec![2, 3, 4]);
    // The single grid element gives one cubic with a triple root.
    let q = vec![(vec![4, 0, 0], 1)];
    assert_eq!(evaluation::filter(&[0], &q, 7), vec![[0, 0, 0]]);
}

#[test]
fn stationary_nonunit_pivot() {
    // Second row equals twice the first over F5. Undoing pivot normalization
    // when k=r incorrectly reports rank two on this matrix.
    let a = Mat::from_fn(2, 2, |i, j| [[2, 1], [4, 2]][i][j]);
    assert_eq!(rank(&a, 2, 5), 1);
    check(a, 5);
}

#[test]
fn dense_quartic_requires_recursive_path() {
    // H(0) H(1) H(2) H(3), with H(d)=d^3-u*d^2+v*d-r.
    // Exactly the multisets meeting the first four nodes survive.
    let p = 11;
    let mut q = con(1);
    for d in 0..4 {
        let part = sub(
            &sum(
                &sub(&con(d * d * d % p), &scale(&var(0), d * d % p, p), p),
                &scale(&var(1), d, p),
                p,
            ),
            &var(2),
            p,
        );
        q = mul(&q, &part, p);
    }
    let q = external(&q);
    let pts = evaluation::filter(&[0, 1, 2, 3, 4, 5, 6, 7], &q, p);
    assert_eq!(pts.len(), 100);
    let cols = evaluation::columns(8, &q);
    assert!(!stream::allowed(pts.len(), cols.len()));
    assert!(stream::allowed(24, cols.len()));
    let mat = evaluation::matrix(&pts, 8, &cols, p);
    let a = Mat::from_fn(pts.len(), cols.len(), |i, j| mat[j][i]);
    let mut f = Field::new(p, 32);
    let prof = Profile::factor(&a, &mut f);
    let heads = minimal_heads(&cols, &prof.pivots);
    let rhs = a.select(&(0..pts.len()).collect::<Vec<_>>(), &heads);
    let coeff = prof.coefficients(&rhs, &mut f);
    let actual = emit(&f, &cols, &prof.pivots, &heads, &coeff);
    let expected = evaluation::eliminate(&cols, mat, p).0;
    assert_eq!(actual, expected);
    gb::read();
    assert_eq!(stream::solve(&pts, &cols, p).0, expected);
}
