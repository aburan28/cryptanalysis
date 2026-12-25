//! Independent finite field check of the coefficient grid, with no crate dependencies.
//! All numbers are tiny. Coefficients are stored from lowest to highest power.
use std::collections::BTreeSet;

fn compositions(n: usize, total: usize) -> Vec<Vec<usize>> {
    if n == 1 {
        return vec![vec![total]];
    }
    let mut rows = Vec::new();
    for i in 0..=total {
        for mut row in compositions(n - 1, total - i) {
            row.push(i);
            rows.push(row);
        }
    }
    rows
}
fn choose(n: usize, k: usize) -> usize {
    (0..k).fold(1, |v, i| v * (n - i) / (i + 1))
}
fn roots(m: &[usize], domain: &[usize], p: usize) -> Vec<usize> {
    let mut q = vec![1];
    for (&count, &d) in m.iter().zip(domain) {
        for _ in 0..count {
            let mut next = vec![0; q.len() + 1];
            for (i, &a) in q.iter().enumerate() {
                next[i] = (next[i] + a * (p - d)) % p;
                next[i + 1] = a;
            }
            q = next;
        }
    }
    q
}
// Horner expansion of f(d+U) in F_p[U], valid even when p divides a factorial.
fn taylor(f: &[usize], d: usize, p: usize) -> Vec<usize> {
    let mut a = vec![0; f.len()];
    for &c in f.iter().rev() {
        for i in (1..a.len()).rev() {
            a[i] = (a[i] * d + a[i - 1]) % p;
        }
        a[0] = (a[0] * d + c) % p;
    }
    a
}
fn check(p: usize, domain: &[usize], m: usize) {
    let w = domain.len();
    let ks: Vec<_> = (0..m).flat_map(|s| compositions(w, s)).collect();
    let valid: BTreeSet<_> = compositions(w, m)
        .iter()
        .map(|a| roots(a, domain, p))
        .collect();
    assert_eq!(valid.len(), choose(w + m - 1, m));
    assert_eq!(ks.len(), choose(w + m - 1, m - 1));
    let jets = |f: &[usize]| domain.iter().map(|&d| taylor(f, d, p)).collect::<Vec<_>>();
    let value = |a: &[Vec<usize>], k: &[usize]| {
        a.iter()
            .zip(k)
            .fold(1, |v, (b, &i)| v * b.get(i).copied().unwrap_or(0) % p)
    };
    // Test the homogeneous top products on polynomials of degree below m.
    for (i, ell) in ks.iter().enumerate() {
        let test = jets(&roots(ell, domain, p));
        for (j, k) in ks.iter().enumerate() {
            let v = value(&test, k);
            if i == j {
                assert_ne!(v, 0);
            }
            if j < i || k.iter().zip(ell).any(|(a, b)| a < b) {
                assert_eq!(v, 0);
            }
        }
    }
    // Enumerate even the nonsplit monic polynomials for this negative check.
    let examined = p.pow(m as u32);
    for mut z in 0..examined {
        let mut h = Vec::new();
        for _ in 0..m {
            h.push(z % p);
            z /= p;
        }
        h.push(1);
        let test = jets(&h);
        assert_eq!(ks.iter().all(|k| value(&test, k) == 0), valid.contains(&h));
    }
    println!("{p}\t{w}\t{m}\t{}\t{}\t{examined}", ks.len(), valid.len());
}
fn main() {
    println!("p\tw\tfree_coordinates\ttop_rank\tmultisets\tmonic_polynomials_checked");
    for m in 2..=6 {
        check(2, &[0, 1], m);
        check(3, &[0, 1, 2], m);
        check(5, &[0, 1, 3, 4], m);
    }
    check(7, &[0, 2, 3, 4, 6], 4);
    check(23, &[0, 1, 3, 4, 5, 6, 7, 9, 11, 12, 13, 17, 18, 19], 3);
}

#[test]
fn check_coefficient_grid() {
    main();
}
