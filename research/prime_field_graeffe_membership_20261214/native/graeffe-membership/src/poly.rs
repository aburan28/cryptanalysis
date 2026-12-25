//! Univariate polynomials over `F_p`, with every field operation counted.
//!
//! Coefficients are little-endian: `c[i]` multiplies `x^i`. A "monic polynomial of degree `m`"
//! is stored with exactly `m + 1` coefficients and `c[m] == 1`.
//!
//! # Dense counting
//!
//! No routine below inspects a coefficient's **value** to skip work: a product with a zero
//! coefficient is computed and charged like any other (`PROTOCOL.md` section 2, "the full
//! coefficient convolution"). With value-dependent skips the count would depend on the planted
//! structure of the input (for `t = 1` every root lies in a two-element `V`, so half the
//! coefficients of `C` vanish) and the A-versus-B comparison would measure that structure, not
//! the algorithms. Degree-dependent control flow (the Euclidean loop of `gcd`, making a polynomial
//! monic) is algorithmic and is kept.

use crate::field::Fp;

/// Trim trailing zero coefficients (keeping at least one).
pub fn trim(c: &mut Vec<u64>) {
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
}

/// Degree, with the zero polynomial reported as `None`.
pub fn degree(c: &[u64]) -> Option<usize> {
    (0..c.len()).rev().find(|&i| c[i] != 0)
}

/// Monic `prod (x - r_i)`, built with counted arithmetic.
pub fn from_roots(f: &mut Fp, roots: &[u64]) -> Vec<u64> {
    let mut c = vec![1u64];
    for &r in roots {
        // multiply by (x - r)
        let mut next = vec![0u64; c.len() + 1];
        for i in 0..c.len() {
            next[i + 1] = f.add(next[i + 1], c[i]);
            let t = f.mul(c[i], r);
            next[i] = f.sub(next[i], t);
        }
        c = next;
    }
    c
}

/// Schoolbook product.
pub fn mul(f: &mut Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            let t = f.mul(ai, bj);
            out[i + j] = f.add(out[i + j], t);
        }
    }
    out
}

/// Square, exploiting symmetry: the cross terms are computed once and doubled. This is
/// value-independent (it is the same work for every input), so it is the strongest form of the
/// squaring step, and is used by the `qring` baseline so the baseline is not handicapped
/// (`PROTOCOL.md` section 2).
pub fn square(f: &mut Fp, a: &[u64]) -> Vec<u64> {
    let n = a.len();
    let mut out = vec![0u64; 2 * n - 1];
    for i in 0..n {
        let sq = f.mul(a[i], a[i]);
        out[2 * i] = f.add(out[2 * i], sq);
        for j in (i + 1)..n {
            let t = f.mul(a[i], a[j]);
            let t2 = f.add(t, t);
            out[i + j] = f.add(out[i + j], t2);
        }
    }
    out
}

/// Reduce `a` modulo the monic `m` in place of a division: no inversion is needed.
pub fn rem_monic(f: &mut Fp, a: &[u64], m: &[u64]) -> Vec<u64> {
    let dm = m.len() - 1;
    debug_assert_eq!(m[dm], 1, "rem_monic requires a monic modulus");
    let mut r = a.to_vec();
    if r.len() <= dm {
        r.resize(dm.max(1), 0);
        return r;
    }
    for i in (dm..r.len()).rev() {
        let coeff = r[i];
        r[i] = 0;
        for j in 0..dm {
            let t = f.mul(coeff, m[j]);
            r[i - dm + j] = f.sub(r[i - dm + j], t);
        }
    }
    r.truncate(dm);
    if r.is_empty() {
        r.push(0);
    }
    r
}

/// Quotient and remainder by a monic divisor.
pub fn divrem_monic(f: &mut Fp, a: &[u64], m: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let dm = m.len() - 1;
    debug_assert_eq!(m[dm], 1, "divrem_monic requires a monic divisor");
    let mut r = a.to_vec();
    if r.len() <= dm {
        let mut rem = r;
        rem.resize(dm.max(1), 0);
        return (vec![0], rem);
    }
    let mut q = vec![0u64; r.len() - dm];
    for i in (dm..r.len()).rev() {
        let coeff = r[i];
        q[i - dm] = coeff;
        r[i] = 0;
        for j in 0..dm {
            let t = f.mul(coeff, m[j]);
            r[i - dm + j] = f.sub(r[i - dm + j], t);
        }
    }
    r.truncate(dm.max(1));
    trim(&mut q);
    trim(&mut r);
    (q, r)
}

/// Monic gcd (the zero polynomial is handled by returning the other argument, made monic).
pub fn gcd(f: &mut Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    trim(&mut x);
    trim(&mut y);
    while degree(&y).is_some() {
        let yd = degree(&y).unwrap();
        // Make y monic so the remainder step needs no inversion inside the loop body.
        if y[yd] != 1 {
            let iv = f.inv(y[yd]);
            for v in y.iter_mut() {
                *v = f.mul(*v, iv);
            }
        }
        let r = {
            let ymonic: Vec<u64> = y[..=yd].to_vec();
            let (_, r) = divrem_monic(f, &x, &ymonic);
            r
        };
        x = y;
        y = r;
        trim(&mut x);
        trim(&mut y);
    }
    if let Some(d) = degree(&x) {
        if x[d] != 1 {
            let iv = f.inv(x[d]);
            for v in x.iter_mut() {
                *v = f.mul(*v, iv);
            }
        }
        x.truncate(d + 1);
    }
    x
}

/// `base^e mod m` for a monic modulus `m`.
pub fn powmod(f: &mut Fp, base: &[u64], mut e: u64, m: &[u64]) -> Vec<u64> {
    let dm = m.len() - 1;
    let mut acc = vec![0u64; dm];
    if dm == 0 {
        return vec![0];
    }
    acc[0] = 1;
    let mut b = rem_monic(f, base, m);
    while e > 0 {
        if e & 1 == 1 {
            let t = mul(f, &acc, &b);
            acc = rem_monic(f, &t, m);
        }
        e >>= 1;
        if e > 0 {
            let t = square(f, &b);
            b = rem_monic(f, &t, m);
        }
    }
    acc
}

/// One **Graeffe squaring step** exactly as `PROTOCOL.md` section 2 specifies arm A:
/// the full coefficient convolution of `C(x) C(-x)`, with the odd-index coefficients
/// **asserted** zero rather than assumed, then `G[j] = (-1)^m d[2j]`.
///
/// Returns `None` if an odd-index coefficient is nonzero (an implementation defect; never
/// observed for a well-formed input, and asserted in the unit tests).
pub fn graeffe_full(f: &mut Fp, c: &[u64]) -> Option<Vec<u64>> {
    let m = c.len() - 1;
    // C(-x): coefficient i carries (-1)^i.
    let mut cneg = c.to_vec();
    for (i, v) in cneg.iter_mut().enumerate() {
        if i % 2 == 1 {
            *v = f.neg(*v);
        }
    }
    let d = mul(f, c, &cneg);
    for (i, &v) in d.iter().enumerate() {
        if i % 2 == 1 && v != 0 {
            return None;
        }
    }
    let mut g = Vec::with_capacity(m + 1);
    for j in 0..=m {
        let v = d[2 * j];
        g.push(if m % 2 == 1 { f.neg(v) } else { v });
    }
    Some(g)
}

/// The same Graeffe step computed from the **symmetric recurrence**
/// `d[2j] = (-1)^j c_j^2 + 2 * sum_{i<j} (-1)^i c_i c_{2j-i}`, which halves the work twice
/// over the full convolution. Reported as the additional arm `graeffe_sym`; its verdict must
/// equal `graeffe_full`'s on every sample.
pub fn graeffe_sym(f: &mut Fp, c: &[u64]) -> Vec<u64> {
    let m = c.len() - 1;
    let mut g = Vec::with_capacity(m + 1);
    for j in 0..=m {
        let n = 2 * j;
        let lo = n.saturating_sub(m);
        let mut acc = 0u64;
        let mut i = lo;
        while i < j {
            let t = f.mul(c[i], c[n - i]);
            let t2 = f.add(t, t);
            if i % 2 == 1 {
                acc = f.sub(acc, t2);
            } else {
                acc = f.add(acc, t2);
            }
            i += 1;
        }
        if j >= lo && j <= m && n - j <= m {
            let sq = f.mul(c[j], c[j]);
            if j % 2 == 1 {
                acc = f.sub(acc, sq);
            } else {
                acc = f.add(acc, sq);
            }
        }
        g.push(if m % 2 == 1 { f.neg(acc) } else { acc });
    }
    g
}

/// Taylor shift: the coefficients of `g(x + a)`, by repeated synthetic division.
pub fn taylor_shift(f: &mut Fp, g: &[u64], a: u64) -> Vec<u64> {
    let n = g.len();
    let mut out = vec![0u64; n];
    let mut cur = g.to_vec();
    for item in out.iter_mut().take(n) {
        let d = cur.len() - 1;
        if d == 0 {
            *item = cur[0];
            break;
        }
        let mut q = vec![0u64; d];
        q[d - 1] = cur[d];
        for j in (0..d - 1).rev() {
            let t = f.mul(a, q[j + 1]);
            q[j] = f.add(cur[j + 1], t);
        }
        let t = f.mul(a, q[0]);
        *item = f.add(cur[0], t);
        cur = q;
    }
    out
}

/// Evaluate at a point (Horner).
pub fn eval(f: &mut Fp, c: &[u64], x: u64) -> u64 {
    let mut acc = 0u64;
    for &v in c.iter().rev() {
        acc = f.mul(acc, x);
        acc = f.add(acc, v);
    }
    acc
}

/// `(x - c)^m`, monic of degree `m`, built with counted arithmetic.
pub fn x_minus_c_pow(f: &mut Fp, c: u64, m: usize) -> Vec<u64> {
    let roots = vec![c; m];
    from_roots(f, &roots)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p_small() -> Fp {
        Fp::new(12289)
    }

    #[test]
    fn from_roots_builds_the_expected_monic_polynomial() {
        let mut f = p_small();
        // (x-1)(x-2) = x^2 - 3x + 2
        let c = from_roots(&mut f, &[1, 2]);
        assert_eq!(c, vec![2, 12289 - 3, 1]);
        for r in [1u64, 2] {
            assert_eq!(eval(&mut f, &c, r), 0);
        }
    }

    #[test]
    fn rem_monic_agrees_with_divrem() {
        let mut f = p_small();
        let a = vec![5, 4, 3, 2, 1];
        let m = from_roots(&mut f, &[7, 9]);
        let r1 = rem_monic(&mut f, &a, &m);
        let (q, r2) = divrem_monic(&mut f, &a, &m);
        let mut r1t = r1.clone();
        trim(&mut r1t);
        assert_eq!(r1t, r2);
        // a == q*m + r
        let qm = mul(&mut f, &q, &m);
        let mut recon = vec![0u64; a.len().max(qm.len()).max(r2.len())];
        for (i, v) in qm.iter().enumerate() {
            recon[i] = f.add(recon[i], *v);
        }
        for (i, v) in r2.iter().enumerate() {
            recon[i] = f.add(recon[i], *v);
        }
        trim(&mut recon);
        let mut at = a.clone();
        trim(&mut at);
        assert_eq!(recon, at);
    }

    #[test]
    fn graeffe_squares_the_roots() {
        let mut f = p_small();
        for roots in [
            vec![1u64, 2],
            vec![3, 5, 7],
            vec![11, 13, 17, 19],
            vec![2, 2, 5],
            vec![100, 200, 300, 400, 500],
        ] {
            let c = from_roots(&mut f, &roots);
            let g = graeffe_full(&mut f, &c).expect("odd coefficients must vanish");
            let squared: Vec<u64> = roots.iter().map(|&r| f.raw_mul(r, r)).collect();
            let want = from_roots(&mut f, &squared);
            assert_eq!(g, want, "roots {roots:?}");
        }
    }

    #[test]
    fn graeffe_sym_equals_graeffe_full() {
        let mut f = p_small();
        let mut rng = crate::hash::SplitMix64::from_state(7);
        for m in 1..=9usize {
            for _ in 0..40 {
                let c: Vec<u64> = (0..m).map(|_| rng.below(12289)).chain([1]).collect();
                let a = graeffe_full(&mut f, &c).expect("odd coefficients must vanish");
                let b = graeffe_sym(&mut f, &c);
                assert_eq!(a, b, "m={m} c={c:?}");
            }
        }
    }

    #[test]
    fn graeffe_sym_is_cheaper_than_the_full_convolution() {
        let mut f = p_small();
        let c: Vec<u64> = (0..8).map(|i| 3 + i as u64).chain([1]).collect();
        f.reset();
        let _ = graeffe_full(&mut f, &c);
        let full = f.snapshot().mul;
        f.reset();
        let _ = graeffe_sym(&mut f, &c);
        let sym = f.snapshot().mul;
        assert!(sym * 2 < full, "sym={sym} full={full}");
    }

    #[test]
    fn taylor_shift_matches_evaluation() {
        let mut f = p_small();
        let g = vec![7u64, 3, 11, 1];
        for a in [2u64, 5, 12288] {
            let s = taylor_shift(&mut f, &g, a);
            for x in [0u64, 1, 4, 100, 9999] {
                let lhs = eval(&mut f, &s, x);
                let shifted = f.raw_add(x, a);
                let rhs = eval(&mut f, &g, shifted);
                assert_eq!(lhs, rhs, "a={a} x={x}");
            }
        }
    }

    #[test]
    fn dickson_step_maps_roots_to_r2_minus_2() {
        let mut f = p_small();
        let roots = vec![4u64, 9, 25];
        let c = from_roots(&mut f, &roots);
        let g = graeffe_full(&mut f, &c).unwrap();
        let h = taylor_shift(&mut f, &g, 2);
        let want: Vec<u64> = roots
            .iter()
            .map(|&r| f.raw_sub(f.raw_mul(r, r), 2))
            .collect();
        assert_eq!(h, from_roots(&mut f, &want));
    }

    #[test]
    fn powmod_matches_repeated_multiplication() {
        let mut f = p_small();
        let m = from_roots(&mut f, &[3, 11, 29]);
        let x = vec![0u64, 1];
        let got = powmod(&mut f, &x, 20, &m);
        let mut want = vec![1u64, 0, 0];
        for _ in 0..20 {
            let t = mul(&mut f, &want, &x);
            want = rem_monic(&mut f, &t, &m);
        }
        assert_eq!(got, want);
    }

    #[test]
    fn gcd_finds_the_common_factor() {
        let mut f = p_small();
        let a = from_roots(&mut f, &[2, 3, 5]);
        let b = from_roots(&mut f, &[3, 5, 7]);
        let g = gcd(&mut f, &a, &b);
        let want = from_roots(&mut f, &[3, 5]);
        assert_eq!(g, want);
    }

    #[test]
    fn square_matches_mul() {
        let mut f = p_small();
        let mut rng = crate::hash::SplitMix64::from_state(11);
        for n in 1..=10usize {
            let a: Vec<u64> = (0..n).map(|_| rng.below(12289)).collect();
            assert_eq!(square(&mut f, &a), mul(&mut f, &a, &a));
        }
    }

    #[test]
    fn counts_are_dense_and_value_independent() {
        // The closed-form costs the report cites, enforced: they must not depend on any
        // coefficient's value (PROTOCOL.md section 2, "full coefficient convolution").
        let mut f = p_small();
        for m in 1..=8usize {
            let dense: Vec<u64> = (0..m).map(|i| 3 + i as u64).chain([1]).collect();
            let mut zeros = vec![0u64; m];
            zeros.push(1);

            f.reset();
            let _ = graeffe_full(&mut f, &dense).unwrap();
            let a = f.snapshot();
            f.reset();
            let _ = graeffe_full(&mut f, &zeros).unwrap();
            let b = f.snapshot();
            assert_eq!((a.mul, a.add), (b.mul, b.add), "graeffe_full m={m}");
            assert_eq!(a.mul, ((m + 1) * (m + 1)) as u64, "graeffe_full m={m}");

            f.reset();
            let _ = graeffe_sym(&mut f, &dense);
            let a = f.snapshot();
            f.reset();
            let _ = graeffe_sym(&mut f, &zeros);
            let b = f.snapshot();
            assert_eq!((a.mul, a.add), (b.mul, b.add), "graeffe_sym m={m}");
            assert_eq!(a.mul, ((m + 1) + m * m / 4) as u64, "graeffe_sym m={m}");

            f.reset();
            let _ = taylor_shift(&mut f, &dense, 2);
            assert_eq!(f.snapshot().mul, (m * (m + 1) / 2) as u64, "taylor_shift m={m}");

            let low: Vec<u64> = (0..m).map(|i| 5 + i as u64).collect();
            f.reset();
            let _ = mul(&mut f, &low, &low);
            assert_eq!(f.snapshot().mul, (m * m) as u64, "mul m={m}");
            f.reset();
            let _ = square(&mut f, &low);
            assert_eq!(f.snapshot().mul, (m * (m + 1) / 2) as u64, "square m={m}");
        }
    }

    #[test]
    fn rem_monic_of_a_square_costs_m_times_m_minus_one() {
        // Exactly the quotient-ring tower's reduction: a degree-(2m-2) product reduced by the monic C.
        let mut f = p_small();
        for m in 2..=8usize {
            let c: Vec<u64> = (0..m).map(|i| 3 + i as u64).chain([1]).collect();
            let r: Vec<u64> = (0..m).map(|i| 9 + i as u64).collect();
            let s = square(&mut f, &r);
            assert_eq!(s.len(), 2 * m - 1);
            f.reset();
            let _ = rem_monic(&mut f, &s, &c);
            assert_eq!(f.snapshot().mul, (m * (m - 1)) as u64, "m={m}");
        }
    }
}
