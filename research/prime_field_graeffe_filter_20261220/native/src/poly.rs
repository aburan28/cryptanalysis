//! Dense univariate polynomials over `F_p` with exact operation counting.

use crate::field::Fp;

/// Trim trailing zero coefficients (keeping at least one element).
pub fn trim(c: &mut Vec<u64>) {
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
}

/// Degree of `c`, or `None` for the zero polynomial.
pub fn degree(c: &[u64]) -> Option<usize> {
    (0..c.len()).rev().find(|&i| c[i] != 0)
}

/// Monic `prod (x - r_i)` built with counted arithmetic.
pub fn from_roots(f: &mut Fp, roots: &[u64]) -> Vec<u64> {
    let mut c = vec![1u64];
    for &r in roots {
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

/// Monic `prod (x - r_i)` built without counting (for candidate fixture construction).
pub fn from_roots_raw(f: &Fp, roots: &[u64]) -> Vec<u64> {
    let mut c = vec![1u64];
    for &r in roots {
        let mut next = vec![0u64; c.len() + 1];
        for i in 0..c.len() {
            next[i + 1] = f.raw_add(next[i + 1], c[i]);
            let t = f.raw_mul(c[i], r);
            next[i] = f.raw_sub(next[i], t);
        }
        c = next;
    }
    c
}

/// Dense schoolbook product.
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

/// Dense symmetric square (`n(n+1)/2` multiplications).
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

/// Dense remainder of `a` modulo monic `m` (fixed-length `deg(m)` output).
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

/// Quotient and remainder of `a` divided by monic `m`.
pub fn divrem_monic(f: &mut Fp, a: &[u64], m: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let dm = m.len() - 1;
    debug_assert_eq!(m[dm], 1, "divrem_monic requires a monic divisor");
    let mut r = a.to_vec();
    if r.len() <= dm {
        let mut rem = r;
        rem.resize(dm.max(1), 0);
        trim(&mut rem);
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

/// Monic Euclidean gcd.
pub fn gcd(f: &mut Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    trim(&mut x);
    trim(&mut y);
    while let Some(yd) = degree(&y) {
        if y[yd] != 1 {
            let iv = f.inv(y[yd]);
            for v in y.iter_mut() {
                *v = f.mul(*v, iv);
            }
        }
        let ymonic: Vec<u64> = y[..=yd].to_vec();
        let (_, r) = divrem_monic(f, &x, &ymonic);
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

/// `base^e mod m` for monic modulus `m`.
pub fn powmod(f: &mut Fp, base: &[u64], mut e: u64, m: &[u64]) -> Vec<u64> {
    let dm = m.len() - 1;
    if dm == 0 {
        return vec![0];
    }
    let mut acc = vec![0u64; dm];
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

/// Standard Graeffe squaring step via full convolution of `C(x) C(-x)`.
/// Exact multiplications: `(m + 1)^2`. Odd-index coefficients are asserted zero.
pub fn graeffe_std(f: &mut Fp, c: &[u64]) -> Option<Vec<u64>> {
    let m = c.len() - 1;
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

/// Symmetric Graeffe squaring step:
/// `d[2j] = (-1)^j c_j^2 + 2 * sum_{i < j} (-1)^i c_i c_{2j - i}`.
/// Exact multiplications: `(m + 1) + floor(m^2 / 4)`.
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
        let sq = f.mul(c[j], c[j]);
        if j % 2 == 1 {
            acc = f.sub(acc, sq);
        } else {
            acc = f.add(acc, sq);
        }
        g.push(if m % 2 == 1 { f.neg(acc) } else { acc });
    }
    g
}

/// Taylor shift `g(x + a)` by repeated synthetic division (`m(m+1)/2` multiplications).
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

/// Cold per-call `(x - c)^m` (`m(m+1)/2` multiplications).
pub fn x_minus_c_pow(f: &mut Fp, c: u64, m: usize) -> Vec<u64> {
    let roots = vec![c; m];
    from_roots(f, &roots)
}
