#![forbid(unsafe_code)]

use crate::stats::SplitMix64;

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mod_i64(x: i64, p: u64) -> u64 {
    let r = (x as i128).rem_euclid(p as i128);
    r as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc: u64 = 1 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Polynomial over F_p stored little-endian (index i = coeff of x^i), normalized.
fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

fn poly_mul_mod(a: &[u64], b: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut prod = vec![0u64; a.len() + b.len() - 1];
    for (i, &ca) in a.iter().enumerate() {
        if ca == 0 {
            continue;
        }
        for (j, &cb) in b.iter().enumerate() {
            prod[i + j] = mod_add(prod[i + j], mod_mul(ca, cb, p), p);
        }
    }
    poly_rem(&prod, m, p)
}

fn poly_rem(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let dm = m.len() - 1;
    let inv_lc = mod_inv(m[dm], p).expect("monic/nonzero leading coeff");
    while r.len() >= m.len() {
        let shift = r.len() - m.len();
        let factor = mod_mul(*r.last().unwrap(), inv_lc, p);
        for (i, &cm) in m.iter().enumerate() {
            let sub = mod_mul(factor, cm, p);
            r[shift + i] = mod_sub(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem(&a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lc) = a.last() {
        let inv = mod_inv(lc, p).unwrap();
        for c in &mut a {
            *c = mod_mul(*c, inv, p);
        }
    }
    a
}

fn poly_pow_mod(base: &[u64], mut exp: u64, m: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut cur = poly_rem(base, m, p);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_mul_mod(&acc, &cur, m, p);
        }
        cur = poly_mul_mod(&cur, &cur, m, p);
        exp >>= 1;
    }
    acc
}

/// Find all distinct F_p-rational roots of polynomial f(x) over odd prime p via Cantor-Zassenhaus.
pub fn poly_roots_fp(f_in: &[u64], p: u64) -> Vec<u64> {
    let mut f = f_in.to_vec();
    poly_trim(&mut f);
    if f.len() <= 1 {
        return Vec::new();
    }
    // Compute g = gcd(f, x^p - x)
    let xp = poly_pow_mod(&[0, 1], p, &f, p);
    let mut xpx = xp;
    if xpx.len() < 2 {
        xpx.resize(2, 0);
    }
    xpx[1] = mod_sub(xpx[1], 1, p);
    poly_trim(&mut xpx);
    let g = poly_gcd(f, xpx, p);
    if g.len() <= 1 {
        return Vec::new();
    }

    let mut roots = Vec::new();
    let mut stack = vec![g];
    let mut rng = SplitMix64::new(p ^ 0x435a_524f_4f54_5321);
    let mut iter_cap = 0usize;
    while let Some(poly) = stack.pop() {
        iter_cap += 1;
        if iter_cap > 2000 {
            break;
        }
        let deg = poly.len() - 1;
        if deg == 0 {
            continue;
        }
        if deg == 1 {
            let root = mod_neg(mod_mul(poly[0], mod_inv(poly[1], p).unwrap(), p), p);
            roots.push(root);
            continue;
        }
        if deg == 2 {
            // x^2 + b x + c = 0 (poly is monic)
            let inv_lc = mod_inv(poly[2], p).unwrap();
            let b = mod_mul(poly[1], inv_lc, p);
            let c = mod_mul(poly[0], inv_lc, p);
            let disc = mod_sub(mod_mul(b, b, p), mod_mul(4 % p, c, p), p);
            if let Some(sd) = mod_sqrt(disc, p) {
                let inv2 = mod_inv(2, p).unwrap();
                let r1 = mod_mul(mod_sub(sd, b, p), inv2, p);
                let r2 = mod_mul(mod_sub(mod_neg(sd, p), b, p), inv2, p);
                roots.push(r1);
                if r2 != r1 {
                    roots.push(r2);
                }
            }
            continue;
        }
        // Check if 0 is a root
        if poly[0] == 0 {
            roots.push(0);
            stack.push(poly[1..].to_vec());
            continue;
        }
        // Split via gcd((x + a)^{(p-1)/2} - 1, poly)
        let a = rng.gen_range(p);
        let mut h = poly_pow_mod(&[a, 1], (p - 1) / 2, &poly, p);
        if h.is_empty() {
            h.push(mod_neg(1, p));
        } else {
            h[0] = mod_sub(h[0], 1, p);
        }
        poly_trim(&mut h);
        let d = poly_gcd(poly.clone(), h, p);
        if d.len() > 1 && d.len() < poly.len() {
            // Divide poly by d
            let q = poly_div_exact(&poly, &d, p);
            stack.push(d);
            stack.push(q);
        } else {
            stack.push(poly);
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots.retain(|&r| poly_eval(f_in, r, p) == 0);
    roots
}

fn poly_div_exact(a: &[u64], d: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let dd = d.len() - 1;
    let inv_lc = mod_inv(d[dd], p).unwrap();
    let mut q = vec![0u64; r.len() - dd];
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let factor = mod_mul(*r.last().unwrap(), inv_lc, p);
        q[shift] = factor;
        for (i, &cd) in d.iter().enumerate() {
            r[shift + i] = mod_sub(r[shift + i], mod_mul(factor, cd, p), p);
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    q
}

/// Exact F_p Gaussian elimination returning (rank, ops_count).
pub fn matrix_rank_fp(mut mat: Vec<Vec<u64>>, p: u64) -> (usize, u64) {
    let rows = mat.len();
    if rows == 0 {
        return (0, 0);
    }
    let cols = mat[0].len();
    let mut ops = 0u64;
    let mut r = 0usize;
    for c in 0..cols {
        if r == rows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_idx) = piv else {
            continue;
        };
        mat.swap(r, p_idx);
        let inv = mod_inv(mat[r][c], p).unwrap();
        ops += 1;
        for val in mat[r].iter_mut().skip(c) {
            *val = mod_mul(*val, inv, p);
            ops += 1;
        }
        for i in (r + 1)..rows {
            let factor = mat[i][c];
            if factor == 0 {
                continue;
            }
            mat[i][c] = 0;
            let piv_row = mat[r].clone();
            for (dst, &pv) in mat[i].iter_mut().zip(piv_row.iter()).skip(c + 1) {
                let sub = mod_mul(factor, pv, p);
                *dst = mod_sub(*dst, sub, p);
                ops += 2;
            }
        }
        r += 1;
    }
    (r, ops)
}

/// Exact F_p right nullspace basis of an m x n matrix A (vectors v with A v = 0), plus ops count.
pub fn right_nullspace_fp(mut mat: Vec<Vec<u64>>, p: u64) -> (Vec<Vec<u64>>, u64) {
    let rows = mat.len();
    if rows == 0 {
        return (Vec::new(), 0);
    }
    let cols = mat[0].len();
    let mut ops = 0u64;
    let mut piv_cols = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        if r == rows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_idx) = piv else {
            continue;
        };
        mat.swap(r, p_idx);
        let inv = mod_inv(mat[r][c], p).unwrap();
        ops += 1;
        for val in mat[r].iter_mut().skip(c) {
            *val = mod_mul(*val, inv, p);
            ops += 1;
        }
        for i in 0..rows {
            if i == r {
                continue;
            }
            let factor = mat[i][c];
            if factor == 0 {
                continue;
            }
            mat[i][c] = 0;
            let piv_row = mat[r].clone();
            for (dst, &pv) in mat[i].iter_mut().zip(piv_row.iter()).skip(c + 1) {
                let sub = mod_mul(factor, pv, p);
                *dst = mod_sub(*dst, sub, p);
                ops += 2;
            }
        }
        piv_cols.push(c);
        r += 1;
    }

    let mut is_piv = vec![false; cols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if is_piv[free_c] {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[free_c] = 1;
        for (row_idx, &pc) in piv_cols.iter().enumerate() {
            v[pc] = mod_neg(mat[row_idx][free_c], p);
        }
        basis.push(v);
    }
    (basis, ops)
}

/// Solve A x = b over F_p (m x n matrix, m >= n or general). Returns Some(x) if consistent + ops.
pub fn solve_linear_fp(a: &[Vec<u64>], b: &[u64], p: u64) -> (Option<Vec<u64>>, u64) {
    let rows = a.len();
    assert_eq!(rows, b.len());
    if rows == 0 {
        return (Some(Vec::new()), 0);
    }
    let cols = a[0].len();
    let mut aug: Vec<Vec<u64>> = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut r = row.clone();
            r.push(b[i] % p);
            r
        })
        .collect();
    let mut ops = 0u64;
    let mut piv_cols = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        if r == rows {
            break;
        }
        let mut piv = None;
        for (i, row) in aug.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_idx) = piv else {
            continue;
        };
        aug.swap(r, p_idx);
        let inv = mod_inv(aug[r][c], p).unwrap();
        ops += 1;
        for val in aug[r].iter_mut().skip(c) {
            *val = mod_mul(*val, inv, p);
            ops += 1;
        }
        for i in 0..rows {
            if i == r {
                continue;
            }
            let factor = aug[i][c];
            if factor == 0 {
                continue;
            }
            aug[i][c] = 0;
            let piv_row = aug[r].clone();
            for (dst, &pv) in aug[i].iter_mut().zip(piv_row.iter()).skip(c + 1) {
                let sub = mod_mul(factor, pv, p);
                *dst = mod_sub(*dst, sub, p);
                ops += 2;
            }
        }
        piv_cols.push(c);
        r += 1;
    }
    for row in aug.iter().skip(r) {
        if row[cols] != 0 {
            return (None, ops);
        }
    }
    let mut x = vec![0u64; cols];
    for (row_idx, &pc) in piv_cols.iter().enumerate() {
        x[pc] = aug[row_idx][cols];
    }
    (Some(x), ops)
}
