//! Univariate polynomials over `F_p`, quotient-ring `F_p[X]/(h(X))` arithmetic,
//! Graeffe root-squaring, and `F_p`-rational root extraction.

use crate::fp::{fp_add, fp_inv, fp_mul, fp_neg, fp_sq, fp_sub, OpCounts, SplitMix64};

pub type Poly = Vec<u64>;

pub fn poly_trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

pub fn poly_deg(a: &[u64]) -> Option<usize> {
    a.iter().rposition(|&c| c != 0)
}

pub fn poly_eval(a: &[u64], x: u64, p: u64, ops: &mut OpCounts) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = fp_mul(acc, x, p, ops);
        acc = fp_add(acc, c, p, ops);
    }
    acc
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let ca = a.get(i).copied().unwrap_or(0);
        let cb = b.get(i).copied().unwrap_or(0);
        out.push(fp_add(ca, cb, p, ops));
    }
    poly_trim(out)
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let ca = a.get(i).copied().unwrap_or(0);
        let cb = b.get(i).copied().unwrap_or(0);
        out.push(fp_sub(ca, cb, p, ops));
    }
    poly_trim(out)
}

pub fn poly_scale(a: &[u64], s: u64, p: u64, ops: &mut OpCounts) -> Poly {
    if s == 0 || a.is_empty() {
        return Vec::new();
    }
    if s == 1 {
        return poly_trim(a.to_vec());
    }
    let out: Poly = a.iter().map(|&c| fp_mul(c, s, p, ops)).collect();
    poly_trim(out)
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let Some(da) = poly_deg(a) else {
        return Vec::new();
    };
    let Some(db) = poly_deg(b) else {
        return Vec::new();
    };
    let mut out = vec![0u64; da + db + 1];
    for (i, &ca) in a[..=da].iter().enumerate() {
        if ca == 0 {
            continue;
        }
        for (j, &cb) in b[..=db].iter().enumerate() {
            if cb == 0 {
                continue;
            }
            let prod = fp_mul(ca, cb, p, ops);
            out[i + j] = fp_add(out[i + j], prod, p, ops);
        }
    }
    poly_trim(out)
}

pub fn poly_sq(a: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let Some(da) = poly_deg(a) else {
        return Vec::new();
    };
    let mut out = vec![0u64; 2 * da + 1];
    for i in 0..=da {
        let ca = a[i];
        if ca == 0 {
            continue;
        }
        let sq = fp_sq(ca, p, ops);
        out[2 * i] = fp_add(out[2 * i], sq, p, ops);
        for j in (i + 1)..=da {
            let cb = a[j];
            if cb == 0 {
                continue;
            }
            let prod = fp_mul(ca, cb, p, ops);
            let twice = fp_add(prod, prod, p, ops);
            out[i + j] = fp_add(out[i + j], twice, p, ops);
        }
    }
    poly_trim(out)
}

pub fn poly_monic(a: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let Some(da) = poly_deg(a) else {
        return Vec::new();
    };
    let lead = a[da];
    if lead == 1 {
        return a[..=da].to_vec();
    }
    let inv = fp_inv(lead, p, ops);
    let mut out = Vec::with_capacity(da + 1);
    for &c in &a[..da] {
        out.push(fp_mul(c, inv, p, ops));
    }
    out.push(1);
    out
}

/// Remainder `a mod b` where `b` is non-zero. Uses zero inversions if `b` is monic.
pub fn poly_rem(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let db = poly_deg(b).expect("poly_rem division by zero");
    let mut rem = poly_trim(a.to_vec());
    if rem.len() <= db {
        return rem;
    }
    let lead_b = b[db];
    let inv_b = if lead_b == 1 {
        1
    } else {
        fp_inv(lead_b, p, ops)
    };
    while let Some(dr) = poly_deg(&rem) {
        if dr < db {
            break;
        }
        let shift = dr - db;
        let coeff = if inv_b == 1 {
            rem[dr]
        } else {
            fp_mul(rem[dr], inv_b, p, ops)
        };
        rem[dr] = 0;
        for i in 0..db {
            if b[i] != 0 {
                let term = fp_mul(coeff, b[i], p, ops);
                rem[shift + i] = fp_sub(rem[shift + i], term, p, ops);
            }
        }
        while rem.last() == Some(&0) {
            rem.pop();
        }
    }
    rem
}

pub fn poly_div_exact_or_rem(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounts) -> (Poly, Poly) {
    let db = poly_deg(b).expect("poly_div division by zero");
    let mut rem = poly_trim(a.to_vec());
    if rem.len() <= db {
        return (Vec::new(), rem);
    }
    let inv_b = if b[db] == 1 {
        1
    } else {
        fp_inv(b[db], p, ops)
    };
    let mut q = vec![0u64; rem.len() - db];
    while let Some(dr) = poly_deg(&rem) {
        if dr < db {
            break;
        }
        let shift = dr - db;
        let coeff = if inv_b == 1 {
            rem[dr]
        } else {
            fp_mul(rem[dr], inv_b, p, ops)
        };
        q[shift] = coeff;
        rem[dr] = 0;
        for i in 0..db {
            if b[i] != 0 {
                let term = fp_mul(coeff, b[i], p, ops);
                rem[shift + i] = fp_sub(rem[shift + i], term, p, ops);
            }
        }
        while rem.last() == Some(&0) {
            rem.pop();
        }
    }
    (poly_trim(q), rem)
}

/// Monic polynomial GCD over `F_p`.
pub fn poly_gcd(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let mut u = poly_trim(a.to_vec());
    let mut v = poly_trim(b.to_vec());
    while !v.is_empty() {
        let r = poly_rem(&u, &v, p, ops);
        u = v;
        v = r;
    }
    poly_monic(&u, p, ops)
}

/// Build monic split polynomial `prod_{v in roots} (X - v)`.
pub fn poly_from_roots(roots: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let mut acc = vec![1u64];
    for &r in roots {
        let neg_r = fp_neg(r, p, ops);
        acc = poly_mul(&acc, &[neg_r, 1], p, ops);
    }
    acc
}

// --- Quotient-ring arithmetic in R = F_p[X] / (h(X)) for MONIC h of degree d >= 1 ---

pub fn qring_mul(a: &[u64], b: &[u64], h_monic: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    debug_assert_eq!(h_monic.last(), Some(&1));
    let prod = poly_mul(a, b, p, ops);
    poly_rem(&prod, h_monic, p, ops)
}

pub fn qring_sq(a: &[u64], h_monic: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    debug_assert_eq!(h_monic.last(), Some(&1));
    let sq = poly_sq(a, p, ops);
    poly_rem(&sq, h_monic, p, ops)
}

/// Multiply by `X` in `F_p[X]/(h(X))` (`d` field muls when top coeff is non-zero, 0 otherwise).
pub fn qring_mul_x(a: &[u64], h_monic: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    let d = h_monic.len() - 1;
    debug_assert!(d >= 1 && h_monic[d] == 1);
    if a.is_empty() {
        return Vec::new();
    }
    let mut shifted = vec![0u64; a.len() + 1];
    shifted[1..].copy_from_slice(a);
    if shifted.len() <= d {
        return poly_trim(shifted);
    }
    // `a` had degree `d - 1`, so `shifted` has degree `d` with leading coeff `top`.
    let top = shifted[d];
    shifted.truncate(d);
    if top != 0 {
        for i in 0..d {
            if h_monic[i] != 0 {
                let term = fp_mul(top, h_monic[i], p, ops);
                shifted[i] = fp_sub(shifted[i], term, p, ops);
            }
        }
    }
    poly_trim(shifted)
}

/// `(X + delta)^exp mod h_monic` in `F_p[X]/(h_monic(X))`.
pub fn qring_pow_linear(
    delta: u64,
    mut exp: u64,
    h_monic: &[u64],
    p: u64,
    ops: &mut OpCounts,
) -> Poly {
    let base0 = poly_rem(&[delta % p, 1], h_monic, p, ops);
    if exp == 0 {
        return vec![1];
    }
    let top_bit = 63 - exp.leading_zeros();
    let mut acc = base0.clone();
    for bit in (0..top_bit).rev() {
        acc = qring_sq(&acc, h_monic, p, ops);
        if ((exp >> bit) & 1) == 1 {
            if delta == 0 {
                acc = qring_mul_x(&acc, h_monic, p, ops);
            } else {
                acc = qring_mul(&acc, &base0, h_monic, p, ops);
            }
        }
    }
    let _ = &mut exp;
    acc
}

/// Binary exponentiation `X^B mod h_monic` using squarings and shifts-by-`X`.
pub fn qring_pow_x(b_exp: u64, h_monic: &[u64], p: u64, ops: &mut OpCounts) -> Poly {
    qring_pow_linear(0, b_exp, h_monic, p, ops)
}

/// `t` Graeffe root-squaring steps on a monic polynomial `h(X)` of degree `d`:
/// each step decomposes `cur(X) = E(X^2) + X * O(X^2)` and sets
/// `next(Y) = (-1)^d * (E(Y)^2 - Y * O(Y)^2)`.
pub fn graeffe_steps(h_monic: &[u64], steps: usize, p: u64, ops: &mut OpCounts) -> Poly {
    let mut cur = poly_trim(h_monic.to_vec());
    let d = poly_deg(&cur).expect("graeffe requires non-zero poly");
    for _ in 0..steps {
        let mut even = Vec::with_capacity(d / 2 + 1);
        let mut odd = Vec::with_capacity(d / 2 + 1);
        for (idx, &c) in cur.iter().enumerate() {
            if idx % 2 == 0 {
                even.push(c);
            } else {
                odd.push(c);
            }
        }
        let e2 = poly_sq(&even, p, ops);
        let o2 = poly_sq(&odd, p, ops);
        let mut yo2 = Vec::with_capacity(o2.len() + 1);
        if !o2.is_empty() {
            yo2.push(0);
            yo2.extend_from_slice(&o2);
        }
        let diff = poly_sub(&e2, &yo2, p, ops);
        cur = if d.is_multiple_of(2) {
            diff
        } else {
            poly_sub(&[], &diff, p, ops)
        };
    }
    cur
}

/// Extract distinct `F_p`-rational roots of a monic GCD polynomial `g(X)`.
/// Fast path for `deg <= 1`; Cantor-Zassenhaus distinct-degree / equal-degree split for `deg >= 2`.
pub fn fp_roots_of_monic(
    g_monic: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounts,
) -> Vec<u64> {
    let Some(dg) = poly_deg(g_monic) else {
        return Vec::new();
    };
    if dg == 0 {
        return Vec::new();
    }
    if dg == 1 {
        return vec![fp_neg(g_monic[0], p, ops)];
    }
    // Intersect with X^p - X mod g_monic so g_split is a product of distinct linear F_p factors.
    let xp = qring_pow_x(p, g_monic, p, ops);
    let xp_minus_x = poly_sub(&xp, &[0, 1], p, ops);
    let g_split = poly_gcd(&xp_minus_x, g_monic, p, ops);
    let mut out = Vec::new();
    cz_split_linear(&g_split, p, rng, ops, &mut out);
    out.sort_unstable();
    out.dedup();
    out
}

fn cz_split_linear(
    f_monic: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounts,
    out: &mut Vec<u64>,
) {
    let Some(df) = poly_deg(f_monic) else {
        return;
    };
    if df == 0 {
        return;
    }
    if df == 1 {
        out.push(fp_neg(f_monic[0], p, ops));
        return;
    }
    let half = (p - 1) / 2;
    loop {
        let delta = rng.range(p);
        let h = qring_pow_linear(delta, half, f_monic, p, ops);
        let h_minus_1 = poly_sub(&h, &[1], p, ops);
        let factor = poly_gcd(&h_minus_1, f_monic, p, ops);
        let dfac = poly_deg(&factor).unwrap_or(0);
        if dfac > 0 && dfac < df {
            let (other, rem) = poly_div_exact_or_rem(f_monic, &factor, p, ops);
            debug_assert!(rem.is_empty());
            cz_split_linear(&factor, p, rng, ops, out);
            cz_split_linear(&other, p, rng, ops, out);
            return;
        }
    }
}
