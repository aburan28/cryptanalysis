//! Exact univariate polynomial arithmetic over `F_p[x]` and Cantor--Zassenhaus root finding.

use crate::fp::{OpCounters, add_mod, inv_mod_c, mul_mod_c, neg_mod, sub_mod};
use crate::prng::SplitMix64;

fn trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last().copied() == Some(0) {
        a.pop();
    }
    a
}

#[must_use]
pub fn poly_deg(a: &[u64]) -> isize {
    (a.len() as isize) - 1
}

#[must_use]
pub fn poly_eval(a: &[u64], x: u64, p: u64, c: &mut OpCounters) -> u64 {
    let mut acc = 0u64;
    for &coeff in a.iter().rev() {
        acc = add_mod(mul_mod_c(acc, x, p, c), coeff, p);
    }
    acc
}

pub fn poly_make_monic(mut a: Vec<u64>, p: u64, c: &mut OpCounters) -> Vec<u64> {
    a = trim(a);
    if let Some(&lc) = a.last()
        && lc != 1
    {
        let inv = inv_mod_c(lc, p, c);
        for coeff in &mut a {
            *coeff = mul_mod_c(*coeff, inv, p, c);
        }
    }
    a
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = sub_mod(av, bv, p);
    }
    trim(out)
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = mul_mod_c(ai, bj, p, c);
            out[i + j] = add_mod(out[i + j], prod, p);
        }
    }
    trim(out)
}

pub fn poly_div_rem(a: &[u64], b: &[u64], p: u64, c: &mut OpCounters) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty(), "polynomial division by zero");
    let mut r = trim(a.to_vec());
    let db = b.len() - 1;
    if r.len() <= db {
        return (Vec::new(), r);
    }
    let inv_lc = if b[db] == 1 {
        1
    } else {
        inv_mod_c(b[db], p, c)
    };
    let mut q = vec![0u64; r.len() - db];
    while r.len() > db {
        let shift = r.len() - 1 - db;
        let lc = *r.last().expect("non-empty");
        let factor = if inv_lc == 1 {
            lc
        } else {
            mul_mod_c(lc, inv_lc, p, c)
        };
        q[shift] = factor;
        for (i, &bi) in b.iter().enumerate() {
            if bi != 0 {
                let prod = mul_mod_c(factor, bi, p, c);
                r[shift + i] = sub_mod(r[shift + i], prod, p);
            }
        }
        r = trim(r);
    }
    (trim(q), r)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    poly_div_rem(a, b, p, c).1
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    let mut x = trim(a.to_vec());
    let mut y = trim(b.to_vec());
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p, c);
        x = y;
        y = r;
    }
    poly_make_monic(x, p, c)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64, c: &mut OpCounters) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut cur = poly_rem(base, modulus, p, c);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&res, &cur, p, c);
            res = poly_rem(&prod, modulus, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(&cur, &cur, p, c);
            cur = poly_rem(&sq, modulus, p, c);
        }
    }
    res
}

fn split_linear_factors(
    f: Vec<u64>,
    p: u64,
    rng: &mut SplitMix64,
    c: &mut OpCounters,
    roots: &mut Vec<u64>,
) {
    let d = poly_deg(&f);
    if d <= 0 {
        return;
    }
    if d == 1 {
        // monic x + f[0] = 0 => x = -f[0]
        roots.push(neg_mod(f[0], p));
        return;
    }
    let exp = (p - 1) >> 1;
    loop {
        let shift = rng.gen_range(p);
        let lin = vec![shift, 1u64];
        let mut pw = poly_pow_mod(&lin, exp, &f, p, c);
        // pw - 1
        pw = poly_sub(&pw, &[1u64], p);
        let g = poly_gcd(&f, &pw, p, c);
        let dg = poly_deg(&g);
        if dg > 0 && dg < d {
            let (q, rem) = poly_div_rem(&f, &g, p, c);
            debug_assert!(rem.is_empty());
            split_linear_factors(g, p, rng, c, roots);
            split_linear_factors(poly_make_monic(q, p, c), p, rng, c, roots);
            return;
        }
    }
}

/// Find all distinct roots of `f(x) = 0 mod p` in `F_p` via Cantor--Zassenhaus.
pub fn poly_roots_fp(f: &[u64], p: u64, rng: &mut SplitMix64, c: &mut OpCounters) -> Vec<u64> {
    let f_monic = poly_make_monic(f.to_vec(), p, c);
    if poly_deg(&f_monic) <= 0 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    let mut work = f_monic;
    if work[0] == 0 {
        roots.push(0);
        while !work.is_empty() && work[0] == 0 {
            work.remove(0);
        }
    }
    if poly_deg(&work) <= 0 {
        return roots;
    }
    // g = gcd(x^p - x mod work, work)
    let xp = poly_pow_mod(&[0u64, 1u64], p, &work, p, c);
    let xp_minus_x = poly_sub(&xp, &[0u64, 1u64], p);
    let g = poly_gcd(&work, &xp_minus_x, p, c);
    split_linear_factors(g, p, rng, c, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Count distinct `F_p`-roots of `f` without splitting them.
pub fn poly_root_count_fp(f: &[u64], p: u64, c: &mut OpCounters) -> usize {
    let work = poly_make_monic(f.to_vec(), p, c);
    if poly_deg(&work) <= 0 {
        return 0;
    }
    let xp = poly_pow_mod(&[0u64, 1u64], p, &work, p, c);
    let xp_minus_x = poly_sub(&xp, &[0u64, 1u64], p);
    let g = poly_gcd(&work, &xp_minus_x, p, c);
    poly_deg(&g).max(0) as usize
}

/// Exact discriminant of monic quartic `x^4 + a3 x^3 + a2 x^2 + a1 x + a0` modulo `p`.
pub fn monic_quartic_disc_mod(a3: u64, a2: u64, a1: u64, a0: u64, p: u64) -> u64 {
    let m = i128::from(p);
    let r = |x: i128| -> i128 { ((x % m) + m) % m };
    let b = i128::from(a3);
    let c = i128::from(a2);
    let d = i128::from(a1);
    let e = i128::from(a0);

    let b2 = r(b * b);
    let b3 = r(b2 * b);
    let b4 = r(b2 * b2);
    let c2 = r(c * c);
    let c3 = r(c2 * c);
    let c4 = r(c2 * c2);
    let d2 = r(d * d);
    let d3 = r(d2 * d);
    let d4 = r(d2 * d2);
    let e2 = r(e * e);
    let e3 = r(e2 * e);

    let mut acc: i128 = 0;
    acc = r(acc + 256 * e3);
    acc = r(acc - 192 * r(r(b * d) * e2));
    acc = r(acc - 128 * r(c2 * e2));
    acc = r(acc + 144 * r(r(c * d2) * e));
    acc = r(acc - 27 * d4);
    acc = r(acc + 144 * r(r(b2 * c) * e2));
    acc = r(acc - 6 * r(r(b2 * d2) * e));
    acc = r(acc - 80 * r(r(r(b * c2) * d) * e));
    acc = r(acc + 18 * r(r(b * c) * d3));
    acc = r(acc + 16 * r(c4 * e));
    acc = r(acc - 4 * r(c3 * d2));
    acc = r(acc - 27 * r(b4 * e2));
    acc = r(acc + 18 * r(r(r(b3 * c) * d) * e));
    acc = r(acc - 4 * r(b3 * d3));
    acc = r(acc - 4 * r(r(b2 * c3) * e));
    acc = r(acc + r(r(b2 * c2) * d2));
    acc as u64
}
