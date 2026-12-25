#![forbid(unsafe_code)]

use crate::field::{FieldCtx, SplitMix64};

/// Univariate polynomial over F_p in ascending degree order: coeffs[i] is coeff of X^i.
/// Normalized so the leading coefficient is nonzero (empty vec represents 0).
pub type Poly = Vec<u64>;

#[inline]
pub fn trim(p: &mut Poly) {
    while matches!(p.last(), Some(&0)) {
        p.pop();
    }
}

#[inline]
pub fn deg(p: &[u64]) -> isize {
    p.len() as isize - 1
}

pub fn poly_add(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> Poly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = match (av, bv) {
            (0, x) | (x, 0) => x,
            _ => ctx.add(av, bv),
        };
    }
    trim(&mut out);
    out
}

pub fn poly_sub(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> Poly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = match (av, bv) {
            (x, 0) => x,
            (0, y) => ctx.neg(y),
            _ => ctx.sub(av, bv),
        };
    }
    trim(&mut out);
    out
}

pub fn poly_neg(ctx: &mut FieldCtx, a: &[u64]) -> Poly {
    let mut out = Vec::with_capacity(a.len());
    for &c in a {
        out.push(if c == 0 { 0 } else { ctx.neg(c) });
    }
    trim(&mut out);
    out
}

pub fn poly_scale(ctx: &mut FieldCtx, a: &[u64], s: u64) -> Poly {
    if s == 0 || a.is_empty() {
        return Vec::new();
    }
    if s == 1 {
        return a.to_vec();
    }
    let mut out = Vec::with_capacity(a.len());
    for &c in a {
        out.push(if c == 0 { 0 } else { ctx.mul(c, s) });
    }
    trim(&mut out);
    out
}

pub fn poly_mul(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> Poly {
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
            let prod = ctx.mul(ai, bj);
            out[i + j] = if out[i + j] == 0 {
                prod
            } else {
                ctx.add(out[i + j], prod)
            };
        }
    }
    trim(&mut out);
    out
}

pub fn poly_eval(ctx: &mut FieldCtx, a: &[u64], x: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        let t = ctx.mul(acc, x);
        acc = ctx.add(t, c);
    }
    acc
}

pub fn poly_make_monic(ctx: &mut FieldCtx, a: &[u64]) -> Poly {
    if a.is_empty() {
        return Vec::new();
    }
    let lc = *a.last().unwrap();
    if lc == 1 {
        return a.to_vec();
    }
    let inv = ctx.inv(lc).expect("nonzero lc");
    poly_scale(ctx, a, inv)
}

pub fn poly_div_rem(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> (Poly, Poly) {
    assert!(!b.is_empty(), "division by zero polynomial");
    let mut r = a.to_vec();
    trim(&mut r);
    let db = b.len() - 1;
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let inv_lc = if b[db] == 1 {
        1
    } else {
        ctx.inv(b[db]).expect("nonzero lc")
    };
    let mut q = vec![0u64; r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let shift = r.len() - b.len();
        let coeff = if inv_lc == 1 {
            *r.last().unwrap()
        } else {
            ctx.mul(*r.last().unwrap(), inv_lc)
        };
        q[shift] = coeff;
        for i in 0..=db {
            if b[i] != 0 {
                let prod = ctx.mul(coeff, b[i]);
                r[shift + i] = ctx.sub(r[shift + i], prod);
            }
        }
        trim(&mut r);
    }
    trim(&mut q);
    (q, r)
}

pub fn poly_rem(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> Poly {
    poly_div_rem(ctx, a, b).1
}

/// Inversion-free pseudo-remainder of `a` modulo `b` (up to nonzero scalar factor).
pub fn poly_pseudorem(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> Poly {
    assert!(!b.is_empty());
    let mut r = a.to_vec();
    trim(&mut r);
    let db = b.len() - 1;
    if r.len() < b.len() {
        return r;
    }
    let lcb = b[db];
    while r.len() >= b.len() {
        let shift = r.len() - b.len();
        let lcr = *r.last().unwrap();
        // Multiply r by lcb and subtract lcr * b * X^shift
        if lcb != 1 {
            for c in r.iter_mut() {
                if *c != 0 {
                    *c = ctx.mul(*c, lcb);
                }
            }
        }
        for i in 0..=db {
            if b[i] != 0 {
                let prod = ctx.mul(lcr, b[i]);
                r[shift + i] = ctx.sub(r[shift + i], prod);
            }
        }
        trim(&mut r);
    }
    r
}

/// Inversion-free Euclidean GCD in F_p[X] using pseudo-remainders with constant early-exit.
/// Returns a polynomial proportional to gcd(a, b); if gcd is constant, returns `[1]`.
pub fn poly_pseudogcd(ctx: &mut FieldCtx, a: &[u64], b: &[u64]) -> Poly {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    trim(&mut u);
    trim(&mut v);
    if u.is_empty() {
        return v;
    }
    if v.is_empty() {
        return u;
    }
    if u.len() == 1 || v.len() == 1 {
        return vec![1];
    }
    while !v.is_empty() {
        if v.len() == 1 {
            return vec![1];
        }
        let r = poly_pseudorem(ctx, &u, &v);
        u = v;
        v = r;
    }
    u
}

/// Compute base^exp mod modulus (modulus must be nonzero).
pub fn poly_pow_mod(ctx: &mut FieldCtx, base: &[u64], mut exp: u64, modulus: &[u64]) -> Poly {
    let mut res = vec![1u64];
    let mut b = poly_rem(ctx, base, modulus);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(ctx, &res, &b);
            res = poly_rem(ctx, &prod, modulus);
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(ctx, &b, &b);
            b = poly_rem(ctx, &sq, modulus);
        }
    }
    res
}

/// Extract all distinct F_p-roots of `f` using gcd(f, X^p - X) + deterministic Cantor-Zassenhaus.
pub fn poly_roots_fp(ctx: &mut FieldCtx, f: &[u64]) -> Vec<u64> {
    let mut f_clean = f.to_vec();
    trim(&mut f_clean);
    if f_clean.len() <= 1 {
        return Vec::new();
    }
    if f_clean.len() == 2 {
        // c0 + c1*X = 0 => X = -c0 / c1
        let inv = ctx.inv(f_clean[1]).expect("nonzero lc");
        let neg_c0 = ctx.neg(f_clean[0]);
        return vec![ctx.mul(neg_c0, inv)];
    }
    let f_monic = poly_make_monic(ctx, &f_clean);
    // Compute X^p - X mod f_monic
    let xp = poly_pow_mod(ctx, &[0, 1], ctx.p, &f_monic);
    let xp_minus_x = poly_sub(ctx, &xp, &[0, 1]);
    let g = poly_pseudogcd(ctx, &f_monic, &xp_minus_x);
    if g.len() <= 1 {
        return Vec::new();
    }
    let g_monic = poly_make_monic(ctx, &g);
    let mut roots = Vec::new();
    let mut rng = SplitMix64::new(0x517cc1b727220a95 ^ ctx.p ^ (f_clean.len() as u64));
    cz_split(ctx, g_monic, &mut roots, &mut rng);
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn cz_split(ctx: &mut FieldCtx, f: Poly, roots: &mut Vec<u64>, rng: &mut SplitMix64) {
    let d = deg(&f);
    if d <= 0 {
        return;
    }
    if d == 1 {
        let inv = ctx.inv(f[1]).expect("nonzero");
        let neg_c0 = ctx.neg(f[0]);
        roots.push(ctx.mul(neg_c0, inv));
        return;
    }
    if d == 2 {
        // Monic quadratic X^2 + b X + c = 0
        let f_m = poly_make_monic(ctx, &f);
        let b = f_m[1];
        let c = f_m[0];
        let b2 = ctx.sq(b);
        let four_c = ctx.mul(4 % ctx.p, c);
        let disc = ctx.sub(b2, four_c);
        if let Some(sd) = ctx.sqrt(disc) {
            let inv2 = ctx.inv(2).expect("p > 2");
            let neg_b = ctx.neg(b);
            let s1 = ctx.add(neg_b, sd);
            let s2 = ctx.sub(neg_b, sd);
            let r1 = ctx.mul(s1, inv2);
            let r2 = ctx.mul(s2, inv2);
            roots.push(r1);
            if r2 != r1 {
                roots.push(r2);
            }
        }
        return;
    }
    let exp = (ctx.p - 1) / 2;
    let f_m = poly_make_monic(ctx, &f);
    loop {
        let shift = rng.next_range(ctx.p);
        let linear = vec![shift, 1];
        let pw = poly_pow_mod(ctx, &linear, exp, &f_m);
        let pw_m1 = poly_sub(ctx, &pw, &[1]);
        let g = poly_pseudogcd(ctx, &f_m, &pw_m1);
        let dg = deg(&g);
        if dg > 0 && dg < d {
            let g_m = poly_make_monic(ctx, &g);
            let (q, _) = poly_div_rem(ctx, &f_m, &g_m);
            cz_split(ctx, g_m, roots, rng);
            cz_split(ctx, q, roots, rng);
            return;
        }
    }
}

/// Lagrange interpolation through points (x_i, y_i) returning polynomial of degree <= n-1.
pub fn lagrange_interpolate(ctx: &mut FieldCtx, pts: &[(u64, u64)]) -> Poly {
    let n = pts.len();
    let mut res = Vec::new();
    for i in 0..n {
        let (xi, yi) = pts[i];
        let mut basis = vec![1u64];
        let mut denom = 1u64;
        for (j, &(xj, _)) in pts.iter().enumerate() {
            if i == j {
                continue;
            }
            let neg_xj = ctx.neg(xj);
            basis = poly_mul(ctx, &basis, &[neg_xj, 1]);
            let diff = ctx.sub(xi, xj);
            denom = ctx.mul(denom, diff);
        }
        let inv_d = ctx.inv(denom).expect("distinct x_i");
        let scale = ctx.mul(yi, inv_d);
        let term = poly_scale(ctx, &basis, scale);
        res = poly_add(ctx, &res, &term);
    }
    res
}
