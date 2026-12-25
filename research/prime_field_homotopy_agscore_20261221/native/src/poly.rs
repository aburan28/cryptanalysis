#![forbid(unsafe_code)]

use crate::fp::{FpCounter, SplitMix64};

/// Univariate polynomial over F_p in ascending degree `[c_0, c_1, ..., c_d]`, trimmed.
pub type Poly = Vec<u64>;

pub fn poly_trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

pub fn poly_deg(a: &[u64]) -> Option<usize> {
    let mut i = a.len();
    while i > 0 {
        if a[i - 1] != 0 {
            return Some(i - 1);
        }
        i -= 1;
    }
    None
}

pub fn poly_eval(a: &[u64], x: u64, ctx: &FpCounter) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = ctx.mul(acc, x);
        acc = ctx.add(acc, c);
    }
    acc
}

pub fn poly_add(a: &[u64], b: &[u64], ctx: &FpCounter) -> Poly {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let ca = a.get(i).copied().unwrap_or(0);
        let cb = b.get(i).copied().unwrap_or(0);
        out.push(ctx.add(ca, cb));
    }
    poly_trim(out)
}

pub fn poly_sub(a: &[u64], b: &[u64], ctx: &FpCounter) -> Poly {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let ca = a.get(i).copied().unwrap_or(0);
        let cb = b.get(i).copied().unwrap_or(0);
        out.push(ctx.sub(ca, cb));
    }
    poly_trim(out)
}

pub fn poly_scale(a: &[u64], s: u64, ctx: &FpCounter) -> Poly {
    if s == 0 || a.is_empty() {
        return Vec::new();
    }
    let out: Vec<u64> = a.iter().map(|&c| ctx.mul(c, s)).collect();
    poly_trim(out)
}

pub fn poly_mul(a: &[u64], b: &[u64], ctx: &FpCounter) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ca) in a.iter().enumerate() {
        if ca == 0 {
            continue;
        }
        for (j, &cb) in b.iter().enumerate() {
            if cb == 0 {
                continue;
            }
            let prod = ctx.mul(ca, cb);
            out[i + j] = ctx.add(out[i + j], prod);
        }
    }
    poly_trim(out)
}

pub fn poly_make_monic(a: &[u64], ctx: &FpCounter) -> Poly {
    let trimmed = poly_trim(a.to_vec());
    if trimmed.is_empty() {
        return trimmed;
    }
    let lc = *trimmed.last().unwrap();
    if lc == 1 {
        return trimmed;
    }
    let inv_lc = ctx.inv(lc).expect("nonzero leading coefficient");
    poly_scale(&trimmed, inv_lc, ctx)
}

pub fn poly_div_rem(dividend: &[u64], divisor: &[u64], ctx: &FpCounter) -> (Poly, Poly) {
    let mut rem = poly_trim(dividend.to_vec());
    let div = poly_trim(divisor.to_vec());
    assert!(!div.is_empty(), "polynomial division by zero");
    let d_div = div.len() - 1;
    if rem.len() < div.len() {
        return (Vec::new(), rem);
    }
    let inv_lc = ctx.inv(*div.last().unwrap()).unwrap();
    let mut quot = vec![0u64; rem.len() - d_div];
    while rem.len() >= div.len() && !rem.is_empty() {
        let shift = rem.len() - div.len();
        let coeff = ctx.mul(*rem.last().unwrap(), inv_lc);
        quot[shift] = coeff;
        for (j, &dc) in div.iter().enumerate() {
            if dc != 0 {
                let prod = ctx.mul(coeff, dc);
                rem[shift + j] = ctx.sub(rem[shift + j], prod);
            }
        }
        rem = poly_trim(rem);
    }
    (poly_trim(quot), rem)
}

pub fn poly_rem(dividend: &[u64], divisor: &[u64], ctx: &FpCounter) -> Poly {
    poly_div_rem(dividend, divisor, ctx).1
}

pub fn poly_gcd(a: &[u64], b: &[u64], ctx: &FpCounter) -> Poly {
    let mut x = poly_trim(a.to_vec());
    let mut y = poly_trim(b.to_vec());
    while !y.is_empty() {
        let r = poly_rem(&x, &y, ctx);
        x = y;
        y = r;
    }
    poly_make_monic(&x, ctx)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], ctx: &FpCounter) -> Poly {
    let m = poly_trim(modulus.to_vec());
    if m.len() <= 1 {
        return Vec::new();
    }
    let mut acc = vec![1u64];
    let mut cur = poly_rem(base, &m, ctx);
    while exp > 0 {
        if exp & 1 == 1 {
            let p = poly_mul(&acc, &cur, ctx);
            acc = poly_rem(&p, &m, ctx);
        }
        exp >>= 1;
        if exp > 0 {
            let p = poly_mul(&cur, &cur, ctx);
            cur = poly_rem(&p, &m, ctx);
        }
    }
    acc
}

/// Extract all F_p roots of a nonzero univariate polynomial f(u) in F_p[u]
/// using Frobenius gcd(f(u), u^p - u) + Cantor-Zassenhaus equal-degree splitting.
pub fn poly_roots_fp(f: &[u64], rng: &mut SplitMix64, ctx: &FpCounter) -> Vec<u64> {
    let f_monic = poly_make_monic(f, ctx);
    if f_monic.len() <= 1 {
        return Vec::new();
    }
    if f_monic.len() == 2 {
        return vec![ctx.neg(f_monic[0])];
    }
    // Compute u^p mod f(u), then g(u) = gcd(f(u), (u^p mod f) - u).
    let u_poly = vec![0u64, 1u64];
    let up_mod = poly_pow_mod(&u_poly, ctx.p, &f_monic, ctx);
    let diff = poly_sub(&up_mod, &u_poly, ctx);
    let g = if diff.is_empty() {
        f_monic
    } else {
        poly_gcd(&f_monic, &diff, ctx)
    };
    let mut roots = Vec::new();
    cz_split(&g, rng, ctx, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn cz_split(g: &[u64], rng: &mut SplitMix64, ctx: &FpCounter, out: &mut Vec<u64>) {
    let g = poly_trim(g.to_vec());
    if g.len() <= 1 {
        return;
    }
    if g.len() == 2 {
        // c_0 + 1 * u = 0 => u = -c_0
        out.push(ctx.neg(g[0]));
        return;
    }
    let exp = (ctx.p - 1) / 2;
    for _ in 0..64 {
        let a = rng.next_mod(ctx.p);
        // Try (u + a)^((p-1)/2) - 1 mod g(u)
        let lin = vec![a, 1u64];
        let pw = poly_pow_mod(&lin, exp, &g, ctx);
        let pw_minus_1 = poly_sub(&pw, &[1u64], ctx);
        if pw_minus_1.is_empty() {
            continue;
        }
        let factor = poly_gcd(&g, &pw_minus_1, ctx);
        if factor.len() > 1 && factor.len() < g.len() {
            let (other, _) = poly_div_rem(&g, &factor, ctx);
            cz_split(&factor, rng, ctx, out);
            cz_split(&other, rng, ctx, out);
            return;
        }
    }
    // Deterministic fallback scan only if 64 random splits all collided (probability 2^-64).
    for u in 0..ctx.p {
        if poly_eval(&g, u, ctx) == 0 {
            out.push(u);
        }
    }
}

/// Truncated formal power series in F_p[[t]] / (t^K), fixed length K.
pub fn series_mul_trunc(a: &[u64], b: &[u64], k: usize, ctx: &FpCounter) -> Vec<u64> {
    let mut out = vec![0u64; k];
    for i in 0..k.min(a.len()) {
        if a[i] == 0 {
            continue;
        }
        let max_j = (k - i).min(b.len());
        for (j, &bj) in b[..max_j].iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = ctx.mul(a[i], bj);
            out[i + j] = ctx.add(out[i + j], prod);
        }
    }
    out
}

pub fn series_add_trunc(a: &[u64], b: &[u64], k: usize, ctx: &FpCounter) -> Vec<u64> {
    let mut out = vec![0u64; k];
    for (idx, slot) in out.iter_mut().enumerate() {
        let ca = a.get(idx).copied().unwrap_or(0);
        let cb = b.get(idx).copied().unwrap_or(0);
        *slot = ctx.add(ca, cb);
    }
    out
}

pub fn series_sub_trunc(a: &[u64], b: &[u64], k: usize, ctx: &FpCounter) -> Vec<u64> {
    let mut out = vec![0u64; k];
    for (idx, slot) in out.iter_mut().enumerate() {
        let ca = a.get(idx).copied().unwrap_or(0);
        let cb = b.get(idx).copied().unwrap_or(0);
        *slot = ctx.sub(ca, cb);
    }
    out
}

pub fn series_inv_trunc(a: &[u64], k: usize, ctx: &FpCounter) -> Option<Vec<u64>> {
    if a.is_empty() || a[0] == 0 {
        return None;
    }
    let inv0 = ctx.inv(a[0])?;
    let mut g = vec![0u64; k];
    g[0] = inv0;
    let mut prec = 1usize;
    while prec < k {
        let next_prec = (prec * 2).min(k);
        // g <- g * (2 - a * g) mod t^next_prec
        let ag = series_mul_trunc(a, &g[..prec], next_prec, ctx);
        let mut two_minus_ag = vec![0u64; next_prec];
        two_minus_ag[0] = ctx.sub(2 % ctx.p, ag[0]);
        for idx in 1..next_prec {
            two_minus_ag[idx] = ctx.neg(ag[idx]);
        }
        g = series_mul_trunc(&g[..prec], &two_minus_ag, next_prec, ctx);
        prec = next_prec;
    }
    Some(g)
}

/// Dense Gaussian elimination over F_p returning a nonzero kernel vector of an M x N matrix
/// (returns None if kernel is trivial).
pub fn find_nonzero_kernel_vector(
    rows: &[Vec<u64>],
    num_cols: usize,
    ctx: &FpCounter,
) -> Option<Vec<u64>> {
    let mut mat = rows.to_vec();
    let num_rows = mat.len();
    let mut pivot_cols = Vec::new();
    let mut r = 0usize;
    for col in 0..num_cols {
        let mut piv = None;
        for (row_idx, row) in mat.iter().enumerate().skip(r) {
            if row[col] != 0 {
                piv = Some(row_idx);
                break;
            }
        }
        let Some(piv_row) = piv else {
            continue;
        };
        mat.swap(r, piv_row);
        let inv_p = ctx.inv(mat[r][col]).unwrap();
        for val in &mut mat[r][col..num_cols] {
            if *val != 0 {
                *val = ctx.mul(*val, inv_p);
            }
        }
        let piv_slice = mat[r].clone();
        for (row_idx, row) in mat.iter_mut().enumerate().take(num_rows) {
            if row_idx == r || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            row[col] = 0;
            for (c, &pv) in piv_slice.iter().enumerate().take(num_cols).skip(col + 1) {
                if pv != 0 {
                    let prod = ctx.mul(factor, pv);
                    row[c] = ctx.sub(row[c], prod);
                }
            }
        }
        pivot_cols.push((r, col));
        r += 1;
        if r == num_rows {
            break;
        }
    }
    let is_piv: Vec<bool> = (0..num_cols)
        .map(|c| pivot_cols.iter().any(|&(_, pc)| pc == c))
        .collect();
    // Pick the highest-indexed free column so Y-degree is non-trivial when possible.
    let free_col = (0..num_cols).rev().find(|&c| !is_piv[c])?;
    let mut sol = vec![0u64; num_cols];
    sol[free_col] = 1;
    for &(row_idx, pcol) in &pivot_cols {
        let cval = mat[row_idx][free_col];
        if cval != 0 {
            sol[pcol] = ctx.neg(cval);
        }
    }
    Some(sol)
}

/// Exact determinant of a square matrix over F_p via Gaussian elimination.
pub fn matrix_det_fp(mut mat: Vec<Vec<u64>>, ctx: &FpCounter) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut det = 1u64;
    for i in 0..n {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(i) {
            if row[i] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_row) = piv else {
            return 0;
        };
        if piv_row != i {
            mat.swap(i, piv_row);
            det = ctx.neg(det);
        }
        let diag = mat[i][i];
        det = ctx.mul(det, diag);
        let inv_diag = ctx.inv(diag).unwrap();
        let piv_copy = mat[i].clone();
        for row in mat.iter_mut().skip(i + 1) {
            if row[i] == 0 {
                continue;
            }
            let factor = ctx.mul(row[i], inv_diag);
            row[i] = 0;
            for (c, &pv) in piv_copy.iter().enumerate().skip(i + 1) {
                if pv != 0 {
                    let prod = ctx.mul(factor, pv);
                    row[c] = ctx.sub(row[c], prod);
                }
            }
        }
    }
    det
}

/// Lagrange interpolation over F_p from distinct nodes `(xs[k], ys[k])`.
pub fn lagrange_interpolate(xs: &[u64], ys: &[u64], ctx: &FpCounter) -> Poly {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    // master(u) = prod_{k=0}^{n-1} (u - xs[k])
    let mut master = vec![1u64];
    for &xk in xs {
        let lin = vec![ctx.neg(xk), 1u64];
        master = poly_mul(&master, &lin, ctx);
    }
    let mut acc = Vec::new();
    for k in 0..n {
        if ys[k] == 0 {
            continue;
        }
        let lin = vec![ctx.neg(xs[k]), 1u64];
        let (basis_k, _) = poly_div_rem(&master, &lin, ctx);
        let denom = poly_eval(&basis_k, xs[k], ctx);
        let inv_den = ctx.inv(denom).unwrap();
        let weight = ctx.mul(ys[k], inv_den);
        let term = poly_scale(&basis_k, weight, ctx);
        acc = poly_add(&acc, &term, ctx);
    }
    acc
}

/// Bivariate polynomial in F_p[u1, u2] represented as coefficients in u1:
/// `coeffs_u1[i]` is a univariate `Poly` in `u2` multiplying `u1^i`.
pub type BivPoly = Vec<Poly>;

pub fn biv_trim(mut p: BivPoly) -> BivPoly {
    for c in &mut p {
        *c = poly_trim(std::mem::take(c));
    }
    while p.last().is_some_and(|c| c.is_empty()) {
        p.pop();
    }
    p
}

pub fn biv_eval_u2(p: &[Poly], u2_val: u64, ctx: &FpCounter) -> Poly {
    let out: Vec<u64> = p.iter().map(|c| poly_eval(c, u2_val, ctx)).collect();
    poly_trim(out)
}

/// Compute the univariate Sylvester resultant Res_{u1}(A(u1, u2), B(u1, u2)) in F_p[u2]
/// via evaluation-interpolation at D + 1 field points in F_p.
pub fn biv_resultant_u1(
    a_raw: &[Poly],
    b_raw: &[Poly],
    max_total_deg: usize,
    ctx: &FpCounter,
) -> Poly {
    let a = biv_trim(a_raw.to_vec());
    let b = biv_trim(b_raw.to_vec());
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let da = a.len() - 1;
    let db = b.len() - 1;
    if da == 0 && db == 0 {
        return Vec::new();
    }
    if da == 0 {
        // Res = a[0]^db
        let mut out = vec![1u64];
        for _ in 0..db {
            out = poly_mul(&out, &a[0], ctx);
        }
        return out;
    }
    if db == 0 {
        let mut out = vec![1u64];
        for _ in 0..da {
            out = poly_mul(&out, &b[0], ctx);
        }
        return out;
    }
    let deg_bound = (da * max_total_deg + db * max_total_deg).min((ctx.p - 1) as usize);
    let num_pts = deg_bound + 1;
    let xs: Vec<u64> = (0..num_pts as u64).collect();
    let mut ys = Vec::with_capacity(num_pts);
    let dim = da + db;
    for &u2 in &xs {
        let a_eval: Vec<u64> = a.iter().map(|c| poly_eval(c, u2, ctx)).collect();
        let b_eval: Vec<u64> = b.iter().map(|c| poly_eval(c, u2, ctx)).collect();
        let mut sylv = vec![vec![0u64; dim]; dim];
        // db rows of A (descending or ascending u1 powers consistently)
        for row in 0..db {
            for (k, &ak) in a_eval.iter().enumerate() {
                sylv[row][row + (da - k)] = ak;
            }
        }
        for row in 0..da {
            for (k, &bk) in b_eval.iter().enumerate() {
                sylv[db + row][row + (db - k)] = bk;
            }
        }
        ys.push(matrix_det_fp(sylv, ctx));
    }
    lagrange_interpolate(&xs, &ys, ctx)
}
