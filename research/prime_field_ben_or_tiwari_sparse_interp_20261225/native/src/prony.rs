#![forbid(unsafe_code)]

use crate::fp::{
    mod_add, mod_inv, mod_inv_raw, mod_mul, mod_mul_raw, mod_neg, mod_sub, pohlig_hellman_fp,
    FmulCounter,
};
use crate::poly::{find_roots_fp, Poly};
use crate::prng::SplitMix64;

/// Output of exact `F_p` Berlekamp-Massey on sequence `y_0, ..., y_{N-1}`.
#[derive(Clone, Debug)]
pub struct BmResult {
    /// Linear complexity `L`.
    pub length: usize,
    /// Reciprocal locator polynomial `Lambda(Z) = Z^L + C_1 Z^{L-1} + ... + C_L`.
    pub locator: Poly,
}

/// Exact Berlekamp-Massey algorithm over `F_p`.
pub fn berlekamp_massey(seq: &[u64], p: u64, cnt: &mut FmulCounter) -> BmResult {
    let mut c: Vec<u64> = vec![1];
    let mut b: Vec<u64> = vec![1];
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut b_disc: u64 = 1;

    for n in 0..seq.len() {
        // Compute discrepancy d = seq[n] + sum_{i=1}^L c[i] * seq[n - i] mod p.
        let mut d = seq[n] % p;
        for i in 1..=l {
            if i < c.len() && c[i] != 0 {
                let prod = mod_mul(c[i], seq[n - i] % p, p, cnt);
                d = mod_add(d, prod, p);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t_saved = c.clone();
            let inv_b = mod_inv(b_disc, p, cnt).expect("nonzero previous discrepancy");
            let coef = mod_mul(d, inv_b, p, cnt);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                if bi != 0 {
                    let sub_val = mod_mul(coef, bi, p, cnt);
                    c[i + m] = mod_sub(c[i + m], sub_val, p);
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t_saved;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }

    // Pad/truncate connection polynomial to length L + 1.
    let mut conn = vec![0u64; l + 1];
    for (i, slot) in conn.iter_mut().enumerate().take(l + 1) {
        *slot = *c.get(i).unwrap_or(&0);
    }
    // Reciprocal monic locator Lambda(Z) = Z^L * C(Z^{-1}) = sum_{r=0}^L conn[L - r] * Z^r.
    let mut loc_coeffs = vec![0u64; l + 1];
    for r in 0..=l {
        loc_coeffs[r] = conn[l - r];
    }
    let locator = Poly::from_coeffs(loc_coeffs, p);
    BmResult { length: l, locator }
}

/// Exact `O(t^2)` Ben-Or-Tiwari / Prony sparse polynomial interpolation over `F_p`.
///
/// Given `y_evals[j] = f(g^j) mod p` for `j = 0..2t-1`, where `g` is a primitive root of `F_p^*`
/// with known factorization `p_minus_1_factors` of `p - 1`:
/// 1. Runs Berlekamp-Massey to recover the degree-`t` locator `Lambda(Z) = prod (Z - g^{e_r})`.
/// 2. Extracts all `F_p` roots `alpha_r = g^{e_r}` via Cantor-Zassenhaus.
/// 3. Recovers exact exponents `e_r = dlog_g(alpha_r)` via Pohlig-Hellman.
/// 4. Solves the `t x t` transposed Vandermonde system in exact `O(t^2)` via Lagrange / Zippel
///    synthetic division `Q_r(Z) = Lambda(Z) / (Z - alpha_r)` and `c_r = (sum q_{r,j} y_j) / Lambda'(alpha_r)`.
///
/// Returns `Some(terms)` sorted by exponent `(e_r, c_r)` if `Lambda` splits into `L` distinct nonzero roots in `F_p^*`.
pub fn ben_or_tiwari_recover(
    y_evals: &[u64],
    g: u64,
    p: u64,
    p_minus_1_factors: &[(u64, u32)],
    rng: &mut SplitMix64,
    cnt: &mut FmulCounter,
) -> Option<(Vec<(u64, u64)>, BmResult)> {
    let bm = berlekamp_massey(y_evals, p, cnt);
    let t = bm.length;
    if t == 0 {
        return Some((Vec::new(), bm));
    }
    if bm.locator.deg() != Some(t) {
        return None;
    }
    let roots = find_roots_fp(&bm.locator, p, rng, cnt);
    if roots.len() != t || roots.contains(&0) {
        return None;
    }
    let loc_deriv = bm.locator.derivative(p);
    let mut terms = Vec::with_capacity(t);
    for &alpha in &roots {
        let e = pohlig_hellman_fp(g, alpha, p, p_minus_1_factors, cnt)?;
        // Q_r(Z) = Lambda(Z) / (Z - alpha) = sum_{j=0}^{t-1} q_j Z^j
        let (q_poly, rem) = bm.locator.div_by_linear(alpha, p, cnt);
        if rem != 0 {
            return None;
        }
        // Numerator = sum_{j=0}^{t-1} q_j * y_evals[j] mod p
        let mut num = 0u64;
        for (j, &qj) in q_poly.coeffs.iter().enumerate() {
            if qj != 0 {
                let prod = mod_mul(qj, y_evals[j] % p, p, cnt);
                num = mod_add(num, prod, p);
            }
        }
        let denom = loc_deriv.eval(alpha, p, cnt);
        let inv_denom = mod_inv(denom, p, cnt)?;
        let coeff = mod_mul(num, inv_denom, p, cnt);
        if coeff != 0 {
            terms.push((e, coeff));
        }
    }
    terms.sort_by_key(|x| x.0);
    Some((terms, bm))
}

/// Evaluate a sparse polynomial `sum c_r * x^{e_r} mod p` (uncounted oracle evaluation).
pub fn eval_sparse_poly_raw(terms: &[(u64, u64)], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &(e, c) in terms {
        let xp = crate::fp::mod_pow_raw(x, e, p);
        acc = mod_add(acc, mod_mul_raw(c, xp, p), p);
    }
    acc
}

/// Exact Gaussian elimination rank of the `m x m` Hankel matrix `H_m[i][j] = seq[i + j] mod modulus`
/// over the prime field `F_modulus`.
pub fn hankel_rank_mod(seq: &[u64], m: usize, modulus: u64) -> usize {
    assert!(seq.len() >= 2 * m - 1, "need at least 2m - 1 samples for m x m Hankel");
    let mut mat: Vec<Vec<u64>> = (0..m)
        .map(|i| (0..m).map(|j| seq[i + j] % modulus).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..m {
        let mut pivot_row = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot_row = Some(r);
                break;
            }
        }
        let Some(pr) = pivot_row else {
            continue;
        };
        mat.swap(rank, pr);
        let inv_p = mod_inv_raw(mat[rank][col], modulus).expect("prime modulus");
        // Normalize pivot row from col..m.
        for val in mat[rank].iter_mut().skip(col) {
            *val = mod_mul_raw(*val, inv_p, modulus);
        }
        let pivot_snapshot: Vec<u64> = mat[rank][col..m].to_vec();
        for row in mat.iter_mut().skip(rank + 1) {
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for (offset, &pv) in pivot_snapshot.iter().enumerate() {
                let prod = mod_mul_raw(factor, pv, modulus);
                row[col + offset] = mod_sub(row[col + offset], prod, modulus);
            }
        }
        rank += 1;
    }
    rank
}

/// Exact `t = 1` Prony recovery for `F_p^+` additive map `f(x) = c * x` from `2` queries `y_0 = f(1), y_1 = f(g)`.
/// Returns `(alpha = y_1 / y_0, e = dlog_g(alpha), c = y_0)`!
pub fn prony_t1_additive_recover(
    y0: u64,
    y1: u64,
    g: u64,
    p: u64,
    p_minus_1_factors: &[(u64, u32)],
    cnt: &mut FmulCounter,
) -> Option<(u64, u64)> {
    if y0 == 0 {
        return None;
    }
    let inv_y0 = mod_inv(y0, p, cnt)?;
    let alpha = mod_mul(y1, inv_y0, p, cnt);
    // Locator is Z - alpha => root is alpha, exponent e = dlog_g(alpha), coeff c = y0.
    let e = pohlig_hellman_fp(g, alpha, p, p_minus_1_factors, cnt)?;
    let _neg_alpha = mod_neg(alpha, p);
    Some((e, y0 % p))
}
