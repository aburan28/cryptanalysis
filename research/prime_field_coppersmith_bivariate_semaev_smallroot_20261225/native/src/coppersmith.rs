use std::collections::BTreeMap;

use crate::bigint::BigInt;
use crate::ec::{mod_add, mod_inv, mod_mul, mod_sub, SplitMix64};

/// Exact bivariate integer polynomial `sum c_{a,b} x^a y^b`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BivPoly {
    pub terms: BTreeMap<(usize, usize), BigInt>,
}

impl BivPoly {
    pub fn zero() -> Self {
        Self {
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(c: BigInt) -> Self {
        let mut p = Self::zero();
        if !c.is_zero() {
            p.terms.insert((0, 0), c);
        }
        p
    }

    pub fn add_term(&mut self, a: usize, b: usize, c: BigInt) {
        if c.is_zero() {
            return;
        }
        let entry = self.terms.entry((a, b)).or_insert_with(BigInt::zero);
        *entry = &*entry + &c;
        if entry.is_zero() {
            self.terms.remove(&(a, b));
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mut out = Self::zero();
        for (&(a1, b1), c1) in &self.terms {
            for (&(a2, b2), c2) in &other.terms {
                out.add_term(a1 + a2, b1 + b2, c1 * c2);
            }
        }
        out
    }

    pub fn eval_exact(&self, x: &BigInt, y: &BigInt) -> BigInt {
        let max_a = self.terms.keys().map(|&(a, _)| a).max().unwrap_or(0);
        let max_b = self.terms.keys().map(|&(_, b)| b).max().unwrap_or(0);
        let mut xp = vec![BigInt::one(); max_a + 1];
        for i in 1..=max_a {
            xp[i] = &xp[i - 1] * x;
        }
        let mut yp = vec![BigInt::one(); max_b + 1];
        for j in 1..=max_b {
            yp[j] = &yp[j - 1] * y;
        }
        let mut acc = BigInt::zero();
        for (&(a, b), c) in &self.terms {
            let term = &(c * &xp[a]) * &yp[b];
            acc = &acc + &term;
        }
        acc
    }

    pub fn deg_x(&self) -> usize {
        self.terms.keys().map(|&(a, _)| a).max().unwrap_or(0)
    }

    pub fn deg_y(&self) -> usize {
        self.terms.keys().map(|&(_, b)| b).max().unwrap_or(0)
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    /// Shift coordinates `(x, y) -> (x + x0, y + y0)` modulo `p` (keeping leading coeff monic if 1).
    pub fn shift_mod_p(&self, x0: u64, y0: u64, p: u64) -> Self {
        let mut acc: BTreeMap<(usize, usize), u64> = BTreeMap::new();
        let max_deg = self
            .terms
            .keys()
            .map(|&(a, b)| a.max(b))
            .max()
            .unwrap_or(0);
        let mut binom = vec![vec![0u64; max_deg + 1]; max_deg + 1];
        for i in 0..=max_deg {
            binom[i][0] = 1;
            for j in 1..=i {
                binom[i][j] = mod_add(binom[i - 1][j - 1], binom[i - 1][j], p);
            }
        }
        let mut x0p = vec![1u64; max_deg + 1];
        let mut y0p = vec![1u64; max_deg + 1];
        for i in 1..=max_deg {
            x0p[i] = mod_mul(x0p[i - 1], x0 % p, p);
            y0p[i] = mod_mul(y0p[i - 1], y0 % p, p);
        }

        for (&(a, b), c) in &self.terms {
            let cm = c.rem_euclid_u64(p);
            if cm == 0 {
                continue;
            }
            for i in 0..=a {
                let ci = mod_mul(binom[a][i], x0p[a - i], p);
                let cmi = mod_mul(cm, ci, p);
                for j in 0..=b {
                    let cj = mod_mul(binom[b][j], y0p[b - j], p);
                    let add_val = mod_mul(cmi, cj, p);
                    let entry = acc.entry((i, j)).or_insert(0);
                    *entry = mod_add(*entry, add_val, p);
                }
            }
        }

        let mut out = Self::zero();
        for ((a, b), v) in acc {
            if v != 0 {
                // Keep coefficients in symmetric range (-p/2, p/2] except leading 1
                let sv = if v > p / 2 {
                    BigInt::from_i128((v as i128) - (p as i128))
                } else {
                    BigInt::from_u64(v)
                };
                out.add_term(a, b, sv);
            }
        }
        out
    }
}

/// Build the exact `S_2`-symmetric quadratic conic `S_3^sym(u, v; x_Q) mod p`
/// where `u = x_1 + x_2`, `v = x_1 * x_2`, monic in `v^2`.
pub fn build_s3_sym_poly(p: u64, a_c: u64, b_c: u64, x_q: u64) -> BivPoly {
    let xq2 = mod_mul(x_q, x_q, p);
    let c00 = mod_sub(mod_mul(a_c, a_c, p), mod_mul(4, mod_mul(b_c, x_q, p), p), p);
    let c10 = mod_sub(
        0,
        mod_add(mod_mul(2, mod_mul(a_c, x_q, p), p), mod_mul(4, b_c, p), p),
        p,
    );
    let c01 = mod_sub(0, mod_add(mod_mul(4, xq2, p), mod_mul(2, a_c, p), p), p);
    let c20 = xq2;
    let c11 = mod_sub(0, mod_mul(2, x_q, p), p);
    let c02 = 1u64;

    let mut poly = BivPoly::zero();
    for ((a, b), v) in [
        ((0, 0), c00),
        ((1, 0), c10),
        ((0, 1), c01),
        ((2, 0), c20),
        ((1, 1), c11),
        ((0, 2), c02),
    ] {
        poly.add_term(a, b, BigInt::from_u64(v));
    }
    poly
}

/// Build the direct bidegree-(2, 2) Semaev polynomial `S_3(x_1, x_2, x_Q) mod p`,
/// monic in `x_1^2 x_2^2`.
pub fn build_s3_direct_poly(p: u64, a_c: u64, b_c: u64, x_q: u64) -> BivPoly {
    let xq2 = mod_mul(x_q, x_q, p);
    let c00 = mod_sub(mod_mul(a_c, a_c, p), mod_mul(4, mod_mul(b_c, x_q, p), p), p);
    let c10 = mod_sub(
        0,
        mod_add(mod_mul(2, mod_mul(a_c, x_q, p), p), mod_mul(4, b_c, p), p),
        p,
    );
    let c01 = c10;
    let c20 = xq2;
    let c02 = xq2;
    let c11 = mod_sub(0, mod_add(mod_mul(2, xq2, p), mod_mul(2, a_c, p), p), p);
    let c21 = mod_sub(0, mod_mul(2, x_q, p), p);
    let c12 = c21;
    let c22 = 1u64;

    let mut poly = BivPoly::zero();
    for ((a, b), v) in [
        ((0, 0), c00),
        ((1, 0), c10),
        ((0, 1), c01),
        ((2, 0), c20),
        ((1, 1), c11),
        ((0, 2), c02),
        ((2, 1), c21),
        ((1, 2), c12),
        ((2, 2), c22),
    ] {
        poly.add_term(a, b, BigInt::from_u64(v));
    }
    poly
}

/// Build a total-degree-2 bivariate polynomial `g(x, y) == 0 mod p` monic in `y^2`
/// with a planted root `(x_star, y_star)`.
pub fn build_deg2_planted_poly(
    p: u64,
    x_star: u64,
    y_star: u64,
    rng: &mut SplitMix64,
) -> BivPoly {
    let c10 = rng.gen_range(1, p);
    let c01 = rng.gen_range(1, p);
    let c20 = rng.gen_range(1, p);
    let c11 = rng.gen_range(1, p);
    let c02 = 1u64;
    let x2 = mod_mul(x_star, x_star, p);
    let y2 = mod_mul(y_star, y_star, p);
    let xy = mod_mul(x_star, y_star, p);
    let mut val = mod_mul(c02, y2, p);
    val = mod_add(val, mod_mul(c11, xy, p), p);
    val = mod_add(val, mod_mul(c20, x2, p), p);
    val = mod_add(val, mod_mul(c01, y_star, p), p);
    val = mod_add(val, mod_mul(c10, x_star, p), p);
    let c00 = mod_sub(0, val, p);

    let mut poly = BivPoly::zero();
    for ((a, b), v) in [
        ((0, 0), c00),
        ((1, 0), c10),
        ((0, 1), c01),
        ((2, 0), c20),
        ((1, 1), c11),
        ((0, 2), c02),
    ] {
        poly.add_term(a, b, BigInt::from_u64(v));
    }
    poly
}

#[derive(Clone, Debug)]
pub struct ShiftLattice {
    pub monomials: Vec<(usize, usize)>,
    pub scale_x: BigInt,
    pub scale_y: BigInt,
    pub p: u64,
    pub m_param: usize,
    pub basis: Vec<Vec<BigInt>>,
}

/// Construct triangular Howgrave-Graham shift lattice for a total-degree-2 bivariate polynomial
/// monic in `y^2` (used for both `S_3^sym(u', v')` and the total-degree-2 calibration control).
pub fn build_triangular_deg2_lattice(
    f_shifted: &BivPoly,
    p: u64,
    scale_x: u128,
    scale_y: u128,
    m_param: usize,
    t_extra: usize,
) -> ShiftLattice {
    let sx = BigInt::from_u128(scale_x.max(1));
    let sy = BigInt::from_u128(scale_y.max(1));
    let p_big = BigInt::from_u64(p);

    let max_d = 2 * m_param + t_extra;
    let mut monomials = Vec::new();
    for s in 0..=max_d {
        for b in 0..=s {
            let a = s - b;
            monomials.push((a, b));
        }
    }
    let dim = monomials.len();
    let mut mon_idx = BTreeMap::new();
    for (idx, &mon) in monomials.iter().enumerate() {
        mon_idx.insert(mon, idx);
    }

    let mut f_pows = Vec::with_capacity(m_param + 1);
    f_pows.push(BivPoly::constant(BigInt::one()));
    for k in 1..=m_param {
        f_pows.push(f_pows[k - 1].mul(f_shifted));
    }

    let mut p_pows = Vec::with_capacity(m_param + 1);
    p_pows.push(BigInt::one());
    for k in 1..=m_param {
        p_pows.push(&p_pows[k - 1] * &p_big);
    }

    let mut sx_pows = Vec::with_capacity(max_d + 1);
    let mut sy_pows = Vec::with_capacity(max_d + 1);
    sx_pows.push(BigInt::one());
    sy_pows.push(BigInt::one());
    for d in 1..=max_d {
        sx_pows.push(&sx_pows[d - 1] * &sx);
        sy_pows.push(&sy_pows[d - 1] * &sy);
    }

    let mut basis = Vec::with_capacity(dim);
    for &(a, b) in &monomials {
        let k = m_param.min(b / 2);
        let i = a;
        let j = b - 2 * k;
        let pmk = &p_pows[m_param - k];
        let mut row = vec![BigInt::zero(); dim];
        for (&(fa, fb), fc) in &f_pows[k].terms {
            let aa = fa + i;
            let bb = fb + j;
            let idx = mon_idx[&(aa, bb)];
            let scaled = &(fc * pmk) * &(&sx_pows[aa] * &sy_pows[bb]);
            row[idx] = &row[idx] + &scaled;
        }
        basis.push(row);
    }

    ShiftLattice {
        monomials,
        scale_x: sx,
        scale_y: sy,
        p,
        m_param,
        basis,
    }
}

/// Construct rectangular Jochemsz-May shift lattice for direct bidegree-(2, 2) `S_3(x_1', x_2')`
/// monic in `x_1^2 x_2^2`, monomials `[0, 2m + t] x [0, 2m]`.
pub fn build_rectangular_bideg2_lattice(
    f_shifted: &BivPoly,
    p: u64,
    scale_x: u128,
    scale_y: u128,
    m_param: usize,
    t_extra: usize,
) -> ShiftLattice {
    let sx = BigInt::from_u128(scale_x.max(1));
    let sy = BigInt::from_u128(scale_y.max(1));
    let p_big = BigInt::from_u64(p);

    let max_a = 2 * m_param + t_extra;
    let max_b = 2 * m_param;
    let mut monomials = Vec::new();
    for a in 0..=max_a {
        for b in 0..=max_b {
            monomials.push((a, b));
        }
    }
    let dim = monomials.len();
    let mut mon_idx = BTreeMap::new();
    for (idx, &mon) in monomials.iter().enumerate() {
        mon_idx.insert(mon, idx);
    }

    let mut f_pows = Vec::with_capacity(m_param + 1);
    f_pows.push(BivPoly::constant(BigInt::one()));
    for k in 1..=m_param {
        f_pows.push(f_pows[k - 1].mul(f_shifted));
    }

    let mut p_pows = Vec::with_capacity(m_param + 1);
    p_pows.push(BigInt::one());
    for k in 1..=m_param {
        p_pows.push(&p_pows[k - 1] * &p_big);
    }

    let mut sx_pows = Vec::with_capacity(max_a + 1);
    let mut sy_pows = Vec::with_capacity(max_b + 1);
    sx_pows.push(BigInt::one());
    sy_pows.push(BigInt::one());
    for d in 1..=max_a {
        sx_pows.push(&sx_pows[d - 1] * &sx);
    }
    for d in 1..=max_b {
        sy_pows.push(&sy_pows[d - 1] * &sy);
    }

    let mut basis = Vec::with_capacity(dim);
    for &(a, b) in &monomials {
        let k = m_param.min(a / 2).min(b / 2);
        let i = a - 2 * k;
        let j = b - 2 * k;
        let pmk = &p_pows[m_param - k];
        let mut row = vec![BigInt::zero(); dim];
        for (&(fa, fb), fc) in &f_pows[k].terms {
            let aa = fa + i;
            let bb = fb + j;
            let idx = mon_idx[&(aa, bb)];
            let scaled = &(fc * pmk) * &(&sx_pows[aa] * &sy_pows[bb]);
            row[idx] = &row[idx] + &scaled;
        }
        basis.push(row);
    }

    ShiftLattice {
        monomials,
        scale_x: sx,
        scale_y: sy,
        p,
        m_param,
        basis,
    }
}

/// Exact-`BigInt` LLL reduction (`delta = 0.99`) using overflow-safe power-of-2 scaled `f64`
/// Gram-Schmidt with iterative Babai size reduction and exact `BigInt` row updates.
pub fn lll_reduce(basis: &mut [Vec<BigInt>], delta: f64) {
    let n = basis.len();
    if n <= 1 {
        return;
    }
    let cols = basis[0].len();

    let max_bits = basis
        .iter()
        .flat_map(|r| r.iter())
        .map(BigInt::bit_len)
        .max()
        .unwrap_or(0);
    let shift: i32 = (max_bits as i32) - 40;

    let mut bf: Vec<Vec<f64>> = basis
        .iter()
        .map(|row| row.iter().map(|v| v.to_f64_shifted(shift)).collect())
        .collect();
    let mut bstar = vec![vec![0.0f64; cols]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut norm2 = vec![0.0f64; n];

    // Recompute Gram-Schmidt orthogonalization for a SINGLE row `i` (O(i * cols)),
    // assuming rows `0..i` are already orthogonalized.
    #[allow(clippy::needless_range_loop)]
    let recompute_gs_row = |i: usize,
                            bf: &[Vec<f64>],
                            bstar: &mut [Vec<f64>],
                            mu: &mut [Vec<f64>],
                            norm2: &mut [f64]| {
        bstar[i].copy_from_slice(&bf[i]);
        for j in 0..i {
            let mut dot = 0.0f64;
            for c in 0..cols {
                dot += bf[i][c] * bstar[j][c];
            }
            let m_ij = if norm2[j] > 1e-300 {
                dot / norm2[j]
            } else {
                0.0
            };
            mu[i][j] = m_ij;
            if m_ij != 0.0 {
                for c in 0..cols {
                    bstar[i][c] -= m_ij * bstar[j][c];
                }
            }
        }
        // Second pass (DGKS re-orthogonalization) for numerical stability
        for j in 0..i {
            let mut dot = 0.0f64;
            for c in 0..cols {
                dot += bstar[i][c] * bstar[j][c];
            }
            let corr = if norm2[j] > 1e-300 {
                dot / norm2[j]
            } else {
                0.0
            };
            mu[i][j] += corr;
            if corr != 0.0 {
                for c in 0..cols {
                    bstar[i][c] -= corr * bstar[j][c];
                }
            }
        }
        let mut n2 = 0.0f64;
        for c in 0..cols {
            n2 += bstar[i][c] * bstar[i][c];
        }
        norm2[i] = n2;
    };

    recompute_gs_row(0, &bf, &mut bstar, &mut mu, &mut norm2);
    let mut gs_valid = 1usize;

    let mut k = 1usize;
    let mut swap_guard = 0usize;
    let max_swaps = n * n * 40 + 5000;

    while k < n {
        while gs_valid <= k {
            recompute_gs_row(gs_valid, &bf, &mut bstar, &mut mu, &mut norm2);
            gs_valid += 1;
        }

        // Iterative Babai size reduction on row k (recomputing ONLY row k, zero row cloning!)
        for _pass in 0..8 {
            let mut changed = false;
            let mut large_step = false;
            for j in (0..k).rev() {
                let m_kj = mu[k][j];
                if m_kj.abs() > 0.500_001 {
                    let q_big = BigInt::from_rounded_f64(m_kj);
                    if !q_big.is_zero() {
                        let (lo, hi) = basis.split_at_mut(k);
                        let row_j = &lo[j];
                        let row_k = &mut hi[0];
                        for (rk, rj) in row_k.iter_mut().zip(row_j.iter()) {
                            rk.sub_mul_assign(&q_big, rj);
                        }
                        let q_f = q_big.to_f64();
                        if q_f.abs() > 1e5 {
                            large_step = true;
                        }
                        let (mu_lo, mu_hi) = mu.split_at_mut(k);
                        for (m_kl, &m_jl) in mu_hi[0].iter_mut().zip(mu_lo[j].iter()).take(j) {
                            *m_kl -= q_f * m_jl;
                        }
                        mu_hi[0][j] -= q_f;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
            for (bf_c, b_c) in bf[k].iter_mut().zip(basis[k].iter()) {
                *bf_c = b_c.to_f64_shifted(shift);
            }
            recompute_gs_row(k, &bf, &mut bstar, &mut mu, &mut norm2);
            if !large_step {
                let mut still_big = false;
                for &m_kj in mu[k].iter().take(k) {
                    if m_kj.abs() > 0.51 {
                        still_big = true;
                        break;
                    }
                }
                if !still_big {
                    break;
                }
            }
        }

        let lovasz_lhs = norm2[k];
        let lovasz_rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * norm2[k - 1];
        if lovasz_lhs >= lovasz_rhs || swap_guard >= max_swaps {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            bf.swap(k, k - 1);
            // Fast O(cols) exact Gram-Schmidt swap update (refreshing from exact bf periodically)
            let mu0 = mu[k][k - 1];
            let b0 = norm2[k - 1];
            let b1 = norm2[k];
            let b_new = b1 + mu0 * mu0 * b0;
            if b_new > 1e-300 && b0 > 1e-300 && !swap_guard.is_multiple_of(128) {
                let mu_new = mu0 * b0 / b_new;
                let ratio = b1 / b_new;
                let (bs_lo, bs_hi) = bstar.split_at_mut(k);
                let row_km1 = &mut bs_lo[k - 1];
                let row_k = &mut bs_hi[0];
                for (u, v) in row_km1.iter_mut().zip(row_k.iter_mut()) {
                    let old_u = *u;
                    let old_v = *v;
                    *u = old_v + mu0 * old_u;
                    *v = ratio * old_u - mu_new * old_v;
                }
                norm2[k - 1] = b_new;
                norm2[k] = b1 * b0 / b_new;
                mu[k][k - 1] = mu_new;
                let (m_lo, m_hi) = mu.split_at_mut(k);
                m_lo[k - 1][..(k - 1)].swap_with_slice(&mut m_hi[0][..(k - 1)]);
                // Rows > k will be lazily refreshed only when k advances back up
                if gs_valid > k + 1 {
                    gs_valid = k + 1;
                }
            } else {
                gs_valid = k - 1;
            }
            k = if k > 1 { k - 1 } else { 1 };
            swap_guard += 1;
        }
    }
}

/// Convert a scaled lattice row back into an exact unscaled bivariate integer polynomial `h(x, y)`.
pub fn row_to_bivpoly(lat: &ShiftLattice, row: &[BigInt]) -> BivPoly {
    let max_a = lat.monomials.iter().map(|&(a, _)| a).max().unwrap_or(0);
    let max_b = lat.monomials.iter().map(|&(_, b)| b).max().unwrap_or(0);
    let mut sx_pows = vec![BigInt::one(); max_a + 1];
    let mut sy_pows = vec![BigInt::one(); max_b + 1];
    for a in 1..=max_a {
        sx_pows[a] = &sx_pows[a - 1] * &lat.scale_x;
    }
    for b in 1..=max_b {
        sy_pows[b] = &sy_pows[b - 1] * &lat.scale_y;
    }

    let mut poly = BivPoly::zero();
    for (idx, &(a, b)) in lat.monomials.iter().enumerate() {
        if !row[idx].is_zero() {
            let denom = &sx_pows[a] * &sy_pows[b];
            let coeff = row[idx].div_exact(&denom);
            poly.add_term(a, b, coeff);
        }
    }
    poly
}

/// Exact Howgrave-Graham norm check:
/// Returns `(norm_ratio, exact_hg_satisfied)` where `exact_hg_satisfied` checks
/// `dim * ||row||_2^2 < p^(2*m)` in exact `BigInt` arithmetic!
pub fn howgrave_graham_norm_check(row: &[BigInt], p: u64, m_param: usize) -> (f64, bool) {
    let dim = row.len();
    let mut norm2 = BigInt::zero();
    for c in row {
        let sq = c * c;
        norm2 = &norm2 + &sq;
    }
    let pm = BigInt::from_u64(p).pow_u32(m_param as u32);
    let p2m = &pm * &pm;
    let lhs = &BigInt::from_u64(dim as u64) * &norm2;
    let satisfied = lhs < p2m;

    let ratio = if norm2.is_zero() {
        0.0
    } else {
        let log2_lhs = lhs.log2_abs();
        let log2_rhs = p2m.log2_abs();
        let log2_ratio = 0.5 * (log2_lhs - log2_rhs);
        if log2_ratio > 500.0 {
            f64::powf(2.0, 500.0)
        } else {
            log2_ratio.exp2()
        }
    };
    (ratio, satisfied)
}

/// Exact theoretical Minkowski determinant ratio `det(L)^(1/dim) / (p^m / sqrt(dim))`
/// for the lower-triangular triangular-deg2 shift lattice.
pub fn minkowski_det_ratio_triangular_deg2(
    p: u64,
    scale_x: u128,
    scale_y: u128,
    m_param: usize,
    t_extra: usize,
) -> f64 {
    let max_d = 2 * m_param + t_extra;
    let mut s_k: f64 = 0.0;
    let mut s_x: f64 = 0.0;
    let mut s_y: f64 = 0.0;
    let mut dim: usize = 0;
    for s in 0..=max_d {
        for b in 0..=s {
            let a = s - b;
            let k = m_param.min(b / 2);
            s_k += k as f64;
            s_x += a as f64;
            s_y += b as f64;
            dim += 1;
        }
    }
    let log2_p = (p as f64).log2();
    let log2_sx = (scale_x.max(1) as f64).log2();
    let log2_sy = (scale_y.max(1) as f64).log2();
    // det(L) = sx^{s_x} * sy^{s_y} * p^{m*dim - s_k}
    // log2(det^{1/dim} / (p^m / sqrt(dim))) = (s_x*log2_sx + s_y*log2_sy - s_k*log2_p)/dim + 0.5*log2(dim)
    let log2_ratio = (s_x * log2_sx + s_y * log2_sy - s_k * log2_p) / (dim as f64)
        + 0.5 * (dim as f64).log2();
    log2_ratio.min(500.0).exp2()
}

/// Minimum Howgrave-Graham norm ratio among NON-CONSTANT basis vectors (`deg(h) >= 1`),
/// separating genuine small-norm polynomials from the trivial constant row `(p^m, 0, ..., 0)`.
pub fn min_nonconstant_hg_ratio(basis: &[Vec<BigInt>], p: u64, m_param: usize) -> f64 {
    let mut best = f64::INFINITY;
    for row in basis {
        let non_const = row.iter().skip(1).any(|v| !v.is_zero());
        if non_const {
            let (r, _) = howgrave_graham_norm_check(row, p, m_param);
            if r < best {
                best = r;
            }
        }
    }
    best
}

// ============================================================================
// Exact Polynomial-Time Modular Sylvester Resultant + Cantor-Zassenhaus Roots
// ============================================================================

const RESULTANT_PRIMES: [u64; 2] = [2_305_843_009_213_693_951, 1_152_921_504_606_846_883];

/// Univariate polynomial over `F_q` (little-endian: `c[i]` is coeff of `x^i`).
fn poly_trim(p: &mut Vec<u64>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

fn poly_eval_mod(poly: &[u64], x: u64, q: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, x, q), c, q);
    }
    acc
}

fn poly_mul_mod(a: &[u64], b: &[u64], q: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = mod_add(out[i + j], mod_mul(av, bv, q), q);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_rem_mod(mut a: Vec<u64>, b: &[u64], q: u64) -> Vec<u64> {
    poly_trim(&mut a);
    if b.is_empty() {
        return a;
    }
    let db = b.len() - 1;
    let inv_lc = mod_inv(b[db], q).expect("monic/nonzero divisor");
    while a.len() > db {
        let da = a.len() - 1;
        let factor = mod_mul(a[da], inv_lc, q);
        let shift = da - db;
        for j in 0..=db {
            let sub = mod_mul(factor, b[j], q);
            a[shift + j] = mod_sub(a[shift + j], sub, q);
        }
        poly_trim(&mut a);
    }
    a
}

fn poly_div_exact_mod(mut a: Vec<u64>, b: &[u64], q: u64) -> Vec<u64> {
    poly_trim(&mut a);
    let db = b.len() - 1;
    if a.len() <= db {
        return Vec::new();
    }
    let inv_lc = mod_inv(b[db], q).expect("nonzero lc");
    let mut quot = vec![0u64; a.len() - db];
    while a.len() > db {
        let da = a.len() - 1;
        let factor = mod_mul(a[da], inv_lc, q);
        let shift = da - db;
        quot[shift] = factor;
        for j in 0..=db {
            let sub = mod_mul(factor, b[j], q);
            a[shift + j] = mod_sub(a[shift + j], sub, q);
        }
        poly_trim(&mut a);
    }
    poly_trim(&mut quot);
    quot
}

fn poly_gcd_mod(mut a: Vec<u64>, mut b: Vec<u64>, q: u64) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem_mod(a, &b, q);
        a = b;
        b = r;
    }
    if let Some(&lc) = a.last() {
        let inv = mod_inv(lc, q).expect("nonzero lc");
        for c in &mut a {
            *c = mod_mul(*c, inv, q);
        }
    }
    a
}

fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], q: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut cur = poly_rem_mod(base.to_vec(), modulus, q);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_rem_mod(poly_mul_mod(&res, &cur, q), modulus, q);
        }
        exp >>= 1;
        if exp > 0 {
            cur = poly_rem_mod(poly_mul_mod(&cur, &cur, q), modulus, q);
        }
    }
    res
}

/// Cantor-Zassenhaus polynomial-time extraction of ALL roots of `f(x) == 0 mod q`.
pub fn find_roots_mod_q(f: &[u64], q: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let mut poly = f.to_vec();
    poly_trim(&mut poly);
    if poly.len() <= 1 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    if poly[0] == 0 {
        roots.push(0);
        while !poly.is_empty() && poly[0] == 0 {
            poly.remove(0);
        }
    }
    if poly.len() <= 1 {
        return roots;
    }

    // Compute g(x) = gcd(poly(x), x^q - x mod poly(x))
    let x_poly = vec![0u64, 1u64];
    let mut xq = poly_pow_mod(&x_poly, q, &poly, q);
    if xq.len() < 2 {
        xq.resize(2, 0);
    }
    xq[1] = mod_sub(xq[1], 1, q);
    poly_trim(&mut xq);
    let mut g = poly_gcd_mod(poly, xq, q);
    if g.len() <= 1 {
        return roots;
    }

    let mut stack = vec![g];
    let half = (q - 1) / 2;
    while let Some(cur) = stack.pop() {
        let deg = cur.len() - 1;
        if deg == 0 {
            continue;
        }
        if deg == 1 {
            // cur = c0 + 1*x => root = -c0 mod q
            roots.push(mod_sub(0, cur[0], q));
            continue;
        }
        let mut split_done = false;
        for _ in 0..64 {
            let c = rng.gen_range(1, q);
            let shifted = vec![c, 1u64];
            let mut pwr = poly_pow_mod(&shifted, half, &cur, q);
            if pwr.is_empty() {
                pwr.push(q - 1);
            } else {
                pwr[0] = mod_sub(pwr[0], 1, q);
            }
            poly_trim(&mut pwr);
            let d = poly_gcd_mod(cur.clone(), pwr, q);
            if d.len() > 1 && d.len() < cur.len() {
                let other = poly_div_exact_mod(cur.clone(), &d, q);
                stack.push(d);
                stack.push(other);
                split_done = true;
                break;
            }
        }
        if !split_done {
            // Should not occur for squarefree split polynomial over odd prime q
            g = cur;
            let _ = g;
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Exact Gaussian elimination determinant over `F_q`.
#[allow(clippy::needless_range_loop)]
fn det_mod_q(mut mat: Vec<Vec<u64>>, q: u64) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut det = 1u64;
    for col in 0..n {
        let mut piv = None;
        for row in col..n {
            if mat[row][col] != 0 {
                piv = Some(row);
                break;
            }
        }
        let Some(p_row) = piv else {
            return 0;
        };
        if p_row != col {
            mat.swap(p_row, col);
            det = mod_sub(0, det, q);
        }
        let p_val = mat[col][col];
        det = mod_mul(det, p_val, q);
        let inv_p = mod_inv(p_val, q).expect("nonzero pivot");
        for row in (col + 1)..n {
            if mat[row][col] != 0 {
                let factor = mod_mul(mat[row][col], inv_p, q);
                for c in col..n {
                    let sub = mod_mul(factor, mat[col][c], q);
                    mat[row][c] = mod_sub(mat[row][c], sub, q);
                }
            }
        }
    }
    det
}

/// Compute `Res_y(h1(x, y), h2(x, y)) mod q` as a univariate polynomial in `F_q[x]`
/// via exact Sylvester determinant evaluation and Newton interpolation.
fn resultant_y_mod_q(h1: &BivPoly, h2: &BivPoly, q: u64) -> Vec<u64> {
    let d1 = h1.deg_y();
    let d2 = h2.deg_y();
    if d1 == 0 || d2 == 0 {
        return Vec::new();
    }
    // Extract coefficient polynomials in x for each y-degree: a_i(x) for i=0..=d1, b_j(x) for j=0..=d2
    let mut a_polys: Vec<Vec<u64>> = vec![Vec::new(); d1 + 1];
    let mut b_polys: Vec<Vec<u64>> = vec![Vec::new(); d2 + 1];
    for (&(ax, by), c) in &h1.terms {
        let cm = c.rem_euclid_u64(q);
        if cm != 0 {
            if a_polys[by].len() <= ax {
                a_polys[by].resize(ax + 1, 0);
            }
            a_polys[by][ax] = mod_add(a_polys[by][ax], cm, q);
        }
    }
    for (&(ax, by), c) in &h2.terms {
        let cm = c.rem_euclid_u64(q);
        if cm != 0 {
            if b_polys[by].len() <= ax {
                b_polys[by].resize(ax + 1, 0);
            }
            b_polys[by][ax] = mod_add(b_polys[by][ax], cm, q);
        }
    }
    for p_vec in &mut a_polys {
        poly_trim(p_vec);
    }
    for p_vec in &mut b_polys {
        poly_trim(p_vec);
    }

    // Effective y-degrees mod q
    let mut eff_d1 = d1;
    while eff_d1 > 0 && a_polys[eff_d1].is_empty() {
        eff_d1 -= 1;
    }
    let mut eff_d2 = d2;
    while eff_d2 > 0 && b_polys[eff_d2].is_empty() {
        eff_d2 -= 1;
    }
    if eff_d1 == 0 || eff_d2 == 0 {
        return Vec::new();
    }

    let max_dx1 = a_polys[..=eff_d1]
        .iter()
        .map(|v| v.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    let max_dx2 = b_polys[..=eff_d2]
        .iter()
        .map(|v| v.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    let res_deg_bound = eff_d2 * max_dx1 + eff_d1 * max_dx2;
    let n_pts = res_deg_bound + 1;
    let syl_dim = eff_d1 + eff_d2;

    let mut xs = Vec::with_capacity(n_pts);
    let mut ys = Vec::with_capacity(n_pts);
    for t in 0..n_pts {
        let x0 = t as u64;
        let av: Vec<u64> = a_polys[..=eff_d1]
            .iter()
            .map(|p_vec| poly_eval_mod(p_vec, x0, q))
            .collect();
        let bv: Vec<u64> = b_polys[..=eff_d2]
            .iter()
            .map(|p_vec| poly_eval_mod(p_vec, x0, q))
            .collect();
        let mut mat = vec![vec![0u64; syl_dim]; syl_dim];
        // First eff_d2 rows: shifts of h1 (highest y-degree first)
        for r in 0..eff_d2 {
            for k in 0..=eff_d1 {
                mat[r][r + k] = av[eff_d1 - k];
            }
        }
        // Next eff_d1 rows: shifts of h2
        for r in 0..eff_d1 {
            for k in 0..=eff_d2 {
                mat[eff_d2 + r][r + k] = bv[eff_d2 - k];
            }
        }
        xs.push(x0);
        ys.push(det_mod_q(mat, q));
    }

    // Newton divided differences interpolation
    let mut dd = ys;
    for j in 1..n_pts {
        for i in (j..n_pts).rev() {
            let num = mod_sub(dd[i], dd[i - 1], q);
            let den = mod_sub(xs[i], xs[i - j], q);
            dd[i] = mod_mul(num, mod_inv(den, q).expect("distinct nodes"), q);
        }
    }
    // Convert Newton form to monomial basis
    let mut poly = vec![dd[n_pts - 1]];
    for i in (0..(n_pts - 1)).rev() {
        // poly = poly * (x - xs[i]) + dd[i]
        let mut next = vec![0u64; poly.len() + 1];
        for (k, &c) in poly.iter().enumerate() {
            next[k + 1] = mod_add(next[k + 1], c, q);
            let sub = mod_mul(c, xs[i], q);
            next[k] = mod_sub(next[k], sub, q);
        }
        next[0] = mod_add(next[0], dd[i], q);
        poly = next;
    }
    poly_trim(&mut poly);
    poly
}

fn lift_signed_mod_q(r: u64, q: u64) -> i128 {
    if r > q / 2 {
        (r as i128) - (q as i128)
    } else {
        r as i128
    }
}

/// Extract ALL exact small integer roots `(x, y)` with `|x| <= max_x`, `|y| <= max_y`
/// satisfying BOTH `h1(x, y) == 0` AND `hj(x, y) == 0` OVER `Z` in pure polynomial time
/// via Sylvester resultant + Cantor-Zassenhaus (zero brute-force search!).
pub fn extract_integer_roots_resultant(
    polys: &[BivPoly],
    max_x: i128,
    max_y: i128,
    rng: &mut SplitMix64,
) -> (Vec<(i128, i128)>, usize, usize) {
    if polys.len() < 2 {
        return (Vec::new(), 0, 0);
    }
    let h1 = &polys[0];
    let mut found: Vec<(i128, i128)> = Vec::new();
    let mut partner_idx = 0usize;
    let mut res_deg = 0usize;

    // Scan partner h_j (j >= 1) until we find an algebraically independent resultant Res_y(h1, hj) != 0
    for (j, hj) in polys.iter().enumerate().skip(1).take(10) {
        let mut got_nonzero = false;
        for &q in &RESULTANT_PRIMES {
            let res_poly = resultant_y_mod_q(h1, hj, q);
            if res_poly.len() <= 1 {
                continue;
            }
            got_nonzero = true;
            partner_idx = j;
            res_deg = res_poly.len() - 1;
            let x_roots_mod = find_roots_mod_q(&res_poly, q, rng);
            for rx in x_roots_mod {
                let x_cand = lift_signed_mod_q(rx, q);
                if x_cand.abs() > max_x {
                    continue;
                }
                let x_big = BigInt::from_i128(x_cand);
                // Substitute x = x_cand into exact BigInt h1(x_cand, y) -> univariate poly in y
                let mut hy_terms: BTreeMap<usize, BigInt> = BTreeMap::new();
                for (&(ax, by), c) in &h1.terms {
                    let term = c * &x_big.pow_u32(ax as u32);
                    let entry = hy_terms.entry(by).or_insert_with(BigInt::zero);
                    *entry = &*entry + &term;
                }
                let max_by = hy_terms.keys().copied().max().unwrap_or(0);
                let mut hy_mod = vec![0u64; max_by + 1];
                for (&by, c) in &hy_terms {
                    hy_mod[by] = c.rem_euclid_u64(q);
                }
                poly_trim(&mut hy_mod);
                // If h1(x_cand, y) vanishes identically, fall back to hj(x_cand, y)
                let y_roots_mod = if hy_mod.len() > 1 {
                    find_roots_mod_q(&hy_mod, q, rng)
                } else {
                    let mut hj_terms: BTreeMap<usize, BigInt> = BTreeMap::new();
                    for (&(ax, by), c) in &hj.terms {
                        let term = c * &x_big.pow_u32(ax as u32);
                        let entry = hj_terms.entry(by).or_insert_with(BigInt::zero);
                        *entry = &*entry + &term;
                    }
                    let max_by2 = hj_terms.keys().copied().max().unwrap_or(0);
                    let mut hj_mod = vec![0u64; max_by2 + 1];
                    for (&by, c) in &hj_terms {
                        hj_mod[by] = c.rem_euclid_u64(q);
                    }
                    poly_trim(&mut hj_mod);
                    find_roots_mod_q(&hj_mod, q, rng)
                };
                for ry in y_roots_mod {
                    let y_cand = lift_signed_mod_q(ry, q);
                    if y_cand.abs() > max_y {
                        continue;
                    }
                    let y_big = BigInt::from_i128(y_cand);
                    // EXACT over-Z verification in arbitrary-precision BigInt!
                    if h1.eval_exact(&x_big, &y_big).is_zero()
                        && hj.eval_exact(&x_big, &y_big).is_zero()
                        && !found.contains(&(x_cand, y_cand))
                    {
                        found.push((x_cand, y_cand));
                    }
                }
            }
            if !found.is_empty() {
                return (found, partner_idx, res_deg);
            }
        }
        if got_nonzero && !found.is_empty() {
            break;
        }
    }
    (found, partner_idx, res_deg)
}

/// Exact integer square root for non-negative `u128`.
pub fn exact_isqrt_u128(n: u128) -> Option<u128> {
    if n == 0 {
        return Some(0);
    }
    let mut x = (n as f64).sqrt() as u128;
    if x == 0 {
        x = 1;
    }
    loop {
        let nx = (x + n / x) / 2;
        if nx >= x {
            break;
        }
        x = nx;
    }
    [x.saturating_sub(1), x, x + 1]
        .into_iter()
        .find(|&cand| cand.checked_mul(cand) == Some(n))
}

/// Recover `(x1, x2)` from elementary symmetric integers `u = x1 + x2`, `v = x1 * x2`
/// by solving `T^2 - u T + v = 0` over `Z`.
pub fn recover_x1_x2_from_uv(u: i128, v: i128) -> Option<(u64, u64)> {
    if u < 0 || v < 0 {
        return None;
    }
    let u2 = (u as u128).checked_mul(u as u128)?;
    let four_v = (v as u128).checked_mul(4)?;
    if u2 < four_v {
        return None;
    }
    let disc = u2 - four_v;
    let s = exact_isqrt_u128(disc)?;
    let uu = u as u128;
    if uu < s || !(uu - s).is_multiple_of(2) {
        return None;
    }
    let x1 = (uu - s) / 2;
    let x2 = (uu + s) / 2;
    Some((x1 as u64, x2 as u64))
}
