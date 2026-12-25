#![forbid(unsafe_code)]

//! Blind target-field smooth-element index calculus in mu_r subset F_{p^k}^*.
//! Uses Z[x]/(x^k - c) degree-1 prime ideals (q, x - s) with q <= B,
//! k-coordinate Schirokauer map in (Z/r^2 Z)[x]/(x^k - c), and exact F_r
//! left-nullspace Gaussian elimination.

use crate::ec::CurveFp;
use crate::fp::{fp_inv_raw, fp_pow_raw, is_prime_u64, mod_inv_u128, OpCounter};
use crate::fpk::{Fpk, FpkParams, MAX_K};

#[derive(Clone, Debug)]
pub struct FactorBaseIdeal {
    pub q: u64,
    pub s: u64, // root of x^k - c == 0 mod q
}

#[derive(Clone, Debug)]
pub struct TateIcResult {
    pub recovered_s: Option<u64>,
    pub completed: bool,
    pub fb_size: usize,
    pub schirokauer_cols: usize,
    pub relations_collected: usize,
    pub trials: u64,
    pub miller_ops: OpCounter,
    pub final_exp_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub total_mul_eq: u64,
}

struct XorShift64(u64);
impl XorShift64 {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

/// Build degree-1 prime-ideal factor base { (q, s) : q <= B, s^k == c mod q }.
pub fn build_factor_base(k: usize, f_c: u64, bound: u64) -> Vec<FactorBaseIdeal> {
    let mut fb = Vec::new();
    for q in 2..=bound {
        if !is_prime_u64(q) {
            continue;
        }
        let c_mod = f_c % q;
        for s in 0..q {
            if fp_pow_raw(s, k as u64, q) == c_mod {
                fb.push(FactorBaseIdeal { q, s });
            }
        }
    }
    fb
}

/// Compute exact algebraic norm N_{Q[x]/(x^k - c)/Q}(a) using exact integer determinant
/// of the multiplication-by-a companion matrix (via bareiss/Gaussian over i128).
fn norm_abs_i128(coeffs: &[i64], k: usize, f_c: u64) -> Option<u128> {
    // Build k x k matrix M where row i is coeffs * x^i mod (x^k - c)
    let mut m = [[0f64; MAX_K]; MAX_K];
    let mut mi = [[0i128; MAX_K]; MAX_K];
    let fc = f_c as i128;
    #[allow(clippy::needless_range_loop)]
    for col in 0..k {
        for (j, &cj) in coeffs.iter().enumerate().take(k) {
            let deg = j + col;
            let (idx, mult) = if deg < k {
                (deg, 1i128)
            } else {
                (deg - k, fc)
            };
            mi[idx][col] += (cj as i128) * mult;
        }
    }
    // Quick magnitude guard for i128 overflow
    let mut max_abs = 1f64;
    for r in 0..k {
        let mut row_norm = 0f64;
        for c in 0..k {
            let v = mi[r][c] as f64;
            m[r][c] = v;
            row_norm += v * v;
        }
        max_abs *= row_norm.sqrt();
    }
    let _ = m;
    if max_abs > 1e35 {
        return None;
    }
    // Exact Bareiss determinant over i128
    let mut prev_pivot = 1i128;
    let mut sign = 1i128;
    for i in 0..k {
        if mi[i][i] == 0 {
            let mut found = None;
            for (r, row) in mi.iter().enumerate().take(k).skip(i + 1) {
                if row[i] != 0 {
                    found = Some(r);
                    break;
                }
            }
            let Some(r) = found else {
                return Some(0);
            };
            mi.swap(i, r);
            sign = -sign;
        }
        let piv = mi[i][i];
        for r in (i + 1)..k {
            for c in (i + 1)..k {
                let num = mi[r][c].checked_mul(piv)?.checked_sub(mi[r][i].checked_mul(mi[i][c])?)?;
                mi[r][c] = num / prev_pivot;
            }
            mi[r][i] = 0;
        }
        prev_pivot = piv;
    }
    let det = mi[k - 1][k - 1].checked_mul(sign)?;
    Some(det.unsigned_abs())
}

/// Evaluate polynomial a(s) mod q.
fn eval_poly_mod(coeffs: &[i64], k: usize, s: u64, q: u64) -> u64 {
    let mut acc = 0u128;
    let q128 = q as u128;
    let s128 = s as u128;
    for &coef in coeffs[..k].iter().rev() {
        let cm = ((coef as i128).rem_euclid(q as i128)) as u128;
        acc = (acc * s128 + cm) % q128;
    }
    acc as u64
}

/// Check if element alpha = sum c_i x^i factors completely over degree-1 prime ideals in `fb`.
/// If so, return exponent vector of length fb.len().
fn try_factor_over_fb(
    coeffs: &[i64],
    k: usize,
    f_c: u64,
    bound: u64,
    fb: &[FactorBaseIdeal],
    fb_by_q: &[(u64, usize, usize)], // (q, start, len)
    ops: &mut OpCounter,
) -> Option<Vec<i64>> {
    let mut rem = norm_abs_i128(coeffs, k, f_c)?;
    if rem == 0 {
        return None;
    }
    // Charge norm computation (~k^2 F_p muls)
    ops.fp_muls += (k * k) as u64;

    let mut exps = Vec::new();
    let mut matched: Vec<(usize, i64)> = Vec::new();
    for &(q, start, len) in fb_by_q {
        if rem == 1 {
            break;
        }
        let q128 = q as u128;
        if (q128 * q128) > rem && rem > (bound as u128) {
            return None;
        }
        ops.fp_adds += 1; // trial division step
        if rem % q128 != 0 {
            continue;
        }
        // Check degree-1 roots in this prime q
        let mut total_v = 0i64;
        while rem % q128 == 0 {
            rem /= q128;
            total_v += 1;
        }
        let mut hits = Vec::new();
        for offset in 0..len {
            let idx = start + offset;
            if eval_poly_mod(coeffs, k, fb[idx].s, q) == 0 {
                hits.push(idx);
            }
        }
        // Exact single degree-1 ideal hit (avoids ambiguous higher-degree splitting)
        if hits.len() == 1 {
            matched.push((hits[0], total_v));
        } else if hits.len() > 1 {
            // Multiple degree-1 ideals divide alpha: reject for clean valuation accounting
            return None;
        } else {
            // Higher-degree prime ideal factor divides alpha: reject
            return None;
        }
    }
    if rem != 1 {
        return None;
    }
    exps.resize(fb.len(), 0i64);
    for (idx, v) in matched {
        exps[idx] = v;
    }
    Some(exps)
}

/// Centered lift of Fpk element into Z[x]/(x^k - c) with coefficients in (-p/2, p/2].
fn centered_lift(el: &Fpk, p: u64, k: usize) -> [i64; MAX_K] {
    let half = (p / 2) as i64;
    let mut out = [0i64; MAX_K];
    for (i, dst) in out.iter_mut().enumerate().take(k) {
        let v = el.c[i] as i64;
        *dst = if v > half { v - (p as i64) } else { v };
    }
    out
}

/// Compute Schirokauer map Lambda(alpha) = (alpha^eps - 1) / r mod r in (Z/rZ)[x]/(x^k - c),
/// using eps = r^k - 1 (valid since f is irreducible or splits into degrees dividing k?
/// We compute eps = lcm_{d <= k} (r^d - 1) capped to avoid overflow; for exactness in
/// Z/r^2 Z we raise via binary powering mod r^2).
fn schirokauer_map(coeffs: &[i64], k: usize, f_c: u64, r: u64) -> [u64; MAX_K] {
    let r2 = (r as u128) * (r as u128);
    let fc_r2 = (f_c as u128) % r2;
    let mut a = [0u128; MAX_K];
    for i in 0..k {
        a[i] = ((coeffs[i] as i128).rem_euclid(r2 as i128)) as u128;
    }
    // Use exponent eps = prod_{d=1..k} (r^d - 1) reduced as product of powers:
    // Actually raising sequentially to (r^1 - 1), then to (r^2 - 1)... for small k
    // raises to lcm(r^d - 1) which kills every (Z/rZ)[x]/(f_i) component!
    let mut cur = a;
    for d in 1..=k {
        // Only apply d that can appear in factorization of x^k - c mod r (all d <= k suffices).
        // Compute cur = cur^(r^d - 1) mod (r^2, x^k - c)
        cur = pow_mod_r2_rm1_pow(&cur, k, fc_r2, r, d, r2);
    }
    // Wait: raising sequentially gives alpha^{prod(r^d - 1)} == 1 mod r.
    // Lambda_i = ((cur[i] - delta_{i,0}) / r) mod r.
    let mut out = [0u64; MAX_K];
    for i in 0..k {
        let mut v = cur[i];
        if i == 0 {
            v = (v + r2 - 1) % r2;
        }
        out[i] = ((v / (r as u128)) % (r as u128)) as u64;
    }
    out
}

fn mul_mod_r2(a: &[u128; MAX_K], b: &[u128; MAX_K], k: usize, fc_r2: u128, r2: u128) -> [u128; MAX_K] {
    let mut prod = [0u128; 2 * MAX_K];
    for i in 0..k {
        if a[i] == 0 {
            continue;
        }
        for j in 0..k {
            if b[j] == 0 {
                continue;
            }
            let t = crate::fp::mul_mod_u128(a[i], b[j], r2);
            let s = prod[i + j] + t;
            prod[i + j] = if s >= r2 { s - r2 } else { s };
        }
    }
    for i in (k..(2 * k - 1)).rev() {
        if prod[i] != 0 {
            let t = crate::fp::mul_mod_u128(prod[i], fc_r2, r2);
            let s = prod[i - k] + t;
            prod[i - k] = if s >= r2 { s - r2 } else { s };
            prod[i] = 0;
        }
    }
    let mut out = [0u128; MAX_K];
    out[..k].copy_from_slice(&prod[..k]);
    out
}

fn pow_mod_r2_u64(a: &[u128; MAX_K], mut exp: u64, k: usize, fc_r2: u128, r2: u128) -> [u128; MAX_K] {
    let mut res = [0u128; MAX_K];
    res[0] = 1;
    let mut base = *a;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_r2(&res, &base, k, fc_r2, r2);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_r2(&base, &base, k, fc_r2, r2);
        }
    }
    res
}

/// Compute a^(r^d - 1) mod (r^2, x^k - c) without overflowing u128.
fn pow_mod_r2_rm1_pow(a: &[u128; MAX_K], k: usize, fc_r2: u128, r: u64, d: usize, r2: u128) -> [u128; MAX_K] {
    // a^(r^d) via d iterated r-th powers, then divide by a (invert mod r^2? Just use a^(r-1) * ...).
    // Even simpler: r^d - 1 = (r - 1) * (1 + r + r^2 + ... + r^{d-1})
    let mut term = pow_mod_r2_u64(a, r - 1, k, fc_r2, r2);
    let mut acc = term;
    for _ in 1..d {
        term = pow_mod_r2_u64(&term, r, k, fc_r2, r2);
        acc = mul_mod_r2(&acc, &term, k, fc_r2, r2);
    }
    let _ = mod_inv_u128;
    acc
}

/// Solve for a nonzero vector w in the left nullspace of M (rows x cols) over F_r,
/// i.e. w^T * M == 0 mod r. Returns w if found.
fn left_nullspace_vec(rows: &[Vec<u64>], cols: usize, r: u64, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let m = rows.len();
    if m <= cols {
        return None;
    }
    // Transpose M -> A (cols x m), then RREF(A) over F_r, pick any free variable = 1.
    let mut a = vec![vec![0u64; m]; cols];
    for (ri, row) in rows.iter().enumerate() {
        for (ci, &val) in row.iter().enumerate() {
            a[ci][ri] = val % r;
        }
    }
    let mut pivot_col = vec![None; cols];
    let mut is_pivot_var = vec![false; m];
    let mut row_idx = 0usize;
    for col in 0..m {
        if row_idx >= cols {
            break;
        }
        let mut sel = None;
        for (rr, rvec) in a.iter().enumerate().skip(row_idx) {
            if rvec[col] != 0 {
                sel = Some(rr);
                break;
            }
        }
        let Some(sr) = sel else {
            continue;
        };
        a.swap(row_idx, sr);
        let inv = fp_inv_raw(a[row_idx][col], r).unwrap();
        ops.fp_invs += 1;
        for cell in a[row_idx].iter_mut().take(m).skip(col) {
            *cell = (((*cell as u128) * (inv as u128)) % (r as u128)) as u64;
            ops.fp_muls += 1;
        }
        let pivot_slice = a[row_idx][col..m].to_vec();
        for (rr, row_rr) in a.iter_mut().enumerate().take(cols) {
            if rr == row_idx || row_rr[col] == 0 {
                continue;
            }
            let factor = row_rr[col];
            for (dst, &pv) in row_rr[col..m].iter_mut().zip(pivot_slice.iter()) {
                let prod = (((factor as u128) * (pv as u128)) % (r as u128)) as u64;
                *dst = if *dst >= prod {
                    *dst - prod
                } else {
                    *dst + r - prod
                };
                ops.fp_muls += 1;
            }
        }
        pivot_col[row_idx] = Some(col);
        is_pivot_var[col] = true;
        row_idx += 1;
    }
    // Find free variable
    let free_col = (0..m).find(|&c| !is_pivot_var[c])?;
    let mut w = vec![0u64; m];
    w[free_col] = 1;
    for (rr, &pc_opt) in pivot_col.iter().enumerate() {
        if let Some(pc) = pc_opt {
            let v = a[rr][free_col];
            w[pc] = if v == 0 { 0 } else { r - v };
        }
    }
    Some(w)
}

/// Blind Tate-pairing transfer + Z[x]/(x^k - c) index calculus solver.
pub fn tate_transfer_index_calculus(
    curve: &CurveFp,
    q: (u64, u64),
    s_pt: &(Fpk, Fpk),
    fb_bound: u64,
    seed: u64,
    max_trials: u64,
) -> TateIcResult {
    let params: FpkParams = curve.fpk_params();
    let p = curve.p;
    let r = curve.r;
    let k = curve.k;

    let (g_pair, m1, f1) = curve.tate_pairing(curve.g, s_pt);
    let (h_pair, m2, f2) = curve.tate_pairing(q, s_pt);
    let mut miller_ops = m1;
    miller_ops.add_assign(&m2);
    let mut final_exp_ops = f1;
    final_exp_ops.add_assign(&f2);

    let fb = build_factor_base(k, curve.f_c, fb_bound);
    let mut fb_by_q: Vec<(u64, usize, usize)> = Vec::new();
    let mut i = 0;
    while i < fb.len() {
        let qv = fb[i].q;
        let start = i;
        while i < fb.len() && fb[i].q == qv {
            i += 1;
        }
        fb_by_q.push((qv, start, i - start));
    }

    let cols = fb.len() + k;
    let mut rel_rows: Vec<Vec<u64>> = Vec::new();
    let mut rel_uv: Vec<(u64, u64)> = Vec::new();
    let mut rel_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut rng = XorShift64(seed ^ 0xA5A5_5A5A_1234_5678);
    let mut trials = 0u64;

    // Pre-generate random walks t = g^u * h^v mod p, and try centered lift + small scalar tweaks
    let target_rels = cols + 4;
    while rel_rows.len() < target_rels && trials < max_trials {
        trials += 1;
        let u = (rng.next() % (r - 1)) + 1;
        let v = (rng.next() % (r - 1)) + 1;
        let t = g_pair
            .pow_u64(u, &params, &mut rel_ops)
            .mul(&h_pair.pow_u64(v, &params, &mut rel_ops), &params, &mut rel_ops);
        let lift = centered_lift(&t, p, k);
        if let Some(exps) = try_factor_over_fb(&lift, k, curve.f_c, fb_bound, &fb, &fb_by_q, &mut rel_ops) {
            let smap = schirokauer_map(&lift, k, curve.f_c, r);
            rel_ops.fp_muls += (k as u64) * 32; // charge Schirokauer exponentiation
            let mut row = vec![0u64; cols];
            for (idx, &e) in exps.iter().enumerate() {
                row[idx] = ((e as i128).rem_euclid(r as i128)) as u64;
            }
            for j in 0..k {
                row[fb.len() + j] = smap[j];
            }
            rel_rows.push(row);
            rel_uv.push((u, v));
        }
    }

    let mut recovered_s = None;
    let mut completed = false;
    if rel_rows.len() > cols {
        if let Some(w) = left_nullspace_vec(&rel_rows, cols, r, &mut la_ops) {
            let mut u_sum = 0u128;
            let mut v_sum = 0u128;
            for (idx, &wi) in w.iter().enumerate() {
                if wi != 0 {
                    u_sum = (u_sum + (wi as u128) * (rel_uv[idx].0 as u128)) % (r as u128);
                    v_sum = (v_sum + (wi as u128) * (rel_uv[idx].1 as u128)) % (r as u128);
                }
            }
            if v_sum != 0 {
                let inv_v = fp_inv_raw(v_sum as u64, r).unwrap();
                let neg_u = if u_sum == 0 { 0 } else { r - (u_sum as u64) };
                let cand = (((neg_u as u128) * (inv_v as u128)) % (r as u128)) as u64;
                // Blind self-check: g^cand == h in F_{p^k}^*
                let mut chk_ops = OpCounter::default();
                if g_pair.pow_u64(cand, &params, &mut chk_ops) == h_pair {
                    recovered_s = Some(cand);
                    completed = true;
                }
            }
        }
    }

    let total_mul_eq = miller_ops.total_mul_eq()
        + final_exp_ops.total_mul_eq()
        + rel_ops.total_mul_eq()
        + la_ops.total_mul_eq();

    TateIcResult {
        recovered_s,
        completed,
        fb_size: fb.len(),
        schirokauer_cols: k,
        relations_collected: rel_rows.len(),
        trials,
        miller_ops,
        final_exp_ops,
        relation_ops: rel_ops,
        la_ops,
        total_mul_eq,
    }
}
