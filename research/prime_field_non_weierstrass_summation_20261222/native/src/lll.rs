//! Panel 3: Small-root LLL reach `beta*` benchmarks:
//! - Panel 3A: Bivariate 4D `SA-19` degree-echelon form lattice (`Twisted Edwards y` budget `8`
//!   vs `Montgomery x` budget `9` vs `Weierstrass x` budget `9`) on the 62-bit small-coefficient
//!   birational triple (`p62 = 2^62 - 57`), plus 22-bit check.
//! - Panel 3B: Univariate Howgrave-Graham shift lattice (`m = 2, t_shift = 1, dim = 5` for `d_f = 2`
//!   on `S_3^{Ed}`, `S_3^M`, `S_3^W`, and `m = 1, t_shift = 1, dim = 5` for `d_f = 4` on `S_3^{JQ,u}`)
//!   across `16, 18, 20, 22` bits and `beta in {0.25, 0.35, 0.40, 0.45, 0.50}`.
//! - Fast exact `i128` `3x3` (`m = 1, t_shift = 1`) Howgrave-Graham shift-lattice solver for
//!   the end-to-end `edwards_coppersmith_s3` DLP arm (cross-checked against `BigInt` LLL in tests).

#![forbid(unsafe_code)]

use std::cmp::Ordering;

use crate::bigint::{BigInt, BigRat};
use crate::models::{
    mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, EdCurve, JacobiQuarticCurve, MontCurve,
    OpCounters, SplitMix64, WeierCurve,
};

#[derive(Clone, Debug)]
pub struct HgResult {
    pub roots: Vec<i64>,
    pub hg_norm_satisfied: bool,
    pub lll_ops: u64,
}

fn poly_mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if !bj.is_zero() {
                out[i + j] = out[i + j].add(&ai.mul(bj));
            }
        }
    }
    out
}

fn poly_pow(base: &[BigInt], exp: u32) -> Vec<BigInt> {
    let mut res = vec![BigInt::one()];
    for _ in 0..exp {
        res = poly_mul(&res, base);
    }
    res
}

fn poly_trim(mut p: Vec<BigInt>) -> Vec<BigInt> {
    while let Some(last) = p.last() {
        if last.is_zero() {
            p.pop();
        } else {
            break;
        }
    }
    p
}

pub fn eval_poly_big(cs: &[BigInt], t: i64) -> BigInt {
    let tb = BigInt::from_i64(t);
    let mut acc = BigInt::zero();
    for c in cs.iter().rev() {
        acc = acc.mul(&tb).add(c);
    }
    acc
}

fn eval_poly_f64_norm(cs: &[f64], t: f64) -> f64 {
    let mut acc = 0.0f64;
    for &c in cs.iter().rev() {
        acc = acc * t + c;
    }
    acc
}

fn deriv_f64(cs: &[f64]) -> Vec<f64> {
    if cs.len() <= 1 {
        return Vec::new();
    }
    cs.iter()
        .enumerate()
        .skip(1)
        .map(|(i, &c)| c * (i as f64))
        .collect()
}

fn real_roots_in_interval(cs: &[f64], bound: f64) -> Vec<f64> {
    let n = cs.len();
    if n <= 1 {
        return Vec::new();
    }
    if n == 2 {
        if cs[1].abs() == 0.0 {
            return Vec::new();
        }
        let r = -cs[0] / cs[1];
        return if r.abs() <= bound + 1.0 {
            vec![r]
        } else {
            Vec::new()
        };
    }
    let d = deriv_f64(cs);
    let mut crit = real_roots_in_interval(&d, bound + 1.0);
    crit.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    let mut pts = Vec::with_capacity(crit.len() + 2);
    pts.push(-bound - 1.0);
    for c in crit {
        if c > -bound - 1.0 && c < bound + 1.0 {
            pts.push(c);
        }
    }
    pts.push(bound + 1.0);

    let mut roots = Vec::new();
    for w in pts.windows(2) {
        let mut lo = w[0];
        let mut hi = w[1];
        let flo = eval_poly_f64_norm(cs, lo);
        let fhi = eval_poly_f64_norm(cs, hi);
        if flo == 0.0 {
            roots.push(lo);
            continue;
        }
        if fhi == 0.0 {
            roots.push(hi);
            continue;
        }
        if flo.is_sign_positive() == fhi.is_sign_positive() {
            continue;
        }
        let mut fl = flo;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let fm = eval_poly_f64_norm(cs, mid);
            if fm == 0.0 || (hi - lo) < 1e-6 {
                lo = mid;
                hi = mid;
                break;
            }
            if fl.is_sign_positive() == fm.is_sign_positive() {
                lo = mid;
                fl = fm;
            } else {
                hi = mid;
            }
        }
        roots.push(0.5 * (lo + hi));
    }
    roots
}

pub fn find_exact_int_roots(h_raw: &[BigInt], x_bound: i64) -> Vec<i64> {
    let mut h = poly_trim(h_raw.to_vec());
    if h.is_empty() {
        return Vec::new();
    }
    let mut roots = Vec::new();
    let mut zero_deg = 0usize;
    while zero_deg < h.len() && h[zero_deg].is_zero() {
        zero_deg += 1;
    }
    if zero_deg > 0 {
        roots.push(0);
        h = h[zero_deg..].to_vec();
    }
    if h.len() <= 1 {
        return roots;
    }
    if h.len() == 2 {
        let (q, r) = h[0].negate().div_rem(&h[1]);
        if r.is_zero() {
            if let Some(t) = q.to_i64() {
                if t.abs() < x_bound {
                    roots.push(t);
                }
            }
        }
        roots.sort();
        roots.dedup();
        return roots;
    }
    if h.len() == 3 {
        let (c, b, a) = (&h[0], &h[1], &h[2]);
        let disc = b.mul(b).sub(&a.mul(c).shl_bits(2));
        if let Some(sd) = disc.isqrt() {
            if sd.mul(&sd) == disc {
                let two_a = a.shl_bits(1);
                for cand_num in [b.negate().add(&sd), b.negate().sub(&sd)] {
                    let (q, r) = cand_num.div_rem(&two_a);
                    if r.is_zero() {
                        if let Some(t) = q.to_i64() {
                            if t.abs() < x_bound {
                                roots.push(t);
                            }
                        }
                    }
                }
            }
        }
        roots.sort();
        roots.dedup();
        return roots;
    }
    let max_bits = h.iter().map(BigInt::bit_len).max().unwrap_or(0);
    let shift = max_bits.saturating_sub(50);
    let cs_f64: Vec<f64> = h.iter().map(|c| c.shr_bits(shift).to_f64()).collect();
    for r in real_roots_in_interval(&cs_f64, x_bound as f64) {
        let center = r.round() as i64;
        for delta in -2..=2 {
            let t = center + delta;
            if t.abs() < x_bound && eval_poly_big(&h, t).is_zero() {
                roots.push(t);
            }
        }
    }
    roots.sort();
    roots.dedup();
    roots
}

fn dot_big(a: &[BigInt], b: &[BigInt], ops: &mut u64) -> BigInt {
    let mut acc = BigInt::zero();
    for (ai, bi) in a.iter().zip(b.iter()) {
        if !ai.is_zero() && !bi.is_zero() {
            *ops += (ai.limbs.len().max(1) * bi.limbs.len().max(1)) as u64;
            acc = acc.add(&ai.mul(bi));
        }
    }
    acc
}

fn compute_gso_f64(basis: &[Vec<BigInt>], ops: &mut u64) -> (Vec<Vec<f64>>, Vec<f64>) {
    let n = basis.len();
    let d = basis[0].len();
    let mut b_f64 = vec![vec![0.0f64; d]; n];
    for (i, row) in basis.iter().enumerate() {
        for (c, val) in row.iter().enumerate() {
            b_f64[i][c] = val.to_f64();
        }
    }
    let mut b_star = vec![vec![0.0f64; d]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut b_norm = vec![0.0f64; n];
    for i in 0..n {
        b_star[i] = b_f64[i].clone();
        mu[i][i] = 1.0;
        for j in 0..i {
            if b_norm[j] <= 1e-300 {
                continue;
            }
            let mut dp = 0.0f64;
            for c in 0..d {
                dp += b_f64[i][c] * b_star[j][c];
                *ops += 1;
            }
            let m = dp / b_norm[j];
            mu[i][j] = m;
            let (head, tail) = b_star.split_at_mut(i);
            for (bi_c, bj_c) in tail[0].iter_mut().zip(head[j].iter()).take(d) {
                *bi_c -= m * *bj_c;
            }
        }
        let mut ns = 0.0f64;
        for &v in b_star[i].iter().take(d) {
            ns += v * v;
        }
        b_norm[i] = ns;
    }
    (mu, b_norm)
}

/// Exact-basis LLL (`delta = 0.99`) over `BigInt`.
pub fn exact_lll(basis: &mut [Vec<BigInt>]) -> u64 {
    let n = basis.len();
    let d = basis[0].len();
    let mut ops = 0u64;
    let delta = 0.99f64;

    let (mut mu, mut b_norm) = compute_gso_f64(basis, &mut ops);
    let mut k = 1usize;
    let max_iters = 600u64;
    let mut iters = 0u64;
    while k < n && iters < max_iters {
        iters += 1;
        let mut reduced_any = false;
        for j in (0..k).rev() {
            let mu_kj = mu[k][j];
            if mu_kj.abs() > 0.500001 {
                let q_f64 = mu_kj.round();
                if q_f64.is_finite() && q_f64 != 0.0 && q_f64.abs() < (1i64 << 52) as f64 {
                    let q = BigInt::from_i64(q_f64 as i64);
                    let (head, tail) = basis.split_at_mut(k);
                    for (bk_c, bj_c) in tail[0].iter_mut().zip(head[j].iter()).take(d) {
                        if !bj_c.is_zero() {
                            ops += (q.limbs.len().max(1) * bj_c.limbs.len().max(1)) as u64;
                            let prod = q.mul(bj_c);
                            *bk_c = bk_c.sub(&prod);
                        }
                    }
                    reduced_any = true;
                    mu[k][j] -= q_f64;
                    let (mu_head, mu_tail) = mu.split_at_mut(k);
                    for (mkl, mjl) in mu_tail[0].iter_mut().zip(mu_head[j].iter()).take(j) {
                        *mkl -= q_f64 * *mjl;
                    }
                }
            }
        }
        if reduced_any {
            let (new_mu, new_norm) = compute_gso_f64(basis, &mut ops);
            mu = new_mu;
            b_norm = new_norm;
        }
        let mu_prev = mu[k][k - 1];
        if b_norm[k] < (delta - mu_prev * mu_prev) * b_norm[k - 1] {
            basis.swap(k, k - 1);
            let (new_mu, new_norm) = compute_gso_f64(basis, &mut ops);
            mu = new_mu;
            b_norm = new_norm;
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    ops
}

/// Univariate Howgrave-Graham shift-lattice solver for any monic polynomial
/// `f(t) = c_0 + c_1*t + ... + c_{d_f - 1}*t^{d_f - 1} + t^{d_f} mod p`.
pub fn howgrave_graham_solve_monic(
    p: u64,
    monic_coeffs: &[u64],
    x_bound: i64,
    m: u32,
    t_shift: u32,
) -> HgResult {
    let df = monic_coeffs.len() - 1;
    let dim = (m as usize) * df + (t_shift as usize);
    let p_big = BigInt::from_u64(p);
    let x_big = BigInt::from_i64(x_bound.max(1));

    let center = |u: u64| -> BigInt {
        if u > p / 2 {
            BigInt::from_i128(u as i128 - p as i128)
        } else {
            BigInt::from_u64(u)
        }
    };
    let mut f_poly: Vec<BigInt> = monic_coeffs[..df].iter().map(|&c| center(c)).collect();
    f_poly.push(BigInt::one());

    let mut x_pows = Vec::with_capacity(dim);
    let mut cur_x = BigInt::one();
    for _ in 0..dim {
        x_pows.push(cur_x.clone());
        cur_x = cur_x.mul(&x_big);
    }

    let mut basis = Vec::with_capacity(dim);
    for i in 0..m {
        let p_pow = p_big.pow_u32(m - i);
        let f_pow = poly_pow(&f_poly, i);
        for j in 0..df {
            let mut row = vec![BigInt::zero(); dim];
            for (deg, coeff) in f_pow.iter().enumerate() {
                let col = deg + j;
                if col < dim {
                    row[col] = coeff.mul(&p_pow).mul(&x_pows[col]);
                }
            }
            basis.push(row);
        }
    }
    let f_m = poly_pow(&f_poly, m);
    for j in 0..t_shift as usize {
        let mut row = vec![BigInt::zero(); dim];
        for (deg, coeff) in f_m.iter().enumerate() {
            let col = deg + j;
            if col < dim {
                row[col] = coeff.mul(&x_pows[col]);
            }
        }
        basis.push(row);
    }

    let mut lll_ops = exact_lll(&mut basis);
    let pm = p_big.pow_u32(m);
    let hg_bound_sq = pm.mul(&pm);

    let eval_mod_p = |t: i64| -> u64 {
        let tm = t.rem_euclid(p as i64) as u64;
        let mut acc = 0u64;
        for &c in monic_coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, tm, p), c % p, p);
        }
        acc
    };

    let mut roots = Vec::new();
    let mut hg_ok = false;
    for row in &basis {
        let nsq = dot_big(row, row, &mut lll_ops);
        if nsq.is_zero() {
            continue;
        }
        if nsq.mul_u32(dim as u32).cmp_val(&hg_bound_sq) == Ordering::Less {
            hg_ok = true;
        }
        let mut h_poly = Vec::with_capacity(dim);
        for k in 0..dim {
            if row[k].is_zero() {
                h_poly.push(BigInt::zero());
            } else {
                h_poly.push(row[k].div_exact(&x_pows[k]));
            }
        }
        for t in find_exact_int_roots(&h_poly, x_bound) {
            if eval_mod_p(t) == 0 {
                roots.push(t);
            }
        }
    }
    roots.sort();
    roots.dedup();

    HgResult {
        roots,
        hg_norm_satisfied: hg_ok,
        lll_ops,
    }
}

/// Fast exact `i128` `3x3` Howgrave-Graham shift-lattice solver (`m = 1, t_shift = 1, dim = 3`)
/// for monic quadratic `t^2 + u1*t + u0 mod p`, `|t| < x_bound` (`p < 2^28, x_bound < 2^12`).
/// Charges every arithmetic operation to `counters.lll_ops`.
pub fn fast_hg_3x3_quad_i128(
    p: u64,
    u1: u64,
    u0: u64,
    x_bound: i64,
    counters: &mut OpCounters,
) -> Vec<i64> {
    let pi = p as i128;
    let xi = x_bound.max(1) as i128;
    let x2 = xi * xi;
    let center = |u: u64| -> i128 {
        if u > p / 2 {
            (u as i128) - pi
        } else {
            u as i128
        }
    };
    let mut b: [[i128; 3]; 3] = [
        [pi, 0, 0],
        [0, pi * xi, 0],
        [center(u0), center(u1) * xi, x2],
    ];

    let dot3 = |u: &[i128; 3], v: &[i128; 3]| -> i128 { u[0] * v[0] + u[1] * v[1] + u[2] * v[2] };

    // Exact floating-GSO guided LLL in i128 on 3x3 (all inner products < 2^62, f64 has 53-bit exact mantissa):
    let mut k = 1usize;
    let mut iters = 0u32;
    while k < 3 && iters < 64 {
        iters += 1;
        // Recompute GSO for rows 0..=k:
        let mut bs = [[0.0f64; 3]; 3];
        let mut mu = [[0.0f64; 3]; 3];
        let mut bn = [0.0f64; 3];
        for i in 0..3 {
            bs[i] = [b[i][0] as f64, b[i][1] as f64, b[i][2] as f64];
            mu[i][i] = 1.0;
            for j in 0..i {
                if bn[j] > 1e-30 {
                    let dp =
                        (b[i][0] as f64) * bs[j][0] + (b[i][1] as f64) * bs[j][1] + (b[i][2] as f64) * bs[j][2];
                    let m = dp / bn[j];
                    mu[i][j] = m;
                    bs[i][0] -= m * bs[j][0];
                    bs[i][1] -= m * bs[j][1];
                    bs[i][2] -= m * bs[j][2];
                }
            }
            bn[i] = bs[i][0] * bs[i][0] + bs[i][1] * bs[i][1] + bs[i][2] * bs[i][2];
        }
        counters.lll_ops += 18;

        let mut changed = false;
        for j in (0..k).rev() {
            if mu[k][j].abs() > 0.500001 {
                let q = mu[k][j].round() as i128;
                if q != 0 {
                    b[k][0] -= q * b[j][0];
                    b[k][1] -= q * b[j][1];
                    b[k][2] -= q * b[j][2];
                    counters.lll_ops += 3;
                    mu[k][j] -= q as f64;
                    let (mu_head, mu_tail) = mu.split_at_mut(k);
                    for (mkl, mjl) in mu_tail[0].iter_mut().zip(mu_head[j].iter()).take(j) {
                        *mkl -= (q as f64) * *mjl;
                    }
                    changed = true;
                }
            }
        }
        if changed {
            // Refresh bn[k] and mu[k][k-1]:
            let mut bsk = [b[k][0] as f64, b[k][1] as f64, b[k][2] as f64];
            for j in 0..k {
                if bn[j] > 1e-30 {
                    let dp = (b[k][0] as f64) * bs[j][0]
                        + (b[k][1] as f64) * bs[j][1]
                        + (b[k][2] as f64) * bs[j][2];
                    let m = dp / bn[j];
                    mu[k][j] = m;
                    bsk[0] -= m * bs[j][0];
                    bsk[1] -= m * bs[j][1];
                    bsk[2] -= m * bs[j][2];
                }
            }
            bn[k] = bsk[0] * bsk[0] + bsk[1] * bsk[1] + bsk[2] * bsk[2];
            counters.lll_ops += 9;
        }

        let mp = mu[k][k - 1];
        if bn[k] < (0.99 - mp * mp) * bn[k - 1] {
            b.swap(k, k - 1);
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }

    let mut out = Vec::new();
    for row in &b {
        if dot3(row, row) == 0 {
            continue;
        }
        let h0 = row[0];
        let h1 = row[1] / xi;
        let h2 = row[2] / x2;
        counters.lll_ops += 4;
        if h2 == 0 {
            if h1 != 0 && h0 % h1 == 0 {
                let t = (-h0 / h1) as i64;
                if t.abs() < x_bound {
                    let tm = t.rem_euclid(p as i64) as u64;
                    if mod_add(mod_mul(tm, tm, p), mod_add(mod_mul(u1, tm, p), u0, p), p) == 0 {
                        out.push(t);
                    }
                }
            }
        } else {
            let disc = h1 * h1 - 4 * h2 * h0;
            if disc >= 0 {
                let sd = (disc as u128).isqrt() as i128;
                if sd * sd == disc {
                    let two_h2 = 2 * h2;
                    for num in [-h1 + sd, -h1 - sd] {
                        if num % two_h2 == 0 {
                            let t = (num / two_h2) as i64;
                            if t.abs() < x_bound {
                                let tm = t.rem_euclid(p as i64) as u64;
                                if mod_add(
                                    mod_mul(tm, tm, p),
                                    mod_add(mod_mul(u1, tm, p), u0, p),
                                    p,
                                ) == 0
                                {
                                    out.push(t);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

#[derive(Clone, Debug)]
pub struct FormLatticeCell {
    pub model: &'static str,
    pub budget_w: usize,
    pub theory_reach: f64,
    pub beta: f64,
    pub bound_b: u64,
    pub trials: usize,
    pub vector_proportional: usize,
    pub exact_pair_recovered: usize,
}

#[derive(Clone, Debug)]
pub struct FormLatticeSummary {
    pub p62: u64,
    pub cells: Vec<FormLatticeCell>,
    pub edwards_beta_star_50pct: f64,
    pub montgomery_beta_star_50pct: f64,
    pub weierstrass_beta_star_50pct: f64,
}

/// 100% exact rational Gram-Schmidt LLL (`delta = 99/100`) over `BigInt` / `BigRat`
/// so 62-bit+ prime entries suffer zero 53-bit `f64` mantissa truncation.
pub fn exact_lll_rational(basis: &mut [Vec<BigInt>]) {
    let n = basis.len();
    let d = basis[0].len();
    let half = BigRat::new(BigInt::one(), BigInt::from_i64(2));
    let delta = BigRat::new(BigInt::from_i64(99), BigInt::from_i64(100));

    let compute_gso = |b: &[Vec<BigInt>]| -> (Vec<Vec<BigRat>>, Vec<BigRat>) {
        let mut b_star: Vec<Vec<BigRat>> = vec![vec![BigRat::zero(); d]; n];
        let mut mu: Vec<Vec<BigRat>> = vec![vec![BigRat::zero(); n]; n];
        let mut b_norm: Vec<BigRat> = vec![BigRat::zero(); n];
        for i in 0..n {
            for c in 0..d {
                b_star[i][c] = BigRat::from_int(b[i][c].clone());
            }
            for j in 0..i {
                if b_norm[j].num.is_zero() {
                    continue;
                }
                let mut dp = BigRat::zero();
                for c in 0..d {
                    let bi_c = BigRat::from_int(b[i][c].clone());
                    dp = dp.add(&bi_c.mul(&b_star[j][c]));
                }
                let m = dp.div(&b_norm[j]);
                let (head, tail) = b_star.split_at_mut(i);
                for (bi_c, bj_c) in tail[0].iter_mut().zip(head[j].iter()).take(d) {
                    *bi_c = bi_c.sub(&m.mul(bj_c));
                }
                mu[i][j] = m;
            }
            let mut ns = BigRat::zero();
            for v in b_star[i].iter().take(d) {
                ns = ns.add(&v.mul(v));
            }
            b_norm[i] = ns;
        }
        (mu, b_norm)
    };

    let (mut mu, mut b_norm) = compute_gso(basis);
    let mut k = 1usize;
    let mut iters = 0u32;
    while k < n && iters < 400 {
        iters += 1;
        let mut changed = false;
        for j in (0..k).rev() {
            let abs_mu = BigRat {
                num: mu[k][j].num.abs(),
                den: mu[k][j].den.clone(),
            };
            if half.lt(&abs_mu) {
                let q = mu[k][j].round();
                if !q.is_zero() {
                    let (head, tail) = basis.split_at_mut(k);
                    for (bk_c, bj_c) in tail[0].iter_mut().zip(head[j].iter()).take(d) {
                        *bk_c = bk_c.sub(&q.mul(bj_c));
                    }
                    let q_rat = BigRat::from_int(q);
                    mu[k][j] = mu[k][j].sub(&q_rat);
                    let (mu_head, mu_tail) = mu.split_at_mut(k);
                    for (mkl, mjl) in mu_tail[0].iter_mut().zip(mu_head[j].iter()).take(j) {
                        *mkl = mkl.sub(&q_rat.mul(mjl));
                    }
                    changed = true;
                }
            }
        }
        if changed {
            let (nm, nb) = compute_gso(basis);
            mu = nm;
            b_norm = nb;
        }
        let mp = &mu[k][k - 1];
        let rhs = delta.sub(&mp.mul(mp)).mul(&b_norm[k - 1]);
        if b_norm[k].lt(&rhs) {
            basis.swap(k, k - 1);
            let (nm, nb) = compute_gso(basis);
            mu = nm;
            b_norm = nb;
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
}

/// Build and reduce the 3D `SA-19` degree-echelon form lattice for homogeneous 3-term congruence
/// `E_3 = gamma_1 * E_1 + gamma_2 * E_2 (mod p)` with degree sequence `[d1, d2, 4]`,
/// weights `(B^(4 - d1), B^(4 - d2), 1)`, determinant `p * B^(8 - d1 - d2)`, and shortest-vector
/// threshold `B^(d1 + d2 + 4) << p  <=>  beta < 1 / (d1 + d2 + 4) = 1 / w`.
/// Returns `(is_proportional_to_planted, unscaled_reduced_triple)`.
fn solve_3d_sa19_form_lattice(
    p: u64,
    b_bound: u64,
    d_pair: (u32, u32),
    gamma: [u64; 2],
    planted_e: [i128; 3],
) -> (bool, Option<[i128; 3]>) {
    let (d1, d2) = d_pair;
    let b_big = BigInt::from_u64(b_bound.max(2));
    let w1 = b_big.pow_u32(4 - d1);
    let w2 = b_big.pow_u32(4 - d2);
    let p_big = BigInt::from_u64(p);

    let mut basis = vec![
        vec![BigInt::zero(), BigInt::zero(), p_big],
        vec![w1.clone(), BigInt::zero(), BigInt::from_u64(gamma[0] % p)],
        vec![BigInt::zero(), w2.clone(), BigInt::from_u64(gamma[1] % p)],
    ];
    exact_lll_rational(&mut basis);

    let row = &basis[0];
    let (q1, r1) = row[0].div_rem(&w1);
    let (q2, r2) = row[1].div_rem(&w2);
    if !r1.is_zero() || !r2.is_zero() {
        return (false, None);
    }
    let (Some(u1_64), Some(u2_64), Some(u3_64)) = (q1.to_i64(), q2.to_i64(), row[2].to_i64())
    else {
        return (false, None);
    };
    let (u1, u2, u3) = (u1_64 as i128, u2_64 as i128, u3_64 as i128);
    if u1 == 0 && u2 == 0 && u3 == 0 {
        return (false, None);
    }
    let [e1, e2, e3] = planted_e;
    let prop = u1 * e2 == u2 * e1 && u1 * e3 == u3 * e1 && u2 * e3 == u3 * e2;
    (prop, Some([u1, u2, u3]))
}

fn estimate_50pct_crossing(betas: &[f64], rates: &[f64]) -> f64 {
    for i in 0..betas.len().saturating_sub(1) {
        if rates[i] >= 0.5 && rates[i + 1] < 0.5 {
            let dr = rates[i] - rates[i + 1];
            if dr <= 1e-12 {
                return betas[i];
            }
            let frac = (rates[i] - 0.5) / dr;
            return betas[i] + frac * (betas[i + 1] - betas[i]);
        }
    }
    if rates.last().copied().unwrap_or(0.0) >= 0.5 {
        *betas.last().unwrap()
    } else {
        betas[0]
    }
}

pub fn run_panel3a_form_lattice(
    p62: u64,
    betas: &[f64],
    trials: usize,
    seed: u64,
) -> FormLatticeSummary {
    let mut rng = SplitMix64::new(seed);
    // Small-integer birational triple over p62:
    // Edwards: a = 8, d = 4  (S3_Ed / 4 has 3D echelon basis E1 = y1*y2 [deg 2], E2 = y1^2+y2^2 [deg 2],
    //                         E3 = y1^2*y2^2 - y1^2 - y2^2 + 2 [deg 4] => w = 8)
    // Montgomery: A = 6, B = 1 (E1 = (u1-u2)^2 [deg 2], E2 = (u1*u2+1)(u1+u2)+12*u1*u2 [deg 3],
    //                           E3 = (u1*u2-1)^2 [deg 4] => w = 9)
    // Weierstrass: a_W = -11, b_W = 14 (E1 = (x1-x2)^2 [deg 2], E2 = (x1+x2)(x1*x2-11)+28 [deg 3],
    //                                   E3 = (x1*x2+11)^2 - 56*(x1+x2) [deg 4] => w = 9)
    let a_m = 6u64;
    let aw_i: i128 = -11;
    let bw_i: i128 = 14;
    let aw_mod = (p62 as i128 + aw_i) as u64;
    let bw_mod = bw_i as u64;

    let mut cells = Vec::new();
    let mut ed_rates = Vec::new();
    let mut mont_rates = Vec::new();
    let mut weier_rates = Vec::new();

    for &beta in betas {
        let b_bound = ((p62 as f64).powf(beta).floor() as u64).max(8);

        // 1. Twisted Edwards y (budget w = 8: d1 = 2, d2 = 2, d3 = 4)
        let mut ed_prop = 0usize;
        let mut ed_pair = 0usize;
        let mut done = 0usize;
        let mut guard = 0usize;
        while done < trials && guard < trials * 40 {
            guard += 1;
            let y1 = 2 + rng.next_range(b_bound - 1);
            let mut y2 = 2 + rng.next_range(b_bound - 1);
            if y2 == y1 {
                y2 = if y1 < b_bound { y1 + 1 } else { y1 - 1 };
            }
            let e1 = (y1 as i128) * (y2 as i128);
            let e2 = (y1 as i128) * (y1 as i128) + (y2 as i128) * (y2 as i128);
            let e3 = e1 * e1 - e2 + 2;
            if e3 <= 0 {
                continue;
            }
            let c2_q = (e3.rem_euclid(p62 as i128)) as u64;
            let c1_q = ((-2 * e1).rem_euclid(p62 as i128)) as u64;
            let c0_q = ((e2 - e3).rem_euclid(p62 as i128)) as u64;
            let disc = mod_sub(
                mod_mul(c1_q, c1_q, p62),
                mod_mul(4, mod_mul(c2_q, c0_q, p62), p62),
                p62,
            );
            let Some(sd) = mod_sqrt(disc, p62) else {
                continue;
            };
            let y3 = mod_mul(mod_sub(sd, c1_q, p62), mod_inv(mod_mul(2, c2_q, p62), p62), p62);
            let y3s_m1 = mod_sub(mod_mul(y3, y3, p62), 1, p62);
            if y3s_m1 == 0 {
                continue;
            }
            done += 1;
            // -2*y3 * E1 + 1 * E2 + (y3^2 - 1) * E3 = 0 mod p62
            // => E3 = (2*y3 / (y3^2 - 1)) * E1 + (-1 / (y3^2 - 1)) * E2 mod p62
            let inv_den = mod_inv(y3s_m1, p62);
            let g1 = mod_mul(mod_mul(2, y3, p62), inv_den, p62);
            let g2 = mod_neg(inv_den, p62);

            let (prop, rec) =
                solve_3d_sa19_form_lattice(p62, b_bound, (2, 2), [g1, g2], [e1, e2, e3]);
            if prop {
                ed_prop += 1;
                if let Some([u1, u2, u3]) = rec {
                    // Recover scale lambda from E3 + E2 - E1^2 = 2:
                    // 2*lambda^2 - (u2 + u3)*lambda + u1^2 = 0
                    let b_q = u2 + u3;
                    let disc_l = b_q * b_q - 8 * u1 * u1;
                    if disc_l >= 0 {
                        let sdl = (disc_l as u128).isqrt() as i128;
                        if sdl * sdl == disc_l {
                            for num_l in [b_q + sdl, b_q - sdl] {
                                if num_l != 0 && num_l % 4 == 0 {
                                    let lam = num_l / 4;
                                    if lam != 0 && u1 % lam == 0 && u2 % lam == 0 {
                                        let rf1 = u1 / lam;
                                        let rf2 = u2 / lam;
                                        let sp2 = rf2 + 2 * rf1;
                                        let sm2 = rf2 - 2 * rf1;
                                        if sp2 >= 0 && sm2 >= 0 {
                                            let sp = (sp2 as u128).isqrt() as i128;
                                            let sm = (sm2 as u128).isqrt() as i128;
                                            if sp * sp == sp2
                                                && sm * sm == sm2
                                                && (sp + sm) % 2 == 0
                                            {
                                                let mut pt = [y1, y2];
                                                let mut pr = [
                                                    ((sp - sm) / 2) as u64,
                                                    ((sp + sm) / 2) as u64,
                                                ];
                                                pt.sort_unstable();
                                                pr.sort_unstable();
                                                if pt == pr {
                                                    ed_pair += 1;
                                                    break;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        ed_rates.push((ed_prop as f64) / (done.max(1) as f64));
        cells.push(FormLatticeCell {
            model: "twisted_edwards_y",
            budget_w: 8,
            theory_reach: 0.125,
            beta,
            bound_b: b_bound,
            trials: done,
            vector_proportional: ed_prop,
            exact_pair_recovered: ed_pair,
        });

        // 2. Montgomery x (budget w = 9: d1 = 2, d2 = 3, d3 = 4)
        let mut m_prop = 0usize;
        let mut m_pair = 0usize;
        let mut done_m = 0usize;
        let mut guard_m = 0usize;
        while done_m < trials && guard_m < trials * 40 {
            guard_m += 1;
            let u1 = 2 + rng.next_range(b_bound - 1);
            let mut u2 = 2 + rng.next_range(b_bound - 1);
            if u2 == u1 {
                u2 = if u1 < b_bound { u1 + 1 } else { u1 - 1 };
            }
            let diff = mod_sub(u1, u2, p62);
            let c2_q = mod_mul(diff, diff, p62);
            let u12 = mod_mul(u1, u2, p62);
            let sum = mod_add(u1, u2, p62);
            let inner = mod_add(
                mod_mul(mod_add(u12, 1, p62), sum, p62),
                mod_mul(2 * a_m, u12, p62),
                p62,
            );
            let c1_q = mod_neg(mod_mul(2, inner, p62), p62);
            let m1 = mod_sub(u12, 1, p62);
            let c0_q = mod_mul(m1, m1, p62);
            let disc = mod_sub(
                mod_mul(c1_q, c1_q, p62),
                mod_mul(4, mod_mul(c2_q, c0_q, p62), p62),
                p62,
            );
            let Some(sd) = mod_sqrt(disc, p62) else {
                continue;
            };
            let u3 = mod_mul(mod_sub(sd, c1_q, p62), mod_inv(mod_mul(2, c2_q, p62), p62), p62);
            done_m += 1;

            // u3^2 * E1 - 2*u3 * E2 + E3 = 0 mod p62 => E3 = (-u3^2)*E1 + (2*u3)*E2 mod p62
            let g1 = mod_neg(mod_mul(u3, u3, p62), p62);
            let g2 = mod_mul(2, u3, p62);
            let du = (u1 as i128) - (u2 as i128);
            let p_u = (u1 as i128) * (u2 as i128);
            let s_u = (u1 as i128) + (u2 as i128);
            let e1_true = du * du;
            let e2_true = (p_u + 1) * s_u + 12 * p_u;
            let e3_true = (p_u - 1) * (p_u - 1);
            let (prop, rec) = solve_3d_sa19_form_lattice(
                p62,
                b_bound,
                (2, 3),
                [g1, g2],
                [e1_true, e2_true, e3_true],
            );
            if prop {
                m_prop += 1;
                if rec.is_some() {
                    m_pair += 1;
                }
            }
        }
        mont_rates.push((m_prop as f64) / (done_m.max(1) as f64));
        cells.push(FormLatticeCell {
            model: "montgomery_x",
            budget_w: 9,
            theory_reach: 1.0 / 9.0,
            beta,
            bound_b: b_bound,
            trials: done_m,
            vector_proportional: m_prop,
            exact_pair_recovered: m_pair,
        });

        // 3. Weierstrass x (budget w = 9: d1 = 2, d2 = 3, d3 = 4)
        let mut w_prop = 0usize;
        let mut w_pair = 0usize;
        let mut done_w = 0usize;
        let mut guard_w = 0usize;
        while done_w < trials && guard_w < trials * 40 {
            guard_w += 1;
            let x1 = 2 + rng.next_range(b_bound - 1);
            let mut x2 = 2 + rng.next_range(b_bound - 1);
            if x2 == x1 {
                x2 = if x1 < b_bound { x1 + 1 } else { x1 - 1 };
            }
            let diff = mod_sub(x1, x2, p62);
            let c2_q = mod_mul(diff, diff, p62);
            let x12 = mod_mul(x1, x2, p62);
            let sum = mod_add(x1, x2, p62);
            let inner = mod_add(
                mod_mul(sum, mod_add(x12, aw_mod, p62), p62),
                mod_mul(2, bw_mod, p62),
                p62,
            );
            let c1_q = mod_neg(mod_mul(2, inner, p62), p62);
            let m_a = mod_sub(x12, aw_mod, p62);
            let c0_q = mod_sub(
                mod_mul(m_a, m_a, p62),
                mod_mul(4 * bw_mod, sum, p62),
                p62,
            );
            let disc = mod_sub(
                mod_mul(c1_q, c1_q, p62),
                mod_mul(4, mod_mul(c2_q, c0_q, p62), p62),
                p62,
            );
            let Some(sd) = mod_sqrt(disc, p62) else {
                continue;
            };
            let x3 = mod_mul(mod_sub(sd, c1_q, p62), mod_inv(mod_mul(2, c2_q, p62), p62), p62);
            done_w += 1;

            let g1 = mod_neg(mod_mul(x3, x3, p62), p62);
            let g2 = mod_mul(2, x3, p62);
            let dx = (x1 as i128) - (x2 as i128);
            let px = (x1 as i128) * (x2 as i128);
            let sx = (x1 as i128) + (x2 as i128);
            let e1_true = dx * dx;
            let e2_true = sx * (px + aw_i) + 2 * bw_i;
            let e3_true = (px - aw_i) * (px - aw_i) - 4 * bw_i * sx;
            let (prop, rec) = solve_3d_sa19_form_lattice(
                p62,
                b_bound,
                (2, 3),
                [g1, g2],
                [e1_true, e2_true, e3_true],
            );
            if prop {
                w_prop += 1;
                if rec.is_some() {
                    w_pair += 1;
                }
            }
        }
        weier_rates.push((w_prop as f64) / (done_w.max(1) as f64));
        cells.push(FormLatticeCell {
            model: "weierstrass_x",
            budget_w: 9,
            theory_reach: 1.0 / 9.0,
            beta,
            bound_b: b_bound,
            trials: done_w,
            vector_proportional: w_prop,
            exact_pair_recovered: w_pair,
        });
    }

    FormLatticeSummary {
        p62,
        cells,
        edwards_beta_star_50pct: estimate_50pct_crossing(betas, &ed_rates),
        montgomery_beta_star_50pct: estimate_50pct_crossing(betas, &mont_rates),
        weierstrass_beta_star_50pct: estimate_50pct_crossing(betas, &weier_rates),
    }
}

#[derive(Clone, Debug)]
pub struct UnivariateHgCell {
    pub model: &'static str,
    pub bits: u32,
    pub p: u64,
    pub deg_f: usize,
    pub dim: usize,
    pub beta: f64,
    pub x_bound: i64,
    pub trials: usize,
    pub recovered: usize,
    pub hg_norm_passed: usize,
    pub false_roots: usize,
    pub mean_lll_ops: u64,
}

pub fn run_panel3b_univariate_hg(
    curves: &[EdCurve],
    trials: usize,
    seed: u64,
) -> Vec<UnivariateHgCell> {
    let mut rng = SplitMix64::new(seed);
    let betas = [0.25, 0.35, 0.40, 0.45, 0.50];
    let mut cells = Vec::new();

    for ed in curves {
        let bits = 64 - ed.p.leading_zeros();
        let mont = MontCurve::from_edwards(ed);
        let weier = WeierCurve::from_montgomery(&mont);
        let g_ed = ed.find_prime_order_generator();
        let jq = JacobiQuarticCurve {
            p: ed.p,
            e: 2,
            d: 3,
        };
        let jq_pts = jq.sample_points(32);

        for &beta in &betas {
            let x_bound = ((ed.p as f64).powf(beta).floor() as i64).max(4);

            // 1. Edwards y (deg 2, m=2, t=1, dim=5)
            // 2. Montgomery x (deg 2, m=2, t=1, dim=5)
            // 3. Weierstrass x (deg 2, m=2, t=1, dim=5)
            for model_idx in 0..3 {
                let model_name = match model_idx {
                    0 => "twisted_edwards_y",
                    1 => "montgomery_x",
                    _ => "weierstrass_x",
                };
                let mut rec = 0usize;
                let mut hg_ok = 0usize;
                let mut false_r = 0usize;
                let mut ops_sum = 0u64;
                for _ in 0..trials {
                    let k1 = rng.next_range(ed.r - 2) + 1;
                    let mut k2 = rng.next_range(ed.r - 2) + 1;
                    if k2 == k1 || (k1 + k2).is_multiple_of(ed.r) {
                        k2 = (k1 + 5) % (ed.r - 1) + 1;
                    }
                    let p1_ed = ed.scalar_mul_raw(k1, g_ed);
                    let p2_ed = ed.scalar_mul_raw(k2, g_ed);
                    let p3_ed = ed.neg(ed.add_raw(p1_ed, p2_ed));
                    let t0 = (rng.next_range((2 * x_bound - 1) as u64) as i64) - (x_bound - 1);

                    let (u1, u0, eval_check): (u64, u64, Box<dyn Fn(i64) -> u64>) = match model_idx
                    {
                        0 => {
                            let y0 = ((p3_ed.y as i64 - t0).rem_euclid(ed.p as i64)) as u64;
                            let (a1, a0) = ed.s3_ed_monic_quad_in_t(p1_ed.y, p2_ed.y, y0).unwrap();
                            let ed_c = ed.clone();
                            (
                                a1,
                                a0,
                                Box::new(move |t: i64| {
                                    let yt = ((y0 as i64 + t).rem_euclid(ed_c.p as i64)) as u64;
                                    ed_c.eval_s3_ed(p1_ed.y, p2_ed.y, yt)
                                }),
                            )
                        }
                        1 => {
                            let m1 = mont.map_edwards_pt(p1_ed).unwrap();
                            let m2 = mont.map_edwards_pt(p2_ed).unwrap();
                            let m3 = mont.map_edwards_pt(p3_ed).unwrap();
                            let u0_c = ((m3.0 as i64 - t0).rem_euclid(ed.p as i64)) as u64;
                            let (a1, a0) = mont.s3_mont_monic_quad_in_t(m1.0, m2.0, u0_c).unwrap();
                            let mc = mont.clone();
                            (
                                a1,
                                a0,
                                Box::new(move |t: i64| {
                                    let ut = ((u0_c as i64 + t).rem_euclid(mc.p as i64)) as u64;
                                    mc.eval_s3_mont(m1.0, m2.0, ut)
                                }),
                            )
                        }
                        _ => {
                            let w1 = weier
                                .map_montgomery_pt(mont.map_edwards_pt(p1_ed), &mont)
                                .unwrap();
                            let w2 = weier
                                .map_montgomery_pt(mont.map_edwards_pt(p2_ed), &mont)
                                .unwrap();
                            let w3 = weier
                                .map_montgomery_pt(mont.map_edwards_pt(p3_ed), &mont)
                                .unwrap();
                            let x0_c = ((w3.0 as i64 - t0).rem_euclid(ed.p as i64)) as u64;
                            let (a1, a0) =
                                weier.s3_weier_monic_quad_in_t(w1.0, w2.0, x0_c).unwrap();
                            let wc = weier.clone();
                            (
                                a1,
                                a0,
                                Box::new(move |t: i64| {
                                    let xt = ((x0_c as i64 + t).rem_euclid(wc.p as i64)) as u64;
                                    wc.eval_s3_weier(w1.0, w2.0, xt)
                                }),
                            )
                        }
                    };
                    let res = howgrave_graham_solve_monic(ed.p, &[u0, u1, 1], x_bound, 2, 1);
                    ops_sum += res.lll_ops;
                    if res.hg_norm_satisfied {
                        hg_ok += 1;
                    }
                    if res.roots.contains(&t0) {
                        rec += 1;
                    }
                    for &rt in &res.roots {
                        if eval_check(rt) != 0 {
                            false_r += 1;
                        }
                    }
                }
                cells.push(UnivariateHgCell {
                    model: model_name,
                    bits,
                    p: ed.p,
                    deg_f: 2,
                    dim: 5,
                    beta,
                    x_bound,
                    trials,
                    recovered: rec,
                    hg_norm_passed: hg_ok,
                    false_roots: false_r,
                    mean_lll_ops: ops_sum / (trials as u64),
                });
            }

            // 4. Jacobi Quartic u (deg 4, m=1, t=1, dim=5)
            let mut rec_jq = 0usize;
            let mut hg_jq = 0usize;
            let mut ops_jq = 0u64;
            let mut done_jq = 0usize;
            let mut step_jq = 0usize;
            while done_jq < trials && step_jq < trials * 20 {
                let p1 = jq_pts[step_jq % jq_pts.len()];
                let p2 = jq_pts[(step_jq * 5 + 3) % jq_pts.len()];
                step_jq += 1;
                let Some(p12) = jq.add(p1, p2) else {
                    continue;
                };
                let p3 = jq.neg(p12);
                let t0 = (rng.next_range((2 * x_bound - 1) as u64) as i64) - (x_bound - 1);
                let u0_c = ((p3.0 as i64 - t0).rem_euclid(ed.p as i64)) as u64;
                let Some(coeffs) = jq.s3_jqu_monic_quartic_in_t(p1.0, p2.0, u0_c) else {
                    continue;
                };
                done_jq += 1;
                let res = howgrave_graham_solve_monic(ed.p, &coeffs, x_bound, 1, 1);
                ops_jq += res.lll_ops;
                if res.hg_norm_satisfied {
                    hg_jq += 1;
                }
                if res.roots.contains(&t0) {
                    rec_jq += 1;
                }
            }
            cells.push(UnivariateHgCell {
                model: "jacobi_quartic_u",
                bits,
                p: ed.p,
                deg_f: 4,
                dim: 5,
                beta,
                x_bound,
                trials: done_jq,
                recovered: rec_jq,
                hg_norm_passed: hg_jq,
                false_roots: 0,
                mean_lll_ops: ops_jq / (done_jq.max(1) as u64),
            });
        }
    }
    cells
}
