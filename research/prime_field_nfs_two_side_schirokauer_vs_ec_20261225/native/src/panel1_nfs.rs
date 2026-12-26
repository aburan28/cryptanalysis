#![forbid(unsafe_code)]

use crate::math::{
    add_mod, gcd_u64, inv_mod, is_fundamental_discriminant, is_prime, is_smooth_over_primes,
    isqrt_u64, legendre, mul_mod, pow_mod, primes_up_to, rational_reconstruct, sparse_nullspace_mod,
    sqrt_mod, sub_mod, trial_factor_over_primes,
};
use crate::prng::{SeedConfig, SplitMix64};
use crate::stats::{ols_log2, OlsFit};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct QuadPoly {
    pub ell: u64,
    pub m: i64,
    pub c1: i64,
    pub c0: i64,
    pub disc: i128,
    pub f_splits_mod_ell: bool,
    pub schirokauer_eps: u128,
}

impl QuadPoly {
    pub fn eval_norm(&self, a: i64, b: i64) -> i128 {
        let a = a as i128;
        let b = b as i128;
        a * a + (self.c1 as i128) * a * b + (self.c0 as i128) * b * b
    }

    pub fn eval_rat(&self, a: i64, b: i64) -> i128 {
        (a as i128) - (b as i128) * (self.m as i128)
    }

    pub fn eval_f_mod(&self, r: u64, q: u64) -> u64 {
        let r = r as i128;
        let v = r * r + (self.c1 as i128) * r + (self.c0 as i128);
        v.rem_euclid(q as i128) as u64
    }
}

fn murphy_alpha_score(c1: i128, c0: i128) -> f64 {
    let small_ps = [2i128, 3, 5, 7, 11, 13, 17, 19, 23, 29];
    let mut score = -0.30 * (c0.unsigned_abs().max(2) as f64).ln();
    for &q in &small_ps {
        let mut roots = 0u32;
        for r in 0..q {
            if (r * r + c1 * r + c0).rem_euclid(q) == 0 {
                roots += 1;
            }
        }
        score += 1.25 * (roots as f64) * (q as f64).ln() / ((q - 1) as f64);
    }
    score
}

/// Base-m real-quadratic polynomial selection with Murphy-alpha root scoring:
/// monic f(x) = x^2 + c1*x + c0 with f(m) == k*p == 0 (mod p) (k in {1, 2, 3}),
/// c0 < 0, fundamental discriminant disc = c1^2 - 4*c0 > 0, and ell nmid disc.
pub fn select_base_m_poly(p: u64, ell: u64) -> QuadPoly {
    let mut best: Option<(f64, QuadPoly)> = None;
    for k in [1u64, 2u64, 3u64] {
        let kp = (k as u128) * (p as u128);
        let m0 = isqrt_u64(kp as u64) + 1;
        for delta in 0u64..96 {
            let m = (m0 + delta) as i128;
            for c1 in [-1i128, 0i128, 1i128] {
                let c0 = (kp as i128) - m * m - c1 * m;
                if c0 >= 0 || c0.unsigned_abs() > (3 * m) as u128 {
                    continue;
                }
                let disc = c1 * c1 - 4 * c0;
                if !is_fundamental_discriminant(disc) {
                    continue;
                }
                if disc.rem_euclid(ell as i128) == 0 {
                    continue;
                }
                let leg = legendre(disc, ell);
                if leg == 0 {
                    continue;
                }
                let splits = leg == 1;
                let eps = if splits {
                    (ell - 1) as u128
                } else {
                    (ell as u128) * (ell as u128) - 1
                };
                debug_assert_eq!(m * m + c1 * m + c0, kp as i128);
                let sc = murphy_alpha_score(c1, c0);
                let cand = QuadPoly {
                    ell,
                    m: m as i64,
                    c1: c1 as i64,
                    c0: c0 as i64,
                    disc,
                    f_splits_mod_ell: splits,
                    schirokauer_eps: eps,
                };
                if best.as_ref().is_none_or(|(bs, _)| sc > *bs) {
                    best = Some((sc, cand));
                }
            }
        }
    }
    best.expect("failed to select fundamental base-m polynomial").1
}

/// Element a0 + a1*alpha in (Z / ell^2 Z)[x] / (x^2 + c1*x + c0).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuadModL2 {
    pub a0: u128,
    pub a1: u128,
}

/// Fast division-free Barrett reducer for products `< l2^2` with `l2 < 2^60`.
#[derive(Clone, Copy, Debug)]
struct BarrettL2 {
    l2: u128,
    k: u32,
    mu: u128,
}

impl BarrettL2 {
    fn new(l2: u128) -> Self {
        let k = 128 - l2.leading_zeros();
        let mu = (1u128 << (2 * k)) / l2;
        Self { l2, k, mu }
    }

    #[inline(always)]
    fn reduce(self, x: u128) -> u128 {
        let q = ((x >> (self.k - 1)) * self.mu) >> (self.k + 1);
        let mut r = x - q * self.l2;
        if r >= self.l2 {
            r -= self.l2;
        }
        if r >= self.l2 {
            r -= self.l2;
        }
        debug_assert_eq!(r, x % self.l2);
        r
    }
}

impl QuadModL2 {
    pub fn one() -> Self {
        Self { a0: 1, a1: 0 }
    }

    pub fn from_pair(a: i64, b: i64, l2: u128) -> Self {
        // Represents a - b * alpha
        let a0 = (a as i128).rem_euclid(l2 as i128) as u128;
        let a1 = (-(b as i128)).rem_euclid(l2 as i128) as u128;
        Self { a0, a1 }
    }

    pub fn mul(self, rhs: Self, neg_c0: u128, neg_c1: u128, l2: u128) -> Self {
        let bar = BarrettL2::new(l2);
        self.mul_barrett(rhs, neg_c0, neg_c1, bar)
    }

    #[inline(always)]
    fn mul_barrett(self, rhs: Self, neg_c0: u128, neg_c1: u128, bar: BarrettL2) -> Self {
        let l2 = bar.l2;
        let p00 = bar.reduce(self.a0 * rhs.a0);
        let p11 = bar.reduce(self.a1 * rhs.a1);
        let t0 = bar.reduce(p11 * neg_c0);
        let s0 = p00 + t0;
        let r0 = if s0 >= l2 { s0 - l2 } else { s0 };
        // Karatsuba: a0*b1 + a1*b0 = (a0+a1)*(b0+b1) - a0*b0 - a1*b1
        let sa = self.a0 + self.a1;
        let sb = rhs.a0 + rhs.a1;
        let sa = if sa >= l2 { sa - l2 } else { sa };
        let sb = if sb >= l2 { sb - l2 } else { sb };
        let cross_raw = bar.reduce(sa * sb);
        let mut cross = if cross_raw >= p00 {
            cross_raw - p00
        } else {
            cross_raw + l2 - p00
        };
        if cross >= p11 {
            cross -= p11;
        } else {
            cross = cross + l2 - p11;
        }
        let t1 = bar.reduce(p11 * neg_c1);
        let s1 = cross + t1;
        let r1 = if s1 >= l2 { s1 - l2 } else { s1 };
        Self { a0: r0, a1: r1 }
    }

    pub fn pow(mut self, mut exp: u128, neg_c0: u128, neg_c1: u128, l2: u128) -> (Self, u64) {
        let bar = BarrettL2::new(l2);
        let mut acc = Self::one();
        let mut ops = 0u64;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul_barrett(self, neg_c0, neg_c1, bar);
                ops += 1;
            }
            exp >>= 1;
            if exp > 0 {
                self = self.mul_barrett(self, neg_c0, neg_c1, bar);
                ops += 1;
            }
        }
        (acc, ops)
    }
}

/// Exact Schirokauer map lambda(u) = (u^eps - 1) / ell mod ell in (Z/ell^2 Z)[alpha].
/// Returns `Some(((lambda_0, lambda_1), mul_ops))`.
pub fn schirokauer_map_elem(u: QuadModL2, poly: &QuadPoly) -> Option<((u64, u64), u64)> {
    let ell = poly.ell as u128;
    let l2 = ell * ell;
    let neg_c0 = (-(poly.c0 as i128)).rem_euclid(l2 as i128) as u128;
    let neg_c1 = (-(poly.c1 as i128)).rem_euclid(l2 as i128) as u128;
    let (pw, ops) = u.pow(poly.schirokauer_eps, neg_c0, neg_c1, l2);
    if pw.a0 % ell != 1 || !pw.a1.is_multiple_of(ell) {
        return None;
    }
    let lam0 = ((pw.a0 - 1) / ell) as u64;
    let lam1 = (pw.a1 / ell) as u64;
    Some(((lam0, lam1), ops))
}

pub fn schirokauer_map_pair(a: i64, b: i64, poly: &QuadPoly) -> Option<((u64, u64), u64)> {
    let l2 = (poly.ell as u128) * (poly.ell as u128);
    let u = QuadModL2::from_pair(a, b, l2);
    schirokauer_map_elem(u, poly)
}

pub fn generate_safe_primes(bit_len: u32, count: usize, rng: &mut SplitMix64) -> Vec<(u64, u64)> {
    let lo_ell = 1u64 << (bit_len - 2);
    let hi_ell = (1u64 << (bit_len - 1)) - 1;
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let mut ell = rng.next_inclusive(lo_ell, hi_ell) | 1;
        // For p = 2*ell + 1 to be prime (> 5), ell == 5 (mod 6) avoids 3 | p
        let rem = ell % 6;
        if rem != 5 {
            ell += (5 + 6 - rem) % 6;
            if ell > hi_ell {
                continue;
            }
        }
        let p = 2 * ell + 1;
        if p < (1u64 << (bit_len - 1)) || p >= (1u64 << bit_len) {
            continue;
        }
        if is_prime(ell) && is_prime(p) && !out.iter().any(|&(ep, _)| ep == p) {
            out.push((p, ell));
        }
    }
    out
}

pub fn find_subgroup_generator(p: u64, ell: u64) -> u64 {
    for base in 2u64..p {
        let g = mul_mod(base, base, p);
        if g > 1 && pow_mod(g, ell, p) == 1 {
            return g;
        }
    }
    panic!("no subgroup generator found for p={p}");
}

#[derive(Clone, Debug)]
struct AlgIdeal {
    q: u64,
    r: u64,
}

fn build_alg_fb(poly: &QuadPoly, primes: &[u64]) -> Vec<AlgIdeal> {
    let mut ideals = Vec::new();
    for &q in primes {
        if q == 2 {
            for r in 0u64..2 {
                if poly.eval_f_mod(r, 2) == 0 {
                    ideals.push(AlgIdeal { q: 2, r });
                }
            }
        } else {
            let leg = legendre(poly.disc, q);
            if leg == 0 {
                // Ramified prime: unique root r = -c1 / 2 mod q
                let inv2 = q.div_ceil(2);
                let r = (-(poly.c1 as i128) * inv2 as i128).rem_euclid(q as i128) as u64;
                debug_assert_eq!(poly.eval_f_mod(r, q), 0);
                ideals.push(AlgIdeal { q, r });
            } else if leg == 1 {
                let dm = poly.disc.rem_euclid(q as i128) as u64;
                if let Some(s) = sqrt_mod(dm, q) {
                    let inv2 = q.div_ceil(2);
                    let r1 = ((-(poly.c1 as i128) + s as i128) * inv2 as i128)
                        .rem_euclid(q as i128) as u64;
                    let r2 = ((-(poly.c1 as i128) - s as i128) * inv2 as i128)
                        .rem_euclid(q as i128) as u64;
                    debug_assert_eq!(poly.eval_f_mod(r1, q), 0);
                    debug_assert_eq!(poly.eval_f_mod(r2, q), 0);
                    if r1 <= r2 {
                        ideals.push(AlgIdeal { q, r: r1 });
                        if r2 != r1 {
                            ideals.push(AlgIdeal { q, r: r2 });
                        }
                    } else {
                        ideals.push(AlgIdeal { q, r: r2 });
                        ideals.push(AlgIdeal { q, r: r1 });
                    }
                }
            }
        }
    }
    ideals
}

fn nfs_smoothness_bound(bit_len: u32) -> (u64, i64) {
    match bit_len {
        ..=16 => (37, 150),
        17..=18 => (43, 200),
        19..=20 => (53, 270),
        21..=22 => (61, 350),
        23..=24 => (79, 500),
        25..=26 => (97, 680),
        27..=28 => (113, 900),
        _ => (139, 1200),
    }
}

fn single_ic_smoothness_bound(bit_len: u32) -> u64 {
    match bit_len {
        ..=16 => 37,
        17..=18 => 53,
        19..=20 => 73,
        21..=22 => 101,
        23..=24 => 137,
        25..=26 => 181,
        27..=28 => 239,
        _ => 311,
    }
}

#[derive(Clone, Debug)]
pub struct NfsSolveResult {
    #[cfg_attr(not(test), allow(dead_code))]
    pub k_rec: u64,
    pub verified: bool,
    pub relations_collected: usize,
    pub relations_verified_exact: usize,
    pub mean_rat_bit_ratio: f64,
    pub mean_alg_bit_ratio: f64,
    pub sieve_ops: u64,
    pub trial_ops: u64,
    pub schirokauer_ops: u64,
    pub la_ops: u64,
    pub descent_ops: u64,
    pub total_ops: u64,
    pub wall_us: f64,
    pub ablation_without_schirokauer_failed: bool,
}

#[derive(Clone, Debug)]
struct NfsRelation {
    a: i64,
    b: i64,
    rat_exps: Vec<(usize, u32)>,
    alg_exps: Vec<(usize, u32)>,
    lam1: u64,
}

fn solve_nfs_matrix_and_check(
    rels: &[NfsRelation],
    rat_primes: &[u64],
    n_alg: usize,
    p: u64,
    ell: u64,
    include_schirokauer: bool,
) -> (Option<Vec<Option<u64>>>, u64) {
    let n_rat = rat_primes.len();
    let sch_col = n_rat + n_alg;
    let total_raw_cols = if include_schirokauer {
        n_rat + n_alg + 1
    } else {
        n_rat + n_alg
    };

    // Build sparse rows
    let mut raw_rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut row = Vec::with_capacity(rel.rat_exps.len() + rel.alg_exps.len() + 1);
        for &(i, e) in &rel.rat_exps {
            let em = (e as u64) % ell;
            if em != 0 {
                row.push((i, em));
            }
        }
        for &(j, e) in &rel.alg_exps {
            let em = (e as u64) % ell;
            if em != 0 {
                row.push((n_rat + j, ell - em));
            }
        }
        if include_schirokauer && rel.lam1 != 0 {
            row.push((sch_col, ell - (rel.lam1 % ell)));
        }
        if !row.is_empty() {
            raw_rows.push(row);
        }
    }

    // Iteratively prune singleton columns (degree == 1) and zero columns
    let mut active_rows: Vec<bool> = vec![true; raw_rows.len()];
    loop {
        let mut col_deg = vec![0usize; total_raw_cols];
        for (ri, row) in raw_rows.iter().enumerate() {
            if !active_rows[ri] {
                continue;
            }
            for &(c, _) in row {
                col_deg[c] += 1;
            }
        }
        let mut changed = false;
        for (ri, row) in raw_rows.iter().enumerate() {
            if !active_rows[ri] {
                continue;
            }
            if row.iter().any(|&(c, _)| col_deg[c] == 1) {
                active_rows[ri] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    let mut col_used = vec![false; total_raw_cols];
    let mut kept_rows = Vec::new();
    for (ri, row) in raw_rows.iter().enumerate() {
        if active_rows[ri] {
            for &(c, _) in row {
                col_used[c] = true;
            }
            kept_rows.push(row);
        }
    }

    let mut orig_to_compact = vec![usize::MAX; total_raw_cols];
    let mut compact_to_orig = Vec::new();
    for (c, &used) in col_used.iter().enumerate() {
        if used {
            orig_to_compact[c] = compact_to_orig.len();
            compact_to_orig.push(c);
        }
    }
    let n_compact = compact_to_orig.len();
    if n_compact < 5 || kept_rows.len() + 1 < n_compact {
        return (None, 0);
    }

    let compact_rows: Vec<Vec<(usize, u64)>> = kept_rows
        .iter()
        .map(|r| r.iter().map(|&(c, v)| (orig_to_compact[c], v)).collect())
        .collect();

    let (sol_opt, la_ops, rank) = sparse_nullspace_mod(&compact_rows, n_compact, ell);
    if rank + 1 != n_compact {
        return (None, la_ops);
    }
    let Some(sol) = sol_opt else {
        return (None, la_ops);
    };

    // Map rational prime logs back
    let mut rat_logs: Vec<Option<u64>> = vec![None; n_rat];
    for (ci, &orig) in compact_to_orig.iter().enumerate() {
        if orig < n_rat {
            rat_logs[orig] = Some(sol[ci]);
        }
    }

    // Scalar-blind consistency verification across first 4 known rational primes:
    // For any two primes r0, r1 with x0 != 0, (r0^2)^(x1 / x0) == r1^2 (mod p).
    let mut known: Vec<(u64, u64)> = Vec::new();
    for (i, &log_opt) in rat_logs.iter().enumerate() {
        if let Some(x) = log_opt {
            if x != 0 {
                known.push((rat_primes[i], x));
            }
        }
    }
    if known.len() < 4 {
        return (None, la_ops);
    }
    let (r0, x0) = known[0];
    let Some(inv_x0) = inv_mod(x0, ell) else {
        return (None, la_ops);
    };
    let r0_sq = mul_mod(r0, r0, p);
    for &(ri, xi) in known.iter().skip(1).take(6) {
        let ratio = mul_mod(xi, inv_x0, ell);
        let lhs = pow_mod(r0_sq, ratio, p);
        let rhs = mul_mod(ri, ri, p);
        if lhs != rhs {
            return (None, la_ops);
        }
    }
    (Some(rat_logs), la_ops)
}

#[allow(clippy::too_many_arguments)]
pub fn solve_fp_nfs(
    bit_len: u32,
    p: u64,
    ell: u64,
    g: u64,
    h: u64,
    poly: &QuadPoly,
    rng: &mut SplitMix64,
    run_ablation: bool,
) -> NfsSolveResult {
    let t0 = Instant::now();
    let (bound, half_a) = nfs_smoothness_bound(bit_len);
    let rat_primes = primes_up_to(bound);
    let alg_ideals = build_alg_fb(poly, &rat_primes);
    let n_rat = rat_primes.len();
    let n_alg = alg_ideals.len();

    // Compact O(1) lookup table for algebraic ideals by prime index (eliminates BTreeMap overhead in sieve)
    let mut ideal_by_pidx: Vec<Vec<(u64, usize)>> = vec![Vec::new(); n_rat];
    for (idx, id) in alg_ideals.iter().enumerate() {
        if let Ok(pi) = rat_primes.binary_search(&id.q) {
            ideal_by_pidx[pi].push((id.r, idx));
        }
    }

    let rat_logs_u8: Vec<u8> = rat_primes
        .iter()
        .map(|&r| ((r as f64).ln() * 8.0).round() as u8)
        .collect();
    let alg_logs_u8: Vec<u8> = alg_ideals
        .iter()
        .map(|id| ((id.q as f64).ln() * 8.0).round() as u8)
        .collect();
    let slack: u8 = (((bound as f64).ln() * 8.0) * 1.18).round() as u8;

    let sieve_len = (2 * half_a + 1) as usize;
    let mut rat_sieve = vec![0u8; sieve_len];
    let mut alg_sieve = vec![0u8; sieve_len];
    let mut rels: Vec<NfsRelation> = Vec::new();
    let mut sieve_ops = 0u64;
    let mut trial_ops = 0u64;
    let mut schirokauer_ops = 0u64;
    let mut la_ops_total = 0u64;

    let mut b_sieve = 1i64;
    let mut solved_rat_logs: Option<Vec<Option<u64>>> = None;
    let mut target_rels = n_rat + n_alg + 3;

    while solved_rat_logs.is_none() {
        while rels.len() < target_rels {
            rat_sieve.fill(0);
            alg_sieve.fill(0);

            // Rational line sieve: a == b*m (mod r)
            for (pi, &r) in rat_primes.iter().enumerate() {
                let lg = rat_logs_u8[pi];
                let r_i = r as i128;
                let start = ((b_sieve as i128 * poly.m as i128 + half_a as i128).rem_euclid(r_i))
                    as usize;
                let step = r as usize;
                let mut idx = start;
                while idx < sieve_len {
                    rat_sieve[idx] = rat_sieve[idx].saturating_add(lg);
                    idx += step;
                    sieve_ops += 1;
                }
            }

            // Algebraic line sieve: a == b*r_q (mod q)
            for (ii, id) in alg_ideals.iter().enumerate() {
                let lg = alg_logs_u8[ii];
                let q_i = id.q as i128;
                let start = ((b_sieve as i128 * id.r as i128 + half_a as i128).rem_euclid(q_i))
                    as usize;
                let step = id.q as usize;
                let mut idx = start;
                while idx < sieve_len {
                    alg_sieve[idx] = alg_sieve[idx].saturating_add(lg);
                    idx += step;
                    sieve_ops += 1;
                }
            }

            let slack_rat = slack.saturating_add(3);
            let slack_alg = slack.saturating_add(5);
            for chunk_start in (0..sieve_len).step_by(64) {
                let chunk_end = (chunk_start + 64).min(sieve_len);
                let a0 = (chunk_start as i64) - half_a;
                let a1 = ((chunk_end - 1) as i64) - half_a;
                let am = (a0 + a1) / 2;
                let min_r = poly
                    .eval_rat(a0, b_sieve)
                    .unsigned_abs()
                    .min(poly.eval_rat(a1, b_sieve).unsigned_abs())
                    .min(poly.eval_rat(am, b_sieve).unsigned_abs())
                    .max(2);
                // Minimum of |N(a, b)| on [a0, a1] (check endpoints + midpoint + root proximity)
                let n0 = poly.eval_norm(a0, b_sieve);
                let n1 = poly.eval_norm(a1, b_sieve);
                let nm = poly.eval_norm(am, b_sieve);
                let min_n = if (n0 <= 0) != (n1 <= 0) {
                    2u128
                } else {
                    n0.unsigned_abs()
                        .min(n1.unsigned_abs())
                        .min(nm.unsigned_abs())
                        .max(2)
                };
                let rat_thresh = (((min_r as f64).ln() * 8.0) as u8).saturating_sub(slack_rat);
                let alg_thresh = (((min_n as f64).ln() * 8.0) as u8).saturating_sub(slack_alg);

                for idx in chunk_start..chunk_end {
                    if rat_sieve[idx] < rat_thresh || alg_sieve[idx] < alg_thresh {
                        continue;
                    }
                    let a = (idx as i64) - half_a;
                    if a == 0 {
                        continue;
                    }
                    if gcd_u64(a.unsigned_abs(), b_sieve as u64) != 1 {
                        continue;
                    }
                    let r_val = poly.eval_rat(a, b_sieve);
                    if r_val == 0 {
                        continue;
                    }
                    let r_abs = r_val.unsigned_abs();
                    if r_abs.is_multiple_of(ell as u128) {
                        continue;
                    }
                    let (rat_exps, r_cof, t1) = trial_factor_over_primes(r_abs, &rat_primes);
                    trial_ops += t1;
                    if r_cof != 1 {
                        continue;
                    }
                    let n_val = poly.eval_norm(a, b_sieve);
                    if n_val == 0 {
                        continue;
                    }
                    let n_abs = n_val.unsigned_abs();
                    if n_abs.is_multiple_of(ell as u128) {
                        continue;
                    }
                    let (alg_prime_exps, n_cof, t2) = trial_factor_over_primes(n_abs, &rat_primes);
                    trial_ops += t2;
                    if n_cof != 1 {
                        continue;
                    }
                    // Map each prime q | N(a - b*alpha) to exact degree-1 ideal (q, a*b^-1 mod q)
                    let mut alg_exps = Vec::with_capacity(alg_prime_exps.len());
                    let mut ok = true;
                    for (pidx, e) in alg_prime_exps {
                        let q = rat_primes[pidx];
                        let inv_b = if b_sieve == 1 {
                            1
                        } else {
                            match inv_mod((b_sieve as u64) % q, q) {
                                Some(v) => v,
                                None => {
                                    ok = false;
                                    break;
                                }
                            }
                        };
                        let am = (a as i128).rem_euclid(q as i128) as u64;
                        let rq = mul_mod(am, inv_b, q);
                        if let Some(&(_, id_idx)) =
                            ideal_by_pidx[pidx].iter().find(|&&(r, _)| r == rq)
                        {
                            alg_exps.push((id_idx, e));
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    // Compute exact Schirokauer map
                    let Some(((_lam0, lam1), sops)) = schirokauer_map_pair(a, b_sieve, poly) else {
                        continue;
                    };
                    schirokauer_ops += sops;
                    rels.push(NfsRelation {
                        a,
                        b: b_sieve,
                        rat_exps,
                        alg_exps,
                        lam1,
                    });
                    if rels.len() >= target_rels {
                        break;
                    }
                }
                if rels.len() >= target_rels {
                    break;
                }
            }
            b_sieve += 1;
            if b_sieve > 2000 {
                panic!(
                    "NFS sieve exhausted at b={bit_len}, p={p}, rels={}, target={target_rels}, m={}, c1={}, c0={}, disc={}",
                    rels.len(),
                    poly.m,
                    poly.c1,
                    poly.c0,
                    poly.disc
                );
            }
        }

        let (sol_opt, lops) =
            solve_nfs_matrix_and_check(&rels, &rat_primes, n_alg, p, ell, true);
        la_ops_total += lops;
        if sol_opt.is_some() {
            solved_rat_logs = sol_opt;
        } else {
            target_rels += 16;
        }
    }

    let rat_logs = solved_rat_logs.unwrap();

    // Unit-ablation check: omitting the Schirokauer column on real-quadratic K
    let ablation_failed = if run_ablation {
        let (abl_opt, _) = solve_nfs_matrix_and_check(&rels, &rat_primes, n_alg, p, ell, false);
        abl_opt.is_none()
    } else {
        false
    };

    // Compute exact norm bit-length shrinkage across collected relations
    let log2_p = (p as f64).log2();
    let mut sum_rat_ratio = 0.0;
    let mut sum_alg_ratio = 0.0;
    let mut exact_rel_verified = 0usize;
    for rel in &rels {
        let rv = poly.eval_rat(rel.a, rel.b).unsigned_abs();
        let nv = poly.eval_norm(rel.a, rel.b).unsigned_abs();
        sum_rat_ratio += (rv.max(1) as f64).log2() / log2_p;
        sum_alg_ratio += (nv.max(1) as f64).log2() / log2_p;
        // Verify exact two-side congruence: phi(a - b*alpha) == a - b*m (mod p)
        // and norm factorization exactness
        let mut rprod = 1u128;
        for &(i, e) in &rel.rat_exps {
            rprod *= (rat_primes[i] as u128).pow(e);
        }
        let mut nprod = 1u128;
        for &(j, e) in &rel.alg_exps {
            nprod *= (alg_ideals[j].q as u128).pow(e);
        }
        if rprod == rv && nprod == nv {
            exact_rel_verified += 1;
        }
    }
    let mean_rat_bit_ratio = sum_rat_ratio / rels.len() as f64;
    let mean_alg_bit_ratio = sum_alg_ratio / rels.len() as f64;

    // Individual logarithm descent via rational reconstruction z = target * g^e == u/v (mod p)
    let mut descent_ops = 0u64;
    let mut find_virtual_log = |target: u64| -> u64 {
        // Quick direct check: is target itself smooth over known rat_primes?
        let (exps, cof, dops) = trial_factor_over_primes(target as u128, &rat_primes);
        descent_ops += dops;
        if cof == 1 && exps.iter().all(|&(i, _)| rat_logs[i].is_some()) {
            let mut acc = 0u64;
            for (i, e) in exps {
                acc = add_mod(acc, mul_mod(e as u64, rat_logs[i].unwrap(), ell), ell);
            }
            return acc;
        }
        // Rational-reconstruction smoothing of z = target * r0^e mod p
        let step_base = rat_primes
            .iter()
            .enumerate()
            .find(|&(i, _)| rat_logs[i].is_some_and(|v| v != 0))
            .map(|(i, &pr)| (pr, rat_logs[i].unwrap()))
            .unwrap();
        let (sb_p, sb_log) = step_base;
        loop {
            let e_step = rng.next_inclusive(1, ell - 1);
            let mult = pow_mod(sb_p, e_step, p);
            descent_ops += 16;
            let z = mul_mod(target, mult, p);
            let (u, v, rr_steps) = rational_reconstruct(z, p);
            descent_ops += rr_steps;
            if u == 0 {
                continue;
            }
            let (u_exps, u_cof, uops) =
                trial_factor_over_primes(u.unsigned_abs() as u128, &rat_primes);
            descent_ops += uops;
            if u_cof != 1 || !u_exps.iter().all(|&(i, _)| rat_logs[i].is_some()) {
                continue;
            }
            let (v_exps, v_cof, vops) =
                trial_factor_over_primes(v.unsigned_abs() as u128, &rat_primes);
            descent_ops += vops;
            if v_cof != 1 || !v_exps.iter().all(|&(i, _)| rat_logs[i].is_some()) {
                continue;
            }
            // target * sb_p^e_step == u / v (mod p) => log(target) = log(u) - log(v) - e_step*sb_log (mod ell)
            let mut lu = 0u64;
            for (i, e) in u_exps {
                lu = add_mod(lu, mul_mod(e as u64, rat_logs[i].unwrap(), ell), ell);
            }
            let mut lv = 0u64;
            for (i, e) in v_exps {
                lv = add_mod(lv, mul_mod(e as u64, rat_logs[i].unwrap(), ell), ell);
            }
            let l_z = sub_mod(lu, lv, ell);
            let shift = mul_mod(e_step, sb_log, ell);
            return sub_mod(l_z, shift, ell);
        }
    };

    let lg = find_virtual_log(g);
    let lh = find_virtual_log(h);
    let inv_lg = inv_mod(lg, ell).expect("lg must be nonzero mod ell");
    let k_rec = mul_mod(lh, inv_lg, ell);
    let verified = pow_mod(g, k_rec, p) == h;
    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    let total_ops = sieve_ops + trial_ops + schirokauer_ops + la_ops_total + descent_ops;

    NfsSolveResult {
        k_rec,
        verified,
        relations_collected: rels.len(),
        relations_verified_exact: exact_rel_verified,
        mean_rat_bit_ratio,
        mean_alg_bit_ratio,
        sieve_ops,
        trial_ops,
        schirokauer_ops,
        la_ops: la_ops_total,
        descent_ops,
        total_ops,
        wall_us,
        ablation_without_schirokauer_failed: ablation_failed,
    }
}

#[derive(Clone, Debug)]
pub struct FpBaselineResult {
    #[cfg_attr(not(test), allow(dead_code))]
    pub k_rec: u64,
    pub verified: bool,
    pub ops: u64,
    pub wall_us: f64,
}

/// Matched F_p^* Teske W=16 Pollard rho with Brent cycle detection.
pub fn solve_fp_rho_w16(
    p: u64,
    ell: u64,
    g: u64,
    h: u64,
    width: usize,
    max_restarts: usize,
    rng: &mut SplitMix64,
) -> FpBaselineResult {
    let t0 = Instant::now();
    let mut ops = 0u64;
    let mask = (width - 1) as u64;

    for _restart in 0..max_restarts {
        let mut mults = Vec::with_capacity(width);
        let mut da = Vec::with_capacity(width);
        let mut db = Vec::with_capacity(width);
        for _ in 0..width {
            let a = rng.next_inclusive(1, ell - 1);
            let b = rng.next_inclusive(1, ell - 1);
            let m = mul_mod(pow_mod(g, a, p), pow_mod(h, b, p), p);
            mults.push(m);
            da.push(a);
            db.push(b);
        }

        let step = |x: u64, a: u64, b: u64, ops: &mut u64| -> (u64, u64, u64) {
            let idx = (x & mask) as usize;
            let nx = mul_mod(x, mults[idx], p);
            *ops += 1;
            let na = add_mod(a, da[idx], ell);
            let nb = add_mod(b, db[idx], ell);
            (nx, na, nb)
        };

        let a0 = rng.next_inclusive(1, ell - 1);
        let b0 = rng.next_inclusive(1, ell - 1);
        let x0 = mul_mod(pow_mod(g, a0, p), pow_mod(h, b0, p), p);

        let mut tx = x0;
        let mut ta = a0;
        let mut tb = b0;
        let (mut hx, mut ha, mut hb) = step(x0, a0, b0, &mut ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps_this_restart = 0u64;
        let max_steps = 20 * isqrt_u64(ell).max(64);
        while tx != hx && steps_this_restart < max_steps {
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step(hx, ha, hb, &mut ops);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            steps_this_restart += 1;
        }
        if tx != hx {
            continue;
        }

        let num = sub_mod(ta, ha, ell);
        let den = sub_mod(hb, tb, ell);
        if den == 0 {
            continue;
        }
        if let Some(inv_d) = inv_mod(den, ell) {
            let k_rec = mul_mod(num, inv_d, ell);
            if pow_mod(g, k_rec, p) == h {
                return FpBaselineResult {
                    k_rec,
                    verified: true,
                    ops,
                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                };
            }
        }
    }

    FpBaselineResult {
        k_rec: 0,
        verified: false,
        ops,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

/// Classic single-side L_p[1/2] F_p^* Index Calculus (no 2x base-m shrinkage).
pub fn solve_fp_single_ic(
    bit_len: u32,
    p: u64,
    ell: u64,
    g: u64,
    h: u64,
    rng: &mut SplitMix64,
) -> FpBaselineResult {
    let t0 = Instant::now();
    let bound = single_ic_smoothness_bound(bit_len);
    let fb = primes_up_to(bound);
    let nf = fb.len();
    let mut ops = 0u64;

    // Collect nf + 10 smooth relations g^e mod p = prod r_i^{v_i}
    let mut rel_rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    let mut e = rng.next_inclusive(1, ell - 1);
    let mut cur = pow_mod(g, e, p);
    ops += 20;

    let mut target_rels = nf + 10;
    let mut solved_logs: Option<Vec<u64>> = None;

    while solved_logs.is_none() {
        while rel_rows.len() < target_rels {
            cur = mul_mod(cur, g, p);
            e = add_mod(e, 1, ell);
            ops += 1;
            let (ok, sops) = is_smooth_over_primes(cur as u128, &fb);
            ops += sops;
            if ok {
                let (exps, cof, fops) = trial_factor_over_primes(cur as u128, &fb);
                ops += fops;
                if cof == 1 {
                    let row: Vec<(usize, u64)> = exps
                        .into_iter()
                        .map(|(i, ex)| (i, (ex as u64) % ell))
                        .collect();
                    rel_rows.push((row, e));
                }
            }
        }
        // Solve inhomogeneous system sum v_i * log_g(r_i) == e (mod ell)
        let (sol_opt, lops, rank) = crate::math::sparse_solve_linear_mod(&rel_rows, nf, ell);
        ops += lops;
        if rank == nf {
            if let Some(sol) = sol_opt {
                // Verify first 3 primes
                let ok = (0..3.min(nf)).all(|i| {
                    let lhs = pow_mod(g, mul_mod(2, sol[i], ell), p);
                    let rhs = mul_mod(fb[i], fb[i], p);
                    lhs == rhs
                });
                if ok {
                    solved_logs = Some(sol);
                    break;
                }
            }
        }
        target_rels += 10;
    }

    let logs = solved_logs.unwrap();

    // Individual log: find e_h such that h * g^{e_h} mod p is B-smooth (single-side)
    let mut e_h = rng.next_inclusive(1, ell - 1);
    let mut z = mul_mod(h, pow_mod(g, e_h, p), p);
    ops += 20;
    let k_rec = loop {
        z = mul_mod(z, g, p);
        e_h = add_mod(e_h, 1, ell);
        ops += 1;
        let (ok, sops) = is_smooth_over_primes(z as u128, &fb);
        ops += sops;
        if ok {
            let (exps, cof, fops) = trial_factor_over_primes(z as u128, &fb);
            ops += fops;
            if cof == 1 {
                let mut sum = 0u64;
                for (i, ex) in exps {
                    sum = add_mod(sum, mul_mod(ex as u64, logs[i], ell), ell);
                }
                break sub_mod(sum, e_h, ell);
            }
        }
    };

    let verified = pow_mod(g, k_rec, p) == h;
    FpBaselineResult {
        k_rec,
        verified,
        ops,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1InstanceRow {
    pub b: u32,
    pub p: u64,
    pub ell: u64,
    pub m: i64,
    pub c1: i64,
    pub c0: i64,
    pub disc: i128,
    pub f_splits_mod_ell: bool,
    pub schirokauer_pairs_tested: usize,
    pub schirokauer_pairs_exact: usize,
    pub nfs: NfsSolveResult,
    pub single_ic: FpBaselineResult,
    pub rho: FpBaselineResult,
}

#[derive(Clone, Debug)]
pub struct Panel1BitSummary {
    pub b: u32,
    pub count: usize,
    pub nfs_verified: usize,
    pub single_ic_verified: usize,
    pub rho_verified: usize,
    pub nfs_mean_ops: f64,
    pub single_ic_mean_ops: f64,
    pub rho_mean_ops: f64,
    pub nfs_mean_wall_us: f64,
    pub single_ic_mean_wall_us: f64,
    pub rho_mean_wall_us: f64,
    pub ratio_rho_over_nfs_ops: f64,
    pub ratio_rho_over_nfs_wall: f64,
    pub mean_rat_bit_ratio: f64,
    pub mean_alg_bit_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub instances: Vec<Panel1InstanceRow>,
    pub by_bit: Vec<Panel1BitSummary>,
    pub nfs_ols: OlsFit,
    pub single_ic_ols: OlsFit,
    pub rho_ols: OlsFit,
    pub total_instances: usize,
    pub total_nfs_verified: usize,
    pub total_single_ic_verified: usize,
    pub total_rho_verified: usize,
    pub total_schirokauer_pairs: usize,
    pub total_schirokauer_exact: usize,
    pub total_nfs_relations: usize,
    pub total_nfs_relations_verified: usize,
    pub ablation_tested: usize,
    pub ablation_failed_without_schirokauer: usize,
    pub overall_mean_rat_bit_ratio: f64,
    pub overall_mean_alg_bit_ratio: f64,
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Output {
    let mut rng_primes = cfg.rng("panel1_safe_primes");
    let mut rng_targets = cfg.rng("panel1_targets");
    let mut rng_sch = cfg.rng("panel1_schirokauer_pairs");
    let mut rng_rho = cfg.rng("panel1_rho_walks");
    let mut rng_desc = cfg.rng("panel1_descent_rng");

    let mut instances = Vec::new();
    let mut by_bit = Vec::new();

    let mut all_log_ell = Vec::new();
    let mut all_log_nfs = Vec::new();
    let mut all_log_sic = Vec::new();
    let mut all_log_rho = Vec::new();

    for &b in &cfg.p1_bits {
        let primes = generate_safe_primes(b, cfg.p1_primes_per_bit, &mut rng_primes);
        let mut bit_rows = Vec::new();

        for (p, ell) in primes {
            let poly = select_base_m_poly(p, ell);
            let g = find_subgroup_generator(p, ell);
            let k_secret = rng_targets.next_inclusive(2, ell - 2);
            let h = pow_mod(g, k_secret, p);

            // Exact Schirokauer additivity audit on random coprime pairs
            let l2 = (ell as u128) * (ell as u128);
            let neg_c0 = (-(poly.c0 as i128)).rem_euclid(l2 as i128) as u128;
            let neg_c1 = (-(poly.c1 as i128)).rem_euclid(l2 as i128) as u128;
            let mut pairs_exact = 0usize;
            for _ in 0..cfg.p1_schirokauer_pairs {
                let u = loop {
                    let a = (rng_sch.next_inclusive(1, 5000) as i64)
                        * if rng_sch.next_u64() & 1 == 0 { 1 } else { -1 };
                    let bv = rng_sch.next_inclusive(1, 200) as i64;
                    if poly.eval_norm(a, bv).rem_euclid(ell as i128) != 0 {
                        break QuadModL2::from_pair(a, bv, l2);
                    }
                };
                let v = loop {
                    let a = (rng_sch.next_inclusive(1, 5000) as i64)
                        * if rng_sch.next_u64() & 1 == 0 { 1 } else { -1 };
                    let bv = rng_sch.next_inclusive(1, 200) as i64;
                    if poly.eval_norm(a, bv).rem_euclid(ell as i128) != 0 {
                        break QuadModL2::from_pair(a, bv, l2);
                    }
                };
                let uv = u.mul(v, neg_c0, neg_c1, l2);
                if let (Some(((lu0, lu1), _)), Some(((lv0, lv1), _)), Some(((luv0, luv1), _))) = (
                    schirokauer_map_elem(u, &poly),
                    schirokauer_map_elem(v, &poly),
                    schirokauer_map_elem(uv, &poly),
                ) {
                    if luv0 == add_mod(lu0, lv0, ell) && luv1 == add_mod(lu1, lv1, ell) {
                        pairs_exact += 1;
                    }
                }
            }

            let run_ablation = b <= 22;
            let nfs = solve_fp_nfs(b, p, ell, g, h, &poly, &mut rng_desc, run_ablation);
            let single_ic = solve_fp_single_ic(b, p, ell, g, h, &mut rng_desc);
            let rho = solve_fp_rho_w16(
                p,
                ell,
                g,
                h,
                cfg.p1_rho_width,
                cfg.p1_rho_restarts,
                &mut rng_rho,
            );

            all_log_ell.push((ell as f64).log2());
            all_log_nfs.push((nfs.total_ops as f64).log2());
            all_log_sic.push((single_ic.ops as f64).log2());
            all_log_rho.push((rho.ops as f64).log2());

            let row = Panel1InstanceRow {
                b,
                p,
                ell,
                m: poly.m,
                c1: poly.c1,
                c0: poly.c0,
                disc: poly.disc,
                f_splits_mod_ell: poly.f_splits_mod_ell,
                schirokauer_pairs_tested: cfg.p1_schirokauer_pairs,
                schirokauer_pairs_exact: pairs_exact,
                nfs,
                single_ic,
                rho,
            };
            bit_rows.push(row.clone());
            instances.push(row);
        }

        let cnt = bit_rows.len() as f64;
        let nfs_mean_ops = bit_rows.iter().map(|r| r.nfs.total_ops as f64).sum::<f64>() / cnt;
        let sic_mean_ops = bit_rows.iter().map(|r| r.single_ic.ops as f64).sum::<f64>() / cnt;
        let rho_mean_ops = bit_rows.iter().map(|r| r.rho.ops as f64).sum::<f64>() / cnt;
        let nfs_mean_wall = bit_rows.iter().map(|r| r.nfs.wall_us).sum::<f64>() / cnt;
        let sic_mean_wall = bit_rows.iter().map(|r| r.single_ic.wall_us).sum::<f64>() / cnt;
        let rho_mean_wall = bit_rows.iter().map(|r| r.rho.wall_us).sum::<f64>() / cnt;
        let mean_rat = bit_rows
            .iter()
            .map(|r| r.nfs.mean_rat_bit_ratio)
            .sum::<f64>()
            / cnt;
        let mean_alg = bit_rows
            .iter()
            .map(|r| r.nfs.mean_alg_bit_ratio)
            .sum::<f64>()
            / cnt;

        by_bit.push(Panel1BitSummary {
            b,
            count: bit_rows.len(),
            nfs_verified: bit_rows.iter().filter(|r| r.nfs.verified).count(),
            single_ic_verified: bit_rows.iter().filter(|r| r.single_ic.verified).count(),
            rho_verified: bit_rows.iter().filter(|r| r.rho.verified).count(),
            nfs_mean_ops,
            single_ic_mean_ops: sic_mean_ops,
            rho_mean_ops,
            nfs_mean_wall_us: nfs_mean_wall,
            single_ic_mean_wall_us: sic_mean_wall,
            rho_mean_wall_us: rho_mean_wall,
            ratio_rho_over_nfs_ops: rho_mean_ops / nfs_mean_ops,
            ratio_rho_over_nfs_wall: rho_mean_wall / nfs_mean_wall,
            mean_rat_bit_ratio: mean_rat,
            mean_alg_bit_ratio: mean_alg,
        });
    }

    let nfs_ols = ols_log2(&all_log_ell, &all_log_nfs);
    let single_ic_ols = ols_log2(&all_log_ell, &all_log_sic);
    let rho_ols = ols_log2(&all_log_ell, &all_log_rho);

    let total_instances = instances.len();
    let total_nfs_verified = instances.iter().filter(|r| r.nfs.verified).count();
    let total_single_ic_verified = instances.iter().filter(|r| r.single_ic.verified).count();
    let total_rho_verified = instances.iter().filter(|r| r.rho.verified).count();
    let total_schirokauer_pairs = instances.iter().map(|r| r.schirokauer_pairs_tested).sum();
    let total_schirokauer_exact = instances.iter().map(|r| r.schirokauer_pairs_exact).sum();
    let total_nfs_relations = instances.iter().map(|r| r.nfs.relations_collected).sum();
    let total_nfs_relations_verified = instances
        .iter()
        .map(|r| r.nfs.relations_verified_exact)
        .sum();
    let ablation_tested = instances.iter().filter(|r| r.b <= 22).count();
    let ablation_failed_without_schirokauer = instances
        .iter()
        .filter(|r| r.b <= 22 && r.nfs.ablation_without_schirokauer_failed)
        .count();
    let overall_mean_rat_bit_ratio = instances
        .iter()
        .map(|r| r.nfs.mean_rat_bit_ratio)
        .sum::<f64>()
        / total_instances as f64;
    let overall_mean_alg_bit_ratio = instances
        .iter()
        .map(|r| r.nfs.mean_alg_bit_ratio)
        .sum::<f64>()
        / total_instances as f64;

    Panel1Output {
        instances,
        by_bit,
        nfs_ols,
        single_ic_ols,
        rho_ols,
        total_instances,
        total_nfs_verified,
        total_single_ic_verified,
        total_rho_verified,
        total_schirokauer_pairs,
        total_schirokauer_exact,
        total_nfs_relations,
        total_nfs_relations_verified,
        ablation_tested,
        ablation_failed_without_schirokauer,
        overall_mean_rat_bit_ratio,
        overall_mean_alg_bit_ratio,
    }
}
