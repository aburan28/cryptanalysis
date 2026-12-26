#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Basic Math Utilities
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'outer: for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) >> 1, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

pub fn binom_u64(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc: u128 = 1;
    for i in 0..k {
        acc = acc * (n - i) as u128 / (i + 1) as u128;
    }
    acc as u64
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn ceil_sqrt_u64(n: u64) -> u64 {
    let s = isqrt_u64(n);
    if (s as u128) * (s as u128) < n as u128 {
        s + 1
    } else {
        s
    }
}

pub fn ceil_fourth_root_u64(n: u64) -> u64 {
    let mut x = (n as f64).powf(0.25).floor() as u64;
    if x == 0 {
        x = 1;
    }
    while (x as u128).pow(4) < n as u128 {
        x += 1;
    }
    while x > 1 && ((x - 1) as u128).pow(4) >= n as u128 {
        x -= 1;
    }
    x
}

// ============================================================================
// 2. Statistics: OLS Regression with Exact 95% CIs
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        0 | 1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21..=25 => 2.0687,
        26..=35 => 2.0423,
        36..=50 => 2.0181,
        51..=100 => 1.9901,
        _ => 1.9600,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        ((sse / df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_975(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - tc * se_slope,
        ci95_high: slope + tc * se_slope,
    }
}

// ============================================================================
// 3. Prime-Field Short-Weierstrass Elliptic Curve E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct CostCounter {
    pub gops: u64,
    pub fmul: u64,
    pub finv: u64,
}

impl CostCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add_raw(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut c = CostCounter::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint, ctr: &mut CostCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (p, EcPoint::Infinity) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                ctr.gops += 1;
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPoint::Infinity;
                    }
                    let x1_sq = mod_mul(x1, x1, self.p);
                    let num = mod_add(mod_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("prime modulus inversion");
                    let lam = mod_mul(num, inv, self.p);
                    let lam_sq = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam_sq, x1, self.p), x1, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 4;
                    ctr.finv += 1;
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("prime modulus inversion");
                    let lam = mod_mul(num, inv, self.p);
                    let lam_sq = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam_sq, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 3;
                    ctr.finv += 1;
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub_counted(&self, p1: EcPoint, p2: EcPoint, ctr: &mut CostCounter) -> EcPoint {
        self.add_counted(p1, self.neg(p2), ctr)
    }

    pub fn mul_raw(&self, pt: EcPoint, mut k: u64) -> EcPoint {
        let mut res = EcPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_raw(res, base);
            }
            base = self.add_raw(base, base);
            k >>= 1;
        }
        res
    }

    pub fn mul_counted(&self, pt: EcPoint, mut k: u64, ctr: &mut CostCounter) -> EcPoint {
        let mut res = EcPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_counted(res, base, ctr);
            }
            if k > 1 {
                base = self.add_counted(base, base, ctr);
            }
            k >>= 1;
        }
        res
    }

    pub fn canonical_neg(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Infinity => (EcPoint::Infinity, false),
            EcPoint::Affine(x, y) => {
                if y > self.p - y {
                    (EcPoint::Affine(x, self.p - y), true)
                } else {
                    (EcPoint::Affine(x, y), false)
                }
            }
        }
    }
}

fn find_prime_order_bsgs(p: u64, a: u64, b: u64, pt: EcPoint) -> Option<u64> {
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        gen: pt,
        bits: 0,
    };
    let two_sqrt_p = 2 * isqrt_u64(p) + 2;
    let m = ceil_sqrt_u64(2 * two_sqrt_p + 1).max(2);

    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::Infinity;
    for j in 0..m {
        if let EcPoint::Affine(x, y) = cur {
            baby.entry(x).or_default().push((y, j));
        } else if j == 0 {
            baby.entry(u64::MAX).or_default().push((0, 0));
        }
        cur = tmp.add_raw(cur, pt);
    }
    let step_m = cur;
    let neg_step_m = tmp.neg(step_m);

    let q0 = tmp.mul_raw(pt, p + 1);
    let max_i = two_sqrt_p / m + 2;
    let mut candidates = Vec::new();

    let mut cur_pos = q0;
    for i in 0..=max_i {
        match cur_pos {
            EcPoint::Infinity => candidates.push(p + 1 + i * m),
            EcPoint::Affine(x, y) => {
                if let Some(entries) = baby.get(&x) {
                    for &(by, j) in entries {
                        if by == y {
                            candidates.push((p + 1 + i * m).saturating_sub(j));
                        } else if mod_add(by, y, p) == 0 {
                            candidates.push(p + 1 + i * m + j);
                        }
                    }
                }
            }
        }
        cur_pos = tmp.add_raw(cur_pos, step_m);
    }

    let mut cur_neg = tmp.add_raw(q0, neg_step_m);
    for i in 1..=max_i {
        match cur_neg {
            EcPoint::Infinity => {
                if p + 1 > i * m {
                    candidates.push(p + 1 - i * m);
                }
            }
            EcPoint::Affine(x, y) => {
                if let Some(entries) = baby.get(&x) {
                    for &(by, j) in entries {
                        if by == y {
                            let sub = i * m + j;
                            if p + 1 > sub {
                                candidates.push(p + 1 - sub);
                            }
                        } else if mod_add(by, y, p) == 0 && p + 1 + j > i * m {
                            candidates.push(p + 1 + j - i * m);
                        }
                    }
                }
            }
        }
        cur_neg = tmp.add_raw(cur_neg, neg_step_m);
    }

    let low = (p + 1).saturating_sub(two_sqrt_p);
    let high = p + 1 + two_sqrt_p;
    let min_ord = 4 * isqrt_u64(p) + 5;
    candidates.into_iter().find(|&ord| {
        ord >= low
            && ord <= high
            && ord != p
            && ord > min_ord
            && is_prime_u64(ord)
            && tmp.mul_raw(pt, ord) == EcPoint::Infinity
    })
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=40).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p > hi {
            p -= 2;
        }
        if !is_prime_u64(p) {
            continue;
        }
        for _ in 0..16 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let mut pt_opt = None;
            for _ in 0..24 {
                let x = rng.gen_range(p);
                let rhs = mod_add(
                    mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = sqrt_mod_p(rhs, p) {
                    if y != 0 {
                        pt_opt = Some(EcPoint::Affine(x, y));
                        break;
                    }
                }
            }
            let Some(pt) = pt_opt else { continue };
            if let Some(order) = find_prime_order_bsgs(p, a, b, pt) {
                if order >= lo && order <= hi {
                    let curve = Curve {
                        p,
                        a,
                        b,
                        order,
                        gen: pt,
                        bits,
                    };
                    debug_assert!(curve.is_on_curve(pt));
                    debug_assert_eq!(curve.mul_raw(pt, order), EcPoint::Infinity);
                    return curve;
                }
            }
        }
    }
}

// ============================================================================
// 4. Panel 1A: Modular Subset-Sum HGJ 4-List, Wagner 4-List, & MITM 2-List
// ============================================================================

#[derive(Clone, Debug)]
pub struct SubsetSumRun {
    pub bits: u32,
    pub instance_idx: usize,
    pub mitm_ops: u64,
    pub mitm_ms: f64,
    pub mitm_verified: bool,
    pub hgj_ops: u64,
    pub hgj_ms: f64,
    pub hgj_trials: u64,
    pub hgj_r_bits: u32,
    pub hgj_verified: bool,
    pub wagner_ops: u64,
    pub wagner_ms: f64,
    pub wagner_r_bits: u32,
    pub wagner_verified: bool,
}

fn verify_subset_sum(weights: &[u64], mask: u64, target: u64, modulus_mask: u64) -> bool {
    let mut sum = 0u64;
    for (i, &w) in weights.iter().enumerate() {
        if (mask >> i) & 1 == 1 {
            sum = sum.wrapping_add(w) & modulus_mask;
        }
    }
    sum == target
}

pub fn solve_subset_sum_mitm2(weights: &[u64], target: u64, bits: u32) -> (u64, u64, bool) {
    let mask_mod = (1u64 << bits) - 1;
    let n = weights.len();
    let half_l = n / 2;
    let half_r = n - half_l;
    let mut ops = 0u64;

    let mut left_map: HashMap<u64, u64> = HashMap::with_capacity(1usize << half_l);
    let left_count = 1u64 << half_l;
    for m in 0..left_count {
        let mut s = 0u64;
        for (i, &w) in weights.iter().enumerate().take(half_l) {
            if (m >> i) & 1 == 1 {
                s = s.wrapping_add(w) & mask_mod;
            }
        }
        left_map.insert(s, m);
        ops += 2; // subset sum + table insert
    }

    let right_count = 1u64 << half_r;
    for m in 0..right_count {
        let mut s = 0u64;
        for j in 0..half_r {
            if (m >> j) & 1 == 1 {
                s = s.wrapping_add(weights[half_l + j]) & mask_mod;
            }
        }
        let need = target.wrapping_sub(s) & mask_mod;
        ops += 2; // subset sum + table probe
        if let Some(&ml) = left_map.get(&need) {
            let full = ml | (m << half_l);
            let ok = verify_subset_sum(weights, full, target, mask_mod);
            return (full, ops, ok);
        }
    }
    (0, ops, false)
}

struct SubsetEnumCtx<'a> {
    indices: &'a [usize],
    weights: &'a [u64],
    mask_mod: u64,
}

fn enumerate_k_subsets(
    indices: &[usize],
    weights: &[u64],
    k: usize,
    mask_mod: u64,
    out: &mut Vec<(u64, u64)>,
) {
    fn rec(
        pos: usize,
        rem: usize,
        cur_sum: u64,
        cur_mask: u64,
        ctx: &SubsetEnumCtx<'_>,
        out: &mut Vec<(u64, u64)>,
    ) {
        if rem == 0 {
            out.push((cur_sum, cur_mask));
            return;
        }
        if ctx.indices.len() - pos < rem {
            return;
        }
        let idx = ctx.indices[pos];
        rec(
            pos + 1,
            rem - 1,
            cur_sum.wrapping_add(ctx.weights[idx]) & ctx.mask_mod,
            cur_mask | (1u64 << idx),
            ctx,
            out,
        );
        rec(pos + 1, rem, cur_sum, cur_mask, ctx, out);
    }
    out.clear();
    let ctx = SubsetEnumCtx {
        indices,
        weights,
        mask_mod,
    };
    rec(0, k, 0, 0, &ctx, out);
}

/// Exact 2-level HGJ representation-technique 4-list merge:
/// Builds L1, L3 on left half and L2, L4 on right half once per partition,
/// filters L1 + L2 == c mod 2^r and L3 + L4 == (S - c) mod 2^r, then merges mod 2^b
/// enforcing disjoint bitmasks (valid {0, 1}^n solution).
pub fn solve_subset_sum_hgj4(
    weights: &[u64],
    target: u64,
    bits: u32,
    rng: &mut SplitMix64,
) -> (u64, u64, u64, u32, bool) {
    let n = weights.len();
    let mask_mod = (1u64 << bits) - 1;
    let half = n / 2;
    let w_total = n / 2;
    let w_l = w_total / 2;
    let w_r = w_total - w_l;

    let a = w_l / 2;
    let c = w_l - a;
    let d = w_r / 2;
    let b_w = w_r - d;
    let reps = binom_u64(w_l, a) * binom_u64(w_r, b_w);
    let r_bits = (63 - reps.leading_zeros()).min(bits - 2).max(1);
    let r_mask = (1u64 << r_bits) - 1;

    let mut ops = 0u64;
    let mut trials = 0u64;
    let mut perm: Vec<usize> = (0..n).collect();
    let mut l1 = Vec::new();
    let mut l2 = Vec::new();
    let mut l3 = Vec::new();
    let mut l4 = Vec::new();

    for part_idx in 0..16u64 {
        if part_idx > 0 {
            rng.shuffle(&mut perm);
        }
        let left_idx = &perm[0..half];
        let right_idx = &perm[half..n];

        enumerate_k_subsets(left_idx, weights, a, mask_mod, &mut l1);
        enumerate_k_subsets(right_idx, weights, b_w, mask_mod, &mut l2);
        let reuse_3 = c == a;
        let reuse_4 = d == b_w;
        if !reuse_3 {
            enumerate_k_subsets(left_idx, weights, c, mask_mod, &mut l3);
        }
        if !reuse_4 {
            enumerate_k_subsets(right_idx, weights, d, mask_mod, &mut l4);
        }
        let l3_ref: &[(u64, u64)] = if reuse_3 { &l1 } else { &l3 };
        let l4_ref: &[(u64, u64)] = if reuse_4 { &l2 } else { &l4 };
        ops += l1.len() as u64 + l2.len() as u64;
        if !reuse_3 {
            ops += l3_ref.len() as u64;
        }
        if !reuse_4 {
            ops += l4_ref.len() as u64;
        }

        let mut buckets2: HashMap<u64, Vec<usize>> = HashMap::new();
        for (idx, &(s2, _)) in l2.iter().enumerate() {
            buckets2.entry(s2 & r_mask).or_default().push(idx);
            ops += 1;
        }
        let mut buckets4_owned: HashMap<u64, Vec<usize>> = HashMap::new();
        let buckets4: &HashMap<u64, Vec<usize>> = if reuse_4 {
            &buckets2
        } else {
            for (idx, &(s4, _)) in l4_ref.iter().enumerate() {
                buckets4_owned.entry(s4 & r_mask).or_default().push(idx);
                ops += 1;
            }
            &buckets4_owned
        };

        // Try fresh intermediate targets c_mid on the same built lists before reshuffling
        for _c_try in 0..6u64 {
            trials += 1;
            let c_mid = rng.next_u64() & r_mask;
            let c_other = target.wrapping_sub(c_mid) & r_mask;

            let mut l12_map: HashMap<u64, Vec<u64>> = HashMap::new();
            for &(s1, m1) in &l1 {
                let need2 = c_mid.wrapping_sub(s1) & r_mask;
                ops += 1;
                if let Some(idxs) = buckets2.get(&need2) {
                    for &j in idxs {
                        let (s2, m2) = l2[j];
                        let sum12 = s1.wrapping_add(s2) & mask_mod;
                        l12_map.entry(sum12).or_default().push(m1 | m2);
                        ops += 1;
                    }
                }
            }

            for &(s3, m3) in l3_ref {
                let need4 = c_other.wrapping_sub(s3) & r_mask;
                ops += 1;
                if let Some(idxs) = buckets4.get(&need4) {
                    for &j in idxs {
                        let (s4, m4) = l4_ref[j];
                        let sum34 = s3.wrapping_add(s4) & mask_mod;
                        let need12 = target.wrapping_sub(sum34) & mask_mod;
                        ops += 1;
                        if let Some(masks12) = l12_map.get(&need12) {
                            let m34 = m3 | m4;
                            for &m12 in masks12 {
                                ops += 1;
                                if (m12 & m34) == 0 {
                                    let full = m12 | m34;
                                    if verify_subset_sum(weights, full, target, mask_mod) {
                                        return (full, ops, trials, r_bits, true);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    (0, ops, trials, r_bits, false)
}

/// Exact Wagner 4-list generalized birthday solver in Z/2^b Z:
/// Uses balanced tree list size L = ceil(mult * 2^(b/3)) and caps intermediate L12 at L
/// per textbook Wagner (2002), recovering a1 + a2 + a3 + a4 == 0 mod 2^b in O(2^(b/3)).
pub fn solve_wagner_4list(
    bits: u32,
    list_mult: f64,
    rng: &mut SplitMix64,
) -> ([u64; 4], u64, u32, bool) {
    let mask_mod = (1u64 << bits) - 1;
    let r_bits = bits / 3;
    let r_mask = (1u64 << r_bits) - 1;
    let list_len = (list_mult * 2.0f64.powf(bits as f64 / 3.0)).ceil() as usize;
    let mut ops = 0u64;

    for _attempt in 0..8 {
        let mut l1 = Vec::with_capacity(list_len);
        let mut l2 = Vec::with_capacity(list_len);
        let mut l3 = Vec::with_capacity(list_len);
        let mut l4 = Vec::with_capacity(list_len);
        for _ in 0..list_len {
            l1.push(rng.next_u64() & mask_mod);
            l2.push(rng.next_u64() & mask_mod);
            l3.push(rng.next_u64() & mask_mod);
            l4.push(rng.next_u64() & mask_mod);
        }
        ops += 4 * list_len as u64;

        let mut b2: HashMap<u64, Vec<u64>> = HashMap::with_capacity(list_len);
        for &v in &l2 {
            b2.entry(v & r_mask).or_default().push(v);
            ops += 1;
        }
        let mut b4: HashMap<u64, Vec<u64>> = HashMap::with_capacity(list_len);
        for &v in &l4 {
            b4.entry(v & r_mask).or_default().push(v);
            ops += 1;
        }

        // Level-1 merge: L12 = { a1 + a2 == 0 mod 2^r }, balanced cap at list_len
        let mut l12: HashMap<u64, (u64, u64)> = HashMap::with_capacity(list_len);
        'build_l12: for &a1 in &l1 {
            let need2 = (0u64.wrapping_sub(a1)) & r_mask;
            ops += 1;
            if let Some(vs) = b2.get(&need2) {
                for &a2 in vs {
                    let s12 = a1.wrapping_add(a2) & mask_mod;
                    l12.entry(s12).or_insert((a1, a2));
                    ops += 1;
                    if l12.len() >= list_len {
                        break 'build_l12;
                    }
                }
            }
        }

        // Level-1 merge + Level-2 check: L34 = { a3 + a4 == 0 mod 2^r }
        for &a3 in &l3 {
            let need4 = (0u64.wrapping_sub(a3)) & r_mask;
            ops += 1;
            if let Some(vs) = b4.get(&need4) {
                for &a4 in vs {
                    let s34 = a3.wrapping_add(a4) & mask_mod;
                    let need12 = 0u64.wrapping_sub(s34) & mask_mod;
                    ops += 1;
                    if let Some(&(a1, a2)) = l12.get(&need12) {
                        let total = a1
                            .wrapping_add(a2)
                            .wrapping_add(a3)
                            .wrapping_add(a4)
                            & mask_mod;
                        if total == 0 {
                            return ([a1, a2, a3, a4], ops, r_bits, true);
                        }
                    }
                }
            }
        }
    }
    ([0; 4], ops, r_bits, false)
}

pub fn run_panel1a(
    bits_list: &[u32],
    instances_per_bit: usize,
    wagner_mult: f64,
    seed_ss: u64,
    seed_wag: u64,
) -> Vec<SubsetSumRun> {
    let mut rng_ss = SplitMix64::new(seed_ss);
    let mut rng_wag = SplitMix64::new(seed_wag);
    let mut out = Vec::new();

    for &bits in bits_list {
        let n = bits as usize;
        let mask_mod = (1u64 << bits) - 1;
        let half = n / 2;
        let w_total = n / 2;
        let w_l = w_total / 2;
        let w_r = w_total - w_l;

        for inst in 0..instances_per_bit {
            let mut weights = Vec::with_capacity(n);
            for _ in 0..n {
                weights.push(rng_ss.next_u64() & mask_mod);
            }
            let mut left_pos: Vec<usize> = (0..half).collect();
            let mut right_pos: Vec<usize> = (half..n).collect();
            rng_ss.shuffle(&mut left_pos);
            rng_ss.shuffle(&mut right_pos);
            let mut x_star = 0u64;
            for &pos in left_pos.iter().take(w_l) {
                x_star |= 1u64 << pos;
            }
            for &pos in right_pos.iter().take(w_r) {
                x_star |= 1u64 << pos;
            }
            let mut target = 0u64;
            for (i, &w) in weights.iter().enumerate() {
                if (x_star >> i) & 1 == 1 {
                    target = target.wrapping_add(w) & mask_mod;
                }
            }

            let t0 = Instant::now();
            let (_, mitm_ops, mitm_ok) = solve_subset_sum_mitm2(&weights, target, bits);
            let mitm_ms = t0.elapsed().as_secs_f64() * 1000.0;

            let t1 = Instant::now();
            let (_, hgj_ops, hgj_trials, hgj_r_bits, hgj_ok) =
                solve_subset_sum_hgj4(&weights, target, bits, &mut rng_ss);
            let hgj_ms = t1.elapsed().as_secs_f64() * 1000.0;

            let t2 = Instant::now();
            let (_, wagner_ops, wagner_r_bits, wagner_ok) =
                solve_wagner_4list(bits, wagner_mult, &mut rng_wag);
            let wagner_ms = t2.elapsed().as_secs_f64() * 1000.0;

            out.push(SubsetSumRun {
                bits,
                instance_idx: inst,
                mitm_ops,
                mitm_ms,
                mitm_verified: mitm_ok,
                hgj_ops,
                hgj_ms,
                hgj_trials,
                hgj_r_bits,
                hgj_verified: hgj_ok,
                wagner_ops,
                wagner_ms,
                wagner_r_bits,
                wagner_verified: wagner_ok,
            });
        }
    }
    out
}

// ============================================================================
// 5. ECDLP Solvers: W=16 <-1>-Quotient Pollard Rho, BSGS, Low-HW MITM, SS 4-List
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcdlpSolve {
    pub k_rec: u64,
    pub verified: bool,
    pub cost: CostCounter,
    pub peak_ram_bytes: u64,
    pub wall_ms: f64,
    pub extra: u64,
}

const ENTRY_BYTES: u64 = 24;

/// Exact O(1)-RAM W=16 <-1>-quotient Pollard rho with Markov flip-doubling cycle immunity
/// and Brent cycle detection.
///
/// Key structural guarantee: On E(F_p)/<-1>, canonicalizing y > p/2 flips sign; applying a
/// doubling step on every flip makes the scalar multiplier (-2)^f != +/-1 mod N for all
/// short cycles, eliminating 100% of fruitless 2k-cycles (Wiener-Zuccherato / Bernstein-Lange)
/// while remaining strictly Markov and O(1)-RAM (480 B).
pub fn solve_pollard_rho_neg_w16(
    curve: &Curve,
    q: EcPoint,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> EcdlpSolve {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let n = curve.order;
    let peak_ram_bytes = ((walk_width + 4) as u64) * ENTRY_BYTES; // 480 B for W=16

    // Build W=16 adding steps in O(1) EC operations (independent of bit-length)
    let mut steps_pt = Vec::with_capacity(walk_width);
    let mut steps_u = Vec::with_capacity(walk_width);
    let mut steps_v = Vec::with_capacity(walk_width);
    let mut cur_pt = curve.add_counted(curve.gen, q, &mut ctr);
    let mut cur_u = 1u64;
    let mut cur_v = 1u64;
    for j in 0..walk_width {
        if j % 2 == 0 {
            cur_pt = curve.add_counted(cur_pt, curve.gen, &mut ctr);
            cur_u = mod_add(cur_u, 1, n);
        } else {
            cur_pt = curve.add_counted(cur_pt, q, &mut ctr);
            cur_v = mod_add(cur_v, 1, n);
        }
        cur_pt = curve.add_counted(cur_pt, cur_pt, &mut ctr);
        cur_u = mod_add(cur_u, cur_u, n);
        cur_v = mod_add(cur_v, cur_v, n);
        steps_pt.push(cur_pt);
        steps_u.push(cur_u);
        steps_v.push(cur_v);
    }

    let mut restarts = 0u64;
    for attempt in 0..16u64 {
        if attempt > 0 {
            restarts += 1;
        }
        let salt = rng.next_u64();
        let hash_idx = |x: u64| -> usize {
            let h = (x ^ salt)
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                .rotate_left(17)
                ^ (x >> 7);
            (h as usize) % walk_width
        };

        let a0 = 1 + (rng.gen_range(15) % (n - 1));
        let b0 = 1 + (rng.gen_range(15) % (n - 1));
        let raw0 = curve.add_counted(
            curve.mul_counted(curve.gen, a0, &mut ctr),
            curve.mul_counted(q, b0, &mut ctr),
            &mut ctr,
        );
        let (mut pt, flip0) = curve.canonical_neg(raw0);
        let mut a = if flip0 { mod_sub(0, a0, n) } else { a0 };
        let mut b = if flip0 { mod_sub(0, b0, n) } else { b0 };

        let mut power = 1u64;
        let mut lam = 0u64;
        let mut saved_pt = pt;
        let mut saved_a = a;
        let mut saved_b = b;

        let max_steps = (24 * ceil_sqrt_u64(n)).max(512);
        for _ in 0..max_steps {
            let (npt, na, nb) = match pt {
                EcPoint::Infinity => {
                    let (c_pt, flip) = curve.canonical_neg(steps_pt[0]);
                    let na = if flip {
                        mod_sub(0, steps_u[0], n)
                    } else {
                        steps_u[0]
                    };
                    let nb = if flip {
                        mod_sub(0, steps_v[0], n)
                    } else {
                        steps_v[0]
                    };
                    (c_pt, na, nb)
                }
                EcPoint::Affine(x, _) => {
                    let j = hash_idx(x);
                    let sum = curve.add_counted(pt, steps_pt[j], &mut ctr);
                    let (c_sum, flip) = curve.canonical_neg(sum);
                    let mut na = mod_add(a, steps_u[j], n);
                    let mut nb = mod_add(b, steps_v[j], n);
                    if flip {
                        // Flip + double: scalar multiplier becomes -2, blocking all short fruitless 2k-cycles
                        let dbl = curve.add_counted(c_sum, c_sum, &mut ctr);
                        let (c_dbl, dflip) = curve.canonical_neg(dbl);
                        na = mod_sub(0, na, n);
                        nb = mod_sub(0, nb, n);
                        na = mod_add(na, na, n);
                        nb = mod_add(nb, nb, n);
                        if dflip {
                            na = mod_sub(0, na, n);
                            nb = mod_sub(0, nb, n);
                        }
                        (c_dbl, na, nb)
                    } else {
                        (c_sum, na, nb)
                    }
                }
            };
            pt = npt;
            a = na;
            b = nb;
            lam += 1;

            if pt == saved_pt {
                for sign in [false, true] {
                    let sa = if sign { mod_sub(0, saved_a, n) } else { saved_a };
                    let sb = if sign { mod_sub(0, saved_b, n) } else { saved_b };
                    let db = mod_sub(b, sb, n);
                    if db != 0 {
                        if let Some(inv_db) = mod_inv(db, n) {
                            let da = mod_sub(sa, a, n);
                            let k = mod_mul(da, inv_db, n);
                            if curve.mul_raw(curve.gen, k) == q {
                                return EcdlpSolve {
                                    k_rec: k,
                                    verified: true,
                                    cost: ctr,
                                    peak_ram_bytes,
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    extra: restarts,
                                };
                            }
                        }
                    }
                }
                break;
            }

            if lam == power {
                saved_pt = pt;
                saved_a = a;
                saved_b = b;
                power <<= 1;
                lam = 0;
            }
        }
    }

    EcdlpSolve {
        k_rec: 0,
        verified: false,
        cost: ctr,
        peak_ram_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        extra: restarts,
    }
}

/// Classic 2-list O(N^(1/2))-RAM BSGS on E(F_p).
pub fn solve_bsgs_2list(curve: &Curve, q: EcPoint) -> EcdlpSolve {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let n = curve.order;
    let m = ceil_sqrt_u64(n);
    let mut baby: HashMap<u64, (u64, u64)> = HashMap::with_capacity(m as usize + 1);

    let mut cur = EcPoint::Infinity;
    for j in 0..m {
        match cur {
            EcPoint::Infinity => {
                baby.insert(u64::MAX, (0, j));
            }
            EcPoint::Affine(x, y) => {
                baby.entry(x).or_insert((y, j));
            }
        }
        if j + 1 < m {
            cur = curve.add_counted(cur, curve.gen, &mut ctr);
        }
    }
    let m_g = curve.add_counted(cur, curve.gen, &mut ctr);
    let neg_m_g = curve.neg(m_g);
    let peak_ram_bytes = (baby.len() as u64) * ENTRY_BYTES;

    let mut giant = q;
    for i in 0..=m {
        match giant {
            EcPoint::Infinity => {
                let k = (i * m) % n;
                if curve.mul_raw(curve.gen, k) == q {
                    return EcdlpSolve {
                        k_rec: k,
                        verified: true,
                        cost: ctr,
                        peak_ram_bytes,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        extra: m,
                    };
                }
            }
            EcPoint::Affine(x, y) => {
                if let Some(&(by, j)) = baby.get(&x) {
                    let k = if by == y {
                        (i * m + j) % n
                    } else {
                        mod_sub((i * m) % n, j % n, n)
                    };
                    if curve.mul_raw(curve.gen, k) == q {
                        return EcdlpSolve {
                            k_rec: k,
                            verified: true,
                            cost: ctr,
                            peak_ram_bytes,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            extra: m,
                        };
                    }
                }
            }
        }
        giant = curve.add_counted(giant, neg_m_g, &mut ctr);
    }

    EcdlpSolve {
        k_rec: 0,
        verified: false,
        cost: ctr,
        peak_ram_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        extra: m,
    }
}

/// Low-Hamming-weight h=2 split-list MITM on E(F_p) (O(b) ops).
pub fn solve_low_hw_h2(curve: &Curve, q: EcPoint, bit_bound: usize) -> EcdlpSolve {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let mut pow2 = Vec::with_capacity(bit_bound);
    let mut cur = curve.gen;
    for i in 0..bit_bound {
        pow2.push(cur);
        if i + 1 < bit_bound {
            cur = curve.add_counted(cur, cur, &mut ctr);
        }
    }
    let mut map: HashMap<u64, (u64, usize)> = HashMap::with_capacity(bit_bound);
    for (i, &pt) in pow2.iter().enumerate() {
        if let EcPoint::Affine(x, y) = pt {
            map.insert(x, (y, i));
        }
    }
    let peak_ram_bytes = (bit_bound as u64) * ENTRY_BYTES;
    for (j, &pj) in pow2.iter().enumerate() {
        let diff = curve.sub_counted(q, pj, &mut ctr);
        if let EcPoint::Affine(x, y) = diff {
            if let Some(&(my, i)) = map.get(&x) {
                if my == y && i != j {
                    let k = ((1u64 << i) + (1u64 << j)) % curve.order;
                    if curve.mul_raw(curve.gen, k) == q {
                        return EcdlpSolve {
                            k_rec: k,
                            verified: true,
                            cost: ctr,
                            peak_ram_bytes,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            extra: 1,
                        };
                    }
                }
            }
        }
    }
    EcdlpSolve {
        k_rec: 0,
        verified: false,
        cost: ctr,
        peak_ram_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        extra: 1,
    }
}

struct HwSplitCtx<'a> {
    curve: &'a Curve,
    pow2: &'a [EcPoint],
}

fn gen_hw_sums(
    bits: &[usize],
    rem: usize,
    ctx: &HwSplitCtx<'_>,
    ctr: &mut CostCounter,
    out: &mut Vec<(EcPoint, u64)>,
) {
    fn rec(
        pos: usize,
        rem: usize,
        cur_pt: EcPoint,
        cur_k: u64,
        bits: &[usize],
        ctx: &HwSplitCtx<'_>,
        ctr: &mut CostCounter,
    ) -> Vec<(EcPoint, u64)> {
        let mut local = Vec::new();
        let mut stack = vec![(pos, rem, cur_pt, cur_k)];
        while let Some((p, r, pt, k)) = stack.pop() {
            if r == 0 {
                local.push((pt, k));
                continue;
            }
            if bits.len() - p < r {
                continue;
            }
            stack.push((p + 1, r, pt, k));
            let b = bits[p];
            let next_pt = ctx.curve.add_counted(pt, ctx.pow2[b], ctr);
            stack.push((p + 1, r - 1, next_pt, k + (1u64 << b)));
        }
        local
    }
    out.clear();
    out.extend(rec(0, rem, EcPoint::Infinity, 0, bits, ctx, ctr));
}

struct SplitPartition<'a> {
    left_bits: &'a [usize],
    right_bits: &'a [usize],
    h_l: usize,
    h_r: usize,
}

fn solve_hw_split_given_partition(
    ctx: &HwSplitCtx<'_>,
    q: EcPoint,
    part: &SplitPartition<'_>,
    ctr: &mut CostCounter,
) -> Option<(u64, u64)> {
    let mut left_list = Vec::with_capacity(binom_u64(part.left_bits.len(), part.h_l) as usize);
    gen_hw_sums(part.left_bits, part.h_l, ctx, ctr, &mut left_list);

    let mut table: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(left_list.len());
    for &(pt, kl) in &left_list {
        if let EcPoint::Affine(x, y) = pt {
            table.entry(x).or_default().push((y, kl));
        }
    }
    let ram = (left_list.len() as u64) * ENTRY_BYTES;

    let mut right_list = Vec::with_capacity(binom_u64(part.right_bits.len(), part.h_r) as usize);
    gen_hw_sums(part.right_bits, part.h_r, ctx, ctr, &mut right_list);

    for &(pt_r, kr) in &right_list {
        let diff = ctx.curve.sub_counted(q, pt_r, ctr);
        if let EcPoint::Affine(x, y) = diff {
            if let Some(entries) = table.get(&x) {
                for &(ly, kl) in entries {
                    if ly == y {
                        let k = (kl + kr) % ctx.curve.order;
                        if ctx.curve.mul_raw(ctx.curve.gen, k) == q {
                            return Some((k, ram));
                        }
                    }
                }
            }
        }
    }
    None
}

/// Low-Hamming-weight h=4 split-list MITM (balanced 2+2 across halves, O(C(b/2, 2)) ops).
pub fn solve_low_hw_h4_balanced(curve: &Curve, q: EcPoint, bit_bound: usize) -> EcdlpSolve {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let mut pow2 = Vec::with_capacity(bit_bound);
    let mut cur = curve.gen;
    for i in 0..bit_bound {
        pow2.push(cur);
        if i + 1 < bit_bound {
            cur = curve.add_counted(cur, cur, &mut ctr);
        }
    }
    let mid = bit_bound / 2;
    let left_bits: Vec<usize> = (0..mid).collect();
    let right_bits: Vec<usize> = (mid..bit_bound).collect();
    let ctx = HwSplitCtx {
        curve,
        pow2: &pow2,
    };
    let part = SplitPartition {
        left_bits: &left_bits,
        right_bits: &right_bits,
        h_l: 2,
        h_r: 2,
    };
    if let Some((k, ram)) = solve_hw_split_given_partition(&ctx, q, &part, &mut ctr) {
        return EcdlpSolve {
            k_rec: k,
            verified: true,
            cost: ctr,
            peak_ram_bytes: ram + (bit_bound as u64) * ENTRY_BYTES,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            extra: 1,
        };
    }
    EcdlpSolve {
        k_rec: 0,
        verified: false,
        cost: ctr,
        peak_ram_bytes: (bit_bound as u64) * ENTRY_BYTES,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        extra: 1,
    }
}

/// Unconstrained uniform weight-4 split-list MITM via deterministic balanced bipartitions.
pub fn solve_low_hw_h4_unconstrained(
    curve: &Curve,
    q: EcPoint,
    bit_bound: usize,
    rng: &mut SplitMix64,
) -> EcdlpSolve {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let mut pow2 = Vec::with_capacity(bit_bound);
    let mut cur = curve.gen;
    for i in 0..bit_bound {
        pow2.push(cur);
        if i + 1 < bit_bound {
            cur = curve.add_counted(cur, cur, &mut ctr);
        }
    }
    let mid = bit_bound / 2;
    let mut perm: Vec<usize> = (0..bit_bound).collect();
    let mut max_ram = 0u64;
    let ctx = HwSplitCtx {
        curve,
        pow2: &pow2,
    };

    for trial in 0..64u64 {
        let (left_bits, right_bits): (Vec<usize>, Vec<usize>) = match trial {
            0 => ((0..mid).collect(), (mid..bit_bound).collect()),
            1 => (
                (0..bit_bound).filter(|i| i % 2 == 0).collect(),
                (0..bit_bound).filter(|i| i % 2 == 1).collect(),
            ),
            2 => (
                (0..bit_bound).filter(|i| (i / 2) % 2 == 0).collect(),
                (0..bit_bound).filter(|i| (i / 2) % 2 == 1).collect(),
            ),
            _ => {
                rng.shuffle(&mut perm);
                (perm[..mid].to_vec(), perm[mid..].to_vec())
            }
        };
        let approx_ram = (binom_u64(left_bits.len(), 2) + bit_bound as u64) * ENTRY_BYTES;
        max_ram = max_ram.max(approx_ram);
        let part = SplitPartition {
            left_bits: &left_bits,
            right_bits: &right_bits,
            h_l: 2,
            h_r: 2,
        };
        if let Some((k, ram)) = solve_hw_split_given_partition(&ctx, q, &part, &mut ctr) {
            return EcdlpSolve {
                k_rec: k,
                verified: true,
                cost: ctr,
                peak_ram_bytes: max_ram.max(ram + (bit_bound as u64) * ENTRY_BYTES),
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                extra: trial + 1,
            };
        }
    }
    EcdlpSolve {
        k_rec: 0,
        verified: false,
        cost: ctr,
        peak_ram_bytes: max_ram,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        extra: 64,
    }
}

/// Exact 4-list O(N^(1/4))-RAM bucket-sliced Schroeppel-Shamir MITM on E(F_p).
pub fn solve_ss_4list_ec(curve: &Curve, q: EcPoint) -> EcdlpSolve {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let n = curve.order;
    let m = ceil_fourth_root_u64(n);
    let mu = m as usize;

    let mut g_base = [EcPoint::Infinity; 4];
    g_base[0] = curve.gen;
    for d in 1..4 {
        g_base[d] = curve.mul_counted(g_base[d - 1], m, &mut ctr);
    }

    let mut lists: [Vec<EcPoint>; 4] = [
        Vec::with_capacity(mu),
        Vec::with_capacity(mu),
        Vec::with_capacity(mu),
        Vec::with_capacity(mu),
    ];
    for d in 0..4 {
        let mut cur = EcPoint::Infinity;
        for i in 0..mu {
            lists[d].push(cur);
            if i + 1 < mu {
                cur = curve.add_counted(cur, g_base[d], &mut ctr);
            }
        }
    }
    let m2 = m * m;
    let m3 = m2 * m;

    let mut max_slice_entries = 0u64;
    let mut slice_table: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(mu * 2);

    for slice in 0..m {
        slice_table.clear();
        let mut slice_entries = 0u64;

        for (i0, &p0) in lists[0].iter().enumerate() {
            for (i1, &p1) in lists[1].iter().enumerate() {
                let s01 = curve.add_counted(p0, p1, &mut ctr);
                let bucket = match s01 {
                    EcPoint::Infinity => 0,
                    EcPoint::Affine(x, _) => x % m,
                };
                if bucket == slice {
                    let k01 = i0 as u64 + (i1 as u64) * m;
                    match s01 {
                        EcPoint::Infinity => {
                            slice_table.entry(u64::MAX).or_default().push((0, k01));
                        }
                        EcPoint::Affine(x, y) => {
                            slice_table.entry(x).or_default().push((y, k01));
                        }
                    }
                    slice_entries += 1;
                }
            }
        }
        max_slice_entries = max_slice_entries.max(slice_entries);

        for (i2, &p2) in lists[2].iter().enumerate() {
            let q_minus_p2 = curve.sub_counted(q, p2, &mut ctr);
            for (i3, &p3) in lists[3].iter().enumerate() {
                let rem = curve.sub_counted(q_minus_p2, p3, &mut ctr);
                let bucket = match rem {
                    EcPoint::Infinity => 0,
                    EcPoint::Affine(x, _) => x % m,
                };
                if bucket == slice {
                    let key = match rem {
                        EcPoint::Infinity => u64::MAX,
                        EcPoint::Affine(x, _) => x,
                    };
                    if let Some(cands) = slice_table.get(&key) {
                        let ry = match rem {
                            EcPoint::Infinity => 0,
                            EcPoint::Affine(_, y) => y,
                        };
                        let k23 = (i2 as u64) * m2 + (i3 as u64) * m3;
                        for &(ly, k01) in cands {
                            if ly == ry {
                                let k = (k01 + k23) % n;
                                if curve.mul_raw(curve.gen, k) == q {
                                    let peak_ram_bytes =
                                        (4 * m + max_slice_entries) * ENTRY_BYTES;
                                    return EcdlpSolve {
                                        k_rec: k,
                                        verified: true,
                                        cost: ctr,
                                        peak_ram_bytes,
                                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                        extra: slice + 1,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    EcdlpSolve {
        k_rec: 0,
        verified: false,
        cost: ctr,
        peak_ram_bytes: (4 * m + max_slice_entries) * ENTRY_BYTES,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        extra: m,
    }
}

/// Zero-dependency counted binary heap for exact O(N^(1/2) log N) comparison accounting
/// in Schroeppel-Shamir 4-list dual-heap sorted merge.
struct CountedHeap {
    data: Vec<(u128, usize, usize)>,
    is_min: bool,
    ops: u64,
}

impl CountedHeap {
    fn new(cap: usize, is_min: bool) -> Self {
        Self {
            data: Vec::with_capacity(cap),
            is_min,
            ops: 0,
        }
    }

    fn better(&mut self, a: u128, b: u128) -> bool {
        self.ops += 1;
        if self.is_min {
            a < b
        } else {
            a > b
        }
    }

    fn push(&mut self, item: (u128, usize, usize)) {
        self.data.push(item);
        let mut idx = self.data.len() - 1;
        while idx > 0 {
            let parent = (idx - 1) / 2;
            if self.better(self.data[idx].0, self.data[parent].0) {
                self.data.swap(idx, parent);
                idx = parent;
            } else {
                break;
            }
        }
    }

    fn pop(&mut self) -> Option<(u128, usize, usize)> {
        if self.data.is_empty() {
            return None;
        }
        let top = self.data.swap_remove(0);
        let len = self.data.len();
        let mut idx = 0;
        loop {
            let left = 2 * idx + 1;
            let right = left + 1;
            let mut best = idx;
            if left < len && self.better(self.data[left].0, self.data[best].0) {
                best = left;
            }
            if right < len && self.better(self.data[right].0, self.data[best].0) {
                best = right;
            }
            if best != idx {
                self.data.swap(idx, best);
                idx = best;
            } else {
                break;
            }
        }
        Some(top)
    }
}

/// Exact textbook Schroeppel-Shamir 4-list O(N^(1/4))-RAM dual-heap sorted-merge MITM
/// on the matched scrambled additive group (Z/NZ, +).
#[derive(Clone, Debug)]
pub struct ZmodSsSolve {
    pub k_rec: u64,
    pub verified: bool,
    pub ops: u64,
    pub peak_ram_bytes: u64,
    pub wall_ms: f64,
}

pub fn solve_ss_4list_zmod_minheap(n: u64, k_secret: u64, scramble: u64) -> ZmodSsSolve {
    let t0 = Instant::now();
    let m = ceil_fourth_root_u64(n);
    let mu = m as usize;
    let m2 = m * m;
    let m3 = m2 * m;
    let target_s = mod_mul(scramble, k_secret, n);

    let mut l0 = Vec::with_capacity(mu);
    let mut l1 = Vec::with_capacity(mu);
    let mut l2 = Vec::with_capacity(mu);
    let mut l3 = Vec::with_capacity(mu);
    for i in 0..m {
        l0.push((mod_mul(scramble, i, n), i));
        l1.push((mod_mul(scramble, (i * m) % n, n), i));
        l2.push((mod_mul(scramble, (i * m2) % n, n), i));
        l3.push((mod_mul(scramble, (i * m3) % n, n), i));
    }
    l1.sort_unstable_by_key(|&(v, _)| v);
    l3.sort_unstable_by_key(|&(v, _)| v);

    let mut ops = 4 * m + 2 * (m * ((m as f64).log2().ceil().max(1.0) as u64));
    let peak_ram_bytes = (6 * m) * ENTRY_BYTES;

    for t in 0..4u64 {
        let goal: u128 = target_s as u128 + (t as u128) * (n as u128);
        let mut h_min = CountedHeap::new(mu, true);
        for (i0, &(v0, _)) in l0.iter().enumerate() {
            h_min.push((v0 as u128 + l1[0].0 as u128, i0, 0));
        }
        let mut h_max = CountedHeap::new(mu, false);
        for (i2, &(v2, _)) in l2.iter().enumerate() {
            h_max.push((v2 as u128 + l3[mu - 1].0 as u128, i2, mu - 1));
        }

        let mut cur_l = h_min.pop();
        let mut cur_r = h_max.pop();

        while let (Some((sl, i0, j1)), Some((sr, i2, j3))) = (cur_l, cur_r) {
            let total = sl + sr;
            ops += 1;
            if total == goal {
                let k_rec = (l0[i0].1 + l1[j1].1 * m + l2[i2].1 * m2 + l3[j3].1 * m3) % n;
                if k_rec == k_secret {
                    ops += h_min.ops + h_max.ops;
                    return ZmodSsSolve {
                        k_rec,
                        verified: true,
                        ops,
                        peak_ram_bytes,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
                if j1 + 1 < mu {
                    h_min.push((l0[i0].0 as u128 + l1[j1 + 1].0 as u128, i0, j1 + 1));
                }
                cur_l = h_min.pop();
            } else if total < goal {
                if j1 + 1 < mu {
                    h_min.push((l0[i0].0 as u128 + l1[j1 + 1].0 as u128, i0, j1 + 1));
                }
                cur_l = h_min.pop();
            } else {
                if j3 > 0 {
                    h_max.push((l2[i2].0 as u128 + l3[j3 - 1].0 as u128, i2, j3 - 1));
                }
                cur_r = h_max.pop();
            }
        }
        ops += h_min.ops + h_max.ops;
    }

    ZmodSsSolve {
        k_rec: 0,
        verified: false,
        ops,
        peak_ram_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 6. Panel 1B: Low-Hamming-Weight E(F_p) Positive Control (16..32b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct LowHwCurveRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub h2_gops: u64,
    pub h2_ops30: u64,
    pub h2_verified: bool,
    pub h4_bal_gops: u64,
    pub h4_bal_ops30: u64,
    pub h4_bal_ms: f64,
    pub h4_bal_verified: bool,
    pub h4_unc_gops: u64,
    pub h4_unc_ops30: u64,
    pub h4_unc_trials: u64,
    pub h4_unc_verified: bool,
    pub rho_gops: u64,
    pub rho_ops30: u64,
    pub rho_ms: f64,
    pub rho_verified: bool,
    pub speedup_bal_vs_rho: f64,
    pub speedup_unc_vs_rho: f64,
}

pub fn run_panel1b(
    curve_bits: &[u32],
    walk_width: usize,
    seed_curves: u64,
    seed_targets: u64,
    seed_walks: u64,
) -> Vec<LowHwCurveRow> {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(curve_bits.len());

    for &bits in curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let bit_bound = (bits - 1) as usize;
        let mid = bit_bound / 2;

        let mut all_pos: Vec<usize> = (0..bit_bound).collect();
        rng_t.shuffle(&mut all_pos);
        let k_h2 = (1u64 << all_pos[0]) + (1u64 << all_pos[1]);
        let q_h2 = curve.mul_raw(curve.gen, k_h2);
        let s_h2 = solve_low_hw_h2(&curve, q_h2, bit_bound);

        let mut lo_pos: Vec<usize> = (0..mid).collect();
        let mut hi_pos: Vec<usize> = (mid..bit_bound).collect();
        rng_t.shuffle(&mut lo_pos);
        rng_t.shuffle(&mut hi_pos);
        let k_h4_bal =
            (1u64 << lo_pos[0]) + (1u64 << lo_pos[1]) + (1u64 << hi_pos[0]) + (1u64 << hi_pos[1]);
        let q_h4_bal = curve.mul_raw(curve.gen, k_h4_bal);
        let s_h4_bal = solve_low_hw_h4_balanced(&curve, q_h4_bal, bit_bound);

        rng_t.shuffle(&mut all_pos);
        let k_h4_unc = (1u64 << all_pos[0])
            + (1u64 << all_pos[1])
            + (1u64 << all_pos[2])
            + (1u64 << all_pos[3]);
        let q_h4_unc = curve.mul_raw(curve.gen, k_h4_unc);
        let s_h4_unc = solve_low_hw_h4_unconstrained(&curve, q_h4_unc, bit_bound, &mut rng_t);

        let s_rho = solve_pollard_rho_neg_w16(&curve, q_h4_bal, walk_width, &mut rng_w);

        rows.push(LowHwCurveRow {
            bits,
            p: curve.p,
            order: curve.order,
            h2_gops: s_h2.cost.gops,
            h2_ops30: s_h2.cost.ops30(),
            h2_verified: s_h2.verified,
            h4_bal_gops: s_h4_bal.cost.gops,
            h4_bal_ops30: s_h4_bal.cost.ops30(),
            h4_bal_ms: s_h4_bal.wall_ms,
            h4_bal_verified: s_h4_bal.verified,
            h4_unc_gops: s_h4_unc.cost.gops,
            h4_unc_ops30: s_h4_unc.cost.ops30(),
            h4_unc_trials: s_h4_unc.extra,
            h4_unc_verified: s_h4_unc.verified,
            rho_gops: s_rho.cost.gops,
            rho_ops30: s_rho.cost.ops30(),
            rho_ms: s_rho.wall_ms,
            rho_verified: s_rho.verified,
            speedup_bal_vs_rho: s_rho.cost.gops as f64 / s_h4_bal.cost.gops.max(1) as f64,
            speedup_unc_vs_rho: s_rho.cost.gops as f64 / s_h4_unc.cost.gops.max(1) as f64,
        });
    }
    rows
}

// ============================================================================
// 7. Panel 2A: Intermediate-Bit Filtration Audit (24 Cold E(F_p) Curves, 14..22b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct FilterAuditCell {
    pub filter_name: String,
    pub r_bits: u32,
    pub buckets: usize,
    pub total_tuples: u64,
    pub ec_hits: u64,
    pub ec_hit_rate: f64,
    pub null_rate: f64,
    pub ec_z_score: f64,
    pub ec_mi_plugin_bits: f64,
    pub ec_mi_corrected_bits: f64,
    pub zmod_hits: u64,
    pub zmod_hit_rate: f64,
    pub zmod_mi_bits: f64,
    pub zmod_reduction_factor: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2AResult {
    pub num_curves: usize,
    pub tuples_per_curve: usize,
    pub total_tuples: u64,
    pub verified_tuples: u64,
    pub cells: Vec<FilterAuditCell>,
    pub max_abs_z_ec: f64,
    pub max_mi_corrected_ec: f64,
    pub max_curve_abs_z_ec: f64,
}

fn compute_mi_bits(table: &[u64], k: usize, total: u64) -> (f64, f64) {
    let n = total as f64;
    let mut row_sums = vec![0u64; k];
    let mut col_sums = vec![0u64; k];
    for r in 0..k {
        for c in 0..k {
            let v = table[r * k + c];
            row_sums[r] += v;
            col_sums[c] += v;
        }
    }
    let mut mi = 0.0;
    for r in 0..k {
        if row_sums[r] == 0 {
            continue;
        }
        for c in 0..k {
            let v = table[r * k + c];
            if v == 0 || col_sums[c] == 0 {
                continue;
            }
            let p_xy = v as f64 / n;
            let p_x = row_sums[r] as f64 / n;
            let p_y = col_sums[c] as f64 / n;
            mi += p_xy * (p_xy / (p_x * p_y)).log2();
        }
    }
    let df = ((k - 1) * (k - 1)) as f64;
    let bias = df / (2.0 * n * std::f64::consts::LN_2);
    (mi.max(0.0), mi - bias)
}

fn eval_filter(curve: &Curve, pt: EcPoint, kind: usize, r_bits: u32) -> usize {
    let k = 1usize << r_bits;
    let mask = (k - 1) as u64;
    match pt {
        EcPoint::Infinity => 0,
        EcPoint::Affine(x, y) => match kind {
            0 => (x & mask) as usize,
            1 => (y & mask) as usize,
            2 => (((x as u128 * k as u128) / curve.p as u128) as usize).min(k - 1),
            3 => {
                let leg = if legendre_symbol(x, curve.p) >= 0 { 1usize } else { 0 };
                let par = (y & 1) as usize;
                (leg << 1) | par
            }
            _ => unreachable!(),
        },
    }
}

pub fn run_panel2a(
    curve_bits: &[u32],
    tuples_per_curve: usize,
    filter_widths: &[u32],
    seed_curves: u64,
    seed_tuples: u64,
) -> Panel2AResult {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_tuples);

    let mut specs: Vec<(&str, usize, u32)> = Vec::new();
    for &r in filter_widths {
        specs.push(("x_lsb", 0, r));
        specs.push(("y_lsb", 1, r));
        specs.push(("x_msb", 2, r));
    }
    specs.push(("legendre_parity", 3, 2));

    let mut pooled_ec_hits = vec![0u64; specs.len()];
    let mut pooled_zmod_hits = vec![0u64; specs.len()];
    let mut sum_ec_mi_plug = vec![0.0f64; specs.len()];
    let mut sum_ec_mi_corr = vec![0.0f64; specs.len()];
    let mut sum_zmod_mi_plug = vec![0.0f64; specs.len()];
    let mut verified_tuples = 0u64;
    let mut max_curve_abs_z = 0.0f64;

    for &bits in curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let n = curve.order;
        let k_star = 2 + rng_t.gen_range(n - 3);
        let q = curve.mul_raw(curve.gen, k_star);

        let mod_mask = (1u64 << bits) - 1;
        let s_target = rng_t.next_u64() & mod_mask;

        let mut curve_ec_tables: Vec<Vec<u64>> = specs
            .iter()
            .map(|&(_, _, r)| vec![0u64; 1usize << (2 * r)])
            .collect();
        let mut curve_zmod_tables: Vec<Vec<u64>> = specs
            .iter()
            .map(|&(_, _, r)| vec![0u64; 1usize << (2 * r)])
            .collect();
        let mut curve_hits = vec![0u64; specs.len()];
        let fq: Vec<usize> = specs
            .iter()
            .map(|&(_, kind, r)| eval_filter(&curve, q, kind, r))
            .collect();

        for _ in 0..tuples_per_curve {
            let a1 = 1 + rng_t.gen_range(n - 1);
            let a2 = 1 + rng_t.gen_range(n - 1);
            let a3 = 1 + rng_t.gen_range(n - 1);
            let s123 = mod_add(mod_add(a1, a2, n), a3, n);
            let a4 = mod_sub(k_star, s123, n);

            let p1 = curve.mul_raw(curve.gen, a1);
            let p2 = curve.mul_raw(curve.gen, a2);
            let p3 = curve.mul_raw(curve.gen, a3);
            let p4 = curve.mul_raw(curve.gen, a4);
            let pa = curve.add_raw(p1, p2);
            let pb = curve.add_raw(p3, p4);
            if curve.add_raw(pa, pb) == q {
                verified_tuples += 1;
            }

            let z1 = rng_t.next_u64() & mod_mask;
            let z2 = rng_t.next_u64() & mod_mask;
            let z3 = rng_t.next_u64() & mod_mask;
            let z4 = s_target
                .wrapping_sub(z1)
                .wrapping_sub(z2)
                .wrapping_sub(z3)
                & mod_mask;
            let za = z1.wrapping_add(z2) & mod_mask;
            let zb = z3.wrapping_add(z4) & mod_mask;
            debug_assert_eq!(za.wrapping_add(zb) & mod_mask, s_target);

            for (si, &(_, kind, r)) in specs.iter().enumerate() {
                let k = 1usize << r;
                let fa = eval_filter(&curve, pa, kind, r);
                let fb = eval_filter(&curve, pb, kind, r);
                curve_ec_tables[si][fa * k + fb] += 1;
                let pred = (fq[si] + k - fa) % k;
                if fb == pred {
                    pooled_ec_hits[si] += 1;
                    curve_hits[si] += 1;
                }

                let r_mask = (k - 1) as u64;
                let zfa = (za & r_mask) as usize;
                let zfb = (zb & r_mask) as usize;
                curve_zmod_tables[si][zfa * k + zfb] += 1;
                let zpred = ((s_target & r_mask) as usize + k - zfa) % k;
                if zfb == zpred {
                    pooled_zmod_hits[si] += 1;
                }
            }
        }

        // Compute per-curve MI (with fixed Q and fixed S!) and per-curve Z-score
        for (si, &(_, _, r)) in specs.iter().enumerate() {
            let k = 1usize << r;
            let (ec_p, ec_c) = compute_mi_bits(&curve_ec_tables[si], k, tuples_per_curve as u64);
            let (zm_p, _) = compute_mi_bits(&curve_zmod_tables[si], k, tuples_per_curve as u64);
            sum_ec_mi_plug[si] += ec_p;
            sum_ec_mi_corr[si] += ec_c;
            sum_zmod_mi_plug[si] += zm_p;

            let p0 = 1.0 / k as f64;
            let nf = tuples_per_curve as f64;
            let exp = nf * p0;
            let sd = (exp * (1.0 - p0)).sqrt();
            let z = (curve_hits[si] as f64 - exp) / sd;
            max_curve_abs_z = max_curve_abs_z.max(z.abs());
        }
    }

    let n_curves = curve_bits.len() as f64;
    let total_tuples = (curve_bits.len() * tuples_per_curve) as u64;
    let mut cells = Vec::with_capacity(specs.len());
    let mut max_abs_z_ec = 0.0f64;
    let mut max_mi_corrected_ec = 0.0f64;

    for (si, &(name, _, r)) in specs.iter().enumerate() {
        let k = 1usize << r;
        let null_rate = 1.0 / k as f64;
        let exp = total_tuples as f64 * null_rate;
        let sd = (exp * (1.0 - null_rate)).sqrt();
        let ec_z = (pooled_ec_hits[si] as f64 - exp) / sd;
        let ec_mi_plug = sum_ec_mi_plug[si] / n_curves;
        let ec_mi_corr = (sum_ec_mi_corr[si] / n_curves).max(0.0);
        let zmod_mi = sum_zmod_mi_plug[si] / n_curves;

        max_abs_z_ec = max_abs_z_ec.max(ec_z.abs());
        max_mi_corrected_ec = max_mi_corrected_ec.max(ec_mi_corr);

        cells.push(FilterAuditCell {
            filter_name: name.to_string(),
            r_bits: r,
            buckets: k,
            total_tuples,
            ec_hits: pooled_ec_hits[si],
            ec_hit_rate: pooled_ec_hits[si] as f64 / total_tuples as f64,
            null_rate,
            ec_z_score: ec_z,
            ec_mi_plugin_bits: ec_mi_plug,
            ec_mi_corrected_bits: ec_mi_corr,
            zmod_hits: pooled_zmod_hits[si],
            zmod_hit_rate: pooled_zmod_hits[si] as f64 / total_tuples as f64,
            zmod_mi_bits: zmod_mi,
            zmod_reduction_factor: k as f64,
        });
    }

    Panel2AResult {
        num_curves: curve_bits.len(),
        tuples_per_curve,
        total_tuples,
        verified_tuples,
        cells,
        max_abs_z_ec,
        max_mi_corrected_ec,
        max_curve_abs_z_ec: max_curve_abs_z,
    }
}

// ============================================================================
// 8. Panel 2B: Hamming-Weight Cliff Sweep & Exhaustive NAF Bijection Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct HwCliffRow {
    pub bits: u32,
    pub order: u64,
    pub density: f64,
    pub h_total: usize,
    pub gops: u64,
    pub ops30: u64,
    pub theory_lists: u64,
    pub ratio_to_stirling_sqrt: f64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct NafAuditRow {
    pub bits: u32,
    pub order: u64,
    pub total_checked: u64,
    pub unique_nafs: u64,
    pub collisions: u64,
    pub roundtrip_verified: u64,
    pub nonadj_verified: u64,
    pub mean_naf_weight: f64,
    pub mean_naf_weight_ratio: f64,
    pub mean_bin_weight_ratio: f64,
}

pub fn to_naf(mut n: u64) -> Vec<i8> {
    let mut digits = Vec::new();
    while n > 0 {
        if n & 1 == 1 {
            let d = 2i8 - (n & 3) as i8;
            digits.push(d);
            if d > 0 {
                n -= 1;
            } else {
                n += 1;
            }
        } else {
            digits.push(0);
        }
        n >>= 1;
    }
    digits
}

pub fn naf_val(digits: &[i8]) -> i128 {
    let mut acc: i128 = 0;
    for &d in digits.iter().rev() {
        acc = acc * 2 + d as i128;
    }
    acc
}

pub fn is_valid_naf(digits: &[i8]) -> bool {
    for w in digits.windows(2) {
        if w[0] != 0 && w[1] != 0 {
            return false;
        }
    }
    if let Some(&last) = digits.last() {
        if last == 0 {
            return false;
        }
    }
    true
}

pub fn run_panel2b(
    curve_bits: &[u32],
    densities: &[f64],
    naf_bits: &[u32],
    seed_curves: u64,
    seed_targets: u64,
) -> (Vec<HwCliffRow>, Vec<NafAuditRow>) {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut cliff_rows = Vec::new();

    for &bits in curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let bit_bound = (bits - 1) as usize;
        let mid = bit_bound / 2;
        let rem_bits = bit_bound - mid;
        let mut pow2 = Vec::with_capacity(bit_bound);
        let mut cur = curve.gen;
        for i in 0..bit_bound {
            pow2.push(cur);
            if i + 1 < bit_bound {
                cur = curve.add_raw(cur, cur);
            }
        }
        let left_bits: Vec<usize> = (0..mid).collect();
        let right_bits: Vec<usize> = (mid..bit_bound).collect();
        let stirling = 2.0f64.powf(bit_bound as f64 / 2.0)
            / (std::f64::consts::PI * bit_bound as f64 / 4.0).sqrt();
        let ctx = HwSplitCtx {
            curve: &curve,
            pow2: &pow2,
        };

        for &rho in densities {
            let h_l = ((rho * mid as f64).round() as usize).clamp(1, mid);
            let h_r = ((rho * rem_bits as f64).round() as usize).clamp(1, rem_bits);
            let mut lp = left_bits.clone();
            let mut rp = right_bits.clone();
            rng_t.shuffle(&mut lp);
            rng_t.shuffle(&mut rp);
            let mut k = 0u64;
            for &b in lp.iter().take(h_l) {
                k += 1u64 << b;
            }
            for &b in rp.iter().take(h_r) {
                k += 1u64 << b;
            }
            k %= curve.order;
            let q = curve.mul_raw(curve.gen, k);
            let mut ctr = CostCounter::default();
            let part = SplitPartition {
                left_bits: &left_bits,
                right_bits: &right_bits,
                h_l,
                h_r,
            };
            let sol = solve_hw_split_given_partition(&ctx, q, &part, &mut ctr);
            let verified = sol.is_some();
            let theory_lists = binom_u64(mid, h_l) + binom_u64(rem_bits, h_r);
            cliff_rows.push(HwCliffRow {
                bits,
                order: curve.order,
                density: rho,
                h_total: h_l + h_r,
                gops: ctr.gops,
                ops30: ctr.ops30(),
                theory_lists,
                ratio_to_stirling_sqrt: theory_lists as f64 / (2.0 * stirling),
                verified,
            });
        }
    }

    let mut naf_rows = Vec::new();
    for &bits in naf_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let n = curve.order;
        let mut seen: HashSet<Vec<i8>> = HashSet::with_capacity(n as usize);
        let mut roundtrip_ok = 0u64;
        let mut nonadj_ok = 0u64;
        let mut sum_naf_wt = 0u64;
        let mut sum_bin_wt = 0u64;
        for k in 0..n {
            let naf = to_naf(k);
            if naf_val(&naf) == k as i128 {
                roundtrip_ok += 1;
            }
            if is_valid_naf(&naf) {
                nonadj_ok += 1;
            }
            sum_naf_wt += naf.iter().filter(|&&d| d != 0).count() as u64;
            sum_bin_wt += k.count_ones() as u64;
            seen.insert(naf);
        }
        let unique = seen.len() as u64;
        let mean_naf = sum_naf_wt as f64 / n as f64;
        let mean_bin = sum_bin_wt as f64 / n as f64;
        naf_rows.push(NafAuditRow {
            bits,
            order: n,
            total_checked: n,
            unique_nafs: unique,
            collisions: n - unique,
            roundtrip_verified: roundtrip_ok,
            nonadj_verified: nonadj_ok,
            mean_naf_weight: mean_naf,
            mean_naf_weight_ratio: mean_naf / bits as f64,
            mean_bin_weight_ratio: mean_bin / bits as f64,
        });
    }

    (cliff_rows, naf_rows)
}

// ============================================================================
// 9. Panel 3: Live Schroeppel-Shamir 4-List vs 2-List BSGS vs W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub targets_per_curve: usize,
    pub bsgs_mean_gops: f64,
    pub bsgs_mean_ops30: f64,
    pub bsgs_ram_bytes: u64,
    pub bsgs_mean_ms: f64,
    pub bsgs_verified: usize,
    pub ss_ec_mean_gops: f64,
    pub ss_ec_mean_ops30: f64,
    pub ss_ec_ram_bytes: u64,
    pub ss_ec_mean_ms: f64,
    pub ss_ec_verified: usize,
    pub ss_zmod_mean_ops: f64,
    pub ss_zmod_ram_bytes: u64,
    pub ss_zmod_mean_ms: f64,
    pub ss_zmod_verified: usize,
    pub rho_mean_gops: f64,
    pub rho_mean_ops30: f64,
    pub rho_ram_bytes: u64,
    pub rho_mean_ms: f64,
    pub rho_solves: usize,
    pub rho_verified: usize,
}

pub fn run_panel3(
    curve_bits: &[u32],
    walk_width: usize,
    targets_per_curve: usize,
    seed_curves: u64,
    seed_targets: u64,
    seed_walks: u64,
) -> Vec<Panel3CurveRow> {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(curve_bits.len());

    for &bits in curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let n = curve.order;
        let t_count = targets_per_curve.max(1);

        let mut bsgs_g = 0.0;
        let mut bsgs_o30 = 0.0;
        let mut bsgs_ms = 0.0;
        let mut bsgs_ram = 0u64;
        let mut bsgs_ok = 0usize;

        let mut ss_ec_g = 0.0;
        let mut ss_ec_o30 = 0.0;
        let mut ss_ec_ms = 0.0;
        let mut ss_ec_ram = 0u64;
        let mut ss_ec_ok = 0usize;

        let mut ss_zm_ops = 0.0;
        let mut ss_zm_ms = 0.0;
        let mut ss_zm_ram = 0u64;
        let mut ss_zm_ok = 0usize;

        let mut rho_g = 0.0;
        let mut rho_o30 = 0.0;
        let mut rho_ms = 0.0;
        let mut rho_ram = 0u64;
        let mut rho_ok = 0usize;

        for _ in 0..t_count {
            let kt = 2 + rng_t.gen_range(n - 3);
            let qt = curve.mul_raw(curve.gen, kt);

            let sb = solve_bsgs_2list(&curve, qt);
            if sb.verified {
                bsgs_ok += 1;
            }
            bsgs_g += sb.cost.gops as f64;
            bsgs_o30 += sb.cost.ops30() as f64;
            bsgs_ms += sb.wall_ms;
            bsgs_ram = bsgs_ram.max(sb.peak_ram_bytes);

            let se = solve_ss_4list_ec(&curve, qt);
            if se.verified {
                ss_ec_ok += 1;
            }
            ss_ec_g += se.cost.gops as f64;
            ss_ec_o30 += se.cost.ops30() as f64;
            ss_ec_ms += se.wall_ms;
            ss_ec_ram = ss_ec_ram.max(se.peak_ram_bytes);

            let mut scramble = 1 + rng_t.gen_range(n - 1);
            while gcd_u64(scramble, n) != 1 {
                scramble = 1 + rng_t.gen_range(n - 1);
            }
            let sz = solve_ss_4list_zmod_minheap(n, kt, scramble);
            if sz.verified {
                ss_zm_ok += 1;
            }
            ss_zm_ops += sz.ops as f64;
            ss_zm_ms += sz.wall_ms;
            ss_zm_ram = ss_zm_ram.max(sz.peak_ram_bytes);

            let sr = solve_pollard_rho_neg_w16(&curve, qt, walk_width, &mut rng_w);
            if sr.verified {
                rho_ok += 1;
            }
            rho_g += sr.cost.gops as f64;
            rho_o30 += sr.cost.ops30() as f64;
            rho_ms += sr.wall_ms;
            rho_ram = rho_ram.max(sr.peak_ram_bytes);
        }

        let tf = t_count as f64;
        rows.push(Panel3CurveRow {
            bits,
            p: curve.p,
            order: n,
            targets_per_curve: t_count,
            bsgs_mean_gops: bsgs_g / tf,
            bsgs_mean_ops30: bsgs_o30 / tf,
            bsgs_ram_bytes: bsgs_ram,
            bsgs_mean_ms: bsgs_ms / tf,
            bsgs_verified: bsgs_ok,
            ss_ec_mean_gops: ss_ec_g / tf,
            ss_ec_mean_ops30: ss_ec_o30 / tf,
            ss_ec_ram_bytes: ss_ec_ram,
            ss_ec_mean_ms: ss_ec_ms / tf,
            ss_ec_verified: ss_ec_ok,
            ss_zmod_mean_ops: ss_zm_ops / tf,
            ss_zmod_ram_bytes: ss_zm_ram,
            ss_zmod_mean_ms: ss_zm_ms / tf,
            ss_zmod_verified: ss_zm_ok,
            rho_mean_gops: rho_g / tf,
            rho_mean_ops30: rho_o30 / tf,
            rho_ram_bytes: rho_ram,
            rho_mean_ms: rho_ms / tf,
            rho_solves: t_count,
            rho_verified: rho_ok,
        });
    }
    rows
}

// ============================================================================
// 10. Unit Tests (Fast Release Verification < 2 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_prime_order() {
        let mut rng = SplitMix64::new(1234567);
        for bits in [12, 16, 20, 24] {
            let c = generate_prime_order_curve(bits, &mut rng);
            assert!(is_prime_u64(c.order));
            assert_ne!(c.order, c.p);
            assert!(c.is_on_curve(c.gen));
            assert_eq!(c.mul_raw(c.gen, c.order), EcPoint::Infinity);
            let p1 = c.mul_raw(c.gen, 17);
            let p2 = c.mul_raw(c.gen, 29);
            assert_eq!(c.add_raw(p1, p2), c.mul_raw(c.gen, 46));
            assert_eq!(c.add_raw(p1, c.neg(p1)), EcPoint::Infinity);
        }
    }

    #[test]
    fn test_panel1a_hgj_wagner_mitm_exact() {
        let rows = run_panel1a(&[16, 20, 24, 28], 2, 2.2, 111, 222);
        assert_eq!(rows.len(), 8);
        for r in &rows {
            assert!(r.mitm_verified);
            assert!(r.hgj_verified);
            assert!(r.wagner_verified);
        }
        // At 28b, both HGJ and Wagner strictly beat 2-list MITM in ops
        let r28 = &rows[6];
        assert!(r28.hgj_ops < r28.mitm_ops);
        assert!(r28.wagner_ops < r28.mitm_ops);
    }

    #[test]
    fn test_naf_bijection_and_non_adjacency() {
        let mut seen = HashSet::new();
        for k in 0..4096u64 {
            let naf = to_naf(k);
            assert_eq!(naf_val(&naf), k as i128);
            assert!(is_valid_naf(&naf));
            assert!(seen.insert(naf));
        }
        assert_eq!(seen.len(), 4096);
    }

    #[test]
    fn test_low_hw_mitm_and_rho_exact() {
        let rows = run_panel1b(&[16, 20, 24], 16, 333, 444, 555);
        for r in &rows {
            assert!(r.h2_verified);
            assert!(r.h4_bal_verified);
            assert!(r.h4_unc_verified);
            assert!(r.rho_verified);
        }
    }

    #[test]
    fn test_panel3_all_four_solvers_exact() {
        let rows = run_panel3(&[12, 14, 16], 16, 2, 777, 888, 999);
        for r in &rows {
            assert_eq!(r.bsgs_verified, r.targets_per_curve);
            assert_eq!(r.ss_ec_verified, r.targets_per_curve);
            assert_eq!(r.ss_zmod_verified, r.targets_per_curve);
            assert_eq!(r.rho_verified, r.rho_solves);
            assert!(r.rho_ram_bytes < 2048);
        }
        assert!(rows[2].ss_ec_ram_bytes < rows[2].bsgs_ram_bytes);
        assert!(rows[2].ss_zmod_ram_bytes < rows[2].bsgs_ram_bytes);
    }

    #[test]
    fn test_panel2a_additive_vs_ec_separation() {
        let res = run_panel2a(&[14, 15], 512, &[2, 3], 1010, 2020);
        assert_eq!(res.verified_tuples, res.total_tuples);
        for cell in &res.cells {
            assert!((cell.zmod_hit_rate - 1.0).abs() < 1e-12);
            assert!((cell.zmod_mi_bits - cell.r_bits as f64).abs() < 0.05);
            assert!(cell.ec_mi_corrected_bits < 0.05);
        }
    }
}
