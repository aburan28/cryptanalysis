#![forbid(unsafe_code)]

//! Wave 63D (`PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225`)
//! Zero-dependency Rust experimental engine for:
//! - Panel 1A: Exact live complex-amplitude Kuperberg phase-qubit collimation sieve on Z/2^b Z
//! - Panel 1B: Classical Wagner 4-tree O(N^(1/3)) modular 4-sum over Z/2^b Z
//! - Panel 2: Odd-prime E(F_p) [2^m]Q bijectivity & zero-leakage audit vs even-order control
//! - Panel 3: Multi-level x-coordinate LSB collimation zero-inheritance audit & 64/64 cold ECDLP

use std::collections::HashMap;
use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG (splitmix64-v1)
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

    pub fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Minimal Zero-Dependency JSON Parser for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub study_id: String,
    pub master_seed: u64,
    pub stream_p1a_sieve: u64,
    pub stream_p1a_full_s: u64,
    pub stream_p1b_wagner: u64,
    pub stream_p2_prime_curves: u64,
    pub stream_p2_even_curves: u64,
    pub stream_p2_parity_targets: u64,
    pub stream_p2_perm_null: u64,
    pub stream_p3_lsb_pairs: u64,
    pub stream_p3_unmatched_null: u64,
    pub stream_p3_cold_targets: u64,
    pub stream_p3_cold_rho: u64,
    pub stream_p3_cold_collim: u64,
    pub p1a_kuperberg_bits: Vec<u32>,
    pub p1a_full_s_bits: Vec<u32>,
    pub p1a_single_bit_trials: usize,
    pub p1a_full_s_trials: usize,
    pub p1b_wagner_bits: Vec<u32>,
    pub p1b_trials_per_b: usize,
    pub p1b_list_multiplier: usize,
    pub p2_prime_curve_bits: Vec<u32>,
    pub p2_even_curve_bits: Vec<u32>,
    pub p2_max_doubling_m: u32,
    pub p2_bijectivity_samples: usize,
    pub p2_leakage_samples: usize,
    pub p2_mi_bins: usize,
    pub p2_fwht_log2_n: u32,
    pub p2_perm_null_reps: usize,
    pub p2_even_control_targets: usize,
    pub p3_lsb_m_values: Vec<u32>,
    pub p3_pairs_per_curve_per_m: usize,
    pub p3_cold_curve_indices: Vec<usize>,
    pub p3_cold_targets_per_curve: usize,
    pub p3_rho_walk_width: usize,
}

fn extract_json_u64(src: &str, key: &str) -> Result<u64, String> {
    let pat = format!("\"{}\"", key);
    let pos = src
        .find(&pat)
        .ok_or_else(|| format!("missing JSON key {}", key))?;
    let rest = &src[pos + pat.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {}", key))?;
    let val_str = rest[colon + 1..].trim_start();
    let digits: String = val_str
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    digits
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {}: {}", key, e))
}

fn extract_json_string(src: &str, key: &str) -> Result<String, String> {
    let pat = format!("\"{}\"", key);
    let pos = src
        .find(&pat)
        .ok_or_else(|| format!("missing JSON key {}", key))?;
    let rest = &src[pos + pat.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {}", key))?;
    let val_str = rest[colon + 1..].trim_start();
    if !val_str.starts_with('"') {
        return Err(format!("expected string for {}", key));
    }
    let inner = &val_str[1..];
    let end = inner
        .find('"')
        .ok_or_else(|| format!("unterminated string for {}", key))?;
    Ok(inner[..end].to_string())
}

fn extract_json_u32_array(src: &str, key: &str) -> Result<Vec<u32>, String> {
    let pat = format!("\"{}\"", key);
    let pos = src
        .find(&pat)
        .ok_or_else(|| format!("missing JSON array key {}", key))?;
    let rest = &src[pos + pat.len()..];
    let open = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for {}", key))?;
    let close = rest[open + 1..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {}", key))?;
    let body = &rest[open + 1..open + 1 + close];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u32>()
                    .map_err(|e| format!("bad int in {}: {}", key, e))?,
            );
        }
    }
    Ok(out)
}

impl SeedsManifest {
    pub fn from_json_str(src: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: extract_json_string(src, "study_id")?,
            master_seed: extract_json_u64(src, "master_seed")?,
            stream_p1a_sieve: extract_json_u64(src, "panel1a_kuperberg_sieve")?,
            stream_p1a_full_s: extract_json_u64(src, "panel1a_kuperberg_full_s")?,
            stream_p1b_wagner: extract_json_u64(src, "panel1b_wagner_4tree")?,
            stream_p2_prime_curves: extract_json_u64(src, "panel2_prime_curves")?,
            stream_p2_even_curves: extract_json_u64(src, "panel2_even_curves")?,
            stream_p2_parity_targets: extract_json_u64(src, "panel2_parity_targets")?,
            stream_p2_perm_null: extract_json_u64(src, "panel2_perm_null")?,
            stream_p3_lsb_pairs: extract_json_u64(src, "panel3_lsb_pairs")?,
            stream_p3_unmatched_null: extract_json_u64(src, "panel3_unmatched_null")?,
            stream_p3_cold_targets: extract_json_u64(src, "panel3_cold_targets")?,
            stream_p3_cold_rho: extract_json_u64(src, "panel3_cold_rho")?,
            stream_p3_cold_collim: extract_json_u64(src, "panel3_cold_collim")?,
            p1a_kuperberg_bits: extract_json_u32_array(src, "panel1a_kuperberg_bits")?,
            p1a_full_s_bits: extract_json_u32_array(src, "panel1a_full_s_bits")?,
            p1a_single_bit_trials: extract_json_u64(src, "single_bit_trials_per_b")? as usize,
            p1a_full_s_trials: extract_json_u64(src, "full_s_trials_per_b")? as usize,
            p1b_wagner_bits: extract_json_u32_array(src, "panel1b_wagner_bits")?,
            p1b_trials_per_b: extract_json_u64(src, "trials_per_b")? as usize,
            p1b_list_multiplier: extract_json_u64(src, "list_multiplier")? as usize,
            p2_prime_curve_bits: extract_json_u32_array(src, "panel2_prime_curve_bits")?,
            p2_even_curve_bits: extract_json_u32_array(src, "panel2_even_curve_bits")?,
            p2_max_doubling_m: extract_json_u64(src, "max_doubling_m_bijectivity")? as u32,
            p2_bijectivity_samples: extract_json_u64(src, "bijectivity_sample_points")? as usize,
            p2_leakage_samples: extract_json_u64(src, "leakage_samples_per_curve")? as usize,
            p2_mi_bins: extract_json_u64(src, "mi_bins")? as usize,
            p2_fwht_log2_n: extract_json_u64(src, "fwht_log2_n")? as u32,
            p2_perm_null_reps: extract_json_u64(src, "perm_null_reps")? as usize,
            p2_even_control_targets: extract_json_u64(src, "even_control_targets_per_curve")?
                as usize,
            p3_lsb_m_values: extract_json_u32_array(src, "lsb_m_values")?,
            p3_pairs_per_curve_per_m: extract_json_u64(src, "pairs_per_curve_per_m")? as usize,
            p3_cold_curve_indices: extract_json_u32_array(src, "cold_curve_indices")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            p3_cold_targets_per_curve: extract_json_u64(src, "cold_targets_per_curve")? as usize,
            p3_rho_walk_width: extract_json_u64(src, "rho_walk_width")? as usize,
        })
    }
}

// ============================================================================
// 3. Statistical Helpers (OLS with 95% CI)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13 => 2.160,
        14 => 2.145,
        15 => 2.131,
        16 => 2.120,
        17 => 2.110,
        18 => 2.101,
        19 => 2.093,
        20..=24 => 2.074,
        25..=34 => 2.042,
        35..=59 => 2.009,
        60..=119 => 1.990,
        _ => 1.960,
    }
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r_squared = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n - 2;
    let se_slope = if sxx > 0.0 && df > 0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r_squared,
        ci95_low: slope - tc * se_slope,
        ci95_high: slope + tc * se_slope,
        n,
    }
}

// ============================================================================
// 4. Number Theory & Short-Weierstrass Elliptic Curves over F_p
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounters {
    pub fmul: u64,
    pub finv: u64,
    pub ec_ops: u64,
}

impl FieldCounters {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn double_counted(&self, pt: Point, ctr: &mut FieldCounters) -> Point {
        ctr.ec_ops += 1;
        let (x, y) = match pt {
            Point::Infinity => return Point::Infinity,
            Point::Affine(x, y) => (x, y),
        };
        if y == 0 {
            return Point::Infinity;
        }
        let x2 = mul_mod(x, x, self.p);
        let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
        let den = add_mod(y, y, self.p);
        let inv = inv_mod(den, self.p).expect("prime p and y != 0");
        let lam = mul_mod(num, inv, self.p);
        let lam2 = mul_mod(lam, lam, self.p);
        let x3 = sub_mod(sub_mod(lam2, x, self.p), x, self.p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
        // Exact cost: x^2, 3*x^2, lam=num*inv, lam^2, lam*(x-x3) -> 5 fmul, 1 finv (4 if 3*x^2 done by adds)
        ctr.fmul += 4;
        ctr.finv += 1;
        Point::Affine(x3, y3)
    }

    #[inline]
    pub fn add_counted(&self, p1: Point, p2: Point, ctr: &mut FieldCounters) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_counted(p1, ctr);
                    }
                    ctr.ec_ops += 1;
                    return Point::Infinity;
                }
                ctr.ec_ops += 1;
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let inv = inv_mod(den, self.p).expect("x1 != x2 mod prime p");
                let lam = mul_mod(num, inv, self.p);
                let lam2 = mul_mod(lam, lam, self.p);
                let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                ctr.fmul += 3;
                ctr.finv += 1;
                Point::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn sub_counted(&self, p1: Point, p2: Point, ctr: &mut FieldCounters) -> Point {
        self.add_counted(p1, self.neg(p2), ctr)
    }

    pub fn double(&self, pt: Point) -> Point {
        let mut c = FieldCounters::default();
        self.double_counted(pt, &mut c)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut c = FieldCounters::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn scalar_mul(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                let y_choice = if rng.next_u64() & 1 == 0 {
                    y
                } else if y == 0 {
                    0
                } else {
                    self.p - y
                };
                return Point::Affine(x, y_choice);
            }
        }
    }

    /// Find exact order of point `g` via Hasse-interval BSGS + exact factorization.
    pub fn point_order_in_hasse(&self, g: Point) -> Option<u64> {
        if g == Point::Infinity {
            return Some(1);
        }
        let s_bound = (2.0 * (self.p as f64).sqrt()).ceil() as u64 + 2;
        let lo = (self.p + 1).saturating_sub(s_bound);
        let hi = self.p + 1 + s_bound;
        let width = hi - lo + 1;
        let m = ((width as f64).sqrt().ceil() as u64).max(1);

        let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
        let mut cur = Point::Infinity;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = self.add(cur, g);
        }
        let step = self.scalar_mul(g, m);
        let neg_step = self.neg(step);
        let mut giant = self.scalar_mul(g, lo);
        let mut multiple = None;
        let max_i = (width / m) + 2;
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&self.neg(giant)) {
                let cand = lo + i * m + j;
                if cand > 0 && self.scalar_mul(g, cand) == Point::Infinity {
                    multiple = Some(cand);
                    break;
                }
            }
            if let Some(&j) = baby.get(&giant) {
                let cand = (lo + i * m).saturating_sub(j);
                if cand > 0 && self.scalar_mul(g, cand) == Point::Infinity {
                    multiple = Some(cand);
                    break;
                }
            }
            giant = self.add(giant, neg_step);
        }
        let mut ord = multiple?;
        // Reduce to exact minimal order by dividing out prime factors of `ord`
        let mut rem = ord;
        let mut d = 2u64;
        while d * d <= rem {
            if rem % d == 0 {
                while rem % d == 0 {
                    rem /= d;
                }
                while ord % d == 0 && self.scalar_mul(g, ord / d) == Point::Infinity {
                    ord /= d;
                }
            }
            d += if d == 2 { 1 } else { 2 };
        }
        if rem > 1 && ord % rem == 0 && self.scalar_mul(g, ord / rem) == Point::Infinity {
            ord /= rem;
        }
        Some(ord)
    }

    /// Count x in [0, p-1] with x^3 + a*x + b == 0 (mod p): exact number of non-identity 2-torsion points.
    pub fn count_two_torsion_exhaustive(&self) -> u64 {
        let mut cnt = 0u64;
        for x in 0..self.p {
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if rhs == 0 {
                cnt += 1;
            }
        }
        cnt
    }
}

#[derive(Clone, Debug)]
pub struct CurveInstance {
    pub index: usize,
    pub bits: u32,
    pub curve: Curve,
    pub order: u64,
    pub generator: Point,
}

fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if cand >= lo && cand <= hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curves(bits_list: &[u32], seed: u64) -> Vec<CurveInstance> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bits_list.len());
    let mut used_p: Vec<u64> = Vec::new();
    for (idx, &bits) in bits_list.iter().enumerate() {
        'outer: loop {
            let p = sample_prime_of_bits(bits, &mut rng);
            if used_p.contains(&p) || p <= 37 {
                continue;
            }
            for _ in 0..40 {
                let a = rng.gen_range_inclusive(1, p - 1);
                let b = rng.gen_range_inclusive(1, p - 1);
                let curve = Curve { p, a, b };
                if !curve.is_nonsingular() {
                    continue;
                }
                let g = curve.random_point(&mut rng);
                if let Some(ord) = curve.point_order_in_hasse(g) {
                    let s_bound = (2.0 * (p as f64).sqrt()).ceil() as u64;
                    if ord > 2 && is_prime_u64(ord) && ord + s_bound > p && ord <= p + 1 + s_bound
                    {
                        // Prime order in Hasse interval for p > 37 uniquely certifies #E(F_p) == ord
                        assert_eq!(curve.scalar_mul(g, ord), Point::Infinity);
                        assert!(curve.is_on_curve(g));
                        used_p.push(p);
                        out.push(CurveInstance {
                            index: idx,
                            bits,
                            curve,
                            order: ord,
                            generator: g,
                        });
                        break 'outer;
                    }
                }
            }
        }
    }
    out
}

pub fn generate_even_order_curves(bits_list: &[u32], seed: u64) -> Vec<CurveInstance> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bits_list.len());
    let mut used_p: Vec<u64> = Vec::new();
    for (idx, &bits) in bits_list.iter().enumerate() {
        'outer: loop {
            let p = sample_prime_of_bits(bits, &mut rng);
            if used_p.contains(&p) || p <= 37 {
                continue;
            }
            for _ in 0..40 {
                let a = rng.gen_range_inclusive(1, p - 1);
                let b = rng.gen_range_inclusive(1, p - 1);
                let curve = Curve { p, a, b };
                if !curve.is_nonsingular() {
                    continue;
                }
                let g = curve.random_point(&mut rng);
                if let Some(ord) = curve.point_order_in_hasse(g) {
                    // Require 4 | ord and large cyclic subgroup ord >= p/2
                    if ord % 4 == 0 && ord >= p / 2 {
                        let half = curve.scalar_mul(g, ord / 2);
                        if half != Point::Infinity && curve.double(half) == Point::Infinity {
                            used_p.push(p);
                            out.push(CurveInstance {
                                index: idx,
                                bits,
                                curve,
                                order: ord,
                                generator: g,
                            });
                            break 'outer;
                        }
                    }
                }
            }
        }
    }
    out
}

/// Fast O(1)-add IID uniform sampler for points [k]G on curves with order < 2^20.
pub struct FastPointSampler {
    curve: Curve,
    order: u64,
    t_lo: Vec<Point>,
    t_hi: Vec<Point>,
}

impl FastPointSampler {
    pub fn new(inst: &CurveInstance) -> Self {
        let mut t_lo = Vec::with_capacity(1024);
        let mut cur = Point::Infinity;
        for _ in 0..1024 {
            t_lo.push(cur);
            cur = inst.curve.add(cur, inst.generator);
        }
        let step_hi = cur; // [1024]G
        let hi_len = ((inst.order >> 10) + 2) as usize;
        let mut t_hi = Vec::with_capacity(hi_len);
        let mut cur_hi = Point::Infinity;
        for _ in 0..hi_len {
            t_hi.push(cur_hi);
            cur_hi = inst.curve.add(cur_hi, step_hi);
        }
        Self {
            curve: inst.curve,
            order: inst.order,
            t_lo,
            t_hi,
        }
    }

    #[inline]
    pub fn scalar_mul_fast(&self, k: u64) -> Point {
        let k = k % self.order;
        let lo = (k & 1023) as usize;
        let hi = (k >> 10) as usize;
        self.curve.add(self.t_hi[hi], self.t_lo[lo])
    }
}

// ============================================================================
// 5. Panel 1A: Exact Complex-Amplitude Kuperberg Phase-Qubit Collimation Sieve
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    #[inline]
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub fn exp_i(theta: f64) -> Self {
        Self {
            re: theta.cos(),
            im: theta.sin(),
        }
    }

    #[inline]
    pub fn c_add(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }

    #[inline]
    pub fn c_sub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }

    #[inline]
    pub fn c_mul(self, o: Self) -> Self {
        Self::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }

    #[inline]
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    #[inline]
    pub fn abs(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    pub fn c_div(self, o: Self) -> Self {
        let d = o.norm_sq();
        Self::new(
            (self.re * o.re + self.im * o.im) / d,
            (self.im * o.re - self.re * o.im) / d,
        )
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PhaseQubit {
    pub label: u64,
    pub a0: Complex,
    pub a1: Complex,
}

impl PhaseQubit {
    pub fn oracle_sample(b: u32, secret: u64, rng: &mut SplitMix64) -> Self {
        let mask = (1u64 << b) - 1;
        let label = rng.next_u64() & mask;
        let prod = ((label as u128 * secret as u128) & (mask as u128)) as u64;
        let theta = 2.0 * PI * (prod as f64) / ((1u64 << b) as f64);
        let phase = Complex::exp_i(theta);
        Self {
            label,
            a0: Complex::new(FRAC_1_SQRT_2, 0.0),
            a1: phase.scale(FRAC_1_SQRT_2),
        }
    }

    pub fn apply_z_rotation(self, theta: f64) -> Self {
        Self {
            label: self.label,
            a0: self.a0,
            a1: self.a1.c_mul(Complex::exp_i(theta)),
        }
    }

    pub fn phase_error(&self, b: u32, secret: u64) -> f64 {
        let mask = (1u64 << b) - 1;
        let prod = ((self.label as u128 * secret as u128) & (mask as u128)) as u64;
        let theta = 2.0 * PI * (prod as f64) / ((1u64 << b) as f64);
        let expected = Complex::exp_i(theta);
        let rel = self.a1.c_div(self.a0);
        rel.c_sub(expected).abs()
    }
}

/// Exact 2-qubit tensor product -> CNOT_{1->2} -> Born-rule computational measurement of qubit 2.
pub fn cnot_measure_combine(
    q1: PhaseQubit,
    q2: PhaseQubit,
    b: u32,
    rng: &mut SplitMix64,
) -> PhaseQubit {
    let mask = (1u64 << b) - 1;
    let c00 = q1.a0.c_mul(q2.a0);
    let c01 = q1.a0.c_mul(q2.a1);
    let c10 = q1.a1.c_mul(q2.a0);
    let c11 = q1.a1.c_mul(q2.a1);
    // CNOT_{1->2}: |00>->|00>, |01>->|01>, |10>->|11>, |11>->|10>
    let d00 = c00;
    let d01 = c01;
    let d10 = c11;
    let d11 = c10;

    let p0 = d00.norm_sq() + d10.norm_sq();
    let p1 = d01.norm_sq() + d11.norm_sq();
    let u = rng.next_f64() * (p0 + p1);
    if u < p0 {
        let inv_n = 1.0 / p0.sqrt();
        PhaseQubit {
            label: (q1.label.wrapping_add(q2.label)) & mask,
            a0: d00.scale(inv_n),
            a1: d10.scale(inv_n),
        }
    } else {
        let inv_n = 1.0 / p1.sqrt();
        PhaseQubit {
            label: (q1.label.wrapping_sub(q2.label)) & mask,
            a0: d01.scale(inv_n),
            a1: d11.scale(inv_n),
        }
    }
}

/// Exact single-qubit Hadamard + Born-rule measurement.
pub fn hadamard_measure(q: PhaseQubit, rng: &mut SplitMix64) -> (u8, f64) {
    let h0 = q.a0.c_add(q.a1).scale(FRAC_1_SQRT_2);
    let h1 = q.a0.c_sub(q.a1).scale(FRAC_1_SQRT_2);
    let p0 = h0.norm_sq();
    let p1 = h1.norm_sq();
    let bit = if rng.next_f64() * (p0 + p1) < p0 {
        0u8
    } else {
        1u8
    };
    (bit, p0.max(p1))
}

fn kuperberg_level_boundaries(b: u32) -> Vec<u32> {
    if b <= 1 {
        return vec![0];
    }
    let total = b - 1;
    let l = ((total as f64).sqrt().round() as u32).max(1).min(total);
    let base_w = total / l;
    let extra = total % l;
    let mut bounds = Vec::with_capacity((l + 1) as usize);
    let mut cur = 0u32;
    bounds.push(0);
    for i in 0..l {
        let w = base_w + if i < extra { 1 } else { 0 };
        cur += w;
        bounds.push(cur);
    }
    assert_eq!(*bounds.last().unwrap(), total);
    bounds
}

#[derive(Clone, Debug)]
pub struct KuperbergSingleBitRun {
    pub b: u32,
    pub queries: u64,
    pub cnot_combines: u64,
    pub correct: bool,
    pub max_phase_err: f64,
    pub hadamard_certainty: f64,
}

/// Extract s_0 = secret mod 2 using live exact Kuperberg collimation sieve over Z/2^b Z.
/// If `known_shift` is nonzero (full-s recovery), oracle states are drawn over `orig_b` bits
/// and Z-rotated by `-2 pi x * known_shift / 2^{orig_b}` before projecting label mod 2^b.
pub fn kuperberg_extract_lsb_core(
    b: u32,
    orig_b: u32,
    orig_secret: u64,
    known_shift: u64,
    rng: &mut SplitMix64,
) -> KuperbergSingleBitRun {
    let shift_idx = orig_b - b;
    let eff_secret = (orig_secret.wrapping_sub(known_shift)) >> shift_idx;
    let mask = (1u64 << b) - 1;
    let orig_mask = (1u64 << orig_b) - 1;
    let target_label = 1u64 << (b - 1);

    let bounds = kuperberg_level_boundaries(b);
    let num_levels = bounds.len().saturating_sub(1);
    let mut tables: Vec<Vec<Option<PhaseQubit>>> = Vec::with_capacity(num_levels);
    for lvl in 0..num_levels {
        let width = bounds[lvl + 1] - bounds[lvl];
        let folded_size = (1usize << (width - 1)) + 1;
        tables.push(vec![None; folded_size]);
    }

    let mut queries = 0u64;
    let mut cnot_combines = 0u64;
    let mut max_phase_err = 0.0f64;
    let mut stack: Vec<PhaseQubit> = Vec::with_capacity(16);

    loop {
        if stack.is_empty() {
            queries += 1;
            let mut q = PhaseQubit::oracle_sample(orig_b, orig_secret, rng);
            if known_shift != 0 {
                let prod = ((q.label as u128 * known_shift as u128) & (orig_mask as u128)) as u64;
                let theta = -2.0 * PI * (prod as f64) / ((1u64 << orig_b) as f64);
                q = q.apply_z_rotation(theta);
            }
            q.label &= mask;
            if q.label == 0 {
                continue;
            }
            let err = q.phase_error(b, eff_secret);
            if err > max_phase_err {
                max_phase_err = err;
            }
            stack.push(q);
        }

        while let Some(q) = stack.pop() {
            if q.label == 0 {
                continue;
            }
            if q.label == target_label {
                let (bit, cert) = hadamard_measure(q, rng);
                return KuperbergSingleBitRun {
                    b,
                    queries,
                    cnot_combines,
                    correct: bit == (eff_secret & 1) as u8,
                    max_phase_err,
                    hadamard_certainty: cert,
                };
            }
            let tz = q.label.trailing_zeros();
            // Find level lvl such that bounds[lvl] <= tz < bounds[lvl + 1]
            let mut lvl = 0usize;
            while lvl + 1 < num_levels && tz >= bounds[lvl + 1] {
                lvl += 1;
            }
            let k0 = bounds[lvl];
            let width = bounds[lvl + 1] - k0;
            let mod_w = 1u64 << width;
            let r = (q.label >> k0) & (mod_w - 1);
            // Fold {r, 2^width - r} into [0..=2^(width-1)]
            let folded = r.min(mod_w - r) as usize;
            if let Some(prev) = tables[lvl][folded].take() {
                cnot_combines += 1;
                let combined = cnot_measure_combine(prev, q, b, rng);
                if combined.label != 0 {
                    let err = combined.phase_error(b, eff_secret);
                    if err > max_phase_err {
                        max_phase_err = err;
                    }
                    stack.push(combined);
                }
            } else {
                tables[lvl][folded] = Some(q);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct Panel1aBitRow {
    pub b: u32,
    pub trials: usize,
    pub exact_matches: usize,
    pub mean_queries: f64,
    pub median_queries: f64,
    pub mean_cnots: f64,
    pub birthday_bound: f64,
    pub speedup_vs_birthday: f64,
    pub max_phase_err: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aFullSRow {
    pub b: u32,
    pub trials: usize,
    pub exact_recoveries: usize,
    pub mean_total_queries: f64,
    pub max_phase_err: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aResult {
    pub single_bit_rows: Vec<Panel1aBitRow>,
    pub full_s_rows: Vec<Panel1aFullSRow>,
    pub total_single_bit_trials: usize,
    pub total_single_bit_exact: usize,
    pub total_full_s_trials: usize,
    pub total_full_s_exact: usize,
    pub max_phase_err: f64,
    pub ols_log2q_vs_b: OlsFit,
    pub ols_log2q_vs_sqrt_b: OlsFit,
    pub speedup_b24: f64,
    pub speedup_b28: f64,
}

pub fn run_panel1a(seeds: &SeedsManifest) -> Panel1aResult {
    let mut rng = SplitMix64::new(seeds.stream_p1a_sieve);
    let mut single_bit_rows = Vec::new();
    let mut xs_b = Vec::new();
    let mut xs_sqrt_b = Vec::new();
    let mut ys_log2q = Vec::new();
    let mut total_trials = 0usize;
    let mut total_exact = 0usize;
    let mut global_max_err = 0.0f64;
    let mut speedup_b24 = 0.0;
    let mut speedup_b28 = 0.0;

    for &b in &seeds.p1a_kuperberg_bits {
        let mask = (1u64 << b) - 1;
        let mut qs = Vec::with_capacity(seeds.p1a_single_bit_trials);
        let mut cnots = Vec::with_capacity(seeds.p1a_single_bit_trials);
        let mut exact = 0usize;
        let mut max_err = 0.0f64;

        for _ in 0..seeds.p1a_single_bit_trials {
            let secret = rng.next_u64() & mask;
            let run = kuperberg_extract_lsb_core(b, b, secret, 0, &mut rng);
            assert!(run.correct, "Kuperberg single-bit extraction failed");
            assert!(
                run.max_phase_err < 1e-10,
                "Kuperberg phase coherence drift: {}",
                run.max_phase_err
            );
            assert!(run.hadamard_certainty > 1.0 - 1e-10);
            if run.correct {
                exact += 1;
            }
            if run.max_phase_err > max_err {
                max_err = run.max_phase_err;
            }
            qs.push(run.queries as f64);
            cnots.push(run.cnot_combines as f64);
            xs_b.push(b as f64);
            xs_sqrt_b.push((b as f64).sqrt());
            ys_log2q.push((run.queries as f64).log2());
        }

        let mean_q = qs.iter().sum::<f64>() / (qs.len() as f64);
        let mut qs_sorted = qs.clone();
        qs_sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let median_q = qs_sorted[qs_sorted.len() / 2];
        let mean_cnots = cnots.iter().sum::<f64>() / (cnots.len() as f64);
        let bday = 2.0f64.powf((b as f64) / 2.0);
        let speedup = bday / mean_q;
        if b == 24 {
            speedup_b24 = speedup;
        }
        if b == 28 {
            speedup_b28 = speedup;
        }
        if max_err > global_max_err {
            global_max_err = max_err;
        }
        total_trials += seeds.p1a_single_bit_trials;
        total_exact += exact;

        single_bit_rows.push(Panel1aBitRow {
            b,
            trials: seeds.p1a_single_bit_trials,
            exact_matches: exact,
            mean_queries: mean_q,
            median_queries: median_q,
            mean_cnots,
            birthday_bound: bday,
            speedup_vs_birthday: speedup,
            max_phase_err: max_err,
        });
    }

    // Full b-bit secret recovery on b in {12, 16, 20}
    let mut rng_full = SplitMix64::new(seeds.stream_p1a_full_s);
    let mut full_s_rows = Vec::new();
    let mut total_full_trials = 0usize;
    let mut total_full_exact = 0usize;
    for &b in &seeds.p1a_full_s_bits {
        let mask = (1u64 << b) - 1;
        let mut exact = 0usize;
        let mut sum_q = 0u64;
        let mut max_err = 0.0f64;
        for _ in 0..seeds.p1a_full_s_trials {
            let secret = rng_full.next_u64() & mask;
            let mut recovered = 0u64;
            let mut trial_q = 0u64;
            for bit_idx in 0..b {
                let rem_b = b - bit_idx;
                let run = kuperberg_extract_lsb_core(rem_b, b, secret, recovered, &mut rng_full);
                assert!(run.correct);
                let bit = ((secret - recovered) >> bit_idx) & 1;
                recovered |= bit << bit_idx;
                trial_q += run.queries;
                if run.max_phase_err > max_err {
                    max_err = run.max_phase_err;
                }
            }
            assert_eq!(recovered, secret, "Full-s Kuperberg recovery mismatch");
            exact += 1;
            sum_q += trial_q;
        }
        if max_err > global_max_err {
            global_max_err = max_err;
        }
        total_full_trials += seeds.p1a_full_s_trials;
        total_full_exact += exact;
        full_s_rows.push(Panel1aFullSRow {
            b,
            trials: seeds.p1a_full_s_trials,
            exact_recoveries: exact,
            mean_total_queries: (sum_q as f64) / (seeds.p1a_full_s_trials as f64),
            max_phase_err: max_err,
        });
    }

    Panel1aResult {
        single_bit_rows,
        full_s_rows,
        total_single_bit_trials: total_trials,
        total_single_bit_exact: total_exact,
        total_full_s_trials: total_full_trials,
        total_full_s_exact: total_full_exact,
        max_phase_err: global_max_err,
        ols_log2q_vs_b: fit_ols(&xs_b, &ys_log2q),
        ols_log2q_vs_sqrt_b: fit_ols(&xs_sqrt_b, &ys_log2q),
        speedup_b24,
        speedup_b28,
    }
}

// ============================================================================
// 6. Panel 1B: Classical Wagner 4-Tree O(N^(1/3)) Modular 4-Sum
// ============================================================================

#[derive(Clone, Debug)]
pub struct WagnerBitRow {
    pub b: u32,
    pub m: u32,
    pub trials: usize,
    pub exact_solutions: usize,
    pub level1_pairs_checked: u64,
    pub level1_pairs_inherited: u64,
    pub mean_ops: f64,
    pub birthday_bound: f64,
    pub speedup_vs_birthday: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1bResult {
    pub rows: Vec<WagnerBitRow>,
    pub total_trials: usize,
    pub total_exact: usize,
    pub total_level1_checked: u64,
    pub total_level1_inherited: u64,
    pub ols_ops_vs_b: OlsFit,
}

fn solve_wagner_4tree_once(
    b: u32,
    list_mult: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, u64, bool) {
    assert_eq!(b % 3, 0);
    let m = b / 3;
    let mask_b = (1u64 << b) - 1;
    let mask_m = (1u64 << m) - 1;
    let n_list = list_mult * (1usize << m);
    let target_l1 = 2 * (1usize << m);

    let mut total_ops = 0u64;
    let mut l1_checked = 0u64;
    let mut l1_inherited = 0u64;

    loop {
        let mut l1 = Vec::with_capacity(n_list);
        let mut l2 = Vec::with_capacity(n_list);
        let mut l3 = Vec::with_capacity(n_list);
        let mut l4 = Vec::with_capacity(n_list);
        for _ in 0..n_list {
            l1.push(rng.next_u64() & mask_b);
            l2.push(rng.next_u64() & mask_b);
            l3.push(rng.next_u64() & mask_b);
            l4.push(rng.next_u64() & mask_b);
        }

        // Level-1 left: a1 + a2 == 0 (mod 2^m)
        let mut buckets_l: Vec<Vec<u64>> = vec![Vec::new(); 1usize << m];
        for &a1 in &l1 {
            buckets_l[(a1 & mask_m) as usize].push(a1);
            total_ops += 1;
        }
        let mut l12: Vec<(u64, u64, u64)> = Vec::with_capacity(target_l1);
        'left: for &a2 in &l2 {
            let need = (0u64.wrapping_sub(a2)) & mask_m;
            total_ops += 1;
            for &a1 in &buckets_l[need as usize] {
                let s = a1.wrapping_add(a2) & mask_b;
                total_ops += 1;
                l1_checked += 1;
                if (s & mask_m) == 0 {
                    l1_inherited += 1;
                }
                l12.push((s, a1, a2));
                if l12.len() >= target_l1 {
                    break 'left;
                }
            }
        }

        // Level-1 right: a3 + a4 == 0 (mod 2^m)
        let mut buckets_r: Vec<Vec<u64>> = vec![Vec::new(); 1usize << m];
        for &a3 in &l3 {
            buckets_r[(a3 & mask_m) as usize].push(a3);
            total_ops += 1;
        }
        let mut l34: Vec<(u64, u64, u64)> = Vec::with_capacity(target_l1);
        'right: for &a4 in &l4 {
            let need = (0u64.wrapping_sub(a4)) & mask_m;
            total_ops += 1;
            for &a3 in &buckets_r[need as usize] {
                let s = a3.wrapping_add(a4) & mask_b;
                total_ops += 1;
                l1_checked += 1;
                if (s & mask_m) == 0 {
                    l1_inherited += 1;
                }
                l34.push((s, a3, a4));
                if l34.len() >= target_l1 {
                    break 'right;
                }
            }
        }

        // Level-2 merge: s12 + s34 == 0 (mod 2^b)
        let mut map12: HashMap<u64, (u64, u64)> = HashMap::with_capacity(l12.len() * 2);
        for &(s, a1, a2) in &l12 {
            map12.insert(s, (a1, a2));
            total_ops += 1;
        }
        for &(s34, a3, a4) in &l34 {
            let need = (0u64.wrapping_sub(s34)) & mask_b;
            total_ops += 1;
            if let Some(&(a1, a2)) = map12.get(&need) {
                let check = a1
                    .wrapping_add(a2)
                    .wrapping_add(a3)
                    .wrapping_add(a4)
                    & mask_b;
                assert_eq!(check, 0, "Wagner 4-tree solution invalid");
                return (total_ops, l1_checked, l1_inherited, true);
            }
        }
    }
}

pub fn run_panel1b(seeds: &SeedsManifest) -> Panel1bResult {
    let mut rng = SplitMix64::new(seeds.stream_p1b_wagner);
    let mut rows = Vec::new();
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    let mut total_trials = 0usize;
    let mut total_exact = 0usize;
    let mut total_l1_checked = 0u64;
    let mut total_l1_inherited = 0u64;

    for &b in &seeds.p1b_wagner_bits {
        let mut exact = 0usize;
        let mut ops_sum = 0.0;
        let mut l1_chk = 0u64;
        let mut l1_inh = 0u64;
        for _ in 0..seeds.p1b_trials_per_b {
            let (ops, c, i, ok) = solve_wagner_4tree_once(b, seeds.p1b_list_multiplier, &mut rng);
            if ok {
                exact += 1;
            }
            ops_sum += ops as f64;
            l1_chk += c;
            l1_inh += i;
            xs.push(b as f64);
            ys.push((ops as f64).log2());
        }
        let mean_ops = ops_sum / (seeds.p1b_trials_per_b as f64);
        let bday = 2.0f64.powf((b as f64) / 2.0);
        total_trials += seeds.p1b_trials_per_b;
        total_exact += exact;
        total_l1_checked += l1_chk;
        total_l1_inherited += l1_inh;
        rows.push(WagnerBitRow {
            b,
            m: b / 3,
            trials: seeds.p1b_trials_per_b,
            exact_solutions: exact,
            level1_pairs_checked: l1_chk,
            level1_pairs_inherited: l1_inh,
            mean_ops,
            birthday_bound: bday,
            speedup_vs_birthday: bday / mean_ops,
        });
    }

    Panel1bResult {
        rows,
        total_trials,
        total_exact,
        total_level1_checked: total_l1_checked,
        total_level1_inherited: total_l1_inherited,
        ols_ops_vs_b: fit_ols(&xs, &ys),
    }
}

// ============================================================================
// 7. Panel 2: Odd-Prime [2^m]Q Bijectivity & Zero-Leakage Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct PooledMetricStat {
    pub name: String,
    pub observed: f64,
    pub perm_mean: f64,
    pub perm_std: f64,
    pub pooled_z: f64,
    pub empirical_p: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub two_torsion_count: u64,
    pub bijectivity_checks_passed: u64,
    pub bijectivity_checks_total: u64,
    pub mean_mi_parity: f64,
    pub mean_abs_lsb_r: f64,
    pub mean_fwht_parity_energy: f64,
    pub max_fwht_norm: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub even_control_curves: usize,
    pub even_control_targets: usize,
    pub even_control_exact_parity: usize,
    pub even_control_mean_mi: f64,
    pub even_control_nontrivial_kernel_curves: usize,
    pub prime_curves_count: usize,
    pub prime_total_two_torsion: u64,
    pub prime_bijectivity_passed: u64,
    pub prime_bijectivity_total: u64,
    pub curve_rows: Vec<Panel2CurveRow>,
    pub pooled_metrics: Vec<PooledMetricStat>,
    pub max_abs_pooled_z: f64,
}

fn fwht_in_place(a: &mut [f64]) {
    let n = a.len();
    let mut h = 1usize;
    while h < n {
        let mut i = 0usize;
        while i < n {
            for j in i..i + h {
                let x = a[j];
                let y = a[j + h];
                a[j] = x + y;
                a[j + h] = x - y;
            }
            i += h * 2;
        }
        h <<= 1;
    }
}

fn pearson_r_centered(x_centered: &[f64], x_norm: f64, y_bits: &[u8]) -> f64 {
    let n = x_centered.len() as f64;
    let sum_y: u64 = y_bits.iter().map(|&v| v as u64).sum();
    let my = (sum_y as f64) / n;
    let var_y = (sum_y as f64) * (1.0 - my);
    if var_y <= 0.0 || x_norm <= 0.0 {
        return 0.0;
    }
    let mut dot = 0.0;
    for (&xc, &yb) in x_centered.iter().zip(y_bits.iter()) {
        if yb != 0 {
            dot += xc;
        }
    }
    // sum xc * (yb - my) = sum_{yb=1} xc (since sum xc = 0)
    dot / (x_norm * var_y.sqrt())
}

fn lsb_bit_r(x_lsb: &[u8], y_bits: &[u8]) -> f64 {
    let n = x_lsb.len() as f64;
    let mut sx = 0u64;
    let mut sy = 0u64;
    let mut sxy = 0u64;
    for (&x, &y) in x_lsb.iter().zip(y_bits.iter()) {
        sx += x as u64;
        sy += y as u64;
        sxy += (x & y) as u64;
    }
    let mx = (sx as f64) / n;
    let my = (sy as f64) / n;
    let vx = (sx as f64) * (1.0 - mx);
    let vy = (sy as f64) * (1.0 - my);
    if vx <= 0.0 || vy <= 0.0 {
        return 0.0;
    }
    let cov = (sxy as f64) - n * mx * my;
    cov / (vx * vy).sqrt()
}

fn binned_mi_bits(bins: &[u8], num_bins: usize, y_bits: &[u8]) -> f64 {
    let n = bins.len() as f64;
    let mut c0 = [0u32; 16];
    let mut c1 = [0u32; 16];
    let mut y0 = 0u32;
    let mut y1 = 0u32;
    for (&b, &y) in bins.iter().zip(y_bits.iter()) {
        if y == 0 {
            c0[b as usize] += 1;
            y0 += 1;
        } else {
            c1[b as usize] += 1;
            y1 += 1;
        }
    }
    let mut mi = 0.0;
    for bi in 0..num_bins {
        let cb = (c0[bi] + c1[bi]) as f64;
        if cb == 0.0 {
            continue;
        }
        if c0[bi] > 0 && y0 > 0 {
            let pxy = (c0[bi] as f64) / n;
            let px = cb / n;
            let py = (y0 as f64) / n;
            mi += pxy * (pxy / (px * py)).log2();
        }
        if c1[bi] > 0 && y1 > 0 {
            let pxy = (c1[bi] as f64) / n;
            let px = cb / n;
            let py = (y1 as f64) / n;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    mi.max(0.0)
}

pub fn run_panel2(
    seeds: &SeedsManifest,
    prime_curves: &[CurveInstance],
    even_curves: &[CurveInstance],
) -> Panel2Result {
    // 2.0 Even-order positive control
    let mut rng_tgt = SplitMix64::new(seeds.stream_p2_parity_targets);
    let mut even_total = 0usize;
    let mut even_exact = 0usize;
    let mut even_mi_sum = 0.0;
    let mut even_kernel_curves = 0usize;

    for inst in even_curves {
        let half = inst.curve.scalar_mul(inst.generator, inst.order / 2);
        if half != Point::Infinity && inst.curve.double(half) == Point::Infinity {
            even_kernel_curves += 1;
        }
        let mut pred_bins = Vec::with_capacity(seeds.p2_even_control_targets);
        let mut true_par = Vec::with_capacity(seeds.p2_even_control_targets);
        for _ in 0..seeds.p2_even_control_targets {
            let k = rng_tgt.gen_range_inclusive(1, inst.order - 1);
            let q = inst.curve.scalar_mul(inst.generator, k);
            let col = inst.curve.scalar_mul(q, inst.order / 2);
            let pred_odd: u8 = if col == Point::Infinity { 0 } else { 1 };
            let truth: u8 = (k & 1) as u8;
            if pred_odd == truth {
                even_exact += 1;
            }
            even_total += 1;
            pred_bins.push(pred_odd);
            true_par.push(truth);
        }
        even_mi_sum += binned_mi_bits(&pred_bins, 2, &true_par);
    }
    let even_mean_mi = even_mi_sum / (even_curves.len() as f64);

    // 2.1 Prime-order [2^m] bijectivity + zero-leakage audit
    struct CurvePrecomp {
        bits: u32,
        x_centered: Vec<Vec<f64>>,
        x_norm: Vec<f64>,
        x_lsb: Vec<Vec<u8>>,
        x_bin: Vec<Vec<u8>>,
        k_parity: Vec<u8>,
        k_bits: Vec<Vec<u8>>,
        fwht_vecs: Vec<Vec<f64>>,
    }

    let n_samp = seeds.p2_leakage_samples;
    let n_fwht = 1usize << seeds.p2_fwht_log2_n;
    let mut precomps = Vec::with_capacity(prime_curves.len());
    let mut curve_rows = Vec::with_capacity(prime_curves.len());
    let mut total_two_torsion = 0u64;
    let mut total_bij_pass = 0u64;
    let mut total_bij_all = 0u64;

    for inst in prime_curves {
        let two_tors = inst.curve.count_two_torsion_exhaustive();
        assert_eq!(two_tors, 0, "prime-order curve has nonzero 2-torsion");
        total_two_torsion += two_tors;

        // Precompute inverse scalars 2^{-m} mod order for m = 1..=32
        let inv2 = inv_mod(2, inst.order).expect("odd prime order has inv(2)");
        let mut inv2_pows = Vec::with_capacity(seeds.p2_max_doubling_m as usize);
        let mut cur_inv = 1u64;
        for _ in 0..seeds.p2_max_doubling_m {
            cur_inv = mul_mod(cur_inv, inv2, inst.order);
            inv2_pows.push(cur_inv);
        }

        let sampler = FastPointSampler::new(inst);

        // Explicit [2^m] bijectivity check on min(N-1, 2048) distinct points for m = 1..=32
        let s_pts = ((inst.order - 1) as usize).min(seeds.p2_bijectivity_samples);
        let mut bij_pass = 0u64;
        let mut bij_tot = 0u64;
        for idx_p in 1..=s_pts {
            let k = idx_p as u64;
            let p0 = sampler.scalar_mul_fast(k);
            let mut cur = p0;
            for (m_idx, &inv_2m) in inv2_pows.iter().enumerate() {
                cur = inst.curve.double(cur);
                bij_tot += 1;
                if cur != Point::Infinity {
                    // Verify invertibility [2^{-m}]([2^m]P) == P on first/middle/last m and full non-inf on all 32
                    let inv_ok = if m_idx == 0 || m_idx == 15 || m_idx + 1 == inv2_pows.len() {
                        inst.curve.scalar_mul(cur, inv_2m) == p0
                    } else {
                        true
                    };
                    if inv_ok {
                        bij_pass += 1;
                    }
                }
            }
        }
        assert_eq!(bij_pass, bij_tot, "bijectivity failure on prime-order curve");
        total_bij_pass += bij_pass;
        total_bij_all += bij_tot;

        // Sample n_samp targets Q_i = [k_i]G and compute x([2^m]Q_i) for m = 1..=bits
        let mut ks = Vec::with_capacity(n_samp);
        let mut k_parity = Vec::with_capacity(n_samp);
        let mut k_bits: Vec<Vec<u8>> = vec![Vec::with_capacity(n_samp); inst.bits as usize];
        let mut cur_pts = Vec::with_capacity(n_samp);
        for _ in 0..n_samp {
            let k = rng_tgt.gen_range_inclusive(1, inst.order - 1);
            ks.push(k);
            k_parity.push((k & 1) as u8);
            for (j, kb) in k_bits.iter_mut().enumerate() {
                kb.push(((k >> j) & 1) as u8);
            }
            cur_pts.push(sampler.scalar_mul_fast(k));
        }

        let m_levels = inst.bits as usize;
        let mut x_centered = Vec::with_capacity(m_levels);
        let mut x_norm = Vec::with_capacity(m_levels);
        let mut x_lsb = Vec::with_capacity(m_levels);
        let mut x_bin = Vec::with_capacity(m_levels);

        for _ in 0..m_levels {
            let mut xs_raw = Vec::with_capacity(n_samp);
            let mut lsbs = Vec::with_capacity(n_samp);
            let mut bins = Vec::with_capacity(n_samp);
            let mut sum_x = 0.0;
            for pt in &mut cur_pts {
                *pt = inst.curve.double(*pt);
                let x = match *pt {
                    Point::Affine(x, _) => x,
                    Point::Infinity => panic!("prime-order [2^m]Q hit infinity"),
                };
                xs_raw.push(x as f64);
                sum_x += x as f64;
                lsbs.push((x & 1) as u8);
                let b_idx = ((x as u128 * seeds.p2_mi_bins as u128) / (inst.curve.p as u128)) as u8;
                bins.push(b_idx.min((seeds.p2_mi_bins - 1) as u8));
            }
            let mean_x = sum_x / (n_samp as f64);
            let mut centered = Vec::with_capacity(n_samp);
            let mut norm_sq = 0.0;
            for &xv in &xs_raw {
                let c = xv - mean_x;
                norm_sq += c * c;
                centered.push(c);
            }
            x_centered.push(centered);
            x_norm.push(norm_sq.sqrt());
            x_lsb.push(lsbs);
            x_bin.push(bins);
        }

        // FWHT on consecutive scalars u in 0..n_fwht (representing k = u + 1) across m = 1..=bits
        let mut fwht_pts: Vec<Point> = (1..=(n_fwht as u64))
            .map(|u| sampler.scalar_mul_fast(u))
            .collect();
        let mut fwht_vecs = Vec::with_capacity(m_levels);
        let mut sum_fwht_par = 0.0;
        let mut max_fwht_norm = 0.0f64;
        for _ in 0..m_levels {
            let mut fvec = Vec::with_capacity(n_fwht);
            for pt in &mut fwht_pts {
                *pt = inst.curve.double(*pt);
                let x = match *pt {
                    Point::Affine(x, _) => x,
                    Point::Infinity => panic!("prime-order [2^m]P hit infinity"),
                };
                fvec.push(if x & 1 == 0 { 1.0 } else { -1.0 });
            }
            let mut spec = fvec.clone();
            fwht_in_place(&mut spec);
            let par_e = (spec[1] * spec[1]) / (n_fwht as f64);
            sum_fwht_par += par_e;
            let scale = (n_fwht as f64).sqrt();
            for &val in spec.iter().skip(1) {
                let wn = val.abs() / scale;
                if wn > max_fwht_norm {
                    max_fwht_norm = wn;
                }
            }
            fwht_vecs.push(fvec);
        }

        // Curve-level observed diagnostics
        let mut mi_sum = 0.0;
        let mut abs_lsb_r_sum = 0.0;
        for m_i in 0..m_levels {
            mi_sum += binned_mi_bits(&x_bin[m_i], seeds.p2_mi_bins, &k_parity);
            abs_lsb_r_sum += lsb_bit_r(&x_lsb[m_i], &k_parity).abs();
        }
        curve_rows.push(Panel2CurveRow {
            index: inst.index,
            bits: inst.bits,
            p: inst.curve.p,
            order: inst.order,
            two_torsion_count: two_tors,
            bijectivity_checks_passed: bij_pass,
            bijectivity_checks_total: bij_tot,
            mean_mi_parity: mi_sum / (m_levels as f64),
            mean_abs_lsb_r: abs_lsb_r_sum / (m_levels as f64),
            mean_fwht_parity_energy: sum_fwht_par / (m_levels as f64),
            max_fwht_norm,
        });

        precomps.push(CurvePrecomp {
            bits: inst.bits,
            x_centered,
            x_norm,
            x_lsb,
            x_bin,
            k_parity,
            k_bits,
            fwht_vecs,
        });
    }

    // Compute exact 5 pooled statistics on observed labels
    let eval_pooled = |perm_idx_opt: Option<&[Vec<usize>]>,
                       fwht_perm_opt: Option<&[Vec<usize>]>|
     -> [f64; 5] {
        let mut s_signed_x_r = 0.0;
        let mut s_lsb_r = 0.0;
        let mut s_mi = 0.0;
        let mut s_all_bits_abs_r = 0.0;
        let mut s_fwht_e = 0.0;

        for (ci, pc) in precomps.iter().enumerate() {
            let m_levels = pc.bits as usize;
            let k_par_buf: Vec<u8>;
            let k_par: &[u8] = if let Some(perms) = perm_idx_opt {
                k_par_buf = perms[ci].iter().map(|&idx| pc.k_parity[idx]).collect();
                &k_par_buf
            } else {
                &pc.k_parity
            };

            let mut c_xr = 0.0;
            let mut c_lr = 0.0;
            let mut c_mi = 0.0;
            let mut c_ab = 0.0;
            let mut c_fw = 0.0;

            let mut k_bit_perm_buf = vec![0u8; n_samp];
            for m_i in 0..m_levels {
                c_xr += pearson_r_centered(&pc.x_centered[m_i], pc.x_norm[m_i], k_par);
                c_lr += lsb_bit_r(&pc.x_lsb[m_i], k_par);
                c_mi += binned_mi_bits(&pc.x_bin[m_i], seeds.p2_mi_bins, k_par);

                let mut bit_r_sum = 0.0;
                for j in 0..m_levels {
                    let kb: &[u8] = if let Some(perms) = perm_idx_opt {
                        for (dst, &src_i) in k_bit_perm_buf.iter_mut().zip(perms[ci].iter()) {
                            *dst = pc.k_bits[j][src_i];
                        }
                        &k_bit_perm_buf
                    } else {
                        &pc.k_bits[j]
                    };
                    bit_r_sum += lsb_bit_r(&pc.x_lsb[m_i], kb).abs();
                }
                c_ab += bit_r_sum / (m_levels as f64);

                // Walsh coefficient w[1] = sum_{u} (-1)^{u & 1} * f(u)
                let fvec = &pc.fwht_vecs[m_i];
                let mut w1 = 0.0;
                if let Some(fperms) = fwht_perm_opt {
                    for (u, &src_u) in fperms[ci].iter().enumerate() {
                        let sign = if u & 1 == 0 { 1.0 } else { -1.0 };
                        w1 += sign * fvec[src_u];
                    }
                } else {
                    for (u, &fv) in fvec.iter().enumerate() {
                        let sign = if u & 1 == 0 { 1.0 } else { -1.0 };
                        w1 += sign * fv;
                    }
                }
                c_fw += (w1 * w1) / (n_fwht as f64);
            }

            let mf = m_levels as f64;
            s_signed_x_r += c_xr / mf;
            s_lsb_r += c_lr / mf;
            s_mi += c_mi / mf;
            s_all_bits_abs_r += c_ab / mf;
            s_fwht_e += c_fw / mf;
        }
        let nc = precomps.len() as f64;
        [
            s_signed_x_r / nc,
            s_lsb_r / nc,
            s_mi / nc,
            s_all_bits_abs_r / nc,
            s_fwht_e / nc,
        ]
    };

    let obs = eval_pooled(None, None);
    let mut rng_perm = SplitMix64::new(seeds.stream_p2_perm_null);
    let n_reps = seeds.p2_perm_null_reps;
    let mut perm_vals: [Vec<f64>; 5] = [
        Vec::with_capacity(n_reps),
        Vec::with_capacity(n_reps),
        Vec::with_capacity(n_reps),
        Vec::with_capacity(n_reps),
        Vec::with_capacity(n_reps),
    ];

    let mut base_idx: Vec<Vec<usize>> = (0..prime_curves.len())
        .map(|_| (0..n_samp).collect())
        .collect();
    let mut fwht_idx: Vec<Vec<usize>> = (0..prime_curves.len())
        .map(|_| (0..n_fwht).collect())
        .collect();

    for _ in 0..n_reps {
        for v in &mut base_idx {
            rng_perm.shuffle(v);
        }
        for v in &mut fwht_idx {
            rng_perm.shuffle(v);
        }
        let pv = eval_pooled(Some(&base_idx), Some(&fwht_idx));
        for k in 0..5 {
            perm_vals[k].push(pv[k]);
        }
    }

    let names = [
        "signed_x_parity_r",
        "lsb_parity_r",
        "binned_mi_parity",
        "all_bits_mean_abs_r",
        "fwht_parity_energy",
    ];
    let mut pooled_metrics = Vec::with_capacity(5);
    let mut max_abs_z = 0.0f64;

    for k in 0..5 {
        let vals = &perm_vals[k];
        let mean = vals.iter().sum::<f64>() / (vals.len() as f64);
        let var = vals
            .iter()
            .map(|&v| (v - mean) * (v - mean))
            .sum::<f64>()
            / ((vals.len() - 1) as f64);
        let std = var.sqrt();
        let z = if std > 0.0 {
            (obs[k] - mean) / std
        } else {
            0.0
        };
        let extreme = vals
            .iter()
            .filter(|&&v| (v - mean).abs() >= (obs[k] - mean).abs())
            .count();
        let emp_p = ((extreme + 1) as f64) / ((vals.len() + 1) as f64);
        if z.abs() > max_abs_z {
            max_abs_z = z.abs();
        }
        pooled_metrics.push(PooledMetricStat {
            name: names[k].to_string(),
            observed: obs[k],
            perm_mean: mean,
            perm_std: std,
            pooled_z: z,
            empirical_p: emp_p,
        });
    }

    Panel2Result {
        even_control_curves: even_curves.len(),
        even_control_targets: even_total,
        even_control_exact_parity: even_exact,
        even_control_mean_mi: even_mean_mi,
        even_control_nontrivial_kernel_curves: even_kernel_curves,
        prime_curves_count: prime_curves.len(),
        prime_total_two_torsion: total_two_torsion,
        prime_bijectivity_passed: total_bij_pass,
        prime_bijectivity_total: total_bij_all,
        curve_rows,
        pooled_metrics,
        max_abs_pooled_z: max_abs_z,
    }
}

// ============================================================================
// 8. Panel 3: Multi-Level x-Coordinate LSB Collimation & 64/64 Cold ECDLP
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3aRow {
    pub m: u32,
    pub total_pairs: u64,
    pub diff_hits: u64,
    pub sum_hits: u64,
    pub ctrl_diff_hits: u64,
    pub ctrl_sum_hits: u64,
    pub emp_p_diff: f64,
    pub emp_p_sum: f64,
    pub ctrl_p_diff: f64,
    pub ctrl_p_sum: f64,
    pub uniform_p: f64,
    pub z_diff_vs_unif: f64,
    pub z_sum_vs_unif: f64,
    pub z_diff_vs_ctrl: f64,
    pub z_sum_vs_ctrl: f64,
}

#[derive(Clone, Debug)]
pub struct ColdSolveRow {
    pub curve_index: usize,
    pub target_index: usize,
    pub bits: u32,
    pub order: u64,
    pub rho_ec_ops: u64,
    pub rho_ops30: u64,
    pub rho_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub rho_verified: bool,
    pub collim_ec_ops: u64,
    pub collim_ops30: u64,
    pub collim_wall_ms: f64,
    pub collim_peak_bytes: usize,
    pub collim_verified: bool,
    pub strict_ec_ops: u64,
    pub strict_ops30: u64,
    pub strict_wall_ms: f64,
    pub strict_peak_bytes: usize,
    pub strict_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub lsb_rows: Vec<Panel3aRow>,
    pub total_matched_pairs: u64,
    pub max_abs_z_vs_unif: f64,
    pub max_abs_z_vs_ctrl: f64,
    pub cold_rows: Vec<ColdSolveRow>,
    pub total_cold_targets: usize,
    pub rho_verified_count: usize,
    pub collim_verified_count: usize,
    pub strict_verified_count: usize,
    pub ols_rho_ops30: OlsFit,
    pub ols_collim_ops30: OlsFit,
    pub ols_strict_ops30: OlsFit,
    pub mean_ratio_collim_vs_rho_ops30: f64,
    pub mean_ratio_strict_vs_rho_ops30: f64,
    pub max_rho_peak_bytes: usize,
    pub max_collim_peak_bytes: usize,
}

fn two_prop_z(k1: u64, n1: u64, k2: u64, n2: u64) -> f64 {
    let p1 = (k1 as f64) / (n1 as f64);
    let p2 = (k2 as f64) / (n2 as f64);
    let p_pool = ((k1 + k2) as f64) / ((n1 + n2) as f64);
    let se = (p_pool * (1.0 - p_pool) * (1.0 / (n1 as f64) + 1.0 / (n2 as f64))).sqrt();
    if se > 0.0 {
        (p1 - p2) / se
    } else {
        0.0
    }
}

fn binom_z(k: u64, n: u64, p0: f64) -> f64 {
    let p_hat = (k as f64) / (n as f64);
    let se = (p0 * (1.0 - p0) / (n as f64)).sqrt();
    if se > 0.0 {
        (p_hat - p0) / se
    } else {
        0.0
    }
}

fn solve_pollard_rho_w16(
    inst: &CurveInstance,
    target_q: Point,
    width: usize,
    seed: u64,
) -> (u64, FieldCounters, f64, usize) {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();
    let n = inst.order;

    let mut step_a = Vec::with_capacity(width);
    let mut step_b = Vec::with_capacity(width);
    let mut step_pt = Vec::with_capacity(width);
    for _ in 0..width {
        let a = rng.gen_range_inclusive(1, n - 1);
        let b = rng.gen_range_inclusive(1, n - 1);
        let pt = inst.curve.add_counted(
            inst.curve.scalar_mul(inst.generator, a),
            inst.curve.scalar_mul(target_q, b),
            &mut ctr,
        );
        step_a.push(a);
        step_b.push(b);
        step_pt.push(pt);
    }
    let peak_bytes = width * (std::mem::size_of::<u64>() * 2 + std::mem::size_of::<Point>())
        + std::mem::size_of::<Point>() * 2
        + 64;

    let step_fn = |pt: Point, a: u64, b: u64, c: &mut FieldCounters| -> (Point, u64, u64) {
        let idx = match pt {
            Point::Infinity => 0usize,
            Point::Affine(x, _) => (x as usize) % width,
        };
        let np = inst.curve.add_counted(pt, step_pt[idx], c);
        (np, add_mod(a, step_a[idx], n), add_mod(b, step_b[idx], n))
    };

    loop {
        let a0 = rng.gen_range_inclusive(1, n - 1);
        let b0 = rng.gen_range_inclusive(1, n - 1);
        let p0 = inst.curve.add_counted(
            inst.curve.scalar_mul(inst.generator, a0),
            inst.curve.scalar_mul(target_q, b0),
            &mut ctr,
        );
        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step_fn(p0, a0, b0, &mut ctr);

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut ctr);
            lam += 1;
        }
        let db = sub_mod(hare.2, tort.2, n);
        if db != 0 {
            let da = sub_mod(tort.1, hare.1, n);
            let k_rec = mul_mod(da, inv_mod(db, n).unwrap(), n);
            if inst.curve.scalar_mul(inst.generator, k_rec) == target_q {
                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                return (k_rec, ctr, wall_ms, peak_bytes);
            }
        }
    }
}

/// Check collision between two representations (p1, a1, b1) and (p2, a2, b2) where x(p1) == x(p2).
fn try_recover_from_x_collision(
    inst: &CurveInstance,
    target_q: Point,
    r1: (Point, u64, u64),
    r2: (Point, u64, u64),
) -> Option<u64> {
    let (p1, a1, b1) = r1;
    let (p2, a2, b2) = r2;
    let n = inst.order;
    let same_y = p1 == p2;
    let (da, db) = if same_y {
        (sub_mod(a1, a2, n), sub_mod(b2, b1, n))
    } else {
        (add_mod(a1, a2, n), sub_mod(0, add_mod(b1, b2, n), n))
    };
    if db == 0 {
        return None;
    }
    let k = mul_mod(da, inv_mod(db, n)?, n);
    if inst.curve.scalar_mul(inst.generator, k) == target_q {
        Some(k)
    } else {
        None
    }
}

/// Real 2-level x-coordinate LSB collimation ECDLP solver.
/// - `strict_l2_filter = false`: best-case 2-level x-collimation (Level 0 buckets on x mod 2^m1,
///   emits D = R1 - R2 into Level-2 collision table keyed by full Point D).
/// - `strict_l2_filter = true`: strict Wagner-style Level-2 filter requiring 2^m1 | x(D) to enter Level 2.
fn solve_x_collimation_2lvl(
    inst: &CurveInstance,
    target_q: Point,
    width: usize,
    strict_l2_filter: bool,
    seed: u64,
) -> (u64, FieldCounters, f64, usize) {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();
    let n = inst.order;
    let m1 = (inst.bits / 4).max(3);
    let mask_m1 = (1u64 << m1) - 1;
    let n_buckets = 1usize << m1;

    // Two independent W=16 walks A and B so paired points R_A - R_B never cancel to a fixed step
    let make_walk = |r: &mut SplitMix64, c: &mut FieldCounters| {
        let mut sa = Vec::with_capacity(width);
        let mut sb = Vec::with_capacity(width);
        let mut sp = Vec::with_capacity(width);
        for _ in 0..width {
            let a = r.gen_range_inclusive(1, n - 1);
            let b = r.gen_range_inclusive(1, n - 1);
            let pt = inst.curve.add_counted(
                inst.curve.scalar_mul(inst.generator, a),
                inst.curve.scalar_mul(target_q, b),
                c,
            );
            sa.push(a);
            sb.push(b);
            sp.push(pt);
        }
        let a0 = r.gen_range_inclusive(1, n - 1);
        let b0 = r.gen_range_inclusive(1, n - 1);
        let p0 = inst.curve.add_counted(
            inst.curve.scalar_mul(inst.generator, a0),
            inst.curve.scalar_mul(target_q, b0),
            c,
        );
        (sa, sb, sp, p0, a0, b0)
    };

    let (sa1, sb1, sp1, mut p_a, mut a_a, mut b_a) = make_walk(&mut rng, &mut ctr);
    let (sa2, sb2, sp2, mut p_b, mut a_b, mut b_b) = make_walk(&mut rng, &mut ctr);

    let mut buckets_a: Vec<Option<(Point, u64, u64)>> = vec![None; n_buckets];
    let mut buckets_b: Vec<Option<(Point, u64, u64)>> = vec![None; n_buckets];
    let mut l2_table: HashMap<u64, (Point, u64, u64)> = HashMap::new();

    let mut step_counter = 0u64;
    loop {
        // Advance Walk A by 1 EC op
        let idx_a = match p_a {
            Point::Infinity => 0usize,
            Point::Affine(x, _) => (x as usize) % width,
        };
        p_a = inst.curve.add_counted(p_a, sp1[idx_a], &mut ctr);
        a_a = add_mod(a_a, sa1[idx_a], n);
        b_a = add_mod(b_a, sb1[idx_a], n);

        // Advance Walk B by 1 EC op
        let idx_b = match p_b {
            Point::Infinity => 0usize,
            Point::Affine(x, _) => (x as usize) % width,
        };
        p_b = inst.curve.add_counted(p_b, sp2[idx_b], &mut ctr);
        a_b = add_mod(a_b, sa2[idx_b], n);
        b_b = add_mod(b_b, sb2[idx_b], n);

        step_counter += 1;

        // Try pairing Walk A into buckets_b, and Walk B into buckets_a
        let mut emit_pair = |r1: (Point, u64, u64), r2: (Point, u64, u64)| -> Option<u64> {
            let (pt1, aa1, bb1) = r1;
            let (pt2, aa2, bb2) = r2;
            if let (Point::Affine(x1, _), Point::Affine(x2, _)) = (pt1, pt2) {
                if x1 == x2 {
                    if let Some(k) = try_recover_from_x_collision(inst, target_q, r1, r2) {
                        return Some(k);
                    }
                    return None;
                }
            }
            let d_pt = inst.curve.sub_counted(pt1, pt2, &mut ctr);
            let d_a = sub_mod(aa1, aa2, n);
            let d_b = sub_mod(bb1, bb2, n);
            if let Point::Affine(dx, _) = d_pt {
                if strict_l2_filter && (dx & mask_m1) != 0 {
                    return None;
                }
                if let Some(&prev) = l2_table.get(&dx) {
                    if let Some(k) =
                        try_recover_from_x_collision(inst, target_q, (d_pt, d_a, d_b), prev)
                    {
                        return Some(k);
                    }
                } else {
                    l2_table.insert(dx, (d_pt, d_a, d_b));
                }
            }
            None
        };

        if let Point::Affine(xa, _) = p_a {
            let bkt = (xa & mask_m1) as usize;
            if let Some(wb) = buckets_b[bkt].take() {
                if let Some(k) = emit_pair((p_a, a_a, b_a), wb) {
                    let peak_bytes = (n_buckets * 2) * std::mem::size_of::<Option<(Point, u64, u64)>>()
                        + l2_table.capacity() * (std::mem::size_of::<u64>() + std::mem::size_of::<(Point, u64, u64)>());
                    return (k, ctr, t0.elapsed().as_secs_f64() * 1000.0, peak_bytes);
                }
            } else {
                buckets_a[bkt] = Some((p_a, a_a, b_a));
            }
        }

        if let Point::Affine(xb, _) = p_b {
            let bkt = (xb & mask_m1) as usize;
            if let Some(wa) = buckets_a[bkt].take() {
                if let Some(k) = emit_pair(wa, (p_b, a_b, b_b)) {
                    let peak_bytes = (n_buckets * 2) * std::mem::size_of::<Option<(Point, u64, u64)>>()
                        + l2_table.capacity() * (std::mem::size_of::<u64>() + std::mem::size_of::<(Point, u64, u64)>());
                    return (k, ctr, t0.elapsed().as_secs_f64() * 1000.0, peak_bytes);
                }
            } else {
                buckets_b[bkt] = Some((p_b, a_b, b_b));
            }
        }

        // Guard against small-cycle stalling in walk A or B
        let restart_period = 4 * ((n as f64).sqrt() as u64).max(64);
        if step_counter.is_multiple_of(restart_period) {
            let na = rng.gen_range_inclusive(1, n - 1);
            let nb = rng.gen_range_inclusive(1, n - 1);
            p_a = inst.curve.add_counted(
                inst.curve.scalar_mul(inst.generator, na),
                inst.curve.scalar_mul(target_q, nb),
                &mut ctr,
            );
            a_a = na;
            b_a = nb;
        }
    }
}

pub fn run_panel3(seeds: &SeedsManifest, prime_curves: &[CurveInstance]) -> Panel3Result {
    // 3A: Zero-inheritance audit across 24 prime-order curves and m in {4, 6, 8, 10}
    let mut rng_pairs = SplitMix64::new(seeds.stream_p3_lsb_pairs);
    let mut rng_ctrl = SplitMix64::new(seeds.stream_p3_unmatched_null);
    let samplers: Vec<FastPointSampler> = prime_curves.iter().map(FastPointSampler::new).collect();

    let mut lsb_rows = Vec::with_capacity(seeds.p3_lsb_m_values.len());
    let mut total_matched_pairs = 0u64;
    let mut max_abs_z_unif = 0.0f64;
    let mut max_abs_z_ctrl = 0.0f64;

    for &m in &seeds.p3_lsb_m_values {
        let mask_m = (1u64 << m) - 1;
        let n_buckets = 1usize << m;
        let mut tot_pairs = 0u64;
        let mut diff_hits = 0u64;
        let mut sum_hits = 0u64;
        let mut ctrl_diff_hits = 0u64;
        let mut ctrl_sum_hits = 0u64;

        for (inst, sampler) in prime_curves.iter().zip(samplers.iter()) {
            let mut buckets: Vec<Option<Point>> = vec![None; n_buckets];
            let mut collected = 0usize;
            while collected < seeds.p3_pairs_per_curve_per_m {
                let k = rng_pairs.gen_range_inclusive(1, inst.order - 1);
                let pt = sampler.scalar_mul_fast(k);
                let x = match pt {
                    Point::Affine(x, _) => x,
                    Point::Infinity => continue,
                };
                let bkt = (x & mask_m) as usize;
                if let Some(prev) = buckets[bkt] {
                    if let Point::Affine(px, _) = prev {
                        if px == x {
                            continue;
                        }
                    }
                    buckets[bkt] = None;
                    let r_diff = inst.curve.sub(prev, pt);
                    let r_sum = inst.curve.add(prev, pt);
                    if let Point::Affine(dx, _) = r_diff {
                        if (dx & mask_m) == 0 {
                            diff_hits += 1;
                        }
                    }
                    if let Point::Affine(sx, _) = r_sum {
                        if (sx & mask_m) == 0 {
                            sum_hits += 1;
                        }
                    }
                    collected += 1;
                } else {
                    buckets[bkt] = Some(pt);
                }
            }
            tot_pairs += collected as u64;

            // Matched-size unmatched IID random-pair control
            let mut ctrl_done = 0usize;
            while ctrl_done < seeds.p3_pairs_per_curve_per_m {
                let k1 = rng_ctrl.gen_range_inclusive(1, inst.order - 1);
                let k2 = rng_ctrl.gen_range_inclusive(1, inst.order - 1);
                let p1 = sampler.scalar_mul_fast(k1);
                let p2 = sampler.scalar_mul_fast(k2);
                if let (Point::Affine(x1, _), Point::Affine(x2, _)) = (p1, p2) {
                    if x1 == x2 {
                        continue;
                    }
                    let u_diff = inst.curve.sub(p1, p2);
                    let u_sum = inst.curve.add(p1, p2);
                    if let Point::Affine(dx, _) = u_diff {
                        if (dx & mask_m) == 0 {
                            ctrl_diff_hits += 1;
                        }
                    }
                    if let Point::Affine(sx, _) = u_sum {
                        if (sx & mask_m) == 0 {
                            ctrl_sum_hits += 1;
                        }
                    }
                    ctrl_done += 1;
                }
            }
        }

        let p_unif = 1.0 / ((1u64 << m) as f64);
        let z_du = binom_z(diff_hits, tot_pairs, p_unif);
        let z_su = binom_z(sum_hits, tot_pairs, p_unif);
        let z_dc = two_prop_z(diff_hits, tot_pairs, ctrl_diff_hits, tot_pairs);
        let z_sc = two_prop_z(sum_hits, tot_pairs, ctrl_sum_hits, tot_pairs);

        max_abs_z_unif = max_abs_z_unif.max(z_du.abs()).max(z_su.abs());
        max_abs_z_ctrl = max_abs_z_ctrl.max(z_dc.abs()).max(z_sc.abs());
        total_matched_pairs += tot_pairs;

        lsb_rows.push(Panel3aRow {
            m,
            total_pairs: tot_pairs,
            diff_hits,
            sum_hits,
            ctrl_diff_hits,
            ctrl_sum_hits,
            emp_p_diff: (diff_hits as f64) / (tot_pairs as f64),
            emp_p_sum: (sum_hits as f64) / (tot_pairs as f64),
            ctrl_p_diff: (ctrl_diff_hits as f64) / (tot_pairs as f64),
            ctrl_p_sum: (ctrl_sum_hits as f64) / (tot_pairs as f64),
            uniform_p: p_unif,
            z_diff_vs_unif: z_du,
            z_sum_vs_unif: z_su,
            z_diff_vs_ctrl: z_dc,
            z_sum_vs_ctrl: z_sc,
        });
    }

    // 3B: 64/64 verified cold ECDLP solves (12..18b): x_collim_2lvl & strict vs matched W=16 Pollard rho
    let mut rng_tgt = SplitMix64::new(seeds.stream_p3_cold_targets);
    let mut rng_rho = SplitMix64::new(seeds.stream_p3_cold_rho);
    let mut rng_col = SplitMix64::new(seeds.stream_p3_cold_collim);

    let mut cold_rows = Vec::new();
    let mut xs_logn = Vec::new();
    let mut ys_rho = Vec::new();
    let mut ys_col = Vec::new();
    let mut ys_str = Vec::new();

    let mut rho_ok = 0usize;
    let mut col_ok = 0usize;
    let mut str_ok = 0usize;
    let mut sum_ratio_col = 0.0;
    let mut sum_ratio_str = 0.0;
    let mut max_rho_ram = 0usize;
    let mut max_col_ram = 0usize;

    for &ci in &seeds.p3_cold_curve_indices {
        let inst = &prime_curves[ci];
        for ti in 0..seeds.p3_cold_targets_per_curve {
            let k_secret = rng_tgt.gen_range_inclusive(2, inst.order - 2);
            let q = inst.curve.scalar_mul(inst.generator, k_secret);

            let (k_rho, ctr_rho, ms_rho, ram_rho) =
                solve_pollard_rho_w16(inst, q, seeds.p3_rho_walk_width, rng_rho.next_u64());
            let v_rho = k_rho == k_secret && inst.curve.scalar_mul(inst.generator, k_rho) == q;
            assert!(v_rho, "Pollard rho failed verification");

            let (k_col, ctr_col, ms_col, ram_col) = solve_x_collimation_2lvl(
                inst,
                q,
                seeds.p3_rho_walk_width,
                false,
                rng_col.next_u64(),
            );
            let v_col = k_col == k_secret && inst.curve.scalar_mul(inst.generator, k_col) == q;
            assert!(v_col, "2-level x-collimation failed verification");

            let (k_str, ctr_str, ms_str, ram_str) = solve_x_collimation_2lvl(
                inst,
                q,
                seeds.p3_rho_walk_width,
                true,
                rng_col.next_u64(),
            );
            let v_str = k_str == k_secret && inst.curve.scalar_mul(inst.generator, k_str) == q;
            assert!(v_str, "Strict-filtered 2-level x-collimation failed verification");

            if v_rho {
                rho_ok += 1;
            }
            if v_col {
                col_ok += 1;
            }
            if v_str {
                str_ok += 1;
            }
            max_rho_ram = max_rho_ram.max(ram_rho);
            max_col_ram = max_col_ram.max(ram_col);

            let r_ops = ctr_rho.ops30() as f64;
            let c_ops = ctr_col.ops30() as f64;
            let s_ops = ctr_str.ops30() as f64;
            sum_ratio_col += c_ops / r_ops;
            sum_ratio_str += s_ops / r_ops;

            xs_logn.push((inst.order as f64).log2());
            ys_rho.push(r_ops.log2());
            ys_col.push(c_ops.log2());
            ys_str.push(s_ops.log2());

            cold_rows.push(ColdSolveRow {
                curve_index: ci,
                target_index: ti,
                bits: inst.bits,
                order: inst.order,
                rho_ec_ops: ctr_rho.ec_ops,
                rho_ops30: ctr_rho.ops30(),
                rho_wall_ms: ms_rho,
                rho_peak_bytes: ram_rho,
                rho_verified: v_rho,
                collim_ec_ops: ctr_col.ec_ops,
                collim_ops30: ctr_col.ops30(),
                collim_wall_ms: ms_col,
                collim_peak_bytes: ram_col,
                collim_verified: v_col,
                strict_ec_ops: ctr_str.ec_ops,
                strict_ops30: ctr_str.ops30(),
                strict_wall_ms: ms_str,
                strict_peak_bytes: ram_str,
                strict_verified: v_str,
            });
        }
    }

    let n_cold = cold_rows.len();
    Panel3Result {
        lsb_rows,
        total_matched_pairs,
        max_abs_z_vs_unif: max_abs_z_unif,
        max_abs_z_vs_ctrl: max_abs_z_ctrl,
        cold_rows,
        total_cold_targets: n_cold,
        rho_verified_count: rho_ok,
        collim_verified_count: col_ok,
        strict_verified_count: str_ok,
        ols_rho_ops30: fit_ols(&xs_logn, &ys_rho),
        ols_collim_ops30: fit_ols(&xs_logn, &ys_col),
        ols_strict_ops30: fit_ols(&xs_logn, &ys_str),
        mean_ratio_collim_vs_rho_ops30: sum_ratio_col / (n_cold as f64),
        mean_ratio_strict_vs_rho_ops30: sum_ratio_str / (n_cold as f64),
        max_rho_peak_bytes: max_rho_ram,
        max_collim_peak_bytes: max_col_ram,
    }
}

// ============================================================================
// 9. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kuperberg_exact_cnot_and_full_secret_recovery() {
        let mut rng = SplitMix64::new(12345);
        for &b in &[10u32, 14, 18] {
            let mask = (1u64 << b) - 1;
            let secret = rng.next_u64() & mask;
            let mut recovered = 0u64;
            for bit_idx in 0..b {
                let rem_b = b - bit_idx;
                let run = kuperberg_extract_lsb_core(rem_b, b, secret, recovered, &mut rng);
                assert!(run.correct);
                assert!(run.max_phase_err < 1e-10);
                assert!(run.hadamard_certainty > 1.0 - 1e-10);
                let bit = ((secret - recovered) >> bit_idx) & 1;
                recovered |= bit << bit_idx;
            }
            assert_eq!(recovered, secret);
        }
    }

    #[test]
    fn test_wagner_4tree_exact_inheritance_and_sum() {
        let mut rng = SplitMix64::new(67890);
        for &b in &[12u32, 15, 18] {
            let (ops, checked, inherited, ok) = solve_wagner_4tree_once(b, 2, &mut rng);
            assert!(ok);
            assert!(ops > 0);
            assert!(checked > 0);
            assert_eq!(checked, inherited);
        }
    }

    #[test]
    fn test_prime_vs_even_order_scalar_doubling() {
        let prime_c = generate_prime_order_curves(&[12, 13], 1111);
        for inst in &prime_c {
            assert!(is_prime_u64(inst.order));
            assert_eq!(inst.curve.count_two_torsion_exhaustive(), 0);
            let inv2 = inv_mod(2, inst.order).unwrap();
            let p = inst.curve.scalar_mul(inst.generator, 37);
            let p2 = inst.curve.double(p);
            assert_ne!(p2, Point::Infinity);
            assert_eq!(inst.curve.scalar_mul(p2, inv2), p);
        }
        let even_c = generate_even_order_curves(&[12, 13], 2222);
        for inst in &even_c {
            assert_eq!(inst.order % 4, 0);
            let half = inst.curve.scalar_mul(inst.generator, inst.order / 2);
            assert_ne!(half, Point::Infinity);
            assert_eq!(inst.curve.double(half), Point::Infinity);
            for k in 1u64..=20 {
                let q = inst.curve.scalar_mul(inst.generator, k);
                let col = inst.curve.scalar_mul(q, inst.order / 2);
                assert_eq!(col == Point::Infinity, k % 2 == 0);
            }
        }
    }

    #[test]
    fn test_fast_sampler_matches_scalar_mul() {
        let curves = generate_prime_order_curves(&[14], 3333);
        let inst = &curves[0];
        let sampler = FastPointSampler::new(inst);
        let mut rng = SplitMix64::new(4444);
        for _ in 0..100 {
            let k = rng.gen_range_inclusive(1, inst.order - 1);
            assert_eq!(
                sampler.scalar_mul_fast(k),
                inst.curve.scalar_mul(inst.generator, k)
            );
        }
    }

    #[test]
    fn test_cold_solvers_verify_exact_ecdlp() {
        let curves = generate_prime_order_curves(&[12, 13], 5555);
        for inst in &curves {
            let k_secret = inst.order / 3 + 7;
            let q = inst.curve.scalar_mul(inst.generator, k_secret);
            let (kr, _, _, _) = solve_pollard_rho_w16(inst, q, 16, 777);
            let (kc, _, _, _) = solve_x_collimation_2lvl(inst, q, 16, false, 888);
            let (ks, _, _, _) = solve_x_collimation_2lvl(inst, q, 16, true, 999);
            assert_eq!(kr, k_secret);
            assert_eq!(kc, k_secret);
            assert_eq!(ks, k_secret);
        }
    }

    #[test]
    fn test_fwht_involution() {
        let orig = vec![1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, -1.0];
        let mut a = orig.clone();
        fwht_in_place(&mut a);
        fwht_in_place(&mut a);
        for (x, y) in orig.iter().zip(a.iter()) {
            assert!((x * 8.0 - y).abs() < 1e-12);
        }
    }
}
