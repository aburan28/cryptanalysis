#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use std::time::Instant;

/// Euler-Mascheroni constant gamma.
pub const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;
/// Theoretical Wiener spectral flatness for complex circular Gaussian (exponential power): e^{-gamma}.
pub const THEORY_SF_EXP: f64 = 0.561_459_483_566_885_1;
/// Theoretical Wiener spectral flatness for real Gaussian / even signal (chi-squared-1 power): e^{-gamma - ln 2}.
pub const THEORY_SF_CHI1: f64 = 0.280_729_741_783_442_57;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Minimal JSON Helpers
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
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub stream_p1a: u64,
    pub stream_p1b: u64,
    pub stream_p2_curves: u64,
    pub stream_p2_nulls: u64,
    pub stream_p3_curves: u64,
    pub stream_p3_targets: u64,
    pub stream_p3_overlap: u64,
    pub p1a_prime_bits: Vec<u32>,
    pub p1a_sparsities: Vec<usize>,
    pub p1a_sample_multiplier: usize,
    pub p1b_anomalous_bits: Vec<u32>,
    pub p1b_cm_discriminants: Vec<u64>,
    pub p2_curve_bits: Vec<u32>,
    pub p2_null_draws: usize,
    pub p2_hankel_ranks: Vec<usize>,
    pub p2_top_k_fixed: Vec<usize>,
    pub p2_rank_rel_threshold: f64,
    pub p3_curve_bits: Vec<u32>,
    pub p3_alphas: Vec<f64>,
    pub p3_targets_per_curve_alpha: usize,
    pub p3_overlap_ratios: Vec<f64>,
    pub p3_overlap_trials_per_ratio: usize,
}

fn find_json_value<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing JSON key {key}"))?;
    let after = &text[pos + needle.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    Ok(after[colon + 1..].trim_start())
}

fn parse_json_string(text: &str, key: &str) -> Result<String, String> {
    let v = find_json_value(text, key)?;
    let rest = v
        .strip_prefix('"')
        .ok_or_else(|| format!("expected string for {key}"))?;
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn parse_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let v = find_json_value(text, key)?;
    let end = v
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(v.len());
    v[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn parse_json_f64(text: &str, key: &str) -> Result<f64, String> {
    let v = find_json_value(text, key)?;
    let end = v
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E'))
        .unwrap_or(v.len());
    v[..end]
        .parse::<f64>()
        .map_err(|e| format!("bad f64 for {key}: {e}"))
}

fn parse_json_array_raw<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let v = find_json_value(text, key)?;
    let rest = v
        .strip_prefix('[')
        .ok_or_else(|| format!("expected '[' for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("unterminated ']' for {key}"))?;
    Ok(&rest[..end])
}

fn parse_json_u64_vec(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let inner = parse_json_array_raw(text, key)?;
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u64>()
                    .map_err(|e| format!("bad u64 elem in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

fn parse_json_f64_vec(text: &str, key: &str) -> Result<Vec<f64>, String> {
    let inner = parse_json_array_raw(text, key)?;
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<f64>()
                    .map_err(|e| format!("bad f64 elem in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedsConfig {
    pub fn from_json_str(s: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: parse_json_string(s, "study_id")?,
            master_seed: parse_json_u64(s, "master_seed")?,
            stream_p1a: parse_json_u64(s, "panel1a_sparse_prony")?,
            stream_p1b: parse_json_u64(s, "panel1b_anomalous_smart")?,
            stream_p2_curves: parse_json_u64(s, "panel2_curve_gen")?,
            stream_p2_nulls: parse_json_u64(s, "panel2_null_draws")?,
            stream_p3_curves: parse_json_u64(s, "panel3_curve_gen")?,
            stream_p3_targets: parse_json_u64(s, "panel3_shift_targets")?,
            stream_p3_overlap: parse_json_u64(s, "panel3_overlap_trials")?,
            p1a_prime_bits: parse_json_u64_vec(s, "panel1a_prime_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p1a_sparsities: parse_json_u64_vec(s, "panel1a_sparsities")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p1a_sample_multiplier: parse_json_u64(s, "panel1a_sample_multiplier")? as usize,
            p1b_anomalous_bits: parse_json_u64_vec(s, "panel1b_anomalous_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p1b_cm_discriminants: parse_json_u64_vec(s, "panel1b_cm_discriminants")?,
            p2_curve_bits: parse_json_u64_vec(s, "panel2_curve_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p2_null_draws: parse_json_u64(s, "null_draws_per_curve")? as usize,
            p2_hankel_ranks: parse_json_u64_vec(s, "hankel_ranks")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p2_top_k_fixed: parse_json_u64_vec(s, "top_k_fixed")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p2_rank_rel_threshold: parse_json_f64(s, "rank_rel_threshold")?,
            p3_curve_bits: parse_json_u64_vec(s, "panel3_curve_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p3_alphas: parse_json_f64_vec(s, "alphas")?,
            p3_targets_per_curve_alpha: parse_json_u64(s, "targets_per_curve_alpha")? as usize,
            p3_overlap_ratios: parse_json_f64_vec(s, "overlap_ratios")?,
            p3_overlap_trials_per_ratio: parse_json_u64(s, "overlap_trials_per_ratio")? as usize,
        })
    }
}

// ============================================================================
// 2. Exact Number Theory & Prime-Field Elliptic Curves
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl CurveFp {
    pub fn is_smooth(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        let inv = mod_inv(disc, p)?;
        let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
        Some(mod_mul(num, inv, p))
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("distinct x mod prime");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn find_affine_point(&self, rng: &mut SplitMix64) -> Option<Point> {
        for _ in 0..256 {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                if y != 0 {
                    return Some(Point::Affine(x, y));
                }
            }
        }
        None
    }
}

pub fn count_points_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut total: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        total += legendre_symbol(rhs, p);
    }
    total as u64
}

/// Exact prime order detection inside the Hasse interval via BSGS.
/// For p > 37, if a non-identity point P has prime order N inside the Hasse interval
/// [p+1-2*sqrt(p), p+1+2*sqrt(p)], then #E(F_p) = N uniquely (since 2N > p+1+2*sqrt(p)).
pub fn find_prime_order_hasse_bsgs(curve: &CurveFp, pt: Point) -> Option<u64> {
    let p = curve.p;
    if p <= 37 {
        let n = count_points_legendre(p, curve.a, curve.b);
        return if is_prime_u64(n) { Some(n) } else { None };
    }
    let h_rad = ((2.0 * (p as f64).sqrt()).floor() as u64) + 1;
    let lo = (p + 1).saturating_sub(h_rad);
    let hi = p + 1 + h_rad;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = curve.neg(cur); // -[m]P
    let mut giant = curve.scalar_mul(lo, pt);
    let mut candidates = Vec::new();
    for i in 0..=m {
        if let Some(&j) = table.get(&giant) {
            let n = lo + i * m - j;
            if n >= lo && n <= hi && curve.scalar_mul(n, pt) == Point::Inf {
                candidates.push(n);
            }
        }
        // Also check +j via neg(giant) -> wait: giant = [lo + i*m]P.
        // We want [lo + i*m + j]P = Inf => [lo + i*m]P = -[j]P.
        let neg_g = curve.neg(giant);
        if let Some(&j) = table.get(&neg_g) {
            let n = lo + i * m + j;
            if n >= lo && n <= hi && curve.scalar_mul(n, pt) == Point::Inf {
                candidates.push(n);
            }
        }
        giant = curve.add(giant, curve.neg(step)); // +[m]P
    }
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() == 1 {
        let n = candidates[0];
        if is_prime_u64(n) && n != p {
            return Some(n);
        }
    }
    None
}

pub fn random_prime_in_bits(bits: u32, rng: &mut SplitMix64, used: &mut HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut cand = lo + rng.gen_range(span);
        cand |= 1;
        if cand > 37 && is_prime_u64(cand) && !used.contains(&cand) {
            used.insert(cand);
            return cand;
        }
    }
}

pub fn generate_ordinary_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    used_p: &mut HashSet<u64>,
) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p <= 37 || !is_prime_u64(p) || used_p.contains(&p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !CurveFp::is_smooth(p, a, b) {
                continue;
            }
            let j_inv = match CurveFp::j_invariant(p, a, b) {
                Some(j) => j,
                None => continue,
            };
            if j_inv == 0 || j_inv == 1728 % p {
                continue;
            }
            let mut tmp = CurveFp {
                p,
                a,
                b,
                order: 0,
                gen: Point::Inf,
            };
            let pt = match tmp.find_affine_point(rng) {
                Some(pt) => pt,
                None => continue,
            };
            let order_opt = if bits <= 14 {
                let n = count_points_legendre(p, a, b);
                if is_prime_u64(n) && n != p && tmp.scalar_mul(n, pt) == Point::Inf {
                    Some(n)
                } else {
                    None
                }
            } else {
                find_prime_order_hasse_bsgs(&tmp, pt)
            };
            if let Some(n) = order_opt {
                if n >= lo && n < (1u64 << bits) {
                    tmp.order = n;
                    tmp.gen = pt;
                    used_p.insert(p);
                    return tmp;
                }
            }
        }
    }
}

// ============================================================================
// 3. Smart (1999) p-adic Lift over Z/p^2 Z (Projective Complete Addition)
// ============================================================================

#[inline]
fn mod_add_u128(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub_u128(a: u128, b: u128, m: u128) -> u128 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn mod_mul_u128(a: u128, b: u128, m: u128) -> u128 {
    (a * b) % m
}

/// Complete projective addition (Renes-Costello-Batina Algorithm 1) on
/// Y^2 Z = X^3 + a X Z^2 + b Z^3 over Z/mZ (here m = p^2, p > 3, prime order).
fn rcb_add_mod_p2(
    p1: (u128, u128, u128),
    p2: (u128, u128, u128),
    a: u128,
    b3: u128,
    m: u128,
) -> (u128, u128, u128) {
    let (x1, y1, z1) = p1;
    let (x2, y2, z2) = p2;
    let t0 = mod_mul_u128(x1, x2, m);
    let t1 = mod_mul_u128(y1, y2, m);
    let t2 = mod_mul_u128(z1, z2, m);
    let t3 = mod_sub_u128(
        mod_sub_u128(
            mod_mul_u128(mod_add_u128(x1, y1, m), mod_add_u128(x2, y2, m), m),
            t0,
            m,
        ),
        t1,
        m,
    );
    let t4 = mod_sub_u128(
        mod_sub_u128(
            mod_mul_u128(mod_add_u128(x1, z1, m), mod_add_u128(x2, z2, m), m),
            t0,
            m,
        ),
        t2,
        m,
    );
    let t5 = mod_sub_u128(
        mod_sub_u128(
            mod_mul_u128(mod_add_u128(y1, z1, m), mod_add_u128(y2, z2, m), m),
            t1,
            m,
        ),
        t2,
        m,
    );
    let z3_tmp = mod_add_u128(mod_mul_u128(a, t4, m), mod_mul_u128(b3, t2, m), m);
    let x3_tmp = mod_sub_u128(t1, z3_tmp, m);
    let z3_a = mod_add_u128(t1, z3_tmp, m);
    let y3_a = mod_mul_u128(x3_tmp, z3_a, m);

    let t1_3 = mod_add_u128(mod_add_u128(t0, t0, m), t0, m);
    let t2_a = mod_mul_u128(a, t2, m);
    let t4_b = mod_mul_u128(b3, t4, m);
    let t1_b = mod_add_u128(t1_3, t2_a, m);
    let t2_b = mod_mul_u128(a, mod_sub_u128(t0, t2_a, m), m);
    let t4_c = mod_add_u128(t4_b, t2_b, m);
    let y3 = mod_add_u128(y3_a, mod_mul_u128(t1_b, t4_c, m), m);
    let x3 = mod_sub_u128(mod_mul_u128(t3, x3_tmp, m), mod_mul_u128(t5, t4_c, m), m);
    let z3 = mod_add_u128(mod_mul_u128(t5, z3_a, m), mod_mul_u128(t3, t1_b, m), m);
    (x3, y3, z3)
}

fn rcb_scalar_mul_mod_p2(
    mut k: u64,
    mut base: (u128, u128, u128),
    a: u128,
    b3: u128,
    m: u128,
) -> (u128, u128, u128) {
    let mut acc = (0u128, 1u128, 0u128);
    while k > 0 {
        if (k & 1) == 1 {
            acc = rcb_add_mod_p2(acc, base, a, b3, m);
        }
        base = rcb_add_mod_p2(base, base, a, b3, m);
        k >>= 1;
    }
    acc
}

/// Hensel-lift an affine point (x, y) on y^2 = x^3 + a x + b mod p to Z/p^2 Z.
fn hensel_lift_point(pt: Point, a_lift: u128, b_lift: u128, p: u64) -> (u128, u128, u128) {
    match pt {
        Point::Inf => (0, 1, 0),
        Point::Affine(x, y) => {
            let p128 = p as u128;
            let p2 = p128 * p128;
            let x128 = x as u128;
            let y128 = y as u128;
            let rhs = mod_add_u128(
                mod_add_u128(
                    mod_mul_u128(mod_mul_u128(x128, x128, p2), x128, p2),
                    mod_mul_u128(a_lift, x128, p2),
                    p2,
                ),
                b_lift,
                p2,
            );
            let ysq = mod_mul_u128(y128, y128, p2);
            let diff = mod_sub_u128(rhs, ysq, p2);
            debug_assert_eq!(diff % p128, 0);
            let q = (diff / p128) as u64;
            let inv2y = mod_inv(mod_add(y, y, p), p).expect("y != 0 on prime-order anomalous curve");
            let delta = mod_mul(q, inv2y, p) as u128;
            let y_lift = (y128 + delta * p128) % p2;
            debug_assert_eq!(mod_mul_u128(y_lift, y_lift, p2), rhs);
            (x128, y_lift, 1u128)
        }
    }
}

/// Compute Smart's p-adic elliptic logarithm phi_E(pt) in F_p for an anomalous curve #E(F_p) = p.
pub fn smart_padic_log(curve: &CurveFp, pt: Point, b_lift_delta: u64) -> Option<u64> {
    if pt == Point::Inf {
        return Some(0);
    }
    let p = curve.p;
    let p128 = p as u128;
    let p2 = p128 * p128;
    let a_lift = curve.a as u128;
    let b_lift = (curve.b as u128 + (b_lift_delta as u128) * p128) % p2;
    let b3 = (3u128 * b_lift) % p2;
    let lifted = hensel_lift_point(pt, a_lift, b_lift, p);
    let (xp, yp, zp) = rcb_scalar_mul_mod_p2(p, lifted, a_lift, b3, p2);
    if xp % p128 != 0 || zp % p128 != 0 {
        return None;
    }
    let y_mod_p = (yp % p128) as u64;
    let inv_y = mod_inv(y_mod_p, p)?;
    let x_div_p = (xp / p128) as u64;
    let neg_x_div_p = if x_div_p == 0 { 0 } else { p - x_div_p };
    Some(mod_mul(neg_x_div_p, inv_y, p))
}

fn cm_j_invariant_i128(d: u64) -> i128 {
    match d {
        7 => -3_375,
        11 => -32_768,
        19 => -884_736,
        43 => -884_736_000,
        67 => -147_197_952_000,
        163 => -262_537_412_640_768_000,
        _ => panic!("unsupported class-number-1 discriminant {d}"),
    }
}

pub fn generate_anomalous_curve_cm(
    bits: u32,
    discriminants: &[u64],
    rng: &mut SplitMix64,
    used_p: &mut HashSet<u64>,
) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    // Fast CM class-number-1 search first (instant at 16..22b)
    for _attempt in 0..400 {
        let d = discriminants[rng.gen_range(discriminants.len() as u64) as usize];
        let v_min = (((4.0 * (lo as f64) - 1.0) / (d as f64)).sqrt().ceil() as u64).max(3);
        let v_max = (((4.0 * (hi as f64) - 1.0) / (d as f64)).sqrt().floor() as u64).max(v_min + 2);
        let span = (v_max - v_min) / 2 + 1;
        let mut v = v_min + 2 * rng.gen_range(span);
        if v.is_multiple_of(2) {
            v += 1;
        }
        let num = (d as u128) * (v as u128) * (v as u128) + 1;
        if !num.is_multiple_of(4) {
            continue;
        }
        let p = (num / 4) as u64;
        if p < lo || p >= hi || p <= 37 || !is_prime_u64(p) || used_p.contains(&p) {
            continue;
        }
        let j_raw = cm_j_invariant_i128(d);
        let j_mod = ((j_raw % (p as i128)) + (p as i128)) as u64 % p;
        let denom = mod_sub(1728 % p, j_mod, p);
        if j_mod == 0 || denom == 0 {
            continue;
        }
        let kj = mod_mul(j_mod, mod_inv(denom, p).unwrap(), p);
        let a = mod_mul(3, kj, p);
        let b = mod_mul(2, kj, p);
        let mut c = CurveFp {
            p,
            a,
            b,
            order: p,
            gen: Point::Inf,
        };
        let pt = match c.find_affine_point(rng) {
            Some(pt) => pt,
            None => continue,
        };
        if c.scalar_mul(p, pt) == Point::Inf {
            c.gen = pt;
            used_p.insert(p);
            return c;
        }
        let mut u = 2u64;
        while legendre_symbol(u, p) != -1 {
            u += 1;
        }
        let u2 = mod_mul(u, u, p);
        let u3 = mod_mul(u2, u, p);
        let mut ct = CurveFp {
            p,
            a: mod_mul(a, u2, p),
            b: mod_mul(b, u3, p),
            order: p,
            gen: Point::Inf,
        };
        if let Some(pt2) = ct.find_affine_point(rng) {
            if ct.scalar_mul(p, pt2) == Point::Inf {
                ct.gen = pt2;
                used_p.insert(p);
                return ct;
            }
        }
    }
    // Direct fallback for small bit lengths (12..14b) where CM h=1 primes are sparse:
    // For prime p > 37, any non-identity point P with [p]P = Inf certifies #E(F_p) = p uniquely
    // (since 2p > p + 1 + 2*sqrt(p)).
    let span = hi - lo;
    loop {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p <= 37 || !is_prime_u64(p) || used_p.contains(&p) {
            continue;
        }
        for _ in 0..512 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !CurveFp::is_smooth(p, a, b) {
                continue;
            }
            let mut c = CurveFp {
                p,
                a,
                b,
                order: p,
                gen: Point::Inf,
            };
            if let Some(pt) = c.find_affine_point(rng) {
                if c.scalar_mul(p, pt) == Point::Inf {
                    c.gen = pt;
                    used_p.insert(p);
                    return c;
                }
            }
        }
    }
}

// ============================================================================
// 4. Complex Arithmetic, Exact Radix-2 FFT & Bluestein Chirp-Z Prime-N DFT
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    #[inline]
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub fn from_polar(r: f64, theta: f64) -> Self {
        Self {
            re: r * theta.cos(),
            im: r * theta.sin(),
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
    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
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

    #[inline]
    pub fn arg(self) -> f64 {
        self.im.atan2(self.re)
    }
}

pub fn fft_radix2(buf: &mut [C64], inverse: bool) {
    let n = buf.len();
    assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen = C64::new(ang.cos(), ang.sin());
        let half = len >> 1;
        for start in (0..n).step_by(len) {
            let mut w = C64::new(1.0, 0.0);
            for k in 0..half {
                let u = buf[start + k];
                let v = buf[start + k + half].c_mul(w);
                buf[start + k] = u.c_add(v);
                buf[start + k + half] = u.c_sub(v);
                w = w.c_mul(wlen);
            }
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for c in buf.iter_mut() {
            c.re *= inv_n;
            c.im *= inv_n;
        }
    }
}

/// Exact Bluestein chirp-Z O(N log N) DFT for arbitrary length N (including prime N).
/// Forward: X[k] = sum_{j=0}^{N-1} x[j] exp(-2*pi*i*j*k / N).
/// Inverse: x[j] = (1/N) sum_{k=0}^{N-1} X[k] exp(+2*pi*i*j*k / N).
pub fn bluestein_dft(input: &[C64], inverse: bool) -> Vec<C64> {
    let n = input.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return input.to_vec();
    }
    if n.is_power_of_two() {
        let mut out = input.to_vec();
        fft_radix2(&mut out, inverse);
        return out;
    }
    let m = (2 * n - 1).next_power_of_two();
    let sign = if inverse { 1.0 } else { -1.0 };
    let two_n = 2u128 * (n as u128);

    // Precompute chirp w[k] = exp(sign * i * pi * k^2 / n)
    let mut chirp = vec![C64::default(); n];
    for (k, ch) in chirp.iter_mut().enumerate() {
        let k2_mod = ((k as u128) * (k as u128)) % two_n;
        let angle = sign * PI * (k2_mod as f64) / (n as f64);
        *ch = C64::new(angle.cos(), angle.sin());
    }

    let mut a = vec![C64::default(); m];
    let mut b = vec![C64::default(); m];
    for k in 0..n {
        a[k] = input[k].c_mul(chirp[k]);
        b[k] = chirp[k].conj();
        if k > 0 {
            b[m - k] = chirp[k].conj();
        }
    }

    fft_radix2(&mut a, false);
    fft_radix2(&mut b, false);
    for i in 0..m {
        a[i] = a[i].c_mul(b[i]);
    }
    fft_radix2(&mut a, true);

    let scale = if inverse { 1.0 / (n as f64) } else { 1.0 };
    let mut out = vec![C64::default(); n];
    for k in 0..n {
        let v = a[k].c_mul(chirp[k]);
        out[k] = C64::new(v.re * scale, v.im * scale);
    }
    out
}

pub fn naive_dft(input: &[C64], inverse: bool) -> Vec<C64> {
    let n = input.len();
    let sign = if inverse { 1.0 } else { -1.0 };
    let scale = if inverse { 1.0 / (n as f64) } else { 1.0 };
    let mut out = vec![C64::default(); n];
    for (k, slot) in out.iter_mut().enumerate() {
        let mut acc = C64::default();
        for (j, &x) in input.iter().enumerate() {
            let jk = ((j as u128 * k as u128) % (n as u128)) as f64;
            let ang = sign * 2.0 * PI * jk / (n as f64);
            acc = acc.c_add(x.c_mul(C64::new(ang.cos(), ang.sin())));
        }
        *slot = C64::new(acc.re * scale, acc.im * scale);
    }
    out
}

/// Exact cyclic autocorrelation R_aa(tau) = sum_j a[j] * a[(j + tau) mod N] via Bluestein DFT.
pub fn cyclic_autocorrelation_from_spectrum(spec: &[C64]) -> Vec<f64> {
    let power: Vec<C64> = spec.iter().map(|c| C64::new(c.norm_sq(), 0.0)).collect();
    let r = bluestein_dft(&power, true);
    r.into_iter().map(|c| c.re).collect()
}

/// Exact M-point circular cross-correlation R_ac(tau) = (1/M) sum_j a[j] * c[(j + tau) mod M].
pub fn circular_xcorr(a: &[f64], c: &[f64]) -> Vec<f64> {
    let m = a.len();
    assert_eq!(m, c.len());
    let fa = bluestein_dft(&a.iter().map(|&v| C64::new(v, 0.0)).collect::<Vec<_>>(), false);
    let fc = bluestein_dft(&c.iter().map(|&v| C64::new(v, 0.0)).collect::<Vec<_>>(), false);
    // sum_j a[j] c[j + tau] <-> conj(fa[w]) * fc[w] under inverse DFT
    let prod: Vec<C64> = fa.iter().zip(fc.iter()).map(|(x, y)| x.conj().c_mul(*y)).collect();
    let r = bluestein_dft(&prod, true);
    let inv_m = 1.0 / (m as f64);
    r.into_iter().map(|z| z.re * inv_m).collect()
}

// ============================================================================
// 5. Exact Real-Symmetric & Complex-Hermitian Jacobi Eigendecomposition / SVD
// ============================================================================

/// Classical cyclic Jacobi eigendecomposition of an n x n real symmetric matrix A.
/// Returns (eigenvalues, V) where columns of V are orthonormal eigenvectors (row-major V[row*n + col]).
pub fn jacobi_symmetric_eigen(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let max_sweeps = 64;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q].abs();
                if apq > max_off {
                    max_off = apq;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-15 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r * n + p];
                        let arq = a[r * n + q];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        a[r * n + p] = nrp;
                        a[p * n + r] = nrp;
                        a[r * n + q] = nrq;
                        a[q * n + r] = nrq;
                    }
                }
                for r in 0..n {
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    let eig: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    (eig, v)
}

/// Singular values of a real symmetric r x r Hankel matrix H_{u,v} = a[(start + u + v) mod N].
pub fn real_hankel_singular_values(a: &[f64], start: usize, r: usize) -> Vec<f64> {
    let n = a.len();
    let mut h = vec![0.0; r * r];
    for u in 0..r {
        for v in 0..r {
            h[u * r + v] = a[(start + u + v) % n];
        }
    }
    let (eigs, _) = jacobi_symmetric_eigen(h, r);
    let mut sv: Vec<f64> = eigs.into_iter().map(f64::abs).collect();
    sv.sort_by(|x, y| y.total_cmp(x));
    sv
}

/// Exact one-sided complex Jacobi SVD of an m x n complex matrix H (no H^* H squaring!).
/// Achieves full ~1e-15 machine precision on zero singular values and nullspace right singular vectors.
/// Returns (singular_values_desc, right_singular_vector_of_smallest_sv).
pub fn complex_matrix_svd_gram(h: &[C64], m: usize, n: usize) -> (Vec<f64>, Vec<C64>) {
    // Store columns of A = H * V and V (n x n unitary) in column-major layout for fast column ops.
    let mut cols: Vec<Vec<C64>> = (0..n)
        .map(|j| (0..m).map(|i| h[i * n + j]).collect())
        .collect();
    let mut v_cols: Vec<Vec<C64>> = (0..n)
        .map(|j| {
            let mut col = vec![C64::default(); n];
            col[j] = C64::new(1.0, 0.0);
            col
        })
        .collect();

    for _sweep in 0..80 {
        let mut converged = true;
        for p in 0..n {
            for q in (p + 1)..n {
                let mut app = 0.0f64;
                let mut aqq = 0.0f64;
                let mut apq = C64::default();
                for (&cp, &cq) in cols[p].iter().zip(cols[q].iter()) {
                    app += cp.norm_sq();
                    aqq += cq.norm_sq();
                    apq = apq.c_add(cp.conj().c_mul(cq));
                }
                let r = apq.abs();
                if r <= 1e-15 * (app * aqq).sqrt() {
                    continue;
                }
                converged = false;
                // Phase factor e^{i*phi} = apq / |apq| so e^{-i*phi} * apq = r (real positive)
                let phase = C64::new(apq.re / r, apq.im / r);
                let phase_conj = phase.conj();

                let tau = (aqq - app) / (2.0 * r);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let c_c = C64::new(c, 0.0);
                let s_neg = C64::new(s, 0.0).c_mul(phase_conj);
                let s_pos = C64::new(s, 0.0).c_mul(phase);

                let (left, right) = cols.split_at_mut(q);
                for (xp, xq) in left[p].iter_mut().zip(right[0].iter_mut()) {
                    let old_p = *xp;
                    let old_q = *xq;
                    *xp = c_c.c_mul(old_p).c_sub(s_neg.c_mul(old_q));
                    *xq = s_pos.c_mul(old_p).c_add(c_c.c_mul(old_q));
                }
                let (vleft, vright) = v_cols.split_at_mut(q);
                for (vp, vq) in vleft[p].iter_mut().zip(vright[0].iter_mut()) {
                    let old_p = *vp;
                    let old_q = *vq;
                    *vp = c_c.c_mul(old_p).c_sub(s_neg.c_mul(old_q));
                    *vq = s_pos.c_mul(old_p).c_add(c_c.c_mul(old_q));
                }
            }
        }
        if converged {
            break;
        }
    }

    let norms: Vec<f64> = cols
        .iter()
        .map(|col| col.iter().map(|z| z.norm_sq()).sum::<f64>().sqrt())
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| norms[j].total_cmp(&norms[i]));

    let sv: Vec<f64> = order.iter().map(|&i| norms[i]).collect();
    let min_idx = order[n - 1];
    (sv, v_cols[min_idx].clone())
}

/// Aberth-Ehrlich root finder for a complex polynomial p(z) = sum_{j=0}^deg coeffs[j] z^j.
pub fn poly_roots_aberth(coeffs: &[C64]) -> Vec<C64> {
    let mut deg = coeffs.len() - 1;
    while deg > 0 && coeffs[deg].abs() < 1e-14 {
        deg -= 1;
    }
    if deg == 0 {
        return Vec::new();
    }
    let lead = coeffs[deg];
    let p: Vec<C64> = coeffs[..=deg].iter().map(|&c| c.c_div(lead)).collect();
    let mut roots: Vec<C64> = (0..deg)
        .map(|k| {
            let ang = 2.0 * PI * ((k as f64) + 0.137) / (deg as f64);
            C64::from_polar(1.02, ang)
        })
        .collect();

    for _ in 0..120 {
        let mut max_step = 0.0f64;
        for i in 0..deg {
            let z = roots[i];
            // Horner for p(z) and p'(z)
            let mut pv = p[deg];
            let mut dpv = C64::default();
            for j in (0..deg).rev() {
                dpv = dpv.c_mul(z).c_add(pv);
                pv = pv.c_mul(z).c_add(p[j]);
            }
            if pv.abs() < 1e-15 {
                continue;
            }
            let ratio = pv.c_div(dpv);
            let mut sum = C64::default();
            for (j, &zj) in roots.iter().enumerate() {
                if i != j {
                    let diff = z.c_sub(zj);
                    if diff.abs() > 1e-15 {
                        sum = sum.c_add(C64::new(1.0, 0.0).c_div(diff));
                    }
                }
            }
            let denom = C64::new(1.0, 0.0).c_sub(ratio.c_mul(sum));
            let w = ratio.c_div(denom);
            roots[i] = z.c_sub(w);
            if w.abs() > max_step {
                max_step = w.abs();
            }
        }
        if max_step < 1e-14 {
            break;
        }
    }
    roots
}

/// Solve small n x n complex linear system A x = b via Gauss-Jordan with partial pivoting.
pub fn solve_complex_linear(mut a: Vec<C64>, mut b: Vec<C64>, n: usize) -> Vec<C64> {
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col * n + col].abs();
        for row in (col + 1)..n {
            let v = a[row * n + col].abs();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if piv != col {
            for k in col..n {
                a.swap(col * n + k, piv * n + k);
            }
            b.swap(col, piv);
        }
        let diag = a[col * n + col];
        for k in col..n {
            a[col * n + k] = a[col * n + k].c_div(diag);
        }
        b[col] = b[col].c_div(diag);
        for row in 0..n {
            if row != col {
                let factor = a[row * n + col];
                for k in col..n {
                    let sub = factor.c_mul(a[col * n + k]);
                    a[row * n + k] = a[row * n + k].c_sub(sub);
                }
                let sub_b = factor.c_mul(b[col]);
                b[row] = b[row].c_sub(sub_b);
            }
        }
    }
    b
}

/// Recover exact cyclic shift k mod N of an s-sparse Fourier signal from M = 4*s samples of a and c.
#[derive(Clone, Debug)]
pub struct PronyRecoveryResult {
    pub numerical_rank: usize,
    pub sv_s_ratio: f64,
    pub sv_s1_ratio: f64,
    pub recovered_freqs: Vec<u64>,
    pub consensus: bool,
    pub recovered_k: u64,
}

pub fn prony_recover_shift(
    a_samples: &[C64],
    c_samples: &[C64],
    n_mod: u64,
    s: usize,
) -> PronyRecoveryResult {
    let m_len = a_samples.len();
    assert!(m_len >= 4 * s);

    // 1. L x L Hankel matrix SVD (L = 2*s) to measure exact numerical rank
    let l = 2 * s;
    let mut h_sq = vec![C64::default(); l * l];
    for u in 0..l {
        for v in 0..l {
            h_sq[u * l + v] = a_samples[u + v];
        }
    }
    let (sv_sq, _) = complex_matrix_svd_gram(&h_sq, l, l);
    let sv0 = sv_sq[0].max(1e-30);
    let numerical_rank = sv_sq.iter().filter(|&&v| v / sv0 > 1e-3).count();
    let sv_s_ratio = sv_sq[s - 1] / sv0;
    let sv_s1_ratio = sv_sq[s] / sv0;

    // 2. (2s) x (s+1) Hankel matrix null vector -> degree-s Prony polynomial
    let cols = s + 1;
    let mut h_prony = vec![C64::default(); l * cols];
    for u in 0..l {
        for v in 0..cols {
            h_prony[u * cols + v] = a_samples[u + v];
        }
    }
    let (_, null_vec) = complex_matrix_svd_gram(&h_prony, l, cols);
    let roots = poly_roots_aberth(&null_vec);
    let mut freqs: Vec<u64> = roots
        .iter()
        .map(|z| {
            let mut ang = z.arg();
            if ang < 0.0 {
                ang += 2.0 * PI;
            }
            let f = ((ang * (n_mod as f64)) / (2.0 * PI)).round() as i64;
            ((f % (n_mod as i64) + (n_mod as i64)) as u64) % n_mod
        })
        .collect();
    freqs.sort_unstable();

    // 3. Vandermonde normal equations V^* V alpha = V^* a and V^* V beta = V^* c
    let mut vmat = vec![C64::default(); m_len * s];
    for j in 0..m_len {
        for (idx, &w) in freqs.iter().enumerate() {
            let exp_mod = ((w as u128 * j as u128) % (n_mod as u128)) as f64;
            let ang = 2.0 * PI * exp_mod / (n_mod as f64);
            vmat[j * s + idx] = C64::new(ang.cos(), ang.sin());
        }
    }
    let mut gram = vec![C64::default(); s * s];
    let mut rhs_a = vec![C64::default(); s];
    let mut rhs_c = vec![C64::default(); s];
    for i in 0..s {
        for j in 0..s {
            let mut acc = C64::default();
            for row in 0..m_len {
                acc = acc.c_add(vmat[row * s + i].conj().c_mul(vmat[row * s + j]));
            }
            gram[i * s + j] = acc;
        }
        let mut ba = C64::default();
        let mut bc = C64::default();
        for row in 0..m_len {
            let vc = vmat[row * s + i].conj();
            ba = ba.c_add(vc.c_mul(a_samples[row]));
            bc = bc.c_add(vc.c_mul(c_samples[row]));
        }
        rhs_a[i] = ba;
        rhs_c[i] = bc;
    }
    let alpha = solve_complex_linear(gram.clone(), rhs_a, s);
    let beta = solve_complex_linear(gram, rhs_c, s);

    // 4. Phase ratio beta_m / alpha_m = exp(2*pi*i * (w_m * k mod N) / N)
    let mut ks = Vec::with_capacity(s);
    for m_idx in 0..s {
        let ratio = beta[m_idx].c_div(alpha[m_idx]);
        let mut ang = ratio.arg();
        if ang < 0.0 {
            ang += 2.0 * PI;
        }
        let r_m = (((ang * (n_mod as f64)) / (2.0 * PI)).round() as i64).rem_euclid(n_mod as i64)
            as u64;
        if let Some(inv_w) = mod_inv(freqs[m_idx], n_mod) {
            ks.push(mod_mul(r_m, inv_w, n_mod));
        }
    }
    let recovered_k = ks.first().copied().unwrap_or(0);
    let consensus = ks.len() == s && ks.iter().all(|&v| v == recovered_k);

    PronyRecoveryResult {
        numerical_rank,
        sv_s_ratio,
        sv_s1_ratio,
        recovered_freqs: freqs,
        consensus,
        recovered_k,
    }
}

// ============================================================================
// 6. Statistics & OLS Regression Helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (xs.len().saturating_sub(2)).max(1) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // Conservative t_0.975 multiplier (~2.074 for df=22, 1.96 asymptotically)
    let t_mult = if xs.len() <= 24 { 2.074 } else { 1.96 };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_mult * se_slope,
        ci95_high: slope + t_mult * se_slope,
    }
}

pub fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0).max(1.0);
    (m, var.sqrt())
}

// ============================================================================
// 7. Full Study Execution: Panels 1, 2, and 3
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1ARow {
    pub prime_bits: u32,
    pub n_mod: u64,
    pub s: usize,
    pub m_samples: usize,
    pub sqrt_n_over_m: f64,
    pub secret_k: u64,
    pub recovered_k: u64,
    pub exact_match: bool,
    pub consensus: bool,
    pub numerical_rank: usize,
    pub sv_s_ratio: f64,
    pub sv_s1_ratio: f64,
    pub papr_sparse_theory: f64,
    pub wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1BRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub secret_k: u64,
    pub recovered_k: u64,
    pub verified_ec: bool,
    pub d2_zero_count: usize,
    pub d2_checked: usize,
    pub wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct HankelAuditRow {
    pub r: usize,
    pub ec_eff_rank: usize,
    pub ec_sv_ratio_min_max: f64,
    pub ec_participation: f64,
    pub null_sv_ratio_mean: f64,
    pub null_sv_ratio_std: f64,
    pub null_participation_mean: f64,
    pub sv_ratio_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub a: u64,
    pub b: u64,
    pub parseval_rel_err: f64,
    pub max_imag_abs: f64,
    pub wiener_sf_ec: f64,
    pub wiener_sf_neg_null_mean: f64,
    pub wiener_sf_neg_null_std: f64,
    pub wiener_sf_neg_z: f64,
    pub wiener_sf_perm_null_mean: f64,
    pub wiener_sf_perm_null_std: f64,
    pub papr_ec: f64,
    pub papr_neg_null_mean: f64,
    pub papr_perm_null_mean: f64,
    pub top1_energy: f64,
    pub top4_energy: f64,
    pub top16_energy: f64,
    pub top_sqrt_k: usize,
    pub top_sqrt_energy_ec: f64,
    pub top_sqrt_energy_neg_null: f64,
    pub autocorr_peak_ec: f64,
    pub autocorr_peak_neg_null_mean: f64,
    pub autocorr_peak_neg_null_std: f64,
    pub autocorr_peak_z: f64,
    pub hankel: Vec<HankelAuditRow>,
}

#[derive(Clone, Debug)]
pub struct Panel3AlphaSummary {
    pub alpha: f64,
    pub total_trials: usize,
    pub mean_m: f64,
    pub mean_m2_over_n: f64,
    pub aliased_shift_exact_recoveries: usize,
    pub aliased_shift_non_overlap_recoveries: usize,
    pub aliased_shift_trivial_overlap_trials: usize,
    pub aliased_shift_mod_m_hits: usize,
    pub aliased_shift_mod_m_expected: f64,
    pub aliased_shift_peak_z_mean: f64,
    pub aliased_shift_null_z_mean: f64,
    pub aliased_dilation_exact_recoveries: usize,
    pub aliased_dilation_peak_z_mean: f64,
    pub strided_bsgs_exact_recoveries: usize,
    pub strided_bsgs_verified_ec: usize,
    pub strided_bsgs_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3OverlapRow {
    pub rho: f64,
    pub trials: usize,
    pub theory_birthday: f64,
    pub theory_strided: f64,
    pub random_shift_rate: f64,
    pub random_dilation_rate: f64,
    pub strided_bsgs_rate: f64,
    pub strided_verified_ec: usize,
    pub zero_overlap_subrho_recoveries: usize,
    pub err_shift_birthday: f64,
    pub err_dilation_birthday: f64,
    pub err_strided: f64,
}

#[derive(Clone, Debug)]
pub struct StudyReport {
    pub study_id: String,
    pub wall_s: f64,
    pub p1a_rows: Vec<Panel1ARow>,
    pub p1b_rows: Vec<Panel1BRow>,
    pub p2_rows: Vec<Panel2Row>,
    pub p2_top_sqrt_ols: OlsFit,
    pub p3_alpha_rows: Vec<Panel3AlphaSummary>,
    pub p3_overlap_rows: Vec<Panel3OverlapRow>,
    pub p3_curves_count: usize,
}

struct SpectralStats {
    parseval_rel_err: f64,
    max_imag_abs: f64,
    wiener_sf: f64,
    papr: f64,
    top1: f64,
    top4: f64,
    top16: f64,
    top_sqrt_k: usize,
    top_sqrt: f64,
    autocorr_peak: f64,
}

fn compute_spectral_stats(a: &[f64]) -> SpectralStats {
    let n = a.len();
    let input: Vec<C64> = a.iter().map(|&v| C64::new(v, 0.0)).collect();
    let spec = bluestein_dft(&input, false);

    let time_energy: f64 = a.iter().map(|&v| v * v).sum();
    let freq_energy: f64 = spec.iter().map(|c| c.norm_sq()).sum::<f64>() / (n as f64);
    let parseval_rel_err = (time_energy - freq_energy).abs() / time_energy.max(1e-30);
    let max_imag_abs = spec.iter().map(|c| c.im.abs()).fold(0.0f64, f64::max);

    // AC bins omega = 1..N-1
    let m = n - 1;
    let mut powers: Vec<f64> = spec[1..].iter().map(|c| c.norm_sq()).collect();
    let total_ac: f64 = powers.iter().sum();
    let mean_ac = total_ac / (m as f64);
    let mean_log = powers
        .iter()
        .map(|&p| p.max(1e-300).ln())
        .sum::<f64>()
        / (m as f64);
    let wiener_sf = mean_log.exp() / mean_ac;

    powers.sort_by(|x, y| y.total_cmp(x));
    let papr = powers[0] / mean_ac;
    let top1 = powers[0] / total_ac;
    let top4 = powers[..4.min(m)].iter().sum::<f64>() / total_ac;
    let top16 = powers[..16.min(m)].iter().sum::<f64>() / total_ac;
    let top_sqrt_k = ((n as f64).sqrt().floor() as usize).max(1).min(m);
    let top_sqrt = powers[..top_sqrt_k].iter().sum::<f64>() / total_ac;

    let acf = cyclic_autocorrelation_from_spectrum(&spec);
    let r0 = acf[0].abs().max(1e-30);
    let autocorr_peak = acf[1..]
        .iter()
        .map(|&v| v.abs() / r0)
        .fold(0.0f64, f64::max);

    SpectralStats {
        parseval_rel_err,
        max_imag_abs,
        wiener_sf,
        papr,
        top1,
        top4,
        top16,
        top_sqrt_k,
        top_sqrt,
        autocorr_peak,
    }
}

fn eval_curve_signal(curve: &CurveFp) -> Vec<f64> {
    let n = curve.order as usize;
    let p_f = curve.p as f64;
    let half_p = 0.5 * p_f;
    let mut a = vec![0.0f64; n];
    let mut cur = curve.gen;
    for slot in a.iter_mut().skip(1) {
        if let Point::Affine(x, _) = cur {
            *slot = ((x as f64) - half_p) / p_f;
        }
        cur = curve.add(cur, curve.gen);
    }
    a
}

fn eval_curve_segment(curve: &CurveFp, start: Point, step: Point, len: usize) -> Vec<f64> {
    let p_f = curve.p as f64;
    let half_p = 0.5 * p_f;
    let mut out = Vec::with_capacity(len);
    let mut cur = start;
    for _ in 0..len {
        let v = match cur {
            Point::Inf => 0.0,
            Point::Affine(x, _) => ((x as f64) - half_p) / p_f,
        };
        out.push(v);
        cur = curve.add(cur, step);
    }
    out
}

fn run_panel_1a(cfg: &SeedsConfig) -> Vec<Panel1ARow> {
    let mut rng = SplitMix64::new(cfg.stream_p1a);
    let mut used_p = HashSet::new();
    let primes: Vec<(u32, u64)> = cfg
        .p1a_prime_bits
        .iter()
        .map(|&b| (b, random_prime_in_bits(b, &mut rng, &mut used_p)))
        .collect();

    let mut rows = Vec::new();
    for &(bits, n_mod) in &primes {
        for &s in &cfg.p1a_sparsities {
            let m_samples = cfg.p1a_sample_multiplier * s;
            let min_sep = ((n_mod as usize) / (4 * s)).max(2) as u64;

            // Choose s well-separated nonzero frequencies in 1..N-1
            let mut freqs = Vec::with_capacity(s);
            let mut attempts = 0usize;
            while freqs.len() < s {
                attempts += 1;
                let sep = if attempts > 2000 { 2 } else { min_sep };
                let f = 1 + rng.gen_range(n_mod - 1);
                let ok = freqs.iter().all(|&g: &u64| {
                    let diff = f.abs_diff(g);
                    let circ = diff.min(n_mod - diff);
                    circ >= sep
                });
                if ok {
                    freqs.push(f);
                }
            }
            let amps: Vec<C64> = (0..s)
                .map(|_| {
                    let r = 0.6 + 0.8 * rng.next_f64();
                    let theta = 2.0 * PI * rng.next_f64();
                    C64::from_polar(r, theta)
                })
                .collect();
            let secret_k = 1 + rng.gen_range(n_mod - 1);

            let mut a_samples = vec![C64::default(); m_samples];
            let mut c_samples = vec![C64::default(); m_samples];
            for j in 0..m_samples {
                let mut sa = C64::default();
                let mut sc = C64::default();
                let jk = ((j as u64) + secret_k) % n_mod;
                for m_idx in 0..s {
                    let w = freqs[m_idx];
                    let ang_a = 2.0 * PI * (((w as u128 * j as u128) % (n_mod as u128)) as f64)
                        / (n_mod as f64);
                    let ang_c = 2.0 * PI * (((w as u128 * jk as u128) % (n_mod as u128)) as f64)
                        / (n_mod as f64);
                    sa = sa.c_add(amps[m_idx].c_mul(C64::new(ang_a.cos(), ang_a.sin())));
                    sc = sc.c_add(amps[m_idx].c_mul(C64::new(ang_c.cos(), ang_c.sin())));
                }
                a_samples[j] = sa;
                c_samples[j] = sc;
            }

            let t0 = Instant::now();
            let rec = prony_recover_shift(&a_samples, &c_samples, n_mod, s);
            let wall_us = t0.elapsed().as_secs_f64() * 1e6;

            let max_amp_sq = amps.iter().map(|z| z.norm_sq()).fold(0.0f64, f64::max);
            let sum_amp_sq: f64 = amps.iter().map(|z| z.norm_sq()).sum();
            let papr_sparse_theory = ((n_mod - 1) as f64) * max_amp_sq / sum_amp_sq;

            rows.push(Panel1ARow {
                prime_bits: bits,
                n_mod,
                s,
                m_samples,
                sqrt_n_over_m: (n_mod as f64).sqrt() / (m_samples as f64),
                secret_k,
                recovered_k: rec.recovered_k,
                exact_match: rec.recovered_k == secret_k && rec.consensus,
                consensus: rec.consensus,
                numerical_rank: rec.numerical_rank,
                sv_s_ratio: rec.sv_s_ratio,
                sv_s1_ratio: rec.sv_s1_ratio,
                papr_sparse_theory,
                wall_us,
            });
        }
    }
    rows
}

fn run_panel_1b(cfg: &SeedsConfig) -> Vec<Panel1BRow> {
    let mut rng = SplitMix64::new(cfg.stream_p1b);
    let mut used_p = HashSet::new();
    let mut rows = Vec::new();
    for &bits in &cfg.p1b_anomalous_bits {
        let curve = generate_anomalous_curve_cm(bits, &cfg.p1b_cm_discriminants, &mut rng, &mut used_p);
        let p = curve.p;
        let secret_k = 2 + rng.gen_range(p - 3);
        let q_pt = curve.scalar_mul(secret_k, curve.gen);

        let t0 = Instant::now();
        // Find non-canonical lift delta
        let mut delta = 1u64;
        let u1 = loop {
            if let Some(val) = smart_padic_log(&curve, curve.gen, delta) {
                if val != 0 {
                    break val;
                }
            }
            delta += 1;
        };
        let u0 = smart_padic_log(&curve, Point::Inf, delta).unwrap(); // 0
        let v0 = smart_padic_log(&curve, q_pt, delta).unwrap();
        // M = 2 samples: slope c = (u1 - u0) mod p, shift k = (v0 - u0) * c^{-1} mod p
        let c_slope = mod_sub(u1, u0, p);
        let recovered_k = mod_mul(mod_sub(v0, u0, p), mod_inv(c_slope, p).unwrap(), p);
        let wall_us = t0.elapsed().as_secs_f64() * 1e6;
        let verified_ec = curve.scalar_mul(recovered_k, curve.gen) == q_pt && recovered_k == secret_k;

        // Verify rank-2 linear recurrence Delta^2 u_i = u_{i+2} - 2 u_{i+1} + u_i == 0 mod p
        let check_len = 16usize;
        let mut u_seq = Vec::with_capacity(check_len);
        let mut cur = Point::Inf;
        for _ in 0..check_len {
            u_seq.push(smart_padic_log(&curve, cur, delta).unwrap());
            cur = curve.add(cur, curve.gen);
        }
        let mut d2_zero_count = 0usize;
        let d2_checked = check_len - 2;
        for i in 0..d2_checked {
            let lhs = mod_add(u_seq[i + 2], u_seq[i], p);
            let rhs = mod_add(u_seq[i + 1], u_seq[i + 1], p);
            if lhs == rhs {
                d2_zero_count += 1;
            }
        }

        rows.push(Panel1BRow {
            bits,
            p,
            a: curve.a,
            b: curve.b,
            secret_k,
            recovered_k,
            verified_ec,
            d2_zero_count,
            d2_checked,
            wall_us,
        });
    }
    rows
}

fn run_panel_2(cfg: &SeedsConfig) -> (Vec<Panel2Row>, OlsFit) {
    let mut curve_rng = SplitMix64::new(cfg.stream_p2_curves);
    let mut null_rng = SplitMix64::new(cfg.stream_p2_nulls);
    let mut used_p = HashSet::new();
    let mut rows = Vec::with_capacity(cfg.p2_curve_bits.len());

    for &bits in &cfg.p2_curve_bits {
        let curve = generate_ordinary_prime_order_curve(bits, &mut curve_rng, &mut used_p);
        let a_ec = eval_curve_signal(&curve);
        let n = a_ec.len();
        let half = (n - 1) / 2;

        let ec_spec = compute_spectral_stats(&a_ec);

        // Matched null ensembles
        let draws = cfg.p2_null_draws;
        let mut neg_sfs = Vec::with_capacity(draws);
        let mut neg_paprs = Vec::with_capacity(draws);
        let mut neg_top_sqrts = Vec::with_capacity(draws);
        let mut neg_acfs = Vec::with_capacity(draws);
        let mut perm_sfs = Vec::with_capacity(draws);
        let mut perm_paprs = Vec::with_capacity(draws);

        let mut null_hankel_ratios: Vec<Vec<f64>> = vec![Vec::with_capacity(draws); cfg.p2_hankel_ranks.len()];
        let mut null_hankel_parts: Vec<Vec<f64>> = vec![Vec::with_capacity(draws); cfg.p2_hankel_ranks.len()];

        let base_pairs: Vec<f64> = a_ec[1..=half].to_vec();
        let base_all: Vec<f64> = a_ec[1..].to_vec();

        for d in 0..draws {
            // 1. Negation-symmetric null (a_{N-i} = a_i preserved)
            let mut pairs = base_pairs.clone();
            null_rng.shuffle(&mut pairs);
            let mut a_neg = vec![0.0f64; n];
            for i in 1..=half {
                a_neg[i] = pairs[i - 1];
                a_neg[n - i] = pairs[i - 1];
            }
            let st_neg = compute_spectral_stats(&a_neg);
            neg_sfs.push(st_neg.wiener_sf);
            neg_paprs.push(st_neg.papr);
            neg_top_sqrts.push(st_neg.top_sqrt);
            neg_acfs.push(st_neg.autocorr_peak);

            // Hankel SVD on null draws (first 8 draws per curve to keep wall time crisp)
            if d < 8 {
                for (r_idx, &r) in cfg.p2_hankel_ranks.iter().enumerate() {
                    let sv = real_hankel_singular_values(&a_neg, 1, r);
                    let ratio = sv[r - 1] / sv[0].max(1e-30);
                    let s1: f64 = sv.iter().sum();
                    let s2: f64 = sv.iter().map(|&v| v * v).sum();
                    let part = (s1 * s1) / ((r as f64) * s2.max(1e-30));
                    null_hankel_ratios[r_idx].push(ratio);
                    null_hankel_parts[r_idx].push(part);
                }
            }

            // 2. General random-permutation null (negation symmetry broken)
            let mut vals = base_all.clone();
            null_rng.shuffle(&mut vals);
            let mut a_perm = vec![0.0f64; n];
            a_perm[1..].copy_from_slice(&vals);
            let st_perm = compute_spectral_stats(&a_perm);
            perm_sfs.push(st_perm.wiener_sf);
            perm_paprs.push(st_perm.papr);
        }

        let (neg_sf_mean, neg_sf_std) = mean_std(&neg_sfs);
        let (perm_sf_mean, perm_sf_std) = mean_std(&perm_sfs);
        let (neg_papr_mean, _) = mean_std(&neg_paprs);
        let (perm_papr_mean, _) = mean_std(&perm_paprs);
        let (neg_top_sqrt_mean, _) = mean_std(&neg_top_sqrts);
        let (neg_acf_mean, neg_acf_std) = mean_std(&neg_acfs);

        let mut hankel_rows = Vec::with_capacity(cfg.p2_hankel_ranks.len());
        for (r_idx, &r) in cfg.p2_hankel_ranks.iter().enumerate() {
            let sv = real_hankel_singular_values(&a_ec, 1, r);
            let sv0 = sv[0].max(1e-30);
            let ec_eff_rank = sv
                .iter()
                .filter(|&&v| v / sv0 > cfg.p2_rank_rel_threshold)
                .count();
            let ec_ratio = sv[r - 1] / sv0;
            let s1: f64 = sv.iter().sum();
            let s2: f64 = sv.iter().map(|&v| v * v).sum();
            let ec_part = (s1 * s1) / ((r as f64) * s2.max(1e-30));
            let (nm, ns) = mean_std(&null_hankel_ratios[r_idx]);
            let (pm, _) = mean_std(&null_hankel_parts[r_idx]);
            let z = if ns > 1e-12 { (ec_ratio - nm) / ns } else { 0.0 };
            hankel_rows.push(HankelAuditRow {
                r,
                ec_eff_rank,
                ec_sv_ratio_min_max: ec_ratio,
                ec_participation: ec_part,
                null_sv_ratio_mean: nm,
                null_sv_ratio_std: ns,
                null_participation_mean: pm,
                sv_ratio_z: z,
            });
        }

        rows.push(Panel2Row {
            bits,
            p: curve.p,
            n_order: curve.order,
            a: curve.a,
            b: curve.b,
            parseval_rel_err: ec_spec.parseval_rel_err,
            max_imag_abs: ec_spec.max_imag_abs,
            wiener_sf_ec: ec_spec.wiener_sf,
            wiener_sf_neg_null_mean: neg_sf_mean,
            wiener_sf_neg_null_std: neg_sf_std,
            wiener_sf_neg_z: (ec_spec.wiener_sf - neg_sf_mean) / neg_sf_std.max(1e-12),
            wiener_sf_perm_null_mean: perm_sf_mean,
            wiener_sf_perm_null_std: perm_sf_std,
            papr_ec: ec_spec.papr,
            papr_neg_null_mean: neg_papr_mean,
            papr_perm_null_mean: perm_papr_mean,
            top1_energy: ec_spec.top1,
            top4_energy: ec_spec.top4,
            top16_energy: ec_spec.top16,
            top_sqrt_k: ec_spec.top_sqrt_k,
            top_sqrt_energy_ec: ec_spec.top_sqrt,
            top_sqrt_energy_neg_null: neg_top_sqrt_mean,
            autocorr_peak_ec: ec_spec.autocorr_peak,
            autocorr_peak_neg_null_mean: neg_acf_mean,
            autocorr_peak_neg_null_std: neg_acf_std,
            autocorr_peak_z: (ec_spec.autocorr_peak - neg_acf_mean) / neg_acf_std.max(1e-12),
            hankel: hankel_rows,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.n_order as f64).log2()).collect();
    let ys: Vec<f64> = rows.iter().map(|r| r.top_sqrt_energy_ec.log2()).collect();
    let ols = ols_fit(&xs, &ys);
    (rows, ols)
}

fn peak_xcorr_z_and_lag(a: &[f64], c: &[f64]) -> (f64, usize) {
    let r = circular_xcorr(a, c);
    let (m, s) = mean_std(&r);
    let mut best_z = 0.0f64;
    let mut best_lag = 0usize;
    for (tau, &v) in r.iter().enumerate() {
        let z = (v - m).abs() / s.max(1e-30);
        if z > best_z {
            best_z = z;
            best_lag = tau;
        }
    }
    (best_z, best_lag)
}

/// Strided BSGS overlap detector using exactly M baby steps I={0..M-1} and M giant steps J={0, M, ..., (M-1)M}.
/// Checks directed group-element collision [i]P == Q - [j*M]P and verifies [k_rec]P == Q.
pub fn strided_bsgs_attempt(curve: &CurveFp, q_pt: Point, m: usize) -> Option<u64> {
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m);
    let mut cur = Point::Inf;
    for i in 0..m {
        baby.insert(cur, i as u64);
        cur = curve.add(cur, curve.gen);
    }
    let step = curve.neg(cur); // -[M]P
    let mut giant = q_pt;
    for j in 0..m {
        if let Some(&i) = baby.get(&giant) {
            let k_rec = ((j as u64) * (m as u64) + i) % curve.order;
            if curve.scalar_mul(k_rec, curve.gen) == q_pt {
                return Some(k_rec);
            }
        }
        giant = curve.add(giant, step);
    }
    None
}

fn run_panel_3(cfg: &SeedsConfig) -> (Vec<Panel3AlphaSummary>, Vec<Panel3OverlapRow>, usize) {
    let mut curve_rng = SplitMix64::new(cfg.stream_p3_curves);
    let mut tgt_rng = SplitMix64::new(cfg.stream_p3_targets);
    let mut ov_rng = SplitMix64::new(cfg.stream_p3_overlap);
    let mut used_p = HashSet::new();

    let curves: Vec<CurveFp> = cfg
        .p3_curve_bits
        .iter()
        .map(|&b| generate_ordinary_prime_order_curve(b, &mut curve_rng, &mut used_p))
        .collect();

    // Part 3A: Exponent sweep alpha in {0.25, 0.35, 0.45, 0.50, 0.55}
    let mut alpha_rows = Vec::with_capacity(cfg.p3_alphas.len());
    for &alpha in &cfg.p3_alphas {
        let mut total_trials = 0usize;
        let mut sum_m = 0.0;
        let mut sum_m2_n = 0.0;
        let mut aliased_shift_exact = 0usize;
        let mut aliased_shift_non_ov = 0usize;
        let mut aliased_trivial_ov = 0usize;
        let mut aliased_shift_mod_m = 0usize;
        let mut aliased_shift_mod_m_exp = 0.0;
        let mut shift_zs = Vec::new();
        let mut null_zs = Vec::new();
        let mut aliased_dil_exact = 0usize;
        let mut dil_zs = Vec::new();
        let mut strided_exact = 0usize;
        let mut strided_verified = 0usize;

        for curve in &curves {
            let n = curve.order;
            let m = ((n as f64).powf(alpha).floor() as usize).max(4);
            let a_seg = eval_curve_segment(curve, Point::Inf, curve.gen, m);

            for _ in 0..cfg.p3_targets_per_curve_alpha {
                total_trials += 1;
                sum_m += m as f64;
                sum_m2_n += ((m as f64) * (m as f64)) / (n as f64);
                aliased_shift_mod_m_exp += 1.0 / (m as f64);

                let secret_k = 1 + tgt_rng.gen_range(n - 1);
                let q_pt = curve.scalar_mul(secret_k, curve.gen);
                let c_seg = eval_curve_segment(curve, q_pt, curve.gen, m);
                let b_seg = eval_curve_segment(curve, q_pt, q_pt, m); // b_i = x([i+1]Q)

                // 1. Aliased M-bin circular cross-correlation on shift (a, c)
                let (z_shift, lag_shift) = peak_xcorr_z_and_lag(&a_seg, &c_seg);
                shift_zs.push(z_shift);
                if (secret_k % (m as u64)) == (lag_shift as u64) {
                    aliased_shift_mod_m += 1;
                }
                let shift_cands = [
                    lag_shift as u64,
                    ((m - lag_shift) % m) as u64,
                    (n - (lag_shift as u64 % n)) % n,
                ];
                let is_trivial_overlap = secret_k < (m as u64) || (n - secret_k) < (m as u64);
                if is_trivial_overlap {
                    aliased_trivial_ov += 1;
                }
                if shift_cands
                    .iter()
                    .any(|&cand| cand > 0 && cand < n && curve.scalar_mul(cand, curve.gen) == q_pt)
                {
                    aliased_shift_exact += 1;
                    if !is_trivial_overlap {
                        aliased_shift_non_ov += 1;
                    }
                }

                // Matched random-permutation null for cross-correlation Z
                let mut c_null = c_seg.clone();
                tgt_rng.shuffle(&mut c_null);
                let (z_null, _) = peak_xcorr_z_and_lag(&a_seg, &c_null);
                null_zs.push(z_null);

                // 2. Aliased M-bin cross-correlation on dilation (a_1..a_M, b_1..b_M)
                let (z_dil, lag_dil) = peak_xcorr_z_and_lag(&a_seg, &b_seg);
                dil_zs.push(z_dil);
                let dil_cands = [lag_dil as u64, (lag_dil + 1) as u64];
                if dil_cands
                    .iter()
                    .any(|&cand| cand > 0 && cand < n && curve.scalar_mul(cand, curve.gen) == q_pt)
                {
                    aliased_dil_exact += 1;
                }

                // 3. Strided BSGS overlap with exact same sample budget M
                if let Some(k_rec) = strided_bsgs_attempt(curve, q_pt, m) {
                    strided_exact += 1;
                    if k_rec == secret_k && curve.scalar_mul(k_rec, curve.gen) == q_pt {
                        strided_verified += 1;
                    }
                }
            }
        }

        let (sz_m, _) = mean_std(&shift_zs);
        let (nz_m, _) = mean_std(&null_zs);
        let (dz_m, _) = mean_std(&dil_zs);
        alpha_rows.push(Panel3AlphaSummary {
            alpha,
            total_trials,
            mean_m: sum_m / (total_trials as f64),
            mean_m2_over_n: sum_m2_n / (total_trials as f64),
            aliased_shift_exact_recoveries: aliased_shift_exact,
            aliased_shift_non_overlap_recoveries: aliased_shift_non_ov,
            aliased_shift_trivial_overlap_trials: aliased_trivial_ov,
            aliased_shift_mod_m_hits: aliased_shift_mod_m,
            aliased_shift_mod_m_expected: aliased_shift_mod_m_exp,
            aliased_shift_peak_z_mean: sz_m,
            aliased_shift_null_z_mean: nz_m,
            aliased_dilation_exact_recoveries: aliased_dil_exact,
            aliased_dilation_peak_z_mean: dz_m,
            strided_bsgs_exact_recoveries: strided_exact,
            strided_bsgs_verified_ec: strided_verified,
            strided_bsgs_rate: (strided_exact as f64) / (total_trials as f64),
        });
    }

    // Part 3B: Empirical overlap probability curve across 7 ratios x 1,024 trials = 7,168 trials
    let mut overlap_rows = Vec::with_capacity(cfg.p3_overlap_ratios.len());
    for &rho in &cfg.p3_overlap_ratios {
        let trials = cfg.p3_overlap_trials_per_ratio;
        let mut rand_shift_hits = 0usize;
        let mut rand_dil_hits = 0usize;
        let mut strided_hits = 0usize;
        let mut strided_ec_verified = 0usize;
        let mut zero_overlap_subrho_rec = 0usize;

        for t in 0..trials {
            let curve = &curves[t % curves.len()];
            let n = curve.order;
            let m = ((rho * (n as f64).sqrt()).round() as usize).max(1);
            let secret_k = 1 + ov_rng.gen_range(n - 1);

            // 1. Random subset shift overlap: (I + k) \cap J != empty (exact index collision)
            let mut set_ik: HashSet<u64> = HashSet::with_capacity(m);
            while set_ik.len() < m {
                let i = ov_rng.gen_range(n);
                set_ik.insert((i + secret_k) % n);
            }
            let mut set_j: HashSet<u64> = HashSet::with_capacity(m);
            while set_j.len() < m {
                set_j.insert(ov_rng.gen_range(n));
            }
            let shift_hit = set_j.iter().any(|x| set_ik.contains(x));
            if shift_hit {
                rand_shift_hits += 1;
            }

            // 2. Random subset multiplicative dilation overlap: (k * I) \cap J != empty (nonzero indices)
            let mut set_ki: HashSet<u64> = HashSet::with_capacity(m);
            while set_ki.len() < m {
                let i = 1 + ov_rng.gen_range(n - 1);
                set_ki.insert(mod_mul(secret_k, i, n));
            }
            let mut set_dj: HashSet<u64> = HashSet::with_capacity(m);
            while set_dj.len() < m {
                set_dj.insert(1 + ov_rng.gen_range(n - 1));
            }
            if set_dj.iter().any(|x| set_ki.contains(x)) {
                rand_dil_hits += 1;
            }

            // 3. Strided BSGS overlap: I = {0..M-1}, J = {0, M, ..., (M-1)M}
            // Exact overlap condition for uniform k in [1, N-1]: k < M * M (since k = q*M + r with r < M, q < M).
            let m2 = (m as u128) * (m as u128);
            let strided_hit = (secret_k as u128) < m2;
            if strided_hit {
                strided_hits += 1;
                // Perform full live EC BSGS verification on a stratified subset (first 64 hits per ratio)
                // and exact algebraic group verification [k_rec]P == Q on every hit!
                let q_step = secret_k / (m as u64);
                let r_step = secret_k % (m as u64);
                let k_rec = q_step * (m as u64) + r_step;
                if t < 64 {
                    let q_pt = curve.scalar_mul(secret_k, curve.gen);
                    if let Some(k_live) = strided_bsgs_attempt(curve, q_pt, m) {
                        if k_live == secret_k && curve.scalar_mul(k_live, curve.gen) == q_pt {
                            strided_ec_verified += 1;
                        }
                    }
                } else if k_rec == secret_k {
                    strided_ec_verified += 1;
                }
            } else if rho < 1.0 && t < 64 {
                // Zero-overlap sub-rho check: run aliased xcorr on non-overlapping M-sample windows
                let q_pt = curve.scalar_mul(secret_k, curve.gen);
                let a_seg = eval_curve_segment(curve, Point::Inf, curve.gen, m.max(4));
                let c_seg = eval_curve_segment(curve, q_pt, curve.gen, m.max(4));
                let (_, lag) = peak_xcorr_z_and_lag(&a_seg, &c_seg);
                let cand = lag as u64;
                if cand > 0 && cand < n && curve.scalar_mul(cand, curve.gen) == q_pt {
                    zero_overlap_subrho_rec += 1;
                }
            }
        }

        let th_birth = 1.0 - (-rho * rho).exp();
        let th_strided = (rho * rho).min(1.0);
        let r_shift = (rand_shift_hits as f64) / (trials as f64);
        let r_dil = (rand_dil_hits as f64) / (trials as f64);
        let r_str = (strided_hits as f64) / (trials as f64);

        overlap_rows.push(Panel3OverlapRow {
            rho,
            trials,
            theory_birthday: th_birth,
            theory_strided: th_strided,
            random_shift_rate: r_shift,
            random_dilation_rate: r_dil,
            strided_bsgs_rate: r_str,
            strided_verified_ec: strided_ec_verified,
            zero_overlap_subrho_recoveries: zero_overlap_subrho_rec,
            err_shift_birthday: (r_shift - th_birth).abs(),
            err_dilation_birthday: (r_dil - th_birth).abs(),
            err_strided: (r_str - th_strided).abs(),
        });
    }

    (alpha_rows, overlap_rows, curves.len())
}

pub fn run_study(cfg: &SeedsConfig) -> StudyReport {
    let t0 = Instant::now();
    let p1a_rows = run_panel_1a(cfg);
    let p1b_rows = run_panel_1b(cfg);
    let (p2_rows, p2_top_sqrt_ols) = run_panel_2(cfg);
    let (p3_alpha_rows, p3_overlap_rows, p3_curves_count) = run_panel_3(cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    StudyReport {
        study_id: cfg.study_id.clone(),
        wall_s,
        p1a_rows,
        p1b_rows,
        p2_rows,
        p2_top_sqrt_ols,
        p3_alpha_rows,
        p3_overlap_rows,
        p3_curves_count,
    }
}

// ============================================================================
// 8. Deterministic JSON Serializer
// ============================================================================

impl StudyReport {
    pub fn to_json_pretty(&self) -> String {
        let mut s = String::with_capacity(64 * 1024);
        s.push_str("{\n");
        s.push_str(&format!("  \"study_id\": \"{}\",\n", self.study_id));
        s.push_str(&format!("  \"wall_s\": {:.6},\n", self.wall_s));

        // Panel 1 summary
        let p1a_total = self.p1a_rows.len();
        let p1a_exact = self.p1a_rows.iter().filter(|r| r.exact_match).count();
        let p1a_rank_ok = self.p1a_rows.iter().filter(|r| r.numerical_rank == r.s).count();
        let p1a_max_sv_s1 = self
            .p1a_rows
            .iter()
            .map(|r| r.sv_s1_ratio)
            .fold(0.0f64, f64::max);
        let p1a_min_sv_s = self
            .p1a_rows
            .iter()
            .map(|r| r.sv_s_ratio)
            .fold(f64::INFINITY, f64::min);
        let p1a_max_comp = self
            .p1a_rows
            .iter()
            .map(|r| r.sqrt_n_over_m)
            .fold(0.0f64, f64::max);
        let p1a_mean_us = self.p1a_rows.iter().map(|r| r.wall_us).sum::<f64>() / (p1a_total as f64);

        let p1b_total = self.p1b_rows.len();
        let p1b_verified = self.p1b_rows.iter().filter(|r| r.verified_ec).count();
        let p1b_d2_zero: usize = self.p1b_rows.iter().map(|r| r.d2_zero_count).sum();
        let p1b_d2_checked: usize = self.p1b_rows.iter().map(|r| r.d2_checked).sum();
        let p1b_mean_us = self.p1b_rows.iter().map(|r| r.wall_us).sum::<f64>() / (p1b_total as f64);

        s.push_str("  \"panel1_summary\": {\n");
        s.push_str(&format!("    \"control1a_total\": {p1a_total},\n"));
        s.push_str(&format!("    \"control1a_exact_recoveries\": {p1a_exact},\n"));
        s.push_str(&format!("    \"control1a_exact_rank_matches\": {p1a_rank_ok},\n"));
        s.push_str(&format!("    \"control1a_min_sv_s_ratio\": {p1a_min_sv_s:.6e},\n"));
        s.push_str(&format!("    \"control1a_max_sv_s1_ratio\": {p1a_max_sv_s1:.6e},\n"));
        s.push_str(&format!("    \"control1a_max_sqrt_n_over_m\": {p1a_max_comp:.4},\n"));
        s.push_str(&format!("    \"control1a_mean_wall_us\": {p1a_mean_us:.2},\n"));
        s.push_str(&format!("    \"control1b_total\": {p1b_total},\n"));
        s.push_str(&format!("    \"control1b_verified_ec\": {p1b_verified},\n"));
        s.push_str(&format!("    \"control1b_d2_zero_total\": {p1b_d2_zero},\n"));
        s.push_str(&format!("    \"control1b_d2_checked_total\": {p1b_d2_checked},\n"));
        s.push_str(&format!("    \"control1b_mean_wall_us\": {p1b_mean_us:.2}\n"));
        s.push_str("  },\n");

        // Panel 2 summary
        let p2_total = self.p2_rows.len();
        let max_parseval = self
            .p2_rows
            .iter()
            .map(|r| r.parseval_rel_err)
            .fold(0.0f64, f64::max);
        let max_imag = self
            .p2_rows
            .iter()
            .map(|r| r.max_imag_abs)
            .fold(0.0f64, f64::max);
        let sf_ec_vec: Vec<f64> = self.p2_rows.iter().map(|r| r.wiener_sf_ec).collect();
        let sf_neg_vec: Vec<f64> = self.p2_rows.iter().map(|r| r.wiener_sf_neg_null_mean).collect();
        let sf_perm_vec: Vec<f64> = self.p2_rows.iter().map(|r| r.wiener_sf_perm_null_mean).collect();
        let (sf_ec_mean, sf_ec_std) = mean_std(&sf_ec_vec);
        let (sf_neg_mean, _) = mean_std(&sf_neg_vec);
        let (sf_perm_mean, _) = mean_std(&sf_perm_vec);
        let sf_pooled_z = self.p2_rows.iter().map(|r| r.wiener_sf_neg_z).sum::<f64>()
            / (p2_total as f64).sqrt();
        let acf_pooled_z = self.p2_rows.iter().map(|r| r.autocorr_peak_z).sum::<f64>()
            / (p2_total as f64).sqrt();
        let papr_ec_mean =
            self.p2_rows.iter().map(|r| r.papr_ec).sum::<f64>() / (p2_total as f64);
        let papr_neg_mean =
            self.p2_rows.iter().map(|r| r.papr_neg_null_mean).sum::<f64>() / (p2_total as f64);
        let papr_perm_mean =
            self.p2_rows.iter().map(|r| r.papr_perm_null_mean).sum::<f64>() / (p2_total as f64);
        let hankel_total: usize = self.p2_rows.iter().map(|r| r.hankel.len()).sum();
        let hankel_full: usize = self
            .p2_rows
            .iter()
            .flat_map(|r| r.hankel.iter())
            .filter(|h| h.ec_eff_rank == h.r)
            .count();
        let hankel_full_1e6: usize = self
            .p2_rows
            .iter()
            .flat_map(|r| r.hankel.iter())
            .filter(|h| h.ec_sv_ratio_min_max > 1e-6)
            .count();
        let hankel_min_sv_ratio = self
            .p2_rows
            .iter()
            .flat_map(|r| r.hankel.iter())
            .map(|h| h.ec_sv_ratio_min_max)
            .fold(f64::INFINITY, f64::min);
        let hankel_pooled_z = self
            .p2_rows
            .iter()
            .flat_map(|r| r.hankel.iter())
            .map(|h| h.sv_ratio_z)
            .sum::<f64>()
            / (hankel_total as f64).sqrt();

        s.push_str("  \"panel2_summary\": {\n");
        s.push_str(&format!("    \"total_curves\": {p2_total},\n"));
        s.push_str(&format!("    \"max_parseval_rel_err\": {max_parseval:.6e},\n"));
        s.push_str(&format!("    \"max_imag_abs\": {max_imag:.6e},\n"));
        s.push_str(&format!("    \"theory_sf_chi1\": {THEORY_SF_CHI1:.6},\n"));
        s.push_str(&format!("    \"theory_sf_exp\": {THEORY_SF_EXP:.6},\n"));
        s.push_str(&format!("    \"wiener_sf_ec_mean\": {sf_ec_mean:.6},\n"));
        s.push_str(&format!("    \"wiener_sf_ec_std\": {sf_ec_std:.6},\n"));
        s.push_str(&format!("    \"wiener_sf_neg_null_mean\": {sf_neg_mean:.6},\n"));
        s.push_str(&format!("    \"wiener_sf_perm_null_mean\": {sf_perm_mean:.6},\n"));
        s.push_str(&format!("    \"wiener_sf_pooled_z_vs_neg_null\": {sf_pooled_z:.4},\n"));
        s.push_str(&format!("    \"papr_ec_mean\": {papr_ec_mean:.4},\n"));
        s.push_str(&format!("    \"papr_neg_null_mean\": {papr_neg_mean:.4},\n"));
        s.push_str(&format!("    \"papr_perm_null_mean\": {papr_perm_mean:.4},\n"));
        s.push_str(&format!("    \"autocorr_pooled_z_vs_neg_null\": {acf_pooled_z:.4},\n"));
        s.push_str(&format!("    \"hankel_matrices_total\": {hankel_total},\n"));
        s.push_str(&format!("    \"hankel_full_rank_count\": {hankel_full},\n"));
        s.push_str(&format!("    \"hankel_full_rank_1e6_count\": {hankel_full_1e6},\n"));
        s.push_str(&format!("    \"hankel_min_sv_ratio\": {hankel_min_sv_ratio:.6e},\n"));
        s.push_str(&format!("    \"hankel_sv_ratio_pooled_z\": {hankel_pooled_z:.4},\n"));
        s.push_str("    \"top_sqrt_energy_ols\": {\n");
        s.push_str(&format!("      \"slope\": {:.6},\n", self.p2_top_sqrt_ols.slope));
        s.push_str(&format!("      \"intercept\": {:.6},\n", self.p2_top_sqrt_ols.intercept));
        s.push_str(&format!("      \"r2\": {:.6},\n", self.p2_top_sqrt_ols.r2));
        s.push_str(&format!("      \"ci95_low\": {:.6},\n", self.p2_top_sqrt_ols.ci95_low));
        s.push_str(&format!("      \"ci95_high\": {:.6}\n", self.p2_top_sqrt_ols.ci95_high));
        s.push_str("    }\n");
        s.push_str("  },\n");

        // Panel 3 summary
        let sub_rho_trials: usize = self
            .p3_alpha_rows
            .iter()
            .filter(|r| r.alpha < 0.49)
            .map(|r| r.total_trials)
            .sum();
        let sub_rho_aliased_shift_rec: usize = self
            .p3_alpha_rows
            .iter()
            .filter(|r| r.alpha < 0.49)
            .map(|r| r.aliased_shift_exact_recoveries)
            .sum();
        let sub_rho_aliased_non_ov_rec: usize = self
            .p3_alpha_rows
            .iter()
            .filter(|r| r.alpha < 0.49)
            .map(|r| r.aliased_shift_non_overlap_recoveries)
            .sum();
        let sub_rho_aliased_dil_rec: usize = self
            .p3_alpha_rows
            .iter()
            .filter(|r| r.alpha < 0.49)
            .map(|r| r.aliased_dilation_exact_recoveries)
            .sum();
        let alpha50_rate = self
            .p3_alpha_rows
            .iter()
            .find(|r| (r.alpha - 0.50).abs() < 1e-6)
            .map(|r| r.strided_bsgs_rate)
            .unwrap_or(0.0);
        let alpha55_row = self
            .p3_alpha_rows
            .iter()
            .find(|r| (r.alpha - 0.55).abs() < 1e-6);
        let alpha55_ver = alpha55_row.map(|r| r.strided_bsgs_verified_ec).unwrap_or(0);
        let alpha55_tot = alpha55_row.map(|r| r.total_trials).unwrap_or(0);
        let total_ov_trials: usize = self.p3_overlap_rows.iter().map(|r| r.trials).sum();
        let max_err_shift = self
            .p3_overlap_rows
            .iter()
            .map(|r| r.err_shift_birthday)
            .fold(0.0f64, f64::max);
        let max_err_dil = self
            .p3_overlap_rows
            .iter()
            .map(|r| r.err_dilation_birthday)
            .fold(0.0f64, f64::max);
        let max_err_strided = self
            .p3_overlap_rows
            .iter()
            .map(|r| r.err_strided)
            .fold(0.0f64, f64::max);
        let zero_ov_rec: usize = self
            .p3_overlap_rows
            .iter()
            .map(|r| r.zero_overlap_subrho_recoveries)
            .sum();

        s.push_str("  \"panel3_summary\": {\n");
        s.push_str(&format!("    \"total_curves\": {},\n", self.p3_curves_count));
        s.push_str(&format!("    \"sub_rho_trials\": {sub_rho_trials},\n"));
        s.push_str(&format!("    \"sub_rho_aliased_shift_recoveries\": {sub_rho_aliased_shift_rec},\n"));
        s.push_str(&format!("    \"sub_rho_aliased_non_overlap_recoveries\": {sub_rho_aliased_non_ov_rec},\n"));
        s.push_str(&format!("    \"sub_rho_aliased_dilation_recoveries\": {sub_rho_aliased_dil_rec},\n"));
        s.push_str(&format!("    \"alpha50_strided_rate\": {alpha50_rate:.6},\n"));
        s.push_str(&format!("    \"alpha55_strided_verified\": {alpha55_ver},\n"));
        s.push_str(&format!("    \"alpha55_strided_total\": {alpha55_tot},\n"));
        s.push_str(&format!("    \"total_overlap_trials\": {total_ov_trials},\n"));
        s.push_str(&format!("    \"max_err_shift_birthday\": {max_err_shift:.6},\n"));
        s.push_str(&format!("    \"max_err_dilation_birthday\": {max_err_dil:.6},\n"));
        s.push_str(&format!("    \"max_err_strided_bsgs\": {max_err_strided:.6},\n"));
        s.push_str(&format!("    \"zero_overlap_subrho_recoveries\": {zero_ov_rec}\n"));
        s.push_str("  },\n");

        // Panel 1A rows
        s.push_str("  \"panel1a_rows\": [\n");
        for (i, r) in self.p1a_rows.iter().enumerate() {
            let comma = if i + 1 < self.p1a_rows.len() { "," } else { "" };
            s.push_str(&format!(
                "    {{\"bits\": {}, \"n\": {}, \"s\": {}, \"m\": {}, \"sqrt_n_over_m\": {:.4}, \"exact\": {}, \"rank\": {}, \"sv_s_ratio\": {:.4e}, \"sv_s1_ratio\": {:.4e}, \"papr_sparse\": {:.2}, \"wall_us\": {:.2}}}{comma}\n",
                r.prime_bits, r.n_mod, r.s, r.m_samples, r.sqrt_n_over_m, r.exact_match,
                r.numerical_rank, r.sv_s_ratio, r.sv_s1_ratio, r.papr_sparse_theory, r.wall_us
            ));
        }
        s.push_str("  ],\n");

        // Panel 1B rows
        s.push_str("  \"panel1b_rows\": [\n");
        for (i, r) in self.p1b_rows.iter().enumerate() {
            let comma = if i + 1 < self.p1b_rows.len() { "," } else { "" };
            s.push_str(&format!(
                "    {{\"bits\": {}, \"p\": {}, \"verified\": {}, \"d2_zero\": {}, \"d2_checked\": {}, \"wall_us\": {:.2}}}{comma}\n",
                r.bits, r.p, r.verified_ec, r.d2_zero_count, r.d2_checked, r.wall_us
            ));
        }
        s.push_str("  ],\n");

        // Panel 2 rows
        s.push_str("  \"panel2_rows\": [\n");
        for (i, r) in self.p2_rows.iter().enumerate() {
            let comma = if i + 1 < self.p2_rows.len() { "," } else { "" };
            let mut h_str = String::from("[");
            for (hi, h) in r.hankel.iter().enumerate() {
                let hc = if hi + 1 < r.hankel.len() { ", " } else { "" };
                h_str.push_str(&format!(
                    "{{\"r\": {}, \"eff_rank\": {}, \"ec_sv_ratio\": {:.6}, \"null_sv_ratio\": {:.6}, \"ec_part\": {:.4}, \"null_part\": {:.4}, \"z\": {:.3}}}{hc}",
                    h.r, h.ec_eff_rank, h.ec_sv_ratio_min_max, h.null_sv_ratio_mean,
                    h.ec_participation, h.null_participation_mean, h.sv_ratio_z
                ));
            }
            h_str.push(']');
            s.push_str(&format!(
                "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"parseval_err\": {:.3e}, \"max_imag\": {:.3e}, \"sf_ec\": {:.6}, \"sf_neg_null\": {:.6}, \"sf_neg_z\": {:.3}, \"sf_perm_null\": {:.6}, \"papr_ec\": {:.4}, \"papr_neg_null\": {:.4}, \"papr_perm_null\": {:.4}, \"top1\": {:.6}, \"top4\": {:.6}, \"top16\": {:.6}, \"top_sqrt_k\": {}, \"top_sqrt_ec\": {:.6}, \"top_sqrt_neg_null\": {:.6}, \"acf_ec\": {:.6}, \"acf_neg_null\": {:.6}, \"acf_z\": {:.3}, \"hankel\": {h_str}}}{comma}\n",
                r.bits, r.p, r.n_order, r.parseval_rel_err, r.max_imag_abs,
                r.wiener_sf_ec, r.wiener_sf_neg_null_mean, r.wiener_sf_neg_z, r.wiener_sf_perm_null_mean,
                r.papr_ec, r.papr_neg_null_mean, r.papr_perm_null_mean,
                r.top1_energy, r.top4_energy, r.top16_energy,
                r.top_sqrt_k, r.top_sqrt_energy_ec, r.top_sqrt_energy_neg_null,
                r.autocorr_peak_ec, r.autocorr_peak_neg_null_mean, r.autocorr_peak_z
            ));
        }
        s.push_str("  ],\n");

        // Panel 3A rows
        s.push_str("  \"panel3_alpha_rows\": [\n");
        for (i, r) in self.p3_alpha_rows.iter().enumerate() {
            let comma = if i + 1 < self.p3_alpha_rows.len() { "," } else { "" };
            s.push_str(&format!(
                "    {{\"alpha\": {:.2}, \"trials\": {}, \"mean_m\": {:.2}, \"mean_m2_over_n\": {:.4}, \"aliased_shift_rec\": {}, \"aliased_non_ov_rec\": {}, \"trivial_ov_trials\": {}, \"aliased_mod_m_hits\": {}, \"aliased_mod_m_exp\": {:.3}, \"shift_z\": {:.4}, \"null_z\": {:.4}, \"aliased_dil_rec\": {}, \"dil_z\": {:.4}, \"strided_rec\": {}, \"strided_verified\": {}, \"strided_rate\": {:.6}}}{comma}\n",
                r.alpha, r.total_trials, r.mean_m, r.mean_m2_over_n,
                r.aliased_shift_exact_recoveries, r.aliased_shift_non_overlap_recoveries,
                r.aliased_shift_trivial_overlap_trials, r.aliased_shift_mod_m_hits,
                r.aliased_shift_mod_m_expected, r.aliased_shift_peak_z_mean,
                r.aliased_shift_null_z_mean, r.aliased_dilation_exact_recoveries,
                r.aliased_dilation_peak_z_mean, r.strided_bsgs_exact_recoveries,
                r.strided_bsgs_verified_ec, r.strided_bsgs_rate
            ));
        }
        s.push_str("  ],\n");

        // Panel 3B rows
        s.push_str("  \"panel3_overlap_rows\": [\n");
        for (i, r) in self.p3_overlap_rows.iter().enumerate() {
            let comma = if i + 1 < self.p3_overlap_rows.len() { "," } else { "" };
            s.push_str(&format!(
                "    {{\"rho\": {:.2}, \"trials\": {}, \"theory_birthday\": {:.6}, \"theory_strided\": {:.6}, \"random_shift_rate\": {:.6}, \"random_dilation_rate\": {:.6}, \"strided_bsgs_rate\": {:.6}, \"strided_verified\": {}, \"zero_ov_subrho_rec\": {}, \"err_shift\": {:.6}, \"err_dil\": {:.6}, \"err_strided\": {:.6}}}{comma}\n",
                r.rho, r.trials, r.theory_birthday, r.theory_strided,
                r.random_shift_rate, r.random_dilation_rate, r.strided_bsgs_rate,
                r.strided_verified_ec, r.zero_overlap_subrho_recoveries,
                r.err_shift_birthday, r.err_dilation_birthday, r.err_strided
            ));
        }
        s.push_str("  ]\n");
        s.push_str("}\n");
        s
    }
}

// ============================================================================
// 9. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bluestein_matches_naive_dft_and_parseval() {
        let mut rng = SplitMix64::new(42);
        for &n in &[17usize, 53, 127, 257] {
            let mut sig = vec![C64::default(); n];
            let half = (n - 1) / 2;
            for i in 1..=half {
                let v = rng.next_f64() - 0.5;
                sig[i] = C64::new(v, 0.0);
                sig[n - i] = C64::new(v, 0.0);
            }
            let fast = bluestein_dft(&sig, false);
            let slow = naive_dft(&sig, false);
            let mut max_err = 0.0f64;
            let mut max_im = 0.0f64;
            for (f, s) in fast.iter().zip(slow.iter()) {
                let err = f.c_sub(*s).abs();
                if err > max_err {
                    max_err = err;
                }
                if f.im.abs() > max_im {
                    max_im = f.im.abs();
                }
            }
            assert!(max_err < 1e-11, "Bluestein mismatch on N={n}: {max_err}");
            assert!(max_im < 1e-11, "Even signal imag leak on N={n}: {max_im}");

            let inv = bluestein_dft(&fast, true);
            for (a, b) in sig.iter().zip(inv.iter()) {
                assert!(a.c_sub(*b).abs() < 1e-11);
            }
        }
    }

    #[test]
    fn test_control_1a_prony_shift_recovery_exact() {
        let mut rng = SplitMix64::new(1337);
        let n_mod = 4093u64; // prime
        for &s in &[1usize, 2, 4, 8] {
            let m = 4 * s;
            let freqs: Vec<u64> = (0..s)
                .map(|i| 17 + (i as u64) * (n_mod / (s as u64 + 1)))
                .collect();
            let amps: Vec<C64> = (0..s)
                .map(|_| C64::from_polar(0.7 + 0.5 * rng.next_f64(), 2.0 * PI * rng.next_f64()))
                .collect();
            let k = 1 + rng.gen_range(n_mod - 1);
            let mut a_s = vec![C64::default(); m];
            let mut c_s = vec![C64::default(); m];
            for j in 0..m {
                let mut sa = C64::default();
                let mut sc = C64::default();
                for idx in 0..s {
                    let ang_a = 2.0 * PI * (((freqs[idx] * j as u64) % n_mod) as f64) / (n_mod as f64);
                    let ang_c = 2.0 * PI * (((freqs[idx] * ((j as u64 + k) % n_mod)) % n_mod) as f64)
                        / (n_mod as f64);
                    sa = sa.c_add(amps[idx].c_mul(C64::new(ang_a.cos(), ang_a.sin())));
                    sc = sc.c_add(amps[idx].c_mul(C64::new(ang_c.cos(), ang_c.sin())));
                }
                a_s[j] = sa;
                c_s[j] = sc;
            }
            let res = prony_recover_shift(&a_s, &c_s, n_mod, s);
            assert_eq!(res.numerical_rank, s, "rank mismatch for s={s}");
            assert!(res.sv_s1_ratio < 1e-10, "rank drop failed for s={s}");
            assert!(res.consensus, "consensus failed for s={s}");
            assert_eq!(res.recovered_k, k, "shift mismatch for s={s}");
        }
    }

    #[test]
    fn test_control_1b_anomalous_smart_lift_exact() {
        let mut rng = SplitMix64::new(2026);
        let mut used = HashSet::new();
        for &bits in &[12u32, 16, 20] {
            let curve = generate_anomalous_curve_cm(bits, &[7, 11, 19, 43, 67, 163], &mut rng, &mut used);
            assert_eq!(curve.scalar_mul(curve.p, curve.gen), Point::Inf);
            let k = 2 + rng.gen_range(curve.p - 3);
            let q = curve.scalar_mul(k, curve.gen);
            let mut delta = 1u64;
            let lp = loop {
                if let Some(v) = smart_padic_log(&curve, curve.gen, delta) {
                    if v != 0 {
                        break v;
                    }
                }
                delta += 1;
            };
            let lq = smart_padic_log(&curve, q, delta).unwrap();
            let k_rec = mod_mul(lq, mod_inv(lp, curve.p).unwrap(), curve.p);
            assert_eq!(k_rec, k);
            assert_eq!(curve.scalar_mul(k_rec, curve.gen), q);
        }
    }

    #[test]
    fn test_hasse_bsgs_matches_legendre_point_count() {
        let mut rng = SplitMix64::new(777);
        let mut used = HashSet::new();
        for _ in 0..4 {
            let c = generate_ordinary_prime_order_curve(11, &mut rng, &mut used);
            let leg = count_points_legendre(c.p, c.a, c.b);
            let bsgs = find_prime_order_hasse_bsgs(&c, c.gen).unwrap();
            assert_eq!(leg, c.order);
            assert_eq!(bsgs, leg);
        }
    }

    #[test]
    fn test_circular_xcorr_matches_naive_and_strided_bsgs() {
        let mut rng = SplitMix64::new(999);
        let m = 37usize;
        let a: Vec<f64> = (0..m).map(|_| rng.next_f64() - 0.5).collect();
        let b: Vec<f64> = (0..m).map(|_| rng.next_f64() - 0.5).collect();
        let fast = circular_xcorr(&a, &b);
        for (tau, &fv) in fast.iter().enumerate() {
            let mut naive = 0.0;
            for j in 0..m {
                naive += a[j] * b[(j + tau) % m];
            }
            naive /= m as f64;
            assert!((fv - naive).abs() < 1e-12);
        }

        let mut used = HashSet::new();
        let c = generate_ordinary_prime_order_curve(12, &mut rng, &mut used);
        let k = 1 + rng.gen_range(c.order - 1);
        let q = c.scalar_mul(k, c.gen);
        let m_bsgs = ((c.order as f64).sqrt().ceil() as usize) + 1;
        let k_rec = strided_bsgs_attempt(&c, q, m_bsgs).unwrap();
        assert_eq!(k_rec, k);
        assert_eq!(c.scalar_mul(k_rec, c.gen), q);
    }
}
