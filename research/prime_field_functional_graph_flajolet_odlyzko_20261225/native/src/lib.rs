#![forbid(unsafe_code)]

use std::collections::HashSet;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::time::Instant;

const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;
const INV_E: f64 = 0.367_879_441_171_442_33;

// ============================================================================
// Deterministic PRNG (SplitMix64) & Coordinate Hashing
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        mix64(self.state)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        if bound == 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let v = self.next_u64();
            if v >= threshold {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
pub fn hash_point_xy(seed: u64, pt: Point) -> u64 {
    match pt {
        Point::Inf => mix64(seed ^ 0xa5a5_5a5a_f0f0_0f0f),
        Point::Affine(x, y) => {
            let h1 = mix64(seed ^ x.wrapping_mul(0x9e37_79b9_7f4a_7c15));
            mix64(h1 ^ y.wrapping_mul(0x517c_c1b7_2722_0a95))
        }
    }
}

#[inline]
pub fn hash_point_x_only(seed: u64, pt: Point) -> u64 {
    match pt {
        Point::Inf => mix64(seed ^ 0x3c3c_c3c3_0f0f_f0f0),
        Point::Affine(x, _) => mix64(seed ^ x.wrapping_mul(0x9e37_79b9_7f4a_7c15)),
    }
}

// ============================================================================
// Seed Manifest Parsing (Zero-Dependency)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1_curve_gen: u64,
    pub panel1b_squaring_primes: u64,
    pub panel1c_random_maps: u64,
    pub panel2_r_adding_walks: u64,
    pub panel3_graph_walks: u64,
    pub panel3_cold_curves: u64,
    pub panel3_cold_targets: u64,
    pub panel3_cold_walks: u64,
    pub panel12_curve_bits: Vec<u32>,
    pub panel1b_prime_bits: Vec<u32>,
    pub panel1b_min_two_adicity: u32,
    pub panel1c_random_reps_per_curve: usize,
    pub panel2_r_values: Vec<usize>,
    pub panel2_reps_per_curve_r: usize,
    pub panel3_graph_reps_per_curve: usize,
    pub panel3_skew_heavy_p0: f64,
    pub panel3_skew_extreme_p0: f64,
    pub panel3_cold_curve_bits: Vec<u32>,
    pub panel3_cold_targets_per_curve: usize,
}

fn find_json_value_slice<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let after_key = &text[pos + needle.len()..];
    let colon = after_key
        .find(':')
        .ok_or_else(|| format!("missing colon for {key}"))?;
    Ok(after_key[colon + 1..].trim_start())
}

fn parse_json_string(text: &str, key: &str) -> Result<String, String> {
    let s = find_json_value_slice(text, key)?;
    let rest = s
        .strip_prefix('"')
        .ok_or_else(|| format!("expected string for {key}"))?;
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn parse_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let s = find_json_value_slice(text, key)?;
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn parse_json_f64(text: &str, key: &str) -> Result<f64, String> {
    let s = find_json_value_slice(text, key)?;
    let end = s
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E' || c == '+'))
        .unwrap_or(s.len());
    s[..end]
        .parse::<f64>()
        .map_err(|e| format!("bad f64 for {key}: {e}"))
}

fn parse_json_u32_vec(text: &str, key: &str) -> Result<Vec<u32>, String> {
    let s = find_json_value_slice(text, key)?;
    let rest = s
        .strip_prefix('[')
        .ok_or_else(|| format!("expected '[' for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &rest[..end];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u32>()
                    .map_err(|e| format!("bad u32 in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedManifest {
    pub fn parse(text: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: parse_json_string(text, "study_id")?,
            master_seed: parse_json_u64(text, "master_seed")?,
            panel1_curve_gen: parse_json_u64(text, "panel1_curve_gen")?,
            panel1b_squaring_primes: parse_json_u64(text, "panel1b_squaring_primes")?,
            panel1c_random_maps: parse_json_u64(text, "panel1c_random_maps")?,
            panel2_r_adding_walks: parse_json_u64(text, "panel2_r_adding_walks")?,
            panel3_graph_walks: parse_json_u64(text, "panel3_graph_walks")?,
            panel3_cold_curves: parse_json_u64(text, "panel3_cold_curves")?,
            panel3_cold_targets: parse_json_u64(text, "panel3_cold_targets")?,
            panel3_cold_walks: parse_json_u64(text, "panel3_cold_walks")?,
            panel12_curve_bits: parse_json_u32_vec(text, "panel12_curve_bits")?,
            panel1b_prime_bits: parse_json_u32_vec(text, "panel1b_prime_bits")?,
            panel1b_min_two_adicity: parse_json_u64(text, "panel1b_min_two_adicity")? as u32,
            panel1c_random_reps_per_curve: parse_json_u64(text, "panel1c_random_reps_per_curve")?
                as usize,
            panel2_r_values: parse_json_u32_vec(text, "panel2_r_values")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel2_reps_per_curve_r: parse_json_u64(text, "panel2_reps_per_curve_r")? as usize,
            panel3_graph_reps_per_curve: parse_json_u64(text, "panel3_graph_reps_per_curve")?
                as usize,
            panel3_skew_heavy_p0: parse_json_f64(text, "panel3_skew_heavy_p0")?,
            panel3_skew_extreme_p0: parse_json_f64(text, "panel3_skew_extreme_p0")?,
            panel3_cold_curve_bits: parse_json_u32_vec(text, "panel3_cold_curve_bits")?,
            panel3_cold_targets_per_curve: parse_json_u64(text, "panel3_cold_targets_per_curve")?
                as usize,
        })
    }
}

// ============================================================================
// Exact Number Theory & Prime-Field Elliptic Curves
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % m as u128) as u64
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
    ((a as u128 * b as u128) % m as u128) as u64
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

pub fn inv_mod(a: u64, m: u64) -> u64 {
    assert!(a > 0 && a < m, "inv_mod requires 0 < a < m");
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
    assert_eq!(r, 1, "not invertible mod m");
    if t < 0 {
        t += m as i128;
    }
    t as u64
}

pub fn is_prime(n: u64) -> bool {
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
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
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

#[inline]
pub fn jacobi(mut a: u64, mut n: u64) -> i64 {
    debug_assert!(n & 1 == 1 && n > 1);
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut result = 1i64;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if tz & 1 == 1 {
            let n_mod8 = n & 7;
            if n_mod8 == 3 || n_mod8 == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if jacobi(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let s = (p - 1).trailing_zeros();
    let q = (p - 1) >> s;
    let mut z = 2u64;
    while jacobi(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

pub fn mult_order(base: u64, mod_n: u64) -> u64 {
    let mut x = base % mod_n;
    let mut k = 1u64;
    while x != 1 {
        x = mul_mod(x, base, mod_n);
        k += 1;
    }
    k
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub gen: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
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

    /// Canonical representative for E(F_p)/{+-1}: y <= p - y.
    /// Returns (canonical_point, flipped_sign).
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Affine(x, y) => {
                let ny = if y == 0 { 0 } else { self.p - y };
                if y <= ny {
                    (Point::Affine(x, y), false)
                } else {
                    (Point::Affine(x, ny), true)
                }
            }
        }
    }

    #[inline]
    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let num = add_mod(mul_mod(3, mul_mod(x, x, self.p), self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x, self.p), x, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p1);
                    }
                    return Point::Inf;
                }
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn double_fast(&self, pt: Point, inv_tab: &[u64]) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let num = add_mod(mul_mod(3, mul_mod(x, x, self.p), self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let lam = mul_mod(num, inv_tab[den as usize], self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x, self.p), x, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add_fast(&self, p1: Point, p2: Point, inv_tab: &[u64]) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_fast(p1, inv_tab);
                    }
                    return Point::Inf;
                }
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let lam = mul_mod(num, inv_tab[den as usize], self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total: i64 = 1; // point at infinity
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            total += 1 + jacobi(rhs, p);
        }
        total as u64
    }

    pub fn find_generator(p: u64, a: u64, b: u64, order: u64) -> Point {
        let tmp = Curve {
            p,
            a,
            b,
            order,
            bits: 64 - p.leading_zeros(),
            gen: Point::Inf,
        };
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            if let Some(y) = sqrt_mod_prime(rhs, p) {
                let g = Point::Affine(x, y);
                if g != Point::Inf && tmp.scalar_mul(order, g) == Point::Inf {
                    return g;
                }
            }
        }
        panic!("prime-order curve must have generator");
    }
}

/// Complete enumerated curve table for 10..14b exhaustive functional-graph construction.
pub struct CurveTable {
    pub curve: Curve,
    pub inv_tab: Vec<u64>,
    pub points: Vec<Point>,        // points[k] = [k]G for k in 0..N
    pub x_to_idx: Vec<(u32, u32)>, // x_to_idx[x] = (low_y_idx, high_y_idx)
    pub n_quot: usize,             // (N + 1) / 2
    pub q_rep_k: Vec<u32>,         // canonical rep index k for each quotient class q in 0..N'
    pub k_to_q: Vec<u32>,          // quotient class q for each k in 0..N
    pub k_is_canon: Vec<bool>,     // true iff points[k] has y <= p - y (or Inf)
}

impl CurveTable {
    pub fn build(curve: Curve) -> Self {
        let p = curve.p as usize;
        let n = curve.order as usize;
        let mut inv_tab = vec![0u64; p];
        for (x, slot) in inv_tab.iter_mut().enumerate().skip(1) {
            *slot = inv_mod(x as u64, curve.p);
        }

        let mut points = Vec::with_capacity(n);
        let mut x_to_idx = vec![(u32::MAX, u32::MAX); p];
        let mut cur = Point::Inf;
        for k in 0..n {
            assert!(curve.is_on_curve(cur));
            points.push(cur);
            if let Point::Affine(x, y) = cur {
                let ny = if y == 0 { 0 } else { curve.p - y };
                let entry = &mut x_to_idx[x as usize];
                if y <= ny {
                    assert_eq!(entry.0, u32::MAX, "duplicate low-y point");
                    entry.0 = k as u32;
                } else {
                    assert_eq!(entry.1, u32::MAX, "duplicate high-y point");
                    entry.1 = k as u32;
                }
            }
            cur = curve.add_fast(cur, curve.gen, &inv_tab);
        }
        assert_eq!(cur, Point::Inf, "[N]G must equal O");

        // Build exact canonical quotient table E(F_p)/{+-1} of size N' = (N + 1) / 2.
        let n_quot = n.div_ceil(2);
        let mut q_rep_k = Vec::with_capacity(n_quot);
        let mut k_to_q = vec![u32::MAX; n];
        let mut k_is_canon = vec![false; n];

        // Class 0 is O (k = 0).
        q_rep_k.push(0);
        k_to_q[0] = 0;
        k_is_canon[0] = true;

        for k in 1..n {
            let (canon_pt, flipped) = curve.canonicalize(points[k]);
            if !flipped {
                let q = q_rep_k.len() as u32;
                q_rep_k.push(k as u32);
                k_to_q[k] = q;
                k_is_canon[k] = true;
                let neg_k = n - k;
                assert_eq!(curve.neg(points[k]), points[neg_k]);
                assert_eq!(canon_pt, points[k]);
                k_to_q[neg_k] = q;
            }
        }
        assert_eq!(q_rep_k.len(), n_quot);
        assert!(k_to_q.iter().all(|&q| q != u32::MAX));

        Self {
            curve,
            inv_tab,
            points,
            x_to_idx,
            n_quot,
            q_rep_k,
            k_to_q,
            k_is_canon,
        }
    }

    #[inline]
    pub fn point_to_idx(&self, pt: Point) -> u32 {
        match pt {
            Point::Inf => 0,
            Point::Affine(x, y) => {
                let ny = if y == 0 { 0 } else { self.curve.p - y };
                let entry = self.x_to_idx[x as usize];
                let idx = if y <= ny { entry.0 } else { entry.1 };
                debug_assert_ne!(idx, u32::MAX);
                debug_assert_eq!(self.points[idx as usize], pt);
                idx
            }
        }
    }
}

pub fn sample_prime_with_bits(rng: &mut SplitMix64, bits: u32, used: &mut HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand >= lo && cand < (1u64 << bits) && is_prime(cand) && !used.contains(&cand) {
            used.insert(cand);
            return cand;
        }
    }
}

pub fn sample_prime_order_curve(
    rng: &mut SplitMix64,
    bits: u32,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    loop {
        let p = sample_prime_with_bits(rng, bits, used_primes);
        if p <= 5 {
            continue;
        }
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let disc = add_mod(
                mul_mod(4, pow_mod(a, 3, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let order = Curve::count_points_exact(p, a, b);
            // Exclude anomalous order == p and require odd prime order > 2
            if order != p && order > 3 && is_prime(order) {
                let gen = Curve::find_generator(p, a, b, order);
                return Curve {
                    p,
                    a,
                    b,
                    order,
                    bits,
                    gen,
                };
            }
        }
    }
}

pub fn sample_squaring_primes(
    rng: &mut SplitMix64,
    bits_list: &[u32],
    min_e: u32,
) -> Vec<(u64, u32)> {
    let mut used = HashSet::new();
    let mut out = Vec::with_capacity(bits_list.len());
    for (idx, &bits) in bits_list.iter().enumerate() {
        // Vary target 2-adicity e across {3, 4, 5, 6} cleanly while respecting min_e
        let target_min_e = min_e + (idx as u32 % 4);
        let step = 1u64 << target_min_e;
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let mut found = None;
        for _ in 0..100_000 {
            let k_lo = (lo / step).max(1);
            let k_hi = hi / step;
            let k = k_lo + rng.gen_range(k_hi - k_lo);
            let cand = k * step + 1;
            if cand >= lo && cand < hi && is_prime(cand) && !used.contains(&cand) {
                let e = (cand - 1).trailing_zeros();
                if e >= min_e {
                    used.insert(cand);
                    found = Some((cand, e));
                    break;
                }
            }
        }
        out.push(found.expect("must find prime with required 2-adicity"));
    }
    out
}

// ============================================================================
// Exact O(N) Functional-Graph Analyzer
// ============================================================================

#[derive(Clone, Debug)]
pub struct GraphStats {
    pub n: usize,
    pub leaf_count: usize,
    pub indeg1_count: usize,
    pub indeg2_count: usize,
    pub indeg3_count: usize,
    pub indeg_ge4_count: usize,
    pub max_indeg: usize,
    pub merge_vertices: usize,
    pub excess_indeg: usize,
    pub cyclic_count: usize,
    pub num_components: usize,
    pub max_comp_size: usize,
    pub max_tail: usize,
    pub mean_tail: f64,
    pub mean_cycle: f64,
    pub mean_rho: f64,
    pub leaf_frac: f64,
    pub indeg_var: f64,
    pub giant_comp_frac: f64,
    pub tail_fo_ratio: f64,
    pub cycle_fo_ratio: f64,
    pub rho_fo_ratio: f64,
    pub cyc_nodes_fo_ratio: f64,
    pub comp_fo_ratio_ln2n: f64,
    pub comp_fo_ratio_gamma: f64,
}

pub struct AnalyzerScratch {
    indeg: Vec<u32>,
    state: Vec<u8>,
    pos: Vec<u32>,
    tail: Vec<u32>,
    cyc: Vec<u32>,
    comp: Vec<u32>,
    path: Vec<u32>,
    comp_size: Vec<u32>,
}

impl AnalyzerScratch {
    pub fn new(cap: usize) -> Self {
        Self {
            indeg: Vec::with_capacity(cap),
            state: Vec::with_capacity(cap),
            pos: Vec::with_capacity(cap),
            tail: Vec::with_capacity(cap),
            cyc: Vec::with_capacity(cap),
            comp: Vec::with_capacity(cap),
            path: Vec::with_capacity(1024),
            comp_size: Vec::with_capacity(64),
        }
    }

    pub fn analyze(&mut self, next: &[u32]) -> GraphStats {
        let n = next.len();
        assert!(n > 0);

        self.indeg.clear();
        self.indeg.resize(n, 0);
        for &to in next {
            self.indeg[to as usize] += 1;
        }

        let mut indeg_sum: usize = 0;
        let mut leaf_count = 0usize;
        let mut indeg1_count = 0usize;
        let mut indeg2_count = 0usize;
        let mut indeg3_count = 0usize;
        let mut indeg_ge4_count = 0usize;
        let mut max_indeg = 0usize;
        let mut merge_vertices = 0usize;
        let mut excess_indeg = 0usize;
        let mut sq_diff_sum: u64 = 0;

        for &d_u32 in &self.indeg {
            let d = d_u32 as usize;
            indeg_sum += d;
            if d > max_indeg {
                max_indeg = d;
            }
            match d {
                0 => leaf_count += 1,
                1 => indeg1_count += 1,
                2 => indeg2_count += 1,
                3 => indeg3_count += 1,
                _ => indeg_ge4_count += 1,
            }
            if d >= 2 {
                merge_vertices += 1;
                excess_indeg += d - 1;
            }
            let diff = d as i64 - 1;
            sq_diff_sum += (diff * diff) as u64;
        }
        // Exact functional-graph handshaking & conservation laws
        assert_eq!(indeg_sum, n, "handshaking sum(indeg) != N");
        assert_eq!(excess_indeg, leaf_count, "excess_indeg != leaf_count");

        self.state.clear();
        self.state.resize(n, 0);
        self.pos.clear();
        self.pos.resize(n, 0);
        self.tail.clear();
        self.tail.resize(n, 0);
        self.cyc.clear();
        self.cyc.resize(n, 0);
        self.comp.clear();
        self.comp.resize(n, 0);
        self.comp_size.clear();

        let mut cyclic_count = 0usize;
        for start in 0..n {
            if self.state[start] != 0 {
                continue;
            }
            self.path.clear();
            let mut u = start as u32;
            while self.state[u as usize] == 0 {
                self.state[u as usize] = 1;
                self.pos[u as usize] = self.path.len() as u32;
                self.path.push(u);
                u = next[u as usize];
            }
            if self.state[u as usize] == 1 {
                // New cycle discovered
                let c_start = self.pos[u as usize] as usize;
                let c_len = (self.path.len() - c_start) as u32;
                let cid = self.comp_size.len() as u32;
                self.comp_size.push(self.path.len() as u32);
                cyclic_count += c_len as usize;

                for &v in &self.path[c_start..] {
                    let vi = v as usize;
                    self.tail[vi] = 0;
                    self.cyc[vi] = c_len;
                    self.comp[vi] = cid;
                    self.state[vi] = 2;
                }
                for i in (0..c_start).rev() {
                    let vi = self.path[i] as usize;
                    self.tail[vi] = (c_start - i) as u32;
                    self.cyc[vi] = c_len;
                    self.comp[vi] = cid;
                    self.state[vi] = 2;
                }
            } else {
                // Merged into an existing component
                let ui = u as usize;
                let cid = self.comp[ui];
                let base_tail = self.tail[ui];
                let c_len = self.cyc[ui];
                let plen = self.path.len();
                self.comp_size[cid as usize] += plen as u32;
                for i in (0..plen).rev() {
                    let vi = self.path[i] as usize;
                    self.tail[vi] = base_tail + (plen - i) as u32;
                    self.cyc[vi] = c_len;
                    self.comp[vi] = cid;
                    self.state[vi] = 2;
                }
            }
        }

        let mut comp_sum = 0usize;
        let mut max_comp_size = 0usize;
        for &cs in &self.comp_size {
            let s = cs as usize;
            comp_sum += s;
            if s > max_comp_size {
                max_comp_size = s;
            }
        }
        assert_eq!(comp_sum, n, "component size sum != N");

        let mut tail_sum: u64 = 0;
        let mut cyc_sum: u64 = 0;
        let mut max_tail = 0usize;
        let mut zero_tail_count = 0usize;
        for i in 0..n {
            debug_assert_eq!(self.state[i], 2);
            debug_assert!(self.cyc[i] >= 1);
            let t = self.tail[i] as usize;
            if t == 0 {
                zero_tail_count += 1;
            }
            if t > max_tail {
                max_tail = t;
            }
            tail_sum += t as u64;
            cyc_sum += self.cyc[i] as u64;
        }
        assert_eq!(zero_tail_count, cyclic_count, "cyclic_count mismatch");

        let nf = n as f64;
        let mean_tail = tail_sum as f64 / nf;
        let mean_cycle = cyc_sum as f64 / nf;
        let mean_rho = (tail_sum + cyc_sum) as f64 / nf;
        let sqrt_pi_n_8 = (PI * nf / 8.0).sqrt();
        let sqrt_pi_n_2 = (PI * nf / 2.0).sqrt();
        let half_ln_2n = 0.5 * (2.0 * nf).ln();
        let half_ln_2n_gamma = 0.5 * ((2.0 * nf).ln() + EULER_GAMMA);

        GraphStats {
            n,
            leaf_count,
            indeg1_count,
            indeg2_count,
            indeg3_count,
            indeg_ge4_count,
            max_indeg,
            merge_vertices,
            excess_indeg,
            cyclic_count,
            num_components: self.comp_size.len(),
            max_comp_size,
            max_tail,
            mean_tail,
            mean_cycle,
            mean_rho,
            leaf_frac: leaf_count as f64 / nf,
            indeg_var: sq_diff_sum as f64 / nf,
            giant_comp_frac: max_comp_size as f64 / nf,
            tail_fo_ratio: mean_tail / sqrt_pi_n_8,
            cycle_fo_ratio: mean_cycle / sqrt_pi_n_8,
            rho_fo_ratio: mean_rho / sqrt_pi_n_2,
            cyc_nodes_fo_ratio: cyclic_count as f64 / sqrt_pi_n_2,
            comp_fo_ratio_ln2n: self.comp_size.len() as f64 / half_ln_2n,
            comp_fo_ratio_gamma: self.comp_size.len() as f64 / half_ln_2n_gamma,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct StatsAgg {
    pub count: usize,
    pub sum_tail_fo: f64,
    pub sum_cycle_fo: f64,
    pub sum_rho_fo: f64,
    pub sum_rho_fo_sq: f64,
    pub sum_cyc_nodes_fo: f64,
    pub sum_comp_ln2n: f64,
    pub sum_comp_gamma: f64,
    pub sum_leaf_frac: f64,
    pub sum_indeg_var: f64,
    pub sum_giant_comp: f64,
    pub max_indeg_seen: usize,
    pub total_indeg_gt_r: usize,
}

impl StatsAgg {
    pub fn push(&mut self, s: &GraphStats, r_limit: Option<usize>) {
        self.count += 1;
        self.sum_tail_fo += s.tail_fo_ratio;
        self.sum_cycle_fo += s.cycle_fo_ratio;
        self.sum_rho_fo += s.rho_fo_ratio;
        self.sum_rho_fo_sq += s.rho_fo_ratio * s.rho_fo_ratio;
        self.sum_cyc_nodes_fo += s.cyc_nodes_fo_ratio;
        self.sum_comp_ln2n += s.comp_fo_ratio_ln2n;
        self.sum_comp_gamma += s.comp_fo_ratio_gamma;
        self.sum_leaf_frac += s.leaf_frac;
        self.sum_indeg_var += s.indeg_var;
        self.sum_giant_comp += s.giant_comp_frac;
        if s.max_indeg > self.max_indeg_seen {
            self.max_indeg_seen = s.max_indeg;
        }
        if let Some(rl) = r_limit {
            if s.max_indeg > rl {
                self.total_indeg_gt_r += 1;
            }
        }
    }

    pub fn mean_tail_fo(&self) -> f64 {
        self.sum_tail_fo / self.count as f64
    }
    pub fn mean_cycle_fo(&self) -> f64 {
        self.sum_cycle_fo / self.count as f64
    }
    pub fn mean_rho_fo(&self) -> f64 {
        self.sum_rho_fo / self.count as f64
    }
    pub fn se_rho_fo(&self) -> f64 {
        if self.count <= 1 {
            return 0.0;
        }
        let m = self.mean_rho_fo();
        let var = ((self.sum_rho_fo_sq / self.count as f64) - m * m).max(0.0);
        (var / self.count as f64).sqrt()
    }
    pub fn mean_cyc_nodes_fo(&self) -> f64 {
        self.sum_cyc_nodes_fo / self.count as f64
    }
    pub fn mean_comp_ln2n(&self) -> f64 {
        self.sum_comp_ln2n / self.count as f64
    }
    pub fn mean_comp_gamma(&self) -> f64 {
        self.sum_comp_gamma / self.count as f64
    }
    pub fn mean_leaf_frac(&self) -> f64 {
        self.sum_leaf_frac / self.count as f64
    }
    pub fn mean_indeg_var(&self) -> f64 {
        self.sum_indeg_var / self.count as f64
    }
    pub fn mean_giant_comp(&self) -> f64 {
        self.sum_giant_comp / self.count as f64
    }
}

// ============================================================================
// Walk Rules & Full-Graph Builders
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WalkRule {
    UniformR32,
    Classic3Set,
    HeavySkewR32,
    ExtremeSkewR32,
    NegQuotientR32,
}

impl WalkRule {
    pub const ALL: [WalkRule; 5] = [
        WalkRule::UniformR32,
        WalkRule::Classic3Set,
        WalkRule::HeavySkewR32,
        WalkRule::ExtremeSkewR32,
        WalkRule::NegQuotientR32,
    ];

    pub fn name(self) -> &'static str {
        match self {
            WalkRule::UniformR32 => "uniform_r32",
            WalkRule::Classic3Set => "classic_3set",
            WalkRule::HeavySkewR32 => "heavy_skew_r32",
            WalkRule::ExtremeSkewR32 => "extreme_skew_r32",
            WalkRule::NegQuotientR32 => "neg_quotient_r32",
        }
    }

    pub fn theoretical_rho_ratio(self) -> f64 {
        match self {
            WalkRule::UniformR32 => (32.0f64 / 31.0).sqrt(),
            WalkRule::Classic3Set => (3.0f64 / 2.0).sqrt(),
            WalkRule::HeavySkewR32 => {
                let s2: f64 = 0.5 * 0.5 + 31.0 * (0.5 / 31.0) * (0.5 / 31.0);
                (1.0 / (1.0 - s2)).sqrt()
            }
            WalkRule::ExtremeSkewR32 => {
                let s2: f64 = 0.8 * 0.8 + 31.0 * (0.2 / 31.0) * (0.2 / 31.0);
                (1.0 / (1.0 - s2)).sqrt()
            }
            WalkRule::NegQuotientR32 => (32.0f64 / 31.0).sqrt() / 2.0f64.sqrt(),
        }
    }

    pub fn theoretical_leaf_frac(self) -> f64 {
        match self {
            WalkRule::UniformR32 | WalkRule::NegQuotientR32 => (1.0 - 1.0 / 32.0f64).powi(32),
            WalkRule::Classic3Set => (2.0f64 / 3.0).powi(3),
            WalkRule::HeavySkewR32 => 0.5 * (1.0 - 0.5 / 31.0f64).powi(31),
            WalkRule::ExtremeSkewR32 => 0.2 * (1.0 - 0.2 / 31.0f64).powi(31),
        }
    }

    pub fn theoretical_indeg_var(self) -> f64 {
        match self {
            WalkRule::UniformR32 | WalkRule::NegQuotientR32 => 31.0 / 32.0,
            WalkRule::Classic3Set => 2.0 / 3.0,
            WalkRule::HeavySkewR32 => 1.0 - (0.25 + 0.25 / 31.0),
            WalkRule::ExtremeSkewR32 => 1.0 - (0.64 + 0.04 / 31.0),
        }
    }
}

fn sample_distinct_steps(rng: &mut SplitMix64, order: u64, r: usize) -> Vec<u64> {
    let mut used = HashSet::with_capacity(r);
    let mut steps = Vec::with_capacity(r);
    while steps.len() < r {
        let s = 1 + rng.gen_range(order - 1);
        if used.insert(s) {
            steps.push(s);
        }
    }
    steps
}

#[inline]
fn bucket_skewed(h: u64, r: usize, p0_permille: u64) -> usize {
    if (h >> 16) % 1000 < p0_permille {
        0
    } else {
        1 + (((h >> 32) % (r as u64 - 1)) as usize)
    }
}

pub fn build_r_adding_graph(
    ct: &CurveTable,
    r: usize,
    walk_seed: u64,
    steps_k: &[u64],
    verify_affine: bool,
    out_next: &mut Vec<u32>,
) {
    let n = ct.curve.order as usize;
    out_next.clear();
    out_next.resize(n, 0);
    let step_pts: Vec<Point> = if verify_affine {
        steps_k.iter().map(|&sk| ct.points[sk as usize]).collect()
    } else {
        Vec::new()
    };

    for (k, slot) in out_next.iter_mut().enumerate().take(n) {
        let pt = ct.points[k];
        let h = hash_point_xy(walk_seed, pt);
        let j = ((h >> 16) as usize) % r;
        let idx_fast = ((k as u64 + steps_k[j]) % ct.curve.order) as u32;
        if verify_affine {
            let next_pt = ct.curve.add_fast(pt, step_pts[j], &ct.inv_tab);
            let idx_ec = ct.point_to_idx(next_pt);
            assert_eq!(idx_ec, idx_fast, "r-adding affine vs index mismatch");
        }
        *slot = idx_fast;
    }
}

#[allow(clippy::too_many_arguments)]
pub fn build_walk_rule_graph(
    ct: &CurveTable,
    rule: WalkRule,
    walk_seed: u64,
    steps_k: &[u64],
    q_scalar: u64,
    heavy_permille: u64,
    extreme_permille: u64,
    verify_affine: bool,
    out_next: &mut Vec<u32>,
) {
    let n = ct.curve.order as usize;
    let ord = ct.curve.order;
    match rule {
        WalkRule::UniformR32 => {
            build_r_adding_graph(ct, 32, walk_seed, steps_k, verify_affine, out_next);
        }
        WalkRule::Classic3Set => {
            out_next.clear();
            out_next.resize(n, 0);
            let q_pt = ct.points[q_scalar as usize];
            for (k, slot) in out_next.iter_mut().enumerate().take(n) {
                let pt = ct.points[k];
                let branch = ((hash_point_xy(walk_seed, pt) >> 16) % 3) as usize;
                let idx_fast = match branch {
                    0 => ((k as u64 + 1) % ord) as u32,
                    1 => ((k as u64 + q_scalar) % ord) as u32,
                    _ => ((k as u64 * 2) % ord) as u32,
                };
                if verify_affine {
                    let next_pt = match branch {
                        0 => ct.curve.add_fast(pt, ct.curve.gen, &ct.inv_tab),
                        1 => ct.curve.add_fast(pt, q_pt, &ct.inv_tab),
                        _ => ct.curve.double_fast(pt, &ct.inv_tab),
                    };
                    assert_eq!(ct.point_to_idx(next_pt), idx_fast, "3-set affine mismatch");
                }
                *slot = idx_fast;
            }
        }
        WalkRule::HeavySkewR32 | WalkRule::ExtremeSkewR32 => {
            let p0_pm = if rule == WalkRule::HeavySkewR32 {
                heavy_permille
            } else {
                extreme_permille
            };
            out_next.clear();
            out_next.resize(n, 0);
            let step_pts: Vec<Point> = if verify_affine {
                steps_k.iter().map(|&sk| ct.points[sk as usize]).collect()
            } else {
                Vec::new()
            };
            for (k, slot) in out_next.iter_mut().enumerate().take(n) {
                let pt = ct.points[k];
                let j = bucket_skewed(hash_point_xy(walk_seed, pt), 32, p0_pm);
                let idx_fast = ((k as u64 + steps_k[j]) % ord) as u32;
                if verify_affine {
                    let next_pt = ct.curve.add_fast(pt, step_pts[j], &ct.inv_tab);
                    assert_eq!(ct.point_to_idx(next_pt), idx_fast, "skewed affine mismatch");
                }
                *slot = idx_fast;
            }
        }
        WalkRule::NegQuotientR32 => {
            let nq = ct.n_quot;
            out_next.clear();
            out_next.resize(nq, 0);
            let step_pts: Vec<Point> = if verify_affine {
                steps_k.iter().map(|&sk| ct.points[sk as usize]).collect()
            } else {
                Vec::new()
            };
            for (q_idx, slot) in out_next.iter_mut().enumerate().take(nq) {
                let u_k = ct.q_rep_k[q_idx] as usize;
                let u_pt = ct.points[u_k];
                let j = ((hash_point_x_only(walk_seed, u_pt) >> 16) as usize) % 32;
                let raw_k = ((u_k as u64 + steps_k[j]) % ord) as usize;
                let sign_flipped = !ct.k_is_canon[raw_k];
                let cand_q = ct.k_to_q[raw_k];
                let cand_canon_pt = ct.points[ct.q_rep_k[cand_q as usize] as usize];
                let next_j = ((hash_point_x_only(walk_seed, cand_canon_pt) >> 16) as usize) % 32;

                // Stateless escape_full: if raw step flips sign and lands in same bucket j
                // (exact fruitless 2-cycle condition), or stays at same class (1-cycle), escape via [2]u.
                let next_q_fast = if (sign_flipped && next_j == j) || cand_q as usize == q_idx {
                    let dbl_k = ((u_k as u64 * 2) % ord) as usize;
                    ct.k_to_q[dbl_k]
                } else {
                    cand_q
                };

                if verify_affine {
                    let raw_pt = ct.curve.add_fast(u_pt, step_pts[j], &ct.inv_tab);
                    let (canon_pt, flipped_ec) = ct.curve.canonicalize(raw_pt);
                    let next_j_ec = ((hash_point_x_only(walk_seed, canon_pt) >> 16) as usize) % 32;
                    let final_pt = if (flipped_ec && next_j_ec == j) || canon_pt == u_pt {
                        ct.curve.canonicalize(ct.curve.double_fast(u_pt, &ct.inv_tab)).0
                    } else {
                        canon_pt
                    };
                    let idx_ec = ct.k_to_q[ct.point_to_idx(final_pt) as usize];
                    assert_eq!(idx_ec, next_q_fast, "neg-quotient affine mismatch");
                }
                *slot = next_q_fast;
            }
        }
    }
}

// ============================================================================
// Panel 3B: Live Verified Cold ECDLP Brent Pollard-Rho Solver (All 5 Rules)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

pub struct ColdSolveResult {
    pub steps: u64,
    pub restarts: u32,
    pub verified: bool,
    pub k_rec: u64,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_cold_ecdlp_brent(
    curve: &Curve,
    q_pt: Point,
    rule: WalkRule,
    walk_seed: u64,
    heavy_permille: u64,
    extreme_permille: u64,
) -> ColdSolveResult {
    let ord = curve.order;
    let mut step_rng = SplitMix64::new(mix64(walk_seed ^ 0x1111_2222_3333_4444));
    let mut step_pts = Vec::with_capacity(32);
    let mut step_a = Vec::with_capacity(32);
    let mut step_b = Vec::with_capacity(32);
    for _ in 0..32 {
        let a = 1 + step_rng.gen_range(ord - 1);
        let b = 1 + step_rng.gen_range(ord - 1);
        let p_a = curve.scalar_mul(a, curve.gen);
        let p_b = curve.scalar_mul(b, q_pt);
        let r_pt = curve.add(p_a, p_b);
        step_pts.push(r_pt);
        step_a.push(a);
        step_b.push(b);
    }

    let step_fn = |st: RhoState, cur_seed: u64, op_counter: &mut u64| -> RhoState {
        *op_counter += 1;
        match rule {
            WalkRule::UniformR32 => {
                let j = ((hash_point_xy(cur_seed, st.pt) >> 16) as usize) % 32;
                RhoState {
                    pt: curve.add(st.pt, step_pts[j]),
                    a: add_mod(st.a, step_a[j], ord),
                    b: add_mod(st.b, step_b[j], ord),
                }
            }
            WalkRule::Classic3Set => {
                let branch = ((hash_point_xy(cur_seed, st.pt) >> 16) % 3) as usize;
                match branch {
                    0 => RhoState {
                        pt: curve.add(st.pt, curve.gen),
                        a: add_mod(st.a, 1, ord),
                        b: st.b,
                    },
                    1 => RhoState {
                        pt: curve.add(st.pt, q_pt),
                        a: st.a,
                        b: add_mod(st.b, 1, ord),
                    },
                    _ => RhoState {
                        pt: curve.double(st.pt),
                        a: add_mod(st.a, st.a, ord),
                        b: add_mod(st.b, st.b, ord),
                    },
                }
            }
            WalkRule::HeavySkewR32 | WalkRule::ExtremeSkewR32 => {
                let pm = if rule == WalkRule::HeavySkewR32 {
                    heavy_permille
                } else {
                    extreme_permille
                };
                let j = bucket_skewed(hash_point_xy(cur_seed, st.pt), 32, pm);
                RhoState {
                    pt: curve.add(st.pt, step_pts[j]),
                    a: add_mod(st.a, step_a[j], ord),
                    b: add_mod(st.b, step_b[j], ord),
                }
            }
            WalkRule::NegQuotientR32 => {
                let j = ((hash_point_x_only(cur_seed, st.pt) >> 16) as usize) % 32;
                let raw_pt = curve.add(st.pt, step_pts[j]);
                let raw_a = add_mod(st.a, step_a[j], ord);
                let raw_b = add_mod(st.b, step_b[j], ord);
                let (canon_pt, flipped) = curve.canonicalize(raw_pt);
                let next_j = ((hash_point_x_only(cur_seed, canon_pt) >> 16) as usize) % 32;
                if (flipped && next_j == j) || canon_pt == st.pt {
                    // Escape fruitless 1-/2-cycle via [2]st
                    let dbl_pt = curve.double(st.pt);
                    let dbl_a = add_mod(st.a, st.a, ord);
                    let dbl_b = add_mod(st.b, st.b, ord);
                    let (c_pt, c_flip) = curve.canonicalize(dbl_pt);
                    if c_flip {
                        RhoState {
                            pt: c_pt,
                            a: if dbl_a == 0 { 0 } else { ord - dbl_a },
                            b: if dbl_b == 0 { 0 } else { ord - dbl_b },
                        }
                    } else {
                        RhoState {
                            pt: c_pt,
                            a: dbl_a,
                            b: dbl_b,
                        }
                    }
                } else if flipped {
                    RhoState {
                        pt: canon_pt,
                        a: if raw_a == 0 { 0 } else { ord - raw_a },
                        b: if raw_b == 0 { 0 } else { ord - raw_b },
                    }
                } else {
                    RhoState {
                        pt: canon_pt,
                        a: raw_a,
                        b: raw_b,
                    }
                }
            }
        }
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u32;
    let mut start_rng = SplitMix64::new(mix64(walk_seed ^ 0x5555_6666_7777_8888));

    loop {
        let cur_seed = mix64(walk_seed.wrapping_add((restarts as u64).wrapping_mul(0x9e37_79b9)));
        let a0 = 1 + start_rng.gen_range(ord - 1);
        let b0 = 1 + start_rng.gen_range(ord - 1);
        let mut p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, q_pt));
        let (mut st_a, mut st_b) = (a0, b0);
        if rule == WalkRule::NegQuotientR32 {
            let (cp, fl) = curve.canonicalize(p0);
            p0 = cp;
            if fl {
                st_a = if st_a == 0 { 0 } else { ord - st_a };
                st_b = if st_b == 0 { 0 } else { ord - st_b };
            }
        }
        let mut tortoise = RhoState {
            pt: p0,
            a: st_a,
            b: st_b,
        };
        let mut hare = step_fn(tortoise, cur_seed, &mut total_steps);
        let mut power: u64 = 1;
        let mut lam: u64 = 1;

        while tortoise.pt != hare.pt {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, cur_seed, &mut total_steps);
            lam += 1;
        }

        let db = sub_mod(tortoise.b, hare.b, ord);
        if db != 0 {
            let da = sub_mod(hare.a, tortoise.a, ord);
            let k_rec = mul_mod(da, inv_mod(db, ord), ord);
            let verified = curve.scalar_mul(k_rec, curve.gen) == q_pt;
            assert!(verified, "recovered key failed [k_rec]G == Q");
            return ColdSolveResult {
                steps: total_steps,
                restarts,
                verified,
                k_rec,
            };
        }
        restarts += 1;
        assert!(restarts < 64, "too many degenerate restarts");
    }
}

// ============================================================================
// OLS Regression (log2(y) vs log2(N)) with 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let lx: Vec<f64> = xs.iter().map(|&x| x.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.log2()).collect();
    let mx = lx.iter().sum::<f64>() / nf;
    let my = ly.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * lx[i];
        let err = ly[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = ((sse / (nf - 2.0)) / sxx).sqrt();
    // t_{0.975, df} approximation (accurate for df >= 10, exact enough for n=64 df=62 -> 1.999)
    let t_crit = if n >= 60 { 1.999 } else { 2.093 };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
    }
}

// ============================================================================
// End-to-End Study Execution & JSON Serialization
// ============================================================================

pub fn run_study(manifest: &SeedManifest) -> String {
    let t0 = Instant::now();

    // 1. Sample 24 prime-order curves (10..14b) and build exact CurveTables
    let mut rng_c = SplitMix64::new(manifest.panel1_curve_gen);
    let mut used_p = HashSet::new();
    let mut tables = Vec::with_capacity(manifest.panel12_curve_bits.len());
    for &bits in &manifest.panel12_curve_bits {
        let c = sample_prime_order_curve(&mut rng_c, bits, &mut used_p);
        tables.push(CurveTable::build(c));
    }

    let max_n = tables.iter().map(|t| t.curve.order as usize).max().unwrap_or(16384);
    let mut scratch = AnalyzerScratch::new(max_n.max(16384));
    let mut next_buf = Vec::with_capacity(max_n.max(16384));

    // ========================================================================
    // PANEL 1A: Exact Lattes Doubling F(P) = [2]P on 24 Prime-Order Curves
    // ========================================================================
    let mut p1a_rows = Vec::with_capacity(tables.len());
    let mut p1a_all_zero_leaves = 0usize;
    let mut p1a_all_cyclic = 0usize;
    let mut p1a_all_indeg1 = 0usize;
    let mut p1a_all_zero_merges = 0usize;
    let mut p1a_all_ord_match = 0usize;
    let mut p1a_total_vertices = 0usize;

    for (cid, ct) in tables.iter().enumerate() {
        let n = ct.curve.order as usize;
        p1a_total_vertices += n;
        next_buf.clear();
        next_buf.resize(n, 0);
        for (k, slot) in next_buf.iter_mut().enumerate().take(n) {
            let dbl_pt = ct.curve.double_fast(ct.points[k], &ct.inv_tab);
            let idx_ec = ct.point_to_idx(dbl_pt);
            let idx_alg = ((2 * k as u64) % ct.curve.order) as u32;
            assert_eq!(idx_ec, idx_alg, "Lattes [2]P affine vs 2k mod N mismatch");
            *slot = idx_ec;
        }
        let st = scratch.analyze(&next_buf);
        let ord2 = mult_order(2, ct.curve.order);
        let expected_comps = 1 + ((ct.curve.order - 1) / ord2) as usize;
        let ok_leaves = st.leaf_count == 0;
        let ok_cyclic = st.cyclic_count == n && st.max_tail == 0;
        let ok_indeg1 = st.indeg1_count == n && st.max_indeg == 1;
        let ok_merges = st.merge_vertices == 0 && st.excess_indeg == 0;
        let ok_ord = st.num_components == expected_comps;
        if ok_leaves {
            p1a_all_zero_leaves += 1;
        }
        if ok_cyclic {
            p1a_all_cyclic += 1;
        }
        if ok_indeg1 {
            p1a_all_indeg1 += 1;
        }
        if ok_merges {
            p1a_all_zero_merges += 1;
        }
        if ok_ord {
            p1a_all_ord_match += 1;
        }
        p1a_rows.push((cid, ct.curve.bits, ct.curve.p, ct.curve.order, ord2, expected_comps, st));
    }

    // ========================================================================
    // PANEL 1B: F_p^* Squaring Map x |-> x^2 mod p on 16 Primes (e >= 3)
    // ========================================================================
    let mut rng_sq = SplitMix64::new(manifest.panel1b_squaring_primes);
    let sq_primes = sample_squaring_primes(
        &mut rng_sq,
        &manifest.panel1b_prime_bits,
        manifest.panel1b_min_two_adicity,
    );
    let mut p1b_rows = Vec::with_capacity(sq_primes.len());
    let mut p1b_exact_all = 0usize;

    for (pid, &(p, e)) in sq_primes.iter().enumerate() {
        let m = (p - 1) as usize;
        next_buf.clear();
        next_buf.resize(m, 0);
        // Vertex i in 0..m represents x = i + 1 in F_p^*
        for (i, slot) in next_buf.iter_mut().enumerate().take(m) {
            let x = (i + 1) as u64;
            let x2 = mul_mod(x, x, p);
            *slot = (x2 - 1) as u32;
        }
        let st = scratch.analyze(&next_buf);
        let expected_cyc = m >> e;
        let expected_mean_tail = (e as f64 - 1.0) + 2.0f64.powi(-(e as i32));
        let ok = st.max_tail == e as usize
            && st.cyclic_count == expected_cyc
            && st.leaf_count == m / 2
            && st.indeg2_count == m / 2
            && st.indeg1_count == 0
            && st.indeg3_count == 0
            && st.indeg_ge4_count == 0
            && (st.mean_tail - expected_mean_tail).abs() < 1e-12;
        if ok {
            p1b_exact_all += 1;
        }
        p1b_rows.push((pid, 64 - p.leading_zeros(), p, e, expected_cyc, expected_mean_tail, st, ok));
    }

    // ========================================================================
    // PANEL 1C: True Uniform Random Mappings F_rand : [0..N-1] -> [0..N-1]
    // ========================================================================
    let mut rng_rm = SplitMix64::new(manifest.panel1c_random_maps);
    let mut p1c_agg = StatsAgg::default();
    let mut p1c_curve_means = Vec::with_capacity(tables.len());
    for (cid, ct) in tables.iter().enumerate() {
        let n = ct.curve.order as usize;
        let mut c_agg = StatsAgg::default();
        for _ in 0..manifest.panel1c_random_reps_per_curve {
            next_buf.clear();
            next_buf.resize(n, 0);
            for slot in &mut next_buf {
                *slot = rng_rm.gen_range(n as u64) as u32;
            }
            let st = scratch.analyze(&next_buf);
            c_agg.push(&st, None);
            p1c_agg.push(&st, None);
        }
        p1c_curve_means.push((cid, ct.curve.bits, ct.curve.order, c_agg));
    }

    // ========================================================================
    // PANEL 2: Exhaustive N-Vertex Census of r-Adding Walks (r = 2..64)
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(manifest.panel2_r_adding_walks);
    let mut p2_summary_rows = Vec::with_capacity(manifest.panel2_r_values.len());
    let mut p2_total_graphs = 0usize;
    let mut p2_total_affine_verified_vertices = 0usize;

    for &r in &manifest.panel2_r_values {
        let mut r_agg = StatsAgg::default();
        for ct in &tables {
            for rep in 0..manifest.panel2_reps_per_curve_r {
                let walk_seed = rng_p2.next_u64();
                let steps_k = sample_distinct_steps(&mut rng_p2, ct.curve.order, r);
                let verify_affine = rep == 0;
                build_r_adding_graph(ct, r, walk_seed, &steps_k, verify_affine, &mut next_buf);
                if verify_affine {
                    p2_total_affine_verified_vertices += ct.curve.order as usize;
                }
                let st = scratch.analyze(&next_buf);
                r_agg.push(&st, Some(r));
                p2_total_graphs += 1;
            }
        }
        let theo_leaf = (1.0 - 1.0 / r as f64).powi(r as i32);
        let theo_var = 1.0 - 1.0 / r as f64;
        let theo_teske = (r as f64 / (r as f64 - 1.0)).sqrt();
        p2_summary_rows.push((r, theo_leaf, theo_var, theo_teske, r_agg));
    }

    // ========================================================================
    // PANEL 3A: 5 Walk Rules Full-Graph Census on 24 Prime-Order Curves
    // ========================================================================
    let heavy_pm = (manifest.panel3_skew_heavy_p0 * 1000.0).round() as u64;
    let extreme_pm = (manifest.panel3_skew_extreme_p0 * 1000.0).round() as u64;
    let mut rng_p3g = SplitMix64::new(manifest.panel3_graph_walks);

    let mut p3_rule_aggs: Vec<StatsAgg> = (0..5).map(|_| StatsAgg::default()).collect();
    // For neg_quotient_r32, also track rho normalized by full-curve sqrt(pi*N/2) (not just N')
    let mut p3_neg_rho_vs_full_n_sum = 0.0f64;
    let mut p3_neg_rho_vs_full_n_sq = 0.0f64;
    let mut p3_neg_count = 0usize;

    // Per-curve means across all 5 rules to check curve-by-curve dominance
    let mut p3_curve_rule_rho = vec![[0.0f64; 5]; tables.len()];
    let mut p3_curve_rule_var = vec![[0.0f64; 5]; tables.len()];
    let mut p3_curve_rule_leaf = vec![[0.0f64; 5]; tables.len()];
    let mut p3_total_affine_verified = 0usize;

    for (cid, ct) in tables.iter().enumerate() {
        let full_sqrt_pi_n_2 = (PI * ct.curve.order as f64 / 2.0).sqrt();
        for (ri, &rule) in WalkRule::ALL.iter().enumerate() {
            let mut c_agg = StatsAgg::default();
            let mut c_neg_full_rho_sum = 0.0f64;
            for rep in 0..manifest.panel3_graph_reps_per_curve {
                let walk_seed = rng_p3g.next_u64();
                let steps_k = sample_distinct_steps(&mut rng_p3g, ct.curve.order, 32);
                let q_scalar = 2 + rng_p3g.gen_range(ct.curve.order - 3);
                let verify_affine = rep == 0;
                build_walk_rule_graph(
                    ct,
                    rule,
                    walk_seed,
                    &steps_k,
                    q_scalar,
                    heavy_pm,
                    extreme_pm,
                    verify_affine,
                    &mut next_buf,
                );
                if verify_affine {
                    p3_total_affine_verified += next_buf.len();
                }
                let st = scratch.analyze(&next_buf);
                c_agg.push(&st, None);
                p3_rule_aggs[ri].push(&st, None);
                if rule == WalkRule::NegQuotientR32 {
                    let ratio_full = st.mean_rho / full_sqrt_pi_n_2;
                    c_neg_full_rho_sum += ratio_full;
                    p3_neg_rho_vs_full_n_sum += ratio_full;
                    p3_neg_rho_vs_full_n_sq += ratio_full * ratio_full;
                    p3_neg_count += 1;
                }
            }
            p3_curve_rule_rho[cid][ri] = if rule == WalkRule::NegQuotientR32 {
                c_neg_full_rho_sum / manifest.panel3_graph_reps_per_curve as f64
            } else {
                c_agg.mean_rho_fo()
            };
            p3_curve_rule_var[cid][ri] = c_agg.mean_indeg_var();
            p3_curve_rule_leaf[cid][ri] = c_agg.mean_leaf_frac();
        }
    }

    let mut wins_rho_vs_3set = 0usize;
    let mut wins_rho_vs_heavy = 0usize;
    let mut wins_rho_vs_extreme = 0usize;
    let mut wins_var_vs_all_skew_3set = 0usize;
    let mut wins_leaf_vs_all_skew_3set = 0usize;
    let mut neg_beats_uniform_curves = 0usize;

    for cid in 0..tables.len() {
        let u_rho = p3_curve_rule_rho[cid][0];
        if u_rho < p3_curve_rule_rho[cid][1] {
            wins_rho_vs_3set += 1;
        }
        if u_rho < p3_curve_rule_rho[cid][2] {
            wins_rho_vs_heavy += 1;
        }
        if u_rho < p3_curve_rule_rho[cid][3] {
            wins_rho_vs_extreme += 1;
        }
        if p3_curve_rule_rho[cid][4] < u_rho {
            neg_beats_uniform_curves += 1;
        }
        let u_var = p3_curve_rule_var[cid][0];
        if u_var > p3_curve_rule_var[cid][1]
            && u_var > p3_curve_rule_var[cid][2]
            && u_var > p3_curve_rule_var[cid][3]
        {
            wins_var_vs_all_skew_3set += 1;
        }
        let u_leaf = p3_curve_rule_leaf[cid][0];
        if u_leaf > p3_curve_rule_leaf[cid][1]
            && u_leaf > p3_curve_rule_leaf[cid][2]
            && u_leaf > p3_curve_rule_leaf[cid][3]
        {
            wins_leaf_vs_all_skew_3set += 1;
        }
    }

    let neg_full_rho_mean = p3_neg_rho_vs_full_n_sum / p3_neg_count as f64;
    let neg_full_rho_se = (((p3_neg_rho_vs_full_n_sq / p3_neg_count as f64)
        - neg_full_rho_mean * neg_full_rho_mean)
        .max(0.0)
        / p3_neg_count as f64)
        .sqrt();

    // ========================================================================
    // PANEL 3B: 64/64 Live Verified Cold ECDLP Solves (12..18b, All 5 Rules)
    // ========================================================================
    let mut rng_cc = SplitMix64::new(manifest.panel3_cold_curves);
    let mut used_cold_p = HashSet::new();
    let mut cold_curves = Vec::with_capacity(manifest.panel3_cold_curve_bits.len());
    for &bits in &manifest.panel3_cold_curve_bits {
        cold_curves.push(sample_prime_order_curve(&mut rng_cc, bits, &mut used_cold_p));
    }

    let mut rng_ct = SplitMix64::new(manifest.panel3_cold_targets);
    let mut rng_cw = SplitMix64::new(manifest.panel3_cold_walks);

    let mut cold_orders_per_rule: [Vec<f64>; 5] = Default::default();
    let mut cold_steps_per_rule: [Vec<f64>; 5] = Default::default();
    let mut cold_norm_ratio_sum = [0.0f64; 5];
    let mut cold_verified_counts = [0usize; 5];
    let mut cold_restarts_sum = [0u64; 5];
    let mut cold_total_targets = 0usize;

    for c in &cold_curves {
        let sqrt_pi_n_2 = (PI * c.order as f64 / 2.0).sqrt();
        for _ in 0..manifest.panel3_cold_targets_per_curve {
            let k_secret = 2 + rng_ct.gen_range(c.order - 3);
            let q_pt = c.scalar_mul(k_secret, c.gen);
            cold_total_targets += 1;
            for (ri, &rule) in WalkRule::ALL.iter().enumerate() {
                let wseed = rng_cw.next_u64();
                let res = solve_cold_ecdlp_brent(c, q_pt, rule, wseed, heavy_pm, extreme_pm);
                assert!(res.verified && res.k_rec == k_secret);
                cold_verified_counts[ri] += 1;
                cold_restarts_sum[ri] += res.restarts as u64;
                cold_orders_per_rule[ri].push(c.order as f64);
                cold_steps_per_rule[ri].push(res.steps as f64);
                cold_norm_ratio_sum[ri] += res.steps as f64 / sqrt_pi_n_2;
            }
        }
    }

    let cold_ols: Vec<OlsFit> = (0..5)
        .map(|ri| ols_log2_fit(&cold_orders_per_rule[ri], &cold_steps_per_rule[ri]))
        .collect();
    let cold_mean_norm: Vec<f64> = (0..5)
        .map(|ri| cold_norm_ratio_sum[ri] / cold_total_targets as f64)
        .collect();
    let total_cold_solves: usize = cold_verified_counts.iter().sum();

    let elapsed_s = t0.elapsed().as_secs_f64();

    // ========================================================================
    // Serialize Deterministic JSON Output
    // ========================================================================
    let mut j = String::with_capacity(64 * 1024);
    writeln!(j, "{{").unwrap();
    writeln!(j, "  \"study_id\": \"{}\",", manifest.study_id).unwrap();
    writeln!(j, "  \"wall_s\": {:.4},", elapsed_s).unwrap();

    // Panel 1 summary
    writeln!(j, "  \"panel1_summary\": {{").unwrap();
    writeln!(j, "    \"lattes_2p\": {{").unwrap();
    writeln!(j, "      \"total_curves\": {},", tables.len()).unwrap();
    writeln!(j, "      \"total_vertices\": {},", p1a_total_vertices).unwrap();
    writeln!(j, "      \"zero_leaf_curves\": {},", p1a_all_zero_leaves).unwrap();
    writeln!(j, "      \"all_cyclic_curves\": {},", p1a_all_cyclic).unwrap();
    writeln!(j, "      \"all_indeg1_curves\": {},", p1a_all_indeg1).unwrap();
    writeln!(j, "      \"zero_merge_curves\": {},", p1a_all_zero_merges).unwrap();
    writeln!(j, "      \"exact_ord2_component_curves\": {},", p1a_all_ord_match).unwrap();
    writeln!(j, "      \"mean_tail\": 0.0,").unwrap();
    writeln!(j, "      \"leaf_frac\": 0.0,").unwrap();
    writeln!(j, "      \"indeg_var\": 0.0").unwrap();
    writeln!(j, "    }},").unwrap();

    writeln!(j, "    \"fp_star_squaring\": {{").unwrap();
    writeln!(j, "      \"total_primes\": {},", sq_primes.len()).unwrap();
    writeln!(j, "      \"exact_algebraic_match_primes\": {},", p1b_exact_all).unwrap();
    writeln!(j, "      \"leaf_frac\": 0.5,").unwrap();
    writeln!(j, "      \"indeg2_frac\": 0.5,").unwrap();
    writeln!(j, "      \"indeg1_total\": {},", p1b_rows.iter().map(|r| r.6.indeg1_count).sum::<usize>()).unwrap();
    writeln!(j, "      \"indeg_ge3_total\": {}", p1b_rows.iter().map(|r| r.6.indeg3_count + r.6.indeg_ge4_count).sum::<usize>()).unwrap();
    writeln!(j, "    }},").unwrap();

    writeln!(j, "    \"uniform_random_mapping\": {{").unwrap();
    writeln!(j, "      \"total_graphs\": {},", p1c_agg.count).unwrap();
    writeln!(j, "      \"mean_tail_fo_ratio\": {:.6},", p1c_agg.mean_tail_fo()).unwrap();
    writeln!(j, "      \"mean_cycle_fo_ratio\": {:.6},", p1c_agg.mean_cycle_fo()).unwrap();
    writeln!(j, "      \"mean_rho_fo_ratio\": {:.6},", p1c_agg.mean_rho_fo()).unwrap();
    writeln!(j, "      \"se_rho_fo_ratio\": {:.6},", p1c_agg.se_rho_fo()).unwrap();
    writeln!(j, "      \"mean_cyc_nodes_fo_ratio\": {:.6},", p1c_agg.mean_cyc_nodes_fo()).unwrap();
    writeln!(j, "      \"mean_comp_fo_ratio_ln2n\": {:.6},", p1c_agg.mean_comp_ln2n()).unwrap();
    writeln!(j, "      \"mean_comp_fo_ratio_gamma\": {:.6},", p1c_agg.mean_comp_gamma()).unwrap();
    writeln!(j, "      \"mean_leaf_frac\": {:.6},", p1c_agg.mean_leaf_frac()).unwrap();
    writeln!(j, "      \"theoretical_leaf_frac\": {:.6},", INV_E).unwrap();
    writeln!(j, "      \"mean_indeg_var\": {:.6},", p1c_agg.mean_indeg_var()).unwrap();
    writeln!(j, "      \"mean_giant_comp_frac\": {:.6}", p1c_agg.mean_giant_comp()).unwrap();
    writeln!(j, "    }}").unwrap();
    writeln!(j, "  }},").unwrap();

    // Panel 1A rows
    writeln!(j, "  \"panel1a_lattes_rows\": [").unwrap();
    for (idx, (cid, bits, p, order, ord2, exp_c, st)) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"ord2\": {}, \"components\": {}, \"expected_components\": {}, \"leaves\": {}, \"cyclic\": {}, \"max_tail\": {}, \"max_indeg\": {}, \"merges\": {}}}{}",
            cid, bits, p, order, ord2, st.num_components, exp_c, st.leaf_count, st.cyclic_count, st.max_tail, st.max_indeg, st.merge_vertices, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Panel 1B rows
    writeln!(j, "  \"panel1b_squaring_rows\": [").unwrap();
    for (idx, (pid, bits, p, e, exp_cyc, exp_mt, st, ok)) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"prime_id\": {}, \"bits\": {}, \"p\": {}, \"two_adicity_e\": {}, \"max_tail\": {}, \"mean_tail\": {:.6}, \"expected_mean_tail\": {:.6}, \"cyclic\": {}, \"expected_cyclic\": {}, \"leaf_frac\": {:.6}, \"indeg2_frac\": {:.6}, \"indeg1\": {}, \"indeg_ge3\": {}, \"exact_match\": {}}}{}",
            pid, bits, p, e, st.max_tail, st.mean_tail, exp_mt, st.cyclic_count, exp_cyc, st.leaf_frac, st.indeg2_count as f64 / st.n as f64, st.indeg1_count, st.indeg3_count + st.indeg_ge4_count, ok, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Panel 2 summary
    writeln!(j, "  \"panel2_summary\": {{").unwrap();
    writeln!(j, "    \"total_curves\": {},", tables.len()).unwrap();
    writeln!(j, "    \"reps_per_curve_r\": {},", manifest.panel2_reps_per_curve_r).unwrap();
    writeln!(j, "    \"total_graphs\": {},", p2_total_graphs).unwrap();
    writeln!(j, "    \"affine_verified_vertices\": {},", p2_total_affine_verified_vertices).unwrap();
    writeln!(
        j,
        "    \"total_indeg_gt_r_violations\": {},",
        p2_summary_rows.iter().map(|x| x.4.total_indeg_gt_r).sum::<usize>()
    ).unwrap();
    writeln!(j, "    \"by_r\": [").unwrap();
    for (idx, (r, t_leaf, t_var, t_teske, agg)) in p2_summary_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_summary_rows.len() { "," } else { "" };
        writeln!(
            j,
            "      {{\"r\": {}, \"graphs\": {}, \"mean_tail_fo\": {:.6}, \"mean_cycle_fo\": {:.6}, \"mean_rho_fo\": {:.6}, \"se_rho_fo\": {:.6}, \"theoretical_teske_rho\": {:.6}, \"mean_cyc_nodes_fo\": {:.6}, \"mean_comp_ln2n\": {:.6}, \"mean_comp_gamma\": {:.6}, \"mean_giant_comp\": {:.6}, \"mean_leaf_frac\": {:.6}, \"theoretical_leaf_frac\": {:.6}, \"mean_indeg_var\": {:.6}, \"theoretical_indeg_var\": {:.6}, \"max_indeg_seen\": {}, \"indeg_gt_r_violations\": {}}}{}",
            r,
            agg.count,
            agg.mean_tail_fo(),
            agg.mean_cycle_fo(),
            agg.mean_rho_fo(),
            agg.se_rho_fo(),
            t_teske,
            agg.mean_cyc_nodes_fo(),
            agg.mean_comp_ln2n(),
            agg.mean_comp_gamma(),
            agg.mean_giant_comp(),
            agg.mean_leaf_frac(),
            t_leaf,
            agg.mean_indeg_var(),
            t_var,
            agg.max_indeg_seen,
            agg.total_indeg_gt_r,
            comma
        ).unwrap();
    }
    writeln!(j, "    ]").unwrap();
    writeln!(j, "  }},").unwrap();

    // Panel 3 summary
    writeln!(j, "  \"panel3_summary\": {{").unwrap();
    writeln!(j, "    \"graph_curves\": {},", tables.len()).unwrap();
    writeln!(j, "    \"graph_reps_per_curve\": {},", manifest.panel3_graph_reps_per_curve).unwrap();
    writeln!(j, "    \"affine_verified_vertices\": {},", p3_total_affine_verified).unwrap();
    writeln!(j, "    \"uniform_wins_rho_vs_classic_3set\": {},", wins_rho_vs_3set).unwrap();
    writeln!(j, "    \"uniform_wins_rho_vs_heavy_skew\": {},", wins_rho_vs_heavy).unwrap();
    writeln!(j, "    \"uniform_wins_rho_vs_extreme_skew\": {},", wins_rho_vs_extreme).unwrap();
    writeln!(j, "    \"uniform_wins_var_vs_all_skew_3set\": {},", wins_var_vs_all_skew_3set).unwrap();
    writeln!(j, "    \"uniform_wins_leaf_vs_all_skew_3set\": {},", wins_leaf_vs_all_skew_3set).unwrap();
    writeln!(j, "    \"neg_quotient_beats_uniform_curves\": {},", neg_beats_uniform_curves).unwrap();
    writeln!(j, "    \"cold_curves\": {},", cold_curves.len()).unwrap();
    writeln!(j, "    \"cold_targets_per_rule\": {},", cold_total_targets).unwrap();
    writeln!(j, "    \"total_cold_solves_verified\": {},", total_cold_solves).unwrap();
    writeln!(j, "    \"rules\": [").unwrap();
    for (ri, &rule) in WalkRule::ALL.iter().enumerate() {
        let agg = &p3_rule_aggs[ri];
        let fit = &cold_ols[ri];
        let comma = if ri + 1 < 5 { "," } else { "" };
        let (rho_full, se_full, rho_quot) = if rule == WalkRule::NegQuotientR32 {
            (neg_full_rho_mean, neg_full_rho_se, agg.mean_rho_fo())
        } else {
            (agg.mean_rho_fo(), agg.se_rho_fo(), agg.mean_rho_fo())
        };
        let ratio_vs_uniform = rho_full / p3_rule_aggs[0].mean_rho_fo();
        let cold_ratio_vs_uniform = cold_mean_norm[ri] / cold_mean_norm[0];
        writeln!(
            j,
            "      {{\"rule\": \"{}\", \"graphs\": {}, \"mean_rho_fo_full_n\": {:.6}, \"se_rho_fo_full_n\": {:.6}, \"mean_rho_fo_state_space\": {:.6}, \"theoretical_rho_ratio\": {:.6}, \"graph_ratio_vs_uniform\": {:.6}, \"mean_tail_fo\": {:.6}, \"mean_cycle_fo\": {:.6}, \"mean_leaf_frac\": {:.6}, \"theoretical_leaf_frac\": {:.6}, \"mean_indeg_var\": {:.6}, \"theoretical_indeg_var\": {:.6}, \"mean_giant_comp\": {:.6}, \"cold_verified\": {}, \"cold_restarts\": {}, \"cold_mean_steps_over_sqrt_pin2\": {:.6}, \"cold_ratio_vs_uniform\": {:.6}, \"cold_ols_slope\": {:.6}, \"cold_ols_ci95\": [{:.6}, {:.6}], \"cold_ols_r2\": {:.6}}}{}",
            rule.name(),
            agg.count,
            rho_full,
            se_full,
            rho_quot,
            rule.theoretical_rho_ratio(),
            ratio_vs_uniform,
            agg.mean_tail_fo(),
            agg.mean_cycle_fo(),
            agg.mean_leaf_frac(),
            rule.theoretical_leaf_frac(),
            agg.mean_indeg_var(),
            rule.theoretical_indeg_var(),
            agg.mean_giant_comp(),
            cold_verified_counts[ri],
            cold_restarts_sum[ri],
            cold_mean_norm[ri],
            cold_ratio_vs_uniform,
            fit.slope,
            fit.ci95_low,
            fit.ci95_high,
            fit.r2,
            comma
        ).unwrap();
    }
    writeln!(j, "    ]").unwrap();
    writeln!(j, "  }},").unwrap();

    // Per-curve Panel 3 comparison rows
    writeln!(j, "  \"panel3_curve_rows\": [").unwrap();
    for (cid, ct) in tables.iter().enumerate() {
        let comma = if cid + 1 < tables.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"uniform_rho\": {:.5}, \"classic3_rho\": {:.5}, \"heavy_skew_rho\": {:.5}, \"extreme_skew_rho\": {:.5}, \"neg_quot_rho\": {:.5}, \"uniform_var\": {:.5}, \"classic3_var\": {:.5}, \"heavy_var\": {:.5}, \"extreme_var\": {:.5}}}{}",
            cid,
            ct.curve.bits,
            ct.curve.p,
            ct.curve.order,
            p3_curve_rule_rho[cid][0],
            p3_curve_rule_rho[cid][1],
            p3_curve_rule_rho[cid][2],
            p3_curve_rule_rho[cid][3],
            p3_curve_rule_rho[cid][4],
            p3_curve_rule_var[cid][0],
            p3_curve_rule_var[cid][1],
            p3_curve_rule_var[cid][2],
            p3_curve_rule_var[cid][3],
            comma
        ).unwrap();
    }
    writeln!(j, "  ]").unwrap();
    writeln!(j, "}}").unwrap();
    j
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_analyzer_bijection_and_tree() {
        let mut sc = AnalyzerScratch::new(16);
        // Pure 5-cycle: 0->1->2->3->4->0
        let st = sc.analyze(&[1, 2, 3, 4, 0]);
        assert_eq!(st.leaf_count, 0);
        assert_eq!(st.cyclic_count, 5);
        assert_eq!(st.num_components, 1);
        assert_eq!(st.max_tail, 0);
        assert_eq!(st.mean_tail, 0.0);
        assert_eq!(st.mean_cycle, 5.0);
        assert_eq!(st.indeg_var, 0.0);

        // Star into fixed point 0: 0->0, 1->0, 2->0, 3->0
        let st2 = sc.analyze(&[0, 0, 0, 0]);
        assert_eq!(st2.leaf_count, 3);
        assert_eq!(st2.cyclic_count, 1);
        assert_eq!(st2.max_indeg, 4);
        assert_eq!(st2.excess_indeg, 3);
        assert_eq!(st2.num_components, 1);
        assert!((st2.mean_tail - 0.75).abs() < 1e-12);
    }

    #[test]
    fn test_squaring_map_exact_binary_tree() {
        // p = 17: p - 1 = 16 = 2^4 * 1 (e = 4, m = 1)
        let p = 17u64;
        let next: Vec<u32> = (1..p).map(|x| (mul_mod(x, x, p) - 1) as u32).collect();
        let mut sc = AnalyzerScratch::new(16);
        let st = sc.analyze(&next);
        assert_eq!(st.max_tail, 4);
        assert_eq!(st.cyclic_count, 1);
        assert_eq!(st.leaf_count, 8);
        assert_eq!(st.indeg2_count, 8);
        assert_eq!(st.indeg1_count, 0);
        assert_eq!(st.indeg3_count + st.indeg_ge4_count, 0);
        assert!((st.mean_tail - (3.0 + 1.0 / 16.0)).abs() < 1e-12);
    }

    #[test]
    fn test_curve_table_and_lattes_2p() {
        let mut rng = SplitMix64::new(42);
        let mut used = HashSet::new();
        let c = sample_prime_order_curve(&mut rng, 10, &mut used);
        let ct = CurveTable::build(c.clone());
        assert_eq!(ct.points.len(), c.order as usize);
        assert_eq!(ct.n_quot, (c.order as usize).div_ceil(2));

        let mut next = vec![0u32; c.order as usize];
        for (k, slot) in next.iter_mut().enumerate() {
            let dbl = c.double_fast(ct.points[k], &ct.inv_tab);
            *slot = ct.point_to_idx(dbl);
            assert_eq!(*slot, ((2 * k as u64) % c.order) as u32);
        }
        let mut sc = AnalyzerScratch::new(c.order as usize);
        let st = sc.analyze(&next);
        assert_eq!(st.leaf_count, 0);
        assert_eq!(st.cyclic_count, c.order as usize);
        assert_eq!(st.indeg1_count, c.order as usize);
        assert_eq!(st.merge_vertices, 0);
        let ord2 = mult_order(2, c.order);
        assert_eq!(st.num_components, 1 + ((c.order - 1) / ord2) as usize);
    }

    #[test]
    fn test_r_adding_bounded_indeg_and_affine_parity() {
        let mut rng = SplitMix64::new(1337);
        let mut used = HashSet::new();
        let c = sample_prime_order_curve(&mut rng, 10, &mut used);
        let ct = CurveTable::build(c);
        let mut sc = AnalyzerScratch::new(ct.curve.order as usize);
        let mut next = Vec::new();
        for &r in &[2usize, 4, 8, 16] {
            let steps = sample_distinct_steps(&mut rng, ct.curve.order, r);
            build_r_adding_graph(&ct, r, 999 + r as u64, &steps, true, &mut next);
            let st = sc.analyze(&next);
            assert!(st.max_indeg <= r);
        }
    }

    #[test]
    fn test_all_five_cold_solvers_verify_exact_key() {
        let mut rng = SplitMix64::new(7777);
        let mut used = HashSet::new();
        let c = sample_prime_order_curve(&mut rng, 12, &mut used);
        let k_secret = 2 + rng.gen_range(c.order - 3);
        let q_pt = c.scalar_mul(k_secret, c.gen);
        for (idx, &rule) in WalkRule::ALL.iter().enumerate() {
            let res = solve_cold_ecdlp_brent(&c, q_pt, rule, 1000 + idx as u64, 500, 800);
            assert!(res.verified);
            assert_eq!(res.k_rec, k_secret);
            assert!(res.steps > 0);
        }
    }

    #[test]
    fn test_neg_quotient_graph_affine_parity() {
        let mut rng = SplitMix64::new(2026);
        let mut used = HashSet::new();
        let c = sample_prime_order_curve(&mut rng, 10, &mut used);
        let ct = CurveTable::build(c);
        let steps = sample_distinct_steps(&mut rng, ct.curve.order, 32);
        let mut next = Vec::new();
        build_walk_rule_graph(
            &ct,
            WalkRule::NegQuotientR32,
            5555,
            &steps,
            7,
            500,
            800,
            true,
            &mut next,
        );
        assert_eq!(next.len(), ct.n_quot);
        let mut sc = AnalyzerScratch::new(ct.n_quot);
        let st = sc.analyze(&next);
        assert_eq!(st.n, ct.n_quot);
        assert!(st.mean_rho > 0.0);
    }
}
