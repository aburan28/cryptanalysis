#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Zero-Dep Seeds Manifest Loader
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
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub stream_p1_exhaustive: u64,
    pub stream_p1_bounded: u64,
    pub stream_p1_birational: u64,
    pub stream_p2_g3: u64,
    pub stream_p2_targets: u64,
    pub stream_p2_rho: u64,
    pub p1_exhaustive_bits: Vec<u32>,
    pub p1_bounded_bits: Vec<u32>,
    pub birational_checks_per_curve: usize,
    pub bounded_cf_steps_per_curve: usize,
    pub uniformity_bins: usize,
    pub g3_primes: Vec<u64>,
    pub g3_curves_per_prime: usize,
    pub g3_cf_steps_per_curve: usize,
    pub e2e_bits: Vec<u32>,
    pub e2e_targets_per_curve: usize,
    pub rho_walk_width: usize,
    pub max_rho_steps_mult: usize,
}

fn extract_json_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn extract_json_string(text: &str, key: &str) -> String {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'));
    let inner = &after[1..];
    let end = inner.find('"').expect("unterminated string");
    inner[..end].to_string()
}

fn extract_json_u64_vec(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]") + open;
    let body = &rest[open + 1..close];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid array element"))
        .collect()
}

impl SeedsConfig {
    pub fn from_json_str(text: &str) -> Self {
        Self {
            study_id: extract_json_string(text, "study_id"),
            master_seed: extract_json_u64(text, "master_seed"),
            stream_p1_exhaustive: extract_json_u64(text, "panel1_curve_gen_exhaustive"),
            stream_p1_bounded: extract_json_u64(text, "panel1_curve_gen_bounded"),
            stream_p1_birational: extract_json_u64(text, "panel1_birational_points"),
            stream_p2_g3: extract_json_u64(text, "panel2_g3_curves"),
            stream_p2_targets: extract_json_u64(text, "panel2_e2e_targets"),
            stream_p2_rho: extract_json_u64(text, "panel2_rho_walks"),
            p1_exhaustive_bits: extract_json_u64_vec(text, "exhaustive_10_14b")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            p1_bounded_bits: extract_json_u64_vec(text, "bounded_15_18b")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            birational_checks_per_curve: extract_json_u64(text, "birational_checks_per_curve")
                as usize,
            bounded_cf_steps_per_curve: extract_json_u64(text, "bounded_cf_steps_per_curve")
                as usize,
            uniformity_bins: extract_json_u64(text, "uniformity_histogram_bins") as usize,
            g3_primes: extract_json_u64_vec(text, "primes"),
            g3_curves_per_prime: extract_json_u64(text, "curves_per_prime") as usize,
            g3_cf_steps_per_curve: extract_json_u64(text, "cf_steps_per_curve") as usize,
            e2e_bits: extract_json_u64_vec(text, "bit_schedule")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            e2e_targets_per_curve: extract_json_u64(text, "targets_per_curve") as usize,
            rho_walk_width: extract_json_u64(text, "rho_walk_width") as usize,
            max_rho_steps_mult: extract_json_u64(text, "max_rho_steps_multiplier") as usize,
        }
    }
}

// ============================================================================
// 2. Instrumented Prime-Field Arithmetic F_p & Primality Testing
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub steps: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fmul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sq(a: u64, p: u64, ctr: &mut OpCounter) -> u64 {
    fp_mul(a, a, p, ctr)
}

#[inline]
pub fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul_raw(res, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_inv_raw(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "division by zero mod {p}");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
    assert_eq!(r, 1, "not invertible mod {p}");
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ctr: &mut OpCounter) -> u64 {
    ctr.finv += 1;
    fp_inv_raw(a, p)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &q in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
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
        let mut x = fp_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul_raw(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn fp_sqrt_raw(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow_raw(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(n, q, p);
    let mut r = fp_pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_mul_raw(t, t, p);
        while t2 != 1 {
            t2 = fp_mul_raw(t2, t2, p);
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul_raw(b, b, p);
        t = fp_mul_raw(t, c, p);
        r = fp_mul_raw(r, b, p);
    }
    Some(r)
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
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

// ============================================================================
// 3. Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + A*x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EcPoint {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl EcPoint {
    pub const INF: EcPoint = EcPoint {
        inf: true,
        x: 0,
        y: 0,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

#[derive(Clone, Debug)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
    pub bits: u32,
    pub family: String,
}

impl WeierstrassCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = fp_mul_raw(pt.y, pt.y, self.p);
        let x2 = fp_mul_raw(pt.x, pt.x, self.p);
        let x3 = fp_mul_raw(x2, pt.x, self.p);
        let ax = fp_mul_raw(self.a, pt.x, self.p);
        let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        if pt.inf {
            EcPoint::INF
        } else {
            EcPoint::new(pt.x, fp_neg(pt.y, self.p))
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, ctr: &mut OpCounter) -> EcPoint {
        ctr.steps += 1;
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return EcPoint::INF;
            }
            // Doubling: lambda = (3*x1^2 + a) / (2*y1)
            let x2 = fp_sq(p1.x, p, ctr);
            let num = fp_add(fp_add(fp_add(x2, x2, p), x2, p), self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let inv = fp_inv(den, p, ctr);
            let lam = fp_mul(num, inv, p, ctr);
            let lam2 = fp_sq(lam, p, ctr);
            let x3 = fp_sub(fp_sub(lam2, p1.x, p), p1.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p, ctr), p1.y, p);
            EcPoint::new(x3, y3)
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let den = fp_sub(p2.x, p1.x, p);
            let inv = fp_inv(den, p, ctr);
            let lam = fp_mul(num, inv, p, ctr);
            let lam2 = fp_sq(lam, p, ctr);
            let x3 = fp_sub(fp_sub(lam2, p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p, ctr), p1.y, p);
            EcPoint::new(x3, y3)
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint, ctr: &mut OpCounter) -> EcPoint {
        let mut acc = EcPoint::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctr);
            }
        }
        acc
    }

    pub fn scalar_mul_raw(&self, k: u64, base: EcPoint) -> EcPoint {
        let mut dummy = OpCounter::default();
        self.scalar_mul(k, base, &mut dummy)
    }
}

/// Find the exact order of a point inside the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)]
/// if that order is prime (which uniquely certifies |E(F_p)| = N for all p >= 37).
fn certify_prime_order_hasse(p: u64, a: u64, b: u64, g: EcPoint) -> Option<u64> {
    let curve = WeierstrassCurve {
        p,
        a,
        b,
        order: 0,
        gen: g,
        bits: 0,
        family: String::new(),
    };
    let bound = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 2;

    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = EcPoint::INF;
    let mut dummy = OpCounter::default();
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, g, &mut dummy);
    }

    // Search k in [lo, hi] where [k]g == INF <=> [lo + i*m + j]g == INF <=> [lo + i*m]g == [-j]g
    let step = curve.scalar_mul_raw(m, g);
    let mut giant = curve.scalar_mul_raw(lo, g);
    let max_i = width / m + 2;
    for i in 0..=max_i {
        let neg_giant = curve.neg(giant);
        if let Some(&j) = baby.get(&neg_giant) {
            let cand = lo + i * m + j;
            if cand >= lo
                && cand <= hi
                && is_prime_u64(cand)
                && curve.scalar_mul_raw(cand, g).inf
                && !g.inf
            {
                return Some(cand);
            }
        }
        giant = curve.add(giant, step, &mut dummy);
    }
    None
}

pub fn generate_prime_order_curve(bits: u32, want_j0: bool, rng: &mut SplitMix64) -> WeierstrassCurve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    for _attempt in 0..200_000 {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p > hi {
            p -= 2;
        }
        if p < 37 || !is_prime_u64(p) {
            continue;
        }
        if want_j0 && p % 3 != 1 {
            continue;
        }
        for _c_try in 0..12 {
            let (a, b) = if want_j0 {
                (0u64, 1 + rng.gen_range(p - 1))
            } else {
                (1 + rng.gen_range(p - 1), 1 + rng.gen_range(p - 1))
            };
            // Check smooth discriminant 4*a^3 + 27*b^2 != 0 mod p
            let a2 = fp_mul_raw(a, a, p);
            let a3 = fp_mul_raw(a2, a, p);
            let b2 = fp_mul_raw(b, b, p);
            let disc = fp_add(fp_mul_raw(4 % p, a3, p), fp_mul_raw(27 % p, b2, p), p);
            if disc == 0 {
                continue;
            }
            // Pick a non-2-torsion affine point G = (x_G, y_G), y_G != 0
            let mut found_g = None;
            for _pt_try in 0..40 {
                let x = rng.gen_range(p);
                let rhs = fp_add(
                    fp_add(fp_mul_raw(fp_mul_raw(x, x, p), x, p), fp_mul_raw(a, x, p), p),
                    b,
                    p,
                );
                if rhs == 0 {
                    continue;
                }
                if let Some(y) = fp_sqrt_raw(rhs, p) {
                    if y != 0 {
                        found_g = Some(EcPoint::new(x, y));
                        break;
                    }
                }
            }
            let Some(g) = found_g else { continue };
            if let Some(order) = certify_prime_order_hasse(p, a, b, g) {
                return WeierstrassCurve {
                    p,
                    a,
                    b,
                    order,
                    gen: g,
                    bits,
                    family: if want_j0 {
                        "j0".to_string()
                    } else {
                        "generic".to_string()
                    },
                };
            }
        }
    }
    panic!("failed to generate prime-order curve at {bits}b");
}

// ============================================================================
// 4. Univariate Polynomial Arithmetic F_p[X] (Instrumented)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    /// Coefficients in ascending degree: coeffs[i] is coeff of X^i.
    /// Invariant: coeffs.last() != Some(&0). Empty vec = zero polynomial.
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let v = c % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![v] }
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    #[inline]
    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    #[inline]
    pub fn deg_or_zero(&self) -> usize {
        self.deg().unwrap_or(0)
    }

    #[inline]
    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    pub fn eval(&self, x: u64, p: u64, ctr: &mut OpCounter) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, p, ctr), c, p);
        }
        acc
    }

    pub fn eval_raw(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul_raw(acc, x, p), c, p);
        }
        acc
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = fp_add(a, b, p);
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = fp_sub(a, b, p);
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn scale(&self, s: u64, p: u64, ctr: &mut OpCounter) -> Self {
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        if s == 1 {
            return self.clone();
        }
        let coeffs = self.coeffs.iter().map(|&c| fp_mul(c, s, p, ctr)).collect();
        let mut poly = Self { coeffs };
        poly.trim();
        poly
    }

    pub fn make_monic(&self, p: u64, ctr: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lead();
        if lc == 1 {
            return self.clone();
        }
        let inv = fp_inv(lc, p, ctr);
        self.scale(inv, p, ctr)
    }

    pub fn mul(&self, other: &Self, p: u64, ctr: &mut OpCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = fp_mul(a, b, p, ctr);
                out[i + j] = fp_add(out[i + j], prod, p);
            }
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn div_rem(&self, divisor: &Self, p: u64, ctr: &mut OpCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let d_deg = divisor.deg().unwrap();
        if self.is_zero() || self.deg().unwrap() < d_deg {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let q_len = self.coeffs.len() - d_deg;
        let mut quot = vec![0u64; q_len];
        let inv_lc = if divisor.lead() == 1 {
            1
        } else {
            fp_inv(divisor.lead(), p, ctr)
        };
        for i in (0..q_len).rev() {
            let c = rem[i + d_deg];
            if c == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                c
            } else {
                fp_mul(c, inv_lc, p, ctr)
            };
            quot[i] = factor;
            for j in 0..=d_deg {
                let d_c = divisor.coeffs[j];
                if d_c != 0 {
                    let sub_term = fp_mul(factor, d_c, p, ctr);
                    rem[i + j] = fp_sub(rem[i + j], sub_term, p);
                }
            }
        }
        let mut q = Self { coeffs: quot };
        let mut r = Self { coeffs: rem };
        q.trim();
        r.trim();
        (q, r)
    }

    pub fn rem(&self, divisor: &Self, p: u64, ctr: &mut OpCounter) -> Self {
        self.div_rem(divisor, p, ctr).1
    }

    pub fn derivative(&self, p: u64) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(fp_mul_raw(c, (i as u64) % p, p));
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn gcd(a: &Self, b: &Self, p: u64, ctr: &mut OpCounter) -> Self {
        let mut r0 = a.clone();
        let mut r1 = b.clone();
        while !r1.is_zero() {
            let r2 = r0.rem(&r1, p, ctr);
            r0 = r1;
            r1 = r2;
        }
        r0.make_monic(p, ctr)
    }

    /// Extended Euclidean algorithm: returns (g, u, v) with g monic and u*a + v*b = g.
    pub fn ext_gcd(a: &Self, b: &Self, p: u64, ctr: &mut OpCounter) -> (Self, Self, Self) {
        let (mut r0, mut r1) = (a.clone(), b.clone());
        let (mut s0, mut s1) = (Self::one(), Self::zero());
        let (mut t0, mut t1) = (Self::zero(), Self::one());
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(&r1, p, ctr);
            let s2 = s0.sub(&q.mul(&s1, p, ctr), p);
            let t2 = t0.sub(&q.mul(&t1, p, ctr), p);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (Self::zero(), Self::zero(), Self::zero());
        }
        let lc = r0.lead();
        if lc == 1 {
            (r0, s0, t0)
        } else {
            let inv = fp_inv(lc, p, ctr);
            (
                r0.scale(inv, p, ctr),
                s0.scale(inv, p, ctr),
                t0.scale(inv, p, ctr),
            )
        }
    }

    pub fn is_squarefree(&self, p: u64) -> bool {
        if self.deg_or_zero() == 0 {
            return !self.is_zero();
        }
        let deriv = self.derivative(p);
        let mut dummy = OpCounter::default();
        let g = Self::gcd(self, &deriv, p, &mut dummy);
        g.deg() == Some(0)
    }

    /// Compute (base^exp) mod modulus in F_p[X].
    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64, ctr: &mut OpCounter) -> Self {
        let mut res = Self::one().rem(modulus, p, ctr);
        let mut base = self.rem(modulus, p, ctr);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base, p, ctr).rem(modulus, p, ctr);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, p, ctr).rem(modulus, p, ctr);
            }
        }
        res
    }
}

/// Exact floor square root S(X) = floor(sqrt(D(X))) for monic even-degree D(X) over F_p (p > 2).
/// Guarantees deg(S) = deg(D)/2 and deg(D - S^2) <= deg(D)/2 - 1.
pub fn poly_floor_sqrt(d: &Poly, p: u64) -> Poly {
    let deg_d = d.deg().expect("D cannot be zero");
    assert!(deg_d.is_multiple_of(2) && deg_d >= 2, "D must have even degree >= 2");
    assert_eq!(d.lead(), 1, "D must be monic");
    let h = deg_d / 2; // = g + 1
    let inv2 = fp_inv_raw(2, p);
    let mut s = vec![0u64; h + 1];
    s[h] = 1;
    for k in 1..=h {
        let idx = h - k;
        let target_deg = deg_d - k;
        let d_coeff = d.coeffs.get(target_deg).copied().unwrap_or(0);
        let mut cross = 0u64;
        for i in (idx + 1)..=h {
            let j = target_deg - i;
            if j > idx && j <= h {
                cross = fp_add(cross, fp_mul_raw(s[i], s[j], p), p);
            }
        }
        let diff = fp_sub(d_coeff, cross, p);
        s[idx] = fp_mul_raw(diff, inv2, p);
    }
    let s_poly = Poly::from_coeffs(s, p);
    let mut dummy = OpCounter::default();
    let rem = d.sub(&s_poly.mul(&s_poly, p, &mut dummy), p);
    assert!(
        rem.is_zero() || rem.deg().unwrap() < h,
        "floor sqrt failed degree bound"
    );
    s_poly
}

/// Count distinct F_p-rational roots via deg(gcd(Q, X^p - X)).
pub fn count_distinct_fp_roots(q: &Poly, p: u64) -> usize {
    if q.is_zero() || q.deg() == Some(0) {
        return 0;
    }
    let mut dummy = OpCounter::default();
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, q, p, &mut dummy);
    let xp_minus_x = xp.sub(&x_poly.rem(q, p, &mut dummy), p);
    let g = Poly::gcd(q, &xp_minus_x, p, &mut dummy);
    g.deg_or_zero()
}

/// Explicitly find all F_p-rational roots of Q(X) for small primes p (e.g. p <= 251)
/// and verify complete linear splitting Q(X) = prod (X - r_j) and P(r_j)^2 == D(r_j) mod p.
pub fn verify_complete_splitting_small_p(
    q: &Poly,
    p_poly: &Poly,
    d: &Poly,
    p: u64,
) -> Option<Vec<u64>> {
    let deg_q = q.deg()?;
    if deg_q < 2 {
        return None;
    }
    let distinct = count_distinct_fp_roots(q, p);
    if distinct != deg_q {
        return None;
    }
    let mut roots = Vec::with_capacity(deg_q);
    for r in 0..p {
        if q.eval_raw(r, p) == 0 {
            roots.push(r);
        }
    }
    assert_eq!(
        roots.len(),
        deg_q,
        "root scan disagreed with gcd(Q, X^p - X)"
    );
    // Explicitly verify Q(X) == prod_{r in roots} (X - r)
    let mut dummy = OpCounter::default();
    let mut prod = Poly::one();
    for &r in &roots {
        let lin = Poly::from_coeffs(vec![fp_neg(r, p), 1], p);
        prod = prod.mul(&lin, p, &mut dummy);
        // Verify factor-base curve equation P(r)^2 == D(r) mod p
        let pr = p_poly.eval_raw(r, p);
        let dr = d.eval_raw(r, p);
        assert_eq!(
            fp_mul_raw(pr, pr, p),
            dr,
            "ideal split point failed Y^2 = D(X)"
        );
    }
    assert_eq!(&prod, q, "linear product failed to reconstruct Q(X)");
    Some(roots)
}

// ============================================================================
// 5. Real-Quadratic Quartic Model C_4 : Y^2 = D_4(X) & Birational Map
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum QuarticPoint {
    InfPlus,
    InfMinus,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct QuarticModel {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub x_g: u64,
    pub y_g: u64,
    pub d4: Poly,
    pub s: Poly,
    /// Precomputed first CF ideal (Q_1, P_1) corresponding to [2]G (distance 2).
    pub q1: Poly,
    pub p1: Poly,
}

impl QuarticModel {
    pub fn from_weierstrass(curve: &WeierstrassCurve) -> Self {
        let p = curve.p;
        assert!(!curve.gen.inf && curve.gen.y != 0);
        let xg = curve.gen.x;
        let yg = curve.gen.y;
        // D_4(X) = X^4 - 6*xG*X^2 - 8*yG*X - (3*xG^2 + 4*A)
        let c2 = fp_neg(fp_mul_raw(6 % p, xg, p), p);
        let c1 = fp_neg(fp_mul_raw(8 % p, yg, p), p);
        let xg2 = fp_mul_raw(xg, xg, p);
        let c0 = fp_neg(
            fp_add(fp_mul_raw(3 % p, xg2, p), fp_mul_raw(4 % p, curve.a, p), p),
            p,
        );
        let d4 = Poly::from_coeffs(vec![c0, c1, c2, 0, 1], p);
        assert!(d4.is_squarefree(p), "D_4 must be squarefree");
        let s = poly_floor_sqrt(&d4, p);
        assert_eq!(s.deg(), Some(2));

        let mut dummy = OpCounter::default();
        let d_minus_s2 = d4.sub(&s.mul(&s, p, &mut dummy), p);
        assert_eq!(
            d_minus_s2.deg(),
            Some(1),
            "deg(D_4 - S^2) must equal 1 when y_G != 0"
        );
        let q1 = d_minus_s2.make_monic(p, &mut dummy);
        let p1 = s.clone();

        Self {
            p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            x_g: xg,
            y_g: yg,
            d4,
            s,
            q1,
            p1,
        }
    }

    pub fn is_on_quartic(&self, qp: QuarticPoint) -> bool {
        match qp {
            QuarticPoint::InfPlus | QuarticPoint::InfMinus => true,
            QuarticPoint::Affine(x, y) => {
                fp_mul_raw(y, y, self.p) == self.d4.eval_raw(x, self.p)
            }
        }
    }

    pub fn to_quartic(&self, pt: EcPoint, ctr: &mut OpCounter) -> QuarticPoint {
        if pt.inf {
            return QuarticPoint::InfPlus;
        }
        let p = self.p;
        if pt.x == self.x_g {
            if pt.y == self.y_g {
                return QuarticPoint::InfMinus;
            }
            // P = -G = (x_G, -y_G): X = -(3*x_G^2 + A) / (2*y_G), Y = 3*x_G - X^2
            let xg2 = fp_sq(self.x_g, p, ctr);
            let num = fp_add(fp_add(fp_add(xg2, xg2, p), xg2, p), self.a, p);
            let den = fp_add(self.y_g, self.y_g, p);
            let inv = fp_inv(den, p, ctr);
            let cap_x = fp_neg(fp_mul(num, inv, p, ctr), p);
            let cap_x2 = fp_sq(cap_x, p, ctr);
            let three_xg = fp_add(fp_add(self.x_g, self.x_g, p), self.x_g, p);
            let cap_y = fp_sub(three_xg, cap_x2, p);
            return QuarticPoint::Affine(cap_x, cap_y);
        }
        let num = fp_add(pt.y, self.y_g, p);
        let den = fp_sub(pt.x, self.x_g, p);
        let inv = fp_inv(den, p, ctr);
        let cap_x = fp_mul(num, inv, p, ctr);
        let cap_x2 = fp_sq(cap_x, p, ctr);
        let cap_y = fp_sub(fp_add(fp_add(pt.x, pt.x, p), self.x_g, p), cap_x2, p);
        QuarticPoint::Affine(cap_x, cap_y)
    }

    pub fn to_weierstrass(&self, qp: QuarticPoint) -> EcPoint {
        match qp {
            QuarticPoint::InfPlus => EcPoint::INF,
            QuarticPoint::InfMinus => EcPoint::new(self.x_g, self.y_g),
            QuarticPoint::Affine(cap_x, cap_y) => {
                let p = self.p;
                let inv2 = fp_inv_raw(2, p);
                let x2 = fp_mul_raw(cap_x, cap_x, p);
                let x = fp_mul_raw(fp_add(fp_sub(x2, self.x_g, p), cap_y, p), inv2, p);
                let y = fp_sub(fp_mul_raw(cap_x, fp_sub(x, self.x_g, p), p), self.y_g, p);
                EcPoint::new(x, y)
            }
        }
    }
}

// ============================================================================
// 6. Generic Artin-Stein Continued-Fraction Engine (Any Genus g >= 1)
// ============================================================================

#[derive(Clone, Debug)]
pub struct CfEngine {
    pub p: u64,
    pub genus: usize,
    pub d: Poly,
    pub s: Poly,
    pub q_cur: Poly,
    pub p_cur: Poly,
    pub step_idx: usize,
}

#[derive(Clone, Debug)]
pub struct CfStepOutput {
    pub step_idx: usize,
    pub deg_q_before: usize,
    pub deg_a: usize,
    pub deg_q_after: usize,
    pub a_poly: Poly,
    pub q_after: Poly,
    pub p_after: Poly,
}

impl CfEngine {
    pub fn new(d: Poly, p: u64) -> Self {
        let deg_d = d.deg().expect("D must be nonzero");
        assert!(deg_d >= 4 && deg_d.is_multiple_of(2), "deg(D) must be even >= 4");
        assert_eq!(d.lead(), 1, "D must be monic");
        let genus = deg_d / 2 - 1;
        let s = poly_floor_sqrt(&d, p);
        // Perform the initial step i = 0 (P_0 = 0, Q_0 = 1, a_0 = S -> P_1 = S, Q_1 = monic(D - S^2))
        let mut dummy = OpCounter::default();
        let p1 = s.clone();
        let q1 = d.sub(&p1.mul(&p1, p, &mut dummy), p).make_monic(p, &mut dummy);
        Self {
            p,
            genus,
            d,
            s,
            q_cur: q1,
            p_cur: p1,
            step_idx: 1,
        }
    }

    /// Execute one periodic Artin-Stein CF step i >= 1:
    /// P_i + S = a_i * Q_i + r_i,  P_{i+1} = S - r_i,  Q_{i+1} = monic((D - P_{i+1}^2) / Q_i).
    pub fn step(&mut self, ctr: &mut OpCounter) -> CfStepOutput {
        let p = self.p;
        let deg_q_before = self.q_cur.deg_or_zero();
        let sum_ps = self.p_cur.add(&self.s, p);
        let (a_poly, r_poly) = sum_ps.div_rem(&self.q_cur, p, ctr);
        let deg_a = a_poly.deg_or_zero();
        debug_assert_eq!(deg_a + deg_q_before, self.genus + 1);

        let p_next = self.s.sub(&r_poly, p);
        let p_next_sq = p_next.mul(&p_next, p, ctr);
        let num = self.d.sub(&p_next_sq, p);
        let (q_raw, rem) = num.div_rem(&self.q_cur, p, ctr);
        assert!(rem.is_zero(), "exact polynomial division failed in CF step");
        let q_next = q_raw.make_monic(p, ctr);
        let deg_q_after = q_next.deg_or_zero();
        assert!(
            deg_q_after <= self.genus,
            "reduced ideal degree exceeded genus"
        );

        let out_idx = self.step_idx;
        self.q_cur = q_next.clone();
        self.p_cur = p_next.clone();
        self.step_idx += 1;

        CfStepOutput {
            step_idx: out_idx,
            deg_q_before,
            deg_a,
            deg_q_after,
            a_poly,
            q_after: q_next,
            p_after: p_next,
        }
    }
}

// ============================================================================
// 7. Exact Real-Quadratic Infrastructure Arithmetic on C_4 (f-Representations)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct InfraElem {
    /// Monic polynomial Q of degree 0 or 1.
    pub q: Poly,
    /// Canonically adapted polynomial P = S - ((S - P) mod Q).
    pub p: Poly,
    /// f-representation distance offset: 0 or 1 when deg(Q) == 0; always 0 when deg(Q) == 1.
    pub f: u8,
}

impl QuarticModel {
    pub fn infra_identity(&self) -> InfraElem {
        InfraElem {
            q: Poly::one(),
            p: self.s.clone(),
            f: 0,
        }
    }

    pub fn infra_generator(&self) -> InfraElem {
        InfraElem {
            q: Poly::one(),
            p: self.s.clone(),
            f: 1,
        }
    }

    pub fn infra_from_quartic(&self, qp: QuarticPoint, ctr: &mut OpCounter) -> InfraElem {
        match qp {
            QuarticPoint::InfPlus => self.infra_identity(),
            QuarticPoint::InfMinus => self.infra_generator(),
            QuarticPoint::Affine(x0, y0) => {
                let q = Poly::from_coeffs(vec![fp_neg(x0, self.p), 1], self.p);
                let s_at_x0 = self.s.eval(x0, self.p, ctr);
                let diff = fp_sub(s_at_x0, y0, self.p);
                let p_poly = self.s.sub(&Poly::constant(diff, self.p), self.p);
                InfraElem { q, p: p_poly, f: 0 }
            }
        }
    }

    pub fn infra_to_quartic(&self, elem: &InfraElem) -> QuarticPoint {
        if elem.q.deg_or_zero() == 0 {
            if elem.f == 0 {
                QuarticPoint::InfPlus
            } else {
                QuarticPoint::InfMinus
            }
        } else {
            // Q(X) = X + c0 => root is X0 = -c0
            let x0 = fp_neg(elem.q.coeffs[0], self.p);
            let y0 = elem.p.eval_raw(x0, self.p);
            QuarticPoint::Affine(x0, y0)
        }
    }

    /// Canonical Stein adapted basis: P_can = S - ((S - P) mod Q).
    fn adapt_p(&self, q: &Poly, p_poly: &Poly, ctr: &mut OpCounter) -> Poly {
        if q.deg_or_zero() == 0 {
            return self.s.clone();
        }
        let r = self.s.sub(p_poly, self.p).rem(q, self.p, ctr);
        self.s.sub(&r, self.p)
    }

    /// Exact Artin-Stein CF baby step advancing infrastructure distance by +1.
    pub fn infra_baby_step(&self, elem: &InfraElem, ctr: &mut OpCounter) -> InfraElem {
        ctr.steps += 1;
        if elem.q.deg_or_zero() == 0 {
            if elem.f == 0 {
                return self.infra_generator();
            } else {
                // Distance 1 -> 2: exact CF step from (1, S) produces (Q_1, P_1)
                let p_next = self.s.clone();
                let num = self.d4.sub(&p_next.mul(&p_next, self.p, ctr), self.p);
                let q_next = num.make_monic(self.p, ctr);
                let p_can = self.adapt_p(&q_next, &p_next, ctr);
                return InfraElem {
                    q: q_next,
                    p: p_can,
                    f: 0,
                };
            }
        }
        // deg(Q) == 1: execute exact Artin-Stein CF baby step
        let sum_ps = elem.p.add(&self.s, self.p);
        let (_, r) = sum_ps.div_rem(&elem.q, self.p, ctr);
        let p_next = self.s.sub(&r, self.p);
        let num = self.d4.sub(&p_next.mul(&p_next, self.p, ctr), self.p);
        let (q_raw, rem) = num.div_rem(&elem.q, self.p, ctr);
        debug_assert!(rem.is_zero());
        let q_next = q_raw.make_monic(self.p, ctr);
        let p_can = self.adapt_p(&q_next, &p_next, ctr);
        InfraElem {
            q: q_next,
            p: p_can,
            f: 0,
        }
    }

    /// Exact Stein-Scheidler real-quadratic infrastructure giant step (Cantor ideal composition
    /// + adapted real-quadratic reduction + exact distance adjustment).
    pub fn infra_add(&self, a: &InfraElem, b: &InfraElem, ctr: &mut OpCounter) -> InfraElem {
        if a.q.deg_or_zero() == 0 {
            return if a.f == 0 {
                ctr.steps += 1;
                b.clone()
            } else {
                self.infra_baby_step(b, ctr)
            };
        }
        if b.q.deg_or_zero() == 0 {
            return if b.f == 0 {
                ctr.steps += 1;
                a.clone()
            } else {
                self.infra_baby_step(a, ctr)
            };
        }
        ctr.steps += 1;
        let p = self.p;
        // 1. Cantor ideal composition via extended GCD in F_p[X]
        let (g1, u1, _u2) = Poly::ext_gcd(&a.q, &b.q, p, ctr);
        let p_sum = a.p.add(&b.p, p);
        let (g, v1, v2) = Poly::ext_gcd(&g1, &p_sum, p, ctr);
        if g.deg_or_zero() == 1 {
            // Opposite points P + (G - P) = G => distance 1 => ([1, S], f = 1)
            return self.infra_generator();
        }
        // g == 1: compose Q_comp = Q_1 * Q_2 (deg 2)
        let q_comp = a.q.mul(&b.q, p, ctr);
        let p_diff = b.p.sub(&a.p, p);
        let term1 = v1.mul(&u1, p, ctr).mul(&p_diff, p, ctr);
        let term2 = if v2.is_zero() {
            Poly::zero()
        } else {
            let num1 = self.d4.sub(&a.p.mul(&a.p, p, ctr), p);
            let (q1_cof, rem1) = num1.div_rem(&a.q, p, ctr);
            debug_assert!(rem1.is_zero());
            v2.mul(&q1_cof, p, ctr)
        };
        let shift = term1.add(&term2, p);
        let p_comp = a.p.add(&a.q.mul(&shift, p, ctr), p).rem(&q_comp, p, ctr);

        // 2. Real-quadratic Stein reduction: P_adapt = S - ((S - P_comp) mod Q_comp)
        let p_adapt = self.adapt_p(&q_comp, &p_comp, ctr);
        let num = self.d4.sub(&p_adapt.mul(&p_adapt, p, ctr), p);
        let (q_red_raw, rem_red) = num.div_rem(&q_comp, p, ctr);
        debug_assert!(rem_red.is_zero());
        let q_red = q_red_raw.make_monic(p, ctr);

        // 3. Exact distance adjustment:
        //    - deg(Q_red) == 1 => distance = d_a + d_b - 1 => 1 CF baby step
        //    - deg(Q_red) == 0 => distance = d_a + d_b - 2 => distance +2 => (Q_1, P_1)
        if q_red.deg_or_zero() == 0 {
            return InfraElem {
                q: self.q1.clone(),
                p: self.p1.clone(),
                f: 0,
            };
        }
        // P_red = -P_adapt adapted mod Q_red: S - ((S + P_adapt) mod Q_red)
        let r_neg = self.s.add(&p_adapt, p).rem(&q_red, p, ctr);
        let p_red = self.s.sub(&r_neg, p);
        let reduced = InfraElem {
            q: q_red,
            p: p_red,
            f: 0,
        };
        // Exact +1 baby step without double-counting the giant step in ctr.steps
        let saved_steps = ctr.steps;
        let final_elem = self.infra_baby_step(&reduced, ctr);
        ctr.steps = saved_steps;
        final_elem
    }

    /// Hyperelliptic involution iota([Q, P]) = [Q, -P mod Q] on C_4,
    /// which maps [k]G -> [1 - k]G in E(F_p) using zero field inversions.
    pub fn infra_involution(&self, elem: &InfraElem, ctr: &mut OpCounter) -> InfraElem {
        if elem.q.deg_or_zero() == 0 {
            return if elem.f == 0 {
                self.infra_generator()
            } else {
                self.infra_identity()
            };
        }
        // P_inv = S - ((S + P) mod Q) => P_inv(X_0) = -P(X_0)
        let r = self.s.add(&elem.p, self.p).rem(&elem.q, self.p, ctr);
        let p_inv = self.s.sub(&r, self.p);
        InfraElem {
            q: elem.q.clone(),
            p: p_inv,
            f: 0,
        }
    }

    pub fn infra_scalar_mul(&self, mut k: u64, mut base: InfraElem, ctr: &mut OpCounter) -> InfraElem {
        let mut acc = self.infra_identity();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.infra_add(&acc, &base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.infra_add(&base, &base, ctr);
            }
        }
        acc
    }
}

// ============================================================================
// 8. Matched Scalar-Blind E2E Solvers (BSGS & Pollard Rho in C_4 vs Weierstrass)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveMetrics {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_us: f64,
    pub restarts: u64,
}

/// Scalar-blind Stein-Williams BSGS directly in C_4 real-quadratic infrastructure.
pub fn solve_cf_infrastructure_bsgs(
    curve: &WeierstrassCurve,
    model: &QuarticModel,
    target_q: EcPoint,
) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let n = curve.order;
    let m = isqrt_u64(n) + 1;

    let qp = model.to_quartic(target_q, &mut ctr);
    let target_infra = model.infra_from_quartic(qp, &mut ctr);

    // Baby-step table via exact Artin-Stein CF baby steps (distance 0..m-1)
    let mut table: HashMap<InfraElem, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = model.infra_identity();
    for j in 0..m {
        table.insert(cur.clone(), j);
        cur = model.infra_baby_step(&cur, &mut ctr);
    }
    // After loop, cur = [m]G. One more baby step gives [m + 1]G,
    // and hyperelliptic involution gives iota([m + 1]G) = G - [m + 1]G = [-m]G!
    let m_plus_1 = model.infra_baby_step(&cur, &mut ctr);
    let giant_step = model.infra_involution(&m_plus_1, &mut ctr);

    let mut h = target_infra;
    let mut rec = None;
    for i in 0..=m {
        if let Some(&j) = table.get(&h) {
            rec = Some((i * m + j) % n);
            break;
        }
        h = model.infra_add(&h, &giant_step, &mut ctr);
    }

    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    let recovered_k = rec.expect("cf_infrastructure_bsgs failed to find collision");
    let verified = curve.scalar_mul_raw(recovered_k, curve.gen) == target_q;
    SolveMetrics {
        recovered_k,
        verified,
        steps: ctr.steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        wall_us,
        restarts: 0,
    }
}

fn hash_infra_partition(elem: &InfraElem, salt: u64, mask: usize) -> usize {
    let mut h: u64 = salt ^ (elem.f as u64);
    if let Some(&c0) = elem.q.coeffs.first() {
        h ^= c0.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
    if let Some(&p0) = elem.p.coeffs.first() {
        h ^= p0.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    }
    h ^= h >> 31;
    (h as usize) & mask
}

fn hash_ec_partition(pt: EcPoint, salt: u64, mask: usize) -> usize {
    if pt.inf {
        return (salt as usize) & mask;
    }
    let mut h = salt
        ^ pt.x.wrapping_mul(0x9e37_79b9_7f4a_7c15)
        ^ pt.y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h ^= h >> 31;
    (h as usize) & mask
}

/// Deterministic W=16 distinct (i_r, j_r) index pairs into 8-step doubling ladders
/// of G and Q (total precomp = 7 + 7 + 16 = 30 ops, strictly O(W) independent of log N).
fn generate_rho_ladder_pairs(width: usize, seed: u64) -> Vec<(usize, usize)> {
    let mut rng = SplitMix64::new(seed);
    let mut all_pairs: Vec<(usize, usize)> = Vec::with_capacity(64);
    for i in 0..8usize {
        for j in 0..8usize {
            all_pairs.push((i, j));
        }
    }
    // Fisher-Yates shuffle
    for i in (1..all_pairs.len()).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        all_pairs.swap(i, j);
    }
    all_pairs.truncate(width);
    all_pairs
}

/// Scalar-blind W=16 cycle-free Brent Pollard rho directly in C_4 real-quadratic infrastructure.
pub fn solve_cf_infrastructure_rho(
    curve: &WeierstrassCurve,
    model: &QuarticModel,
    target_q: EcPoint,
    width: usize,
    max_mult: usize,
    walk_seed: u64,
) -> SolveMetrics {
    assert!(width.is_power_of_two());
    let mask = width - 1;
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let n = curve.order;
    let pairs = generate_rho_ladder_pairs(width, walk_seed);

    let qp = model.to_quartic(target_q, &mut ctr);
    let target_infra = model.infra_from_quartic(qp, &mut ctr);
    let gen_infra = model.infra_generator();

    let mut g_lad: Vec<(InfraElem, u64)> = Vec::with_capacity(8);
    let mut q_lad: Vec<(InfraElem, u64)> = Vec::with_capacity(8);
    g_lad.push((gen_infra, 1));
    q_lad.push((target_infra, 1));
    for k in 1..8usize {
        let g_next = model.infra_add(&g_lad[k - 1].0, &g_lad[k - 1].0, &mut ctr);
        let q_next = model.infra_add(&q_lad[k - 1].0, &q_lad[k - 1].0, &mut ctr);
        g_lad.push((g_next, fp_add(g_lad[k - 1].1, g_lad[k - 1].1, n)));
        q_lad.push((q_next, fp_add(q_lad[k - 1].1, q_lad[k - 1].1, n)));
    }
    let mut step_elems: Vec<InfraElem> = Vec::with_capacity(width);
    let mut step_coeffs: Vec<(u64, u64)> = Vec::with_capacity(width);
    for &(ig, iq) in &pairs {
        step_elems.push(model.infra_add(&g_lad[ig].0, &q_lad[iq].0, &mut ctr));
        step_coeffs.push((g_lad[ig].1, q_lad[iq].1));
    }

    let max_steps = (max_mult as u64) * (isqrt_u64(n) + 4);
    let mut rng = SplitMix64::new(walk_seed ^ 0xa5a5_5a5a_1234_5678);

    for restarts in 0..16u64 {
        let salt = rng.next_u64();
        let s0 = rng.gen_range(width as u64) as usize;
        let s1 = rng.gen_range(width as u64) as usize;
        let mut tort = model.infra_add(&step_elems[s0], &step_elems[s1], &mut ctr);
        let mut ta = fp_add(step_coeffs[s0].0, step_coeffs[s1].0, n);
        let mut tb = fp_add(step_coeffs[s0].1, step_coeffs[s1].1, n);

        let idx0 = hash_infra_partition(&tort, salt, mask);
        let mut hare = model.infra_add(&tort, &step_elems[idx0], &mut ctr);
        let mut ha = fp_add(ta, step_coeffs[idx0].0, n);
        let mut hb = fp_add(tb, step_coeffs[idx0].1, n);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut walk_steps = 0u64;

        while walk_steps < max_steps {
            if tort == hare {
                if tb != hb {
                    let num = fp_sub(ta, ha, n);
                    let den = fp_sub(hb, tb, n);
                    let k_rec = fp_mul_raw(num, fp_inv_raw(den, n), n);
                    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
                    let verified = curve.scalar_mul_raw(k_rec, curve.gen) == target_q;
                    return SolveMetrics {
                        recovered_k: k_rec,
                        verified,
                        steps: ctr.steps,
                        fmul: ctr.fmul,
                        finv: ctr.finv,
                        ops30: ctr.ops30(),
                        wall_us,
                        restarts,
                    };
                }
                break;
            }
            if power == lam {
                tort = hare.clone();
                ta = ha;
                tb = hb;
                power *= 2;
                lam = 0;
            }
            let idx = hash_infra_partition(&hare, salt, mask);
            hare = model.infra_add(&hare, &step_elems[idx], &mut ctr);
            ha = fp_add(ha, step_coeffs[idx].0, n);
            hb = fp_add(hb, step_coeffs[idx].1, n);
            lam += 1;
            walk_steps += 1;
        }
    }
    panic!("cf_infrastructure_rho exceeded restart cap on N={n}");
}

/// Matched scalar-blind W=16 cycle-free Brent Pollard rho in affine Weierstrass E(F_p).
pub fn solve_weierstrass_rho(
    curve: &WeierstrassCurve,
    target_q: EcPoint,
    width: usize,
    max_mult: usize,
    walk_seed: u64,
) -> SolveMetrics {
    assert!(width.is_power_of_two());
    let mask = width - 1;
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let n = curve.order;
    let pairs = generate_rho_ladder_pairs(width, walk_seed);

    let mut g_lad: Vec<(EcPoint, u64)> = Vec::with_capacity(8);
    let mut q_lad: Vec<(EcPoint, u64)> = Vec::with_capacity(8);
    g_lad.push((curve.gen, 1));
    q_lad.push((target_q, 1));
    for k in 1..8usize {
        let g_next = curve.add(g_lad[k - 1].0, g_lad[k - 1].0, &mut ctr);
        let q_next = curve.add(q_lad[k - 1].0, q_lad[k - 1].0, &mut ctr);
        g_lad.push((g_next, fp_add(g_lad[k - 1].1, g_lad[k - 1].1, n)));
        q_lad.push((q_next, fp_add(q_lad[k - 1].1, q_lad[k - 1].1, n)));
    }
    let mut step_pts: Vec<EcPoint> = Vec::with_capacity(width);
    let mut step_coeffs: Vec<(u64, u64)> = Vec::with_capacity(width);
    for &(ig, iq) in &pairs {
        step_pts.push(curve.add(g_lad[ig].0, q_lad[iq].0, &mut ctr));
        step_coeffs.push((g_lad[ig].1, q_lad[iq].1));
    }

    let max_steps = (max_mult as u64) * (isqrt_u64(n) + 4);
    let mut rng = SplitMix64::new(walk_seed ^ 0xa5a5_5a5a_1234_5678);

    for restarts in 0..16u64 {
        let salt = rng.next_u64();
        let s0 = rng.gen_range(width as u64) as usize;
        let s1 = rng.gen_range(width as u64) as usize;
        let mut tort = curve.add(step_pts[s0], step_pts[s1], &mut ctr);
        let mut ta = fp_add(step_coeffs[s0].0, step_coeffs[s1].0, n);
        let mut tb = fp_add(step_coeffs[s0].1, step_coeffs[s1].1, n);

        let idx0 = hash_ec_partition(tort, salt, mask);
        let mut hare = curve.add(tort, step_pts[idx0], &mut ctr);
        let mut ha = fp_add(ta, step_coeffs[idx0].0, n);
        let mut hb = fp_add(tb, step_coeffs[idx0].1, n);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut walk_steps = 0u64;

        while walk_steps < max_steps {
            if tort == hare {
                if tb != hb {
                    let num = fp_sub(ta, ha, n);
                    let den = fp_sub(hb, tb, n);
                    let k_rec = fp_mul_raw(num, fp_inv_raw(den, n), n);
                    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
                    let verified = curve.scalar_mul_raw(k_rec, curve.gen) == target_q;
                    return SolveMetrics {
                        recovered_k: k_rec,
                        verified,
                        steps: ctr.steps,
                        fmul: ctr.fmul,
                        finv: ctr.finv,
                        ops30: ctr.ops30(),
                        wall_us,
                        restarts,
                    };
                }
                break;
            }
            if power == lam {
                tort = hare;
                ta = ha;
                tb = hb;
                power *= 2;
                lam = 0;
            }
            let idx = hash_ec_partition(hare, salt, mask);
            hare = curve.add(hare, step_pts[idx], &mut ctr);
            ha = fp_add(ha, step_coeffs[idx].0, n);
            hb = fp_add(hb, step_coeffs[idx].1, n);
            lam += 1;
            walk_steps += 1;
        }
    }
    panic!("weierstrass_rho exceeded restart cap on N={n}");
}

// ============================================================================
// 9. Panel Runners & OLS Statistics
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1CurveResult {
    pub curve_idx: usize,
    pub bits: u32,
    pub family: String,
    pub mode: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub birational_checks: usize,
    pub birational_passed: usize,
    pub cf_steps_walked: usize,
    pub exhaustive_period: Option<u64>,
    pub exact_regulator: Option<u64>,
    pub regulator_eq_order: bool,
    pub giant_order_eq_n: bool,
    pub max_deg_q: usize,
    pub deg_q_eq_0: usize,
    pub deg_q_eq_1: usize,
    pub deg_q_ge_2: usize,
    pub multi_factor_splits: usize,
    pub deg_a_eq_1: usize,
    pub deg_a_eq_2: usize,
    pub deg_a_ge_3: usize,
    pub frac_deg_a_eq_1: f64,
    pub frac_deg_a_ge_2: f64,
    pub root_chi2_stat: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2G3CurveResult {
    pub curve_idx: usize,
    pub p: u64,
    pub cf_steps: usize,
    pub deg_q_0: usize,
    pub deg_q_1: usize,
    pub deg_q_2: usize,
    pub deg_q_3: usize,
    pub deg_a_1: usize,
    pub deg_a_ge_2: usize,
    pub complete_3_linear_splits: usize,
    pub complete_3_linear_verified: usize,
    pub complete_split_rate: f64,
    pub theoretical_split_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2E2ERow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub targets: usize,
    pub bsgs_verified: usize,
    pub infra_rho_verified: usize,
    pub weier_rho_verified: usize,
    pub bsgs_mean_steps: f64,
    pub bsgs_mean_fmul: f64,
    pub bsgs_mean_finv: f64,
    pub bsgs_mean_ops30: f64,
    pub bsgs_mean_wall_us: f64,
    pub infra_rho_mean_steps: f64,
    pub infra_rho_mean_fmul: f64,
    pub infra_rho_mean_finv: f64,
    pub infra_rho_mean_ops30: f64,
    pub infra_rho_mean_wall_us: f64,
    pub infra_rho_restarts: u64,
    pub weier_rho_mean_steps: f64,
    pub weier_rho_mean_fmul: f64,
    pub weier_rho_mean_finv: f64,
    pub weier_rho_mean_ops30: f64,
    pub weier_rho_mean_wall_us: f64,
    pub weier_rho_restarts: u64,
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut ss_tot = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
        ss_tot += (y - my) * (y - my);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    let mut ss_res = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = intercept + slope * x;
        ss_res += (y - pred) * (y - pred);
    }
    let r2 = if ss_tot > 0.0 {
        1.0 - ss_res / ss_tot
    } else {
        1.0
    };
    (slope, intercept, r2)
}

pub fn run_panel1_curve(
    curve_idx: usize,
    curve: &WeierstrassCurve,
    exhaustive: bool,
    birational_checks: usize,
    bounded_steps: usize,
    bins: usize,
    rng: &mut SplitMix64,
) -> Panel1CurveResult {
    let model = QuarticModel::from_weierstrass(curve);
    let mut dummy = OpCounter::default();

    // 1. Exact birational isomorphism checks (always includes O, G, -G, 2G + random multiples)
    let mut passed = 0usize;
    let fixed_scalars = [0u64, 1, curve.order - 1, 2];
    for check_i in 0..birational_checks {
        let k = if check_i < fixed_scalars.len() {
            fixed_scalars[check_i]
        } else {
            rng.gen_range(curve.order)
        };
        let pt = curve.scalar_mul_raw(k, curve.gen);
        let qp = model.to_quartic(pt, &mut dummy);
        let on_c4 = model.is_on_quartic(qp);
        let back = model.to_weierstrass(qp);
        if on_c4 && back == pt {
            passed += 1;
        }
    }

    // 2. Exact infrastructure giant-step order check: [N]G == identity and [N-1]G != identity
    let gen_infra = model.infra_generator();
    let n_elem = model.infra_scalar_mul(curve.order, gen_infra.clone(), &mut dummy);
    let nm1_elem = model.infra_scalar_mul(curve.order - 1, gen_infra, &mut dummy);
    let giant_order_eq_n = n_elem == model.infra_identity() && nm1_elem != model.infra_identity();

    // 3. Artin-Stein continued-fraction walk
    let mut cf = CfEngine::new(model.d4.clone(), curve.p);
    let init_q1 = cf.q_cur.clone();
    let init_p1 = cf.p_cur.clone();

    let max_steps = if exhaustive {
        (curve.order as usize) + 8
    } else {
        bounded_steps
    };

    let mut steps_walked = 0usize;
    let mut deg_q_0 = 0usize;
    let mut deg_q_1 = 0usize;
    let mut deg_q_ge_2 = 0usize;
    let mut multi_splits = 0usize;
    let mut deg_a_1 = 0usize;
    let mut deg_a_2 = 0usize;
    let mut deg_a_ge_3 = 0usize;
    let mut max_deg_q = 0usize;
    let mut reg_accum = 0u64;
    let mut closed_period: Option<u64> = None;
    let mut hist = vec![0usize; bins];
    let mut root_samples = 0usize;

    for _ in 0..max_steps {
        let q_before = cf.q_cur.clone();
        let out = cf.step(&mut dummy);
        steps_walked += 1;
        reg_accum += out.deg_a as u64;

        match out.deg_a {
            1 => deg_a_1 += 1,
            2 => deg_a_2 += 1,
            _ => deg_a_ge_3 += 1,
        }

        if out.deg_q_before > max_deg_q {
            max_deg_q = out.deg_q_before;
        }
        match out.deg_q_before {
            0 => deg_q_0 += 1,
            1 => {
                deg_q_1 += 1;
                // Record exact root of Q_i(X) = X + c0 -> X_i = -c0 mod p
                let root = fp_neg(q_before.coeffs[0], curve.p);
                let bin = ((root as u128 * bins as u128) / (curve.p as u128)) as usize;
                hist[bin.min(bins - 1)] += 1;
                root_samples += 1;
            }
            _ => {
                deg_q_ge_2 += 1;
                multi_splits += 1;
            }
        }

        if exhaustive && out.q_after == init_q1 && out.p_after == init_p1 {
            closed_period = Some(steps_walked as u64);
            break;
        }
    }

    let expected_bin = if root_samples > 0 {
        root_samples as f64 / bins as f64
    } else {
        1.0
    };
    let root_chi2_stat: f64 = hist
        .iter()
        .map(|&c| {
            let diff = c as f64 - expected_bin;
            diff * diff / expected_bin
        })
        .sum();

    let exact_regulator = closed_period.map(|_| reg_accum);
    let regulator_eq_order = match exact_regulator {
        Some(r) => r == curve.order && closed_period == Some(curve.order - 1),
        None => giant_order_eq_n,
    };

    Panel1CurveResult {
        curve_idx,
        bits: curve.bits,
        family: curve.family.clone(),
        mode: if exhaustive {
            "exhaustive".to_string()
        } else {
            "bounded_5k".to_string()
        },
        p: curve.p,
        a: curve.a,
        b: curve.b,
        order: curve.order,
        birational_checks,
        birational_passed: passed,
        cf_steps_walked: steps_walked,
        exhaustive_period: closed_period,
        exact_regulator,
        regulator_eq_order,
        giant_order_eq_n,
        max_deg_q,
        deg_q_eq_0: deg_q_0,
        deg_q_eq_1: deg_q_1,
        deg_q_ge_2,
        multi_factor_splits: multi_splits,
        deg_a_eq_1: deg_a_1,
        deg_a_eq_2: deg_a_2,
        deg_a_ge_3,
        frac_deg_a_eq_1: deg_a_1 as f64 / steps_walked as f64,
        frac_deg_a_ge_2: (deg_a_2 + deg_a_ge_3) as f64 / steps_walked as f64,
        root_chi2_stat,
    }
}

pub fn generate_g3_squarefree_d8(p: u64, rng: &mut SplitMix64) -> Poly {
    for _ in 0..10_000 {
        let mut coeffs = Vec::with_capacity(9);
        for _ in 0..8 {
            coeffs.push(rng.gen_range(p));
        }
        coeffs.push(1); // monic degree 8 => genus g = 3
        let d8 = Poly::from_coeffs(coeffs, p);
        if d8.deg() == Some(8) && d8.is_squarefree(p) {
            return d8;
        }
    }
    panic!("failed to generate squarefree D_8 over F_{p}");
}

pub fn run_panel2_g3_curve(
    curve_idx: usize,
    p: u64,
    steps: usize,
    rng: &mut SplitMix64,
) -> Panel2G3CurveResult {
    let d8 = generate_g3_squarefree_d8(p, rng);
    let mut cf = CfEngine::new(d8.clone(), p);
    let mut dummy = OpCounter::default();

    let mut deg_q_0 = 0usize;
    let mut deg_q_1 = 0usize;
    let mut deg_q_2 = 0usize;
    let mut deg_q_3 = 0usize;
    let mut deg_a_1 = 0usize;
    let mut deg_a_ge_2 = 0usize;
    let mut complete_3 = 0usize;
    let mut complete_3_verified = 0usize;

    for _ in 0..steps {
        let q_now = cf.q_cur.clone();
        let p_now = cf.p_cur.clone();
        let out = cf.step(&mut dummy);
        match out.deg_q_before {
            0 => deg_q_0 += 1,
            1 => deg_q_1 += 1,
            2 => deg_q_2 += 1,
            3 => {
                deg_q_3 += 1;
                if let Some(_roots) = verify_complete_splitting_small_p(&q_now, &p_now, &d8, p) {
                    complete_3 += 1;
                    complete_3_verified += 1;
                }
            }
            other => panic!("unexpected deg(Q) = {other} at g=3"),
        }
        if out.deg_a == 1 {
            deg_a_1 += 1;
        } else {
            deg_a_ge_2 += 1;
        }
    }

    let pf = p as f64;
    let theoretical_split_rate = (pf * (pf - 1.0) * (pf - 2.0)) / (6.0 * pf * pf * pf);

    Panel2G3CurveResult {
        curve_idx,
        p,
        cf_steps: steps,
        deg_q_0,
        deg_q_1,
        deg_q_2,
        deg_q_3,
        deg_a_1,
        deg_a_ge_2,
        complete_3_linear_splits: complete_3,
        complete_3_linear_verified: complete_3_verified,
        complete_split_rate: complete_3 as f64 / steps as f64,
        theoretical_split_rate,
    }
}

pub fn run_panel2_e2e_curve(
    curve_idx: usize,
    curve: &WeierstrassCurve,
    targets_per_curve: usize,
    rho_width: usize,
    max_mult: usize,
    target_rng: &mut SplitMix64,
    rho_rng: &mut SplitMix64,
) -> Panel2E2ERow {
    let model = QuarticModel::from_weierstrass(curve);

    let mut bsgs_ver = 0usize;
    let mut irho_ver = 0usize;
    let mut wrho_ver = 0usize;

    let mut bsgs_steps = 0.0;
    let mut bsgs_fmul = 0.0;
    let mut bsgs_finv = 0.0;
    let mut bsgs_ops30 = 0.0;
    let mut bsgs_us = 0.0;

    let mut irho_steps = 0.0;
    let mut irho_fmul = 0.0;
    let mut irho_finv = 0.0;
    let mut irho_ops30 = 0.0;
    let mut irho_us = 0.0;
    let mut irho_restarts = 0u64;

    let mut wrho_steps = 0.0;
    let mut wrho_fmul = 0.0;
    let mut wrho_finv = 0.0;
    let mut wrho_ops30 = 0.0;
    let mut wrho_us = 0.0;
    let mut wrho_restarts = 0u64;

    for _ in 0..targets_per_curve {
        let secret_k = 2 + target_rng.gen_range(curve.order - 3);
        let target_q = curve.scalar_mul_raw(secret_k, curve.gen);
        let walk_seed = rho_rng.next_u64();

        let m_bsgs = solve_cf_infrastructure_bsgs(curve, &model, target_q);
        assert!(m_bsgs.verified && m_bsgs.recovered_k == secret_k);
        bsgs_ver += 1;
        bsgs_steps += m_bsgs.steps as f64;
        bsgs_fmul += m_bsgs.fmul as f64;
        bsgs_finv += m_bsgs.finv as f64;
        bsgs_ops30 += m_bsgs.ops30 as f64;
        bsgs_us += m_bsgs.wall_us;

        let m_irho = solve_cf_infrastructure_rho(
            curve, &model, target_q, rho_width, max_mult, walk_seed,
        );
        assert!(m_irho.verified && m_irho.recovered_k == secret_k);
        irho_ver += 1;
        irho_steps += m_irho.steps as f64;
        irho_fmul += m_irho.fmul as f64;
        irho_finv += m_irho.finv as f64;
        irho_ops30 += m_irho.ops30 as f64;
        irho_us += m_irho.wall_us;
        irho_restarts += m_irho.restarts;

        let m_wrho = solve_weierstrass_rho(curve, target_q, rho_width, max_mult, walk_seed);
        assert!(m_wrho.verified && m_wrho.recovered_k == secret_k);
        wrho_ver += 1;
        wrho_steps += m_wrho.steps as f64;
        wrho_fmul += m_wrho.fmul as f64;
        wrho_finv += m_wrho.finv as f64;
        wrho_ops30 += m_wrho.ops30 as f64;
        wrho_us += m_wrho.wall_us;
        wrho_restarts += m_wrho.restarts;
    }

    let t = targets_per_curve as f64;
    Panel2E2ERow {
        curve_idx,
        bits: curve.bits,
        p: curve.p,
        order: curve.order,
        targets: targets_per_curve,
        bsgs_verified: bsgs_ver,
        infra_rho_verified: irho_ver,
        weier_rho_verified: wrho_ver,
        bsgs_mean_steps: bsgs_steps / t,
        bsgs_mean_fmul: bsgs_fmul / t,
        bsgs_mean_finv: bsgs_finv / t,
        bsgs_mean_ops30: bsgs_ops30 / t,
        bsgs_mean_wall_us: bsgs_us / t,
        infra_rho_mean_steps: irho_steps / t,
        infra_rho_mean_fmul: irho_fmul / t,
        infra_rho_mean_finv: irho_finv / t,
        infra_rho_mean_ops30: irho_ops30 / t,
        infra_rho_mean_wall_us: irho_us / t,
        infra_rho_restarts: irho_restarts,
        weier_rho_mean_steps: wrho_steps / t,
        weier_rho_mean_fmul: wrho_fmul / t,
        weier_rho_mean_finv: wrho_finv / t,
        weier_rho_mean_ops30: wrho_ops30 / t,
        weier_rho_mean_wall_us: wrho_us / t,
        weier_rho_restarts: wrho_restarts,
    }
}

// ============================================================================
// 10. Comprehensive Unit Tests (Strict < 3 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_birational_exact_isomorphism_exhaustive_small_curve() {
        let mut rng = SplitMix64::new(12345);
        let curve = generate_prime_order_curve(8, false, &mut rng);
        let model = QuarticModel::from_weierstrass(&curve);
        let mut ctr = OpCounter::default();

        // Check every single point on E(F_p)
        for k in 0..curve.order {
            let pt = curve.scalar_mul_raw(k, curve.gen);
            let qp = model.to_quartic(pt, &mut ctr);
            assert!(model.is_on_quartic(qp), "failed quartic eq at k={k}");
            let back = model.to_weierstrass(qp);
            assert_eq!(back, pt, "failed inverse map at k={k}");
        }
    }

    #[test]
    fn test_cf_exact_period_regulator_and_point_correspondence() {
        let mut rng = SplitMix64::new(67890);
        let curve = generate_prime_order_curve(9, false, &mut rng);
        let model = QuarticModel::from_weierstrass(&curve);
        let mut cf = CfEngine::new(model.d4.clone(), curve.p);
        let init_q1 = cf.q_cur.clone();
        let init_p1 = cf.p_cur.clone();
        let mut ctr = OpCounter::default();

        let mut reg = 0u64;
        let mut steps = 0u64;
        for step_k in 1..=(curve.order + 2) {
            // Check exact correspondence: before step_k (1..N-2), (Q_k, P_k) == [(step_k + 1)]G!
            if step_k <= curve.order - 2 {
                assert_eq!(cf.q_cur.deg(), Some(1));
                let x_k = fp_neg(cf.q_cur.coeffs[0], curve.p);
                let y_k = cf.p_cur.eval_raw(x_k, curve.p);
                let pt = model.to_weierstrass(QuarticPoint::Affine(x_k, y_k));
                let expected = curve.scalar_mul_raw(step_k + 1, curve.gen);
                assert_eq!(pt, expected, "CF ideal {step_k} != [{}]G", step_k + 1);
            } else if step_k == curve.order - 1 {
                assert_eq!(cf.q_cur.deg(), Some(0));
            }
            let out = cf.step(&mut ctr);
            reg += out.deg_a as u64;
            steps += 1;
            if out.q_after == init_q1 && out.p_after == init_p1 {
                break;
            }
        }
        assert_eq!(steps, curve.order - 1, "CF period must equal N - 1");
        assert_eq!(reg, curve.order, "CF regulator must equal N");
    }

    #[test]
    fn test_infrastructure_group_law_exhaustive_addition_table() {
        let mut rng = SplitMix64::new(99991);
        let curve = generate_prime_order_curve(7, false, &mut rng);
        let model = QuarticModel::from_weierstrass(&curve);
        let mut ctr = OpCounter::default();

        // Build exact table via baby steps: table[k] <-> [k]G
        let mut elems = Vec::with_capacity(curve.order as usize);
        let mut cur = model.infra_identity();
        for k in 0..curve.order {
            let back = model.to_weierstrass(model.infra_to_quartic(&cur));
            assert_eq!(back, curve.scalar_mul_raw(k, curve.gen));
            elems.push(cur.clone());
            cur = model.infra_baby_step(&cur, &mut ctr);
        }
        // Wrapping around at k = N returns to identity
        assert_eq!(cur, model.infra_identity());

        // Verify ALL pairs (k1, k2) in the full N x N addition table!
        for k1 in 0..curve.order {
            for k2 in 0..curve.order {
                let sum = model.infra_add(&elems[k1 as usize], &elems[k2 as usize], &mut ctr);
                let expected = &elems[((k1 + k2) % curve.order) as usize];
                assert_eq!(&sum, expected, "infra_add mismatch for ({k1}, {k2})");
            }
        }
    }

    #[test]
    fn test_e2e_solvers_parity_and_verification() {
        let mut rng = SplitMix64::new(424242);
        let curve = generate_prime_order_curve(12, false, &mut rng);
        let model = QuarticModel::from_weierstrass(&curve);

        for t in 0..4u64 {
            let secret_k = 2 + rng.gen_range(curve.order - 3);
            let target_q = curve.scalar_mul_raw(secret_k, curve.gen);
            let m_bsgs = solve_cf_infrastructure_bsgs(&curve, &model, target_q);
            let m_irho = solve_cf_infrastructure_rho(&curve, &model, target_q, 16, 64, 700 + t);
            let m_wrho = solve_weierstrass_rho(&curve, target_q, 16, 64, 700 + t);
            assert!(m_bsgs.verified && m_bsgs.recovered_k == secret_k);
            assert!(m_irho.verified && m_irho.recovered_k == secret_k);
            assert!(m_wrho.verified && m_wrho.recovered_k == secret_k);
            assert!(m_irho.ops30 > m_wrho.ops30);
        }
    }

    #[test]
    fn test_g3_positive_control_genuine_splitting() {
        let mut rng = SplitMix64::new(314159);
        let res = run_panel2_g3_curve(0, 61, 1000, &mut rng);
        assert_eq!(res.complete_3_linear_splits, res.complete_3_linear_verified);
        assert!(
            res.complete_split_rate > 0.10 && res.complete_split_rate < 0.23,
            "unexpected g=3 splitting rate {}",
            res.complete_split_rate
        );
    }

    #[test]
    fn test_j0_prime_order_curve_generation_and_cf() {
        let mut rng = SplitMix64::new(271828);
        let curve = generate_prime_order_curve(10, true, &mut rng);
        assert_eq!(curve.a, 0);
        assert_eq!(curve.family, "j0");
        let res = run_panel1_curve(0, &curve, true, 100, 1000, 16, &mut rng);
        assert_eq!(res.birational_passed, 100);
        assert!(res.regulator_eq_order);
        assert_eq!(res.exact_regulator, Some(curve.order));
        assert_eq!(res.multi_factor_splits, 0);
    }
}
