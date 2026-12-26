#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::fmt::Write as _;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Minimal JSON Seed Parser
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

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1_curves: u64,
    pub panel1_aux_search: u64,
    pub panel1_targets: u64,
    pub panel1_rho_walks: u64,
    pub panel2_ss_curves: u64,
    pub panel2_ss_tuples: u64,
    pub panel2_cold_curves: u64,
    pub panel2_cold_tuples: u64,
    pub panel3a_poly_train: u64,
    pub panel3a_poly_holdout: u64,
    pub panel3b_e2e_targets: u64,
    pub panel3b_e2e_walks: u64,
    pub p1_core_bits: Vec<u32>,
    pub p1_extended_bits: Vec<u32>,
    pub p1_curves_per_bit: usize,
    pub p1_targets_per_curve: usize,
    pub p1_b_smooth_targets: Vec<u64>,
    pub p1_aux_search_budget: usize,
    pub p1_rho_walk_width: usize,
    pub p2_ss_bits: Vec<u32>,
    pub p2_ss_curves_per_bit: usize,
    pub p2_ss_tuples_per_curve: usize,
    pub p2_cold_bits: Vec<u32>,
    pub p2_cold_curves_per_bit: usize,
    pub p2_cold_tuples_per_curve: usize,
    pub p2_mi_bins: usize,
    pub p3_poly_bits: Vec<u32>,
    pub p3_poly_curves_per_bit: usize,
    pub p3_interp_train_pairs: usize,
    pub p3_ols_train_pairs: usize,
    pub p3_holdout_pairs_per_curve: usize,
    pub p3_e2e_bits: Vec<u32>,
    pub p3_e2e_curves_per_bit: usize,
    pub p3_e2e_targets_per_curve: usize,
}

fn find_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').ok_or_else(|| format!("no colon for {key}"))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn find_json_string(text: &str, key: &str) -> Result<String, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').ok_or_else(|| format!("no colon for {key}"))?;
    let after = rest[colon + 1..].trim_start();
    if !after.starts_with('"') {
        return Err(format!("expected string for {key}"));
    }
    let inner = &after[1..];
    let end = inner
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(inner[..end].to_string())
}

fn find_json_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').ok_or_else(|| format!("no [ for {key}"))?;
    let rb = rest[lb..].find(']').ok_or_else(|| format!("no ] for {key}"))?;
    let body = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    for part in body.split(',') {
        let s = part.trim();
        if !s.is_empty() {
            out.push(
                s.parse::<u64>()
                    .map_err(|e| format!("bad array int in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedConfig {
    pub fn parse_from_json(text: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: find_json_string(text, "study_id")?,
            master_seed: find_json_u64(text, "master_seed")?,
            panel1_curves: find_json_u64(text, "panel1_curves")?,
            panel1_aux_search: find_json_u64(text, "panel1_aux_search")?,
            panel1_targets: find_json_u64(text, "panel1_targets")?,
            panel1_rho_walks: find_json_u64(text, "panel1_rho_walks")?,
            panel2_ss_curves: find_json_u64(text, "panel2_ss_curves")?,
            panel2_ss_tuples: find_json_u64(text, "panel2_ss_tuples")?,
            panel2_cold_curves: find_json_u64(text, "panel2_cold_curves")?,
            panel2_cold_tuples: find_json_u64(text, "panel2_cold_tuples")?,
            panel3a_poly_train: find_json_u64(text, "panel3a_poly_train")?,
            panel3a_poly_holdout: find_json_u64(text, "panel3a_poly_holdout")?,
            panel3b_e2e_targets: find_json_u64(text, "panel3b_e2e_targets")?,
            panel3b_e2e_walks: find_json_u64(text, "panel3b_e2e_walks")?,
            p1_core_bits: find_json_u64_array(text, "core_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p1_extended_bits: find_json_u64_array(text, "extended_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p1_curves_per_bit: find_json_u64(text, "curves_per_bit")? as usize,
            p1_targets_per_curve: find_json_u64(text, "targets_per_curve")? as usize,
            p1_b_smooth_targets: find_json_u64_array(text, "b_smooth_targets")?,
            p1_aux_search_budget: find_json_u64(text, "aux_search_budget")? as usize,
            p1_rho_walk_width: find_json_u64(text, "rho_walk_width")? as usize,
            p2_ss_bits: find_json_u64_array(text, "ss_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p2_ss_curves_per_bit: find_json_u64(text, "ss_curves_per_bit")? as usize,
            p2_ss_tuples_per_curve: find_json_u64(text, "ss_tuples_per_curve")? as usize,
            p2_cold_bits: find_json_u64_array(text, "cold_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p2_cold_curves_per_bit: find_json_u64(text, "cold_curves_per_bit")? as usize,
            p2_cold_tuples_per_curve: find_json_u64(text, "cold_tuples_per_curve")? as usize,
            p2_mi_bins: find_json_u64(text, "mi_bins")? as usize,
            p3_poly_bits: find_json_u64_array(text, "poly_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p3_poly_curves_per_bit: find_json_u64(text, "poly_curves_per_bit")? as usize,
            p3_interp_train_pairs: find_json_u64(text, "interp_train_pairs")? as usize,
            p3_ols_train_pairs: find_json_u64(text, "ols_train_pairs")? as usize,
            p3_holdout_pairs_per_curve: find_json_u64(text, "holdout_pairs_per_curve")? as usize,
            p3_e2e_bits: find_json_u64_array(text, "e2e_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p3_e2e_curves_per_bit: find_json_u64(text, "e2e_curves_per_bit")? as usize,
            p3_e2e_targets_per_curve: find_json_u64(text, "e2e_targets_per_curve")? as usize,
        })
    }
}

// ============================================================================
// 2. Exact Prime-Field Arithmetic, Primality, Factoring, & Tonelli-Shanks
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    if m < (1u64 << 62) {
        let s = (a % m) + (b % m);
        if s >= m {
            s - m
        } else {
            s
        }
    } else {
        ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = if a < m { a } else { a % m };
    let b = if b < m { b } else { b % m };
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    if m < (1u64 << 31) {
        let aa = if a < m { a } else { a % m };
        let bb = if b < m { b } else { b % m };
        (aa * bb) % m
    } else {
        ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m < (1u64 << 62) {
        let mut t: i64 = 0;
        let mut new_t: i64 = 1;
        let mut r: i64 = m as i64;
        let mut new_r: i64 = (a % m) as i64;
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
            t += m as i64;
        }
        return Some(t as u64);
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while u128::from(x + 1) * u128::from(x + 1) <= u128::from(n) {
        x += 1;
    }
    while u128::from(x) * u128::from(x) > u128::from(n) {
        x -= 1;
    }
    x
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
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn find_qnr(p: u64) -> u64 {
    for z in 2..p {
        if legendre_symbol(z, p) == -1 {
            return z;
        }
    }
    unreachable!("every odd prime has a QNR")
}

pub fn tonelli_shanks_explicit(n_val: u64, p: u64) -> Option<u64> {
    let a = n_val % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let z = find_qnr(p);
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    debug_assert_eq!(mod_mul(r, r, p), a);
    Some(r)
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut factors = Vec::new();
    if n <= 1 {
        return factors;
    }
    let mut d = 2u64;
    while u128::from(d) * u128::from(d) <= u128::from(n) {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            factors.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        factors.push((n, 1));
    }
    factors
}

pub fn mult_order_mod_prime(base: u64, prime: u64) -> u64 {
    let b = base % prime;
    if b == 0 {
        return 0;
    }
    let mut ord = prime - 1;
    let facs = factor_u64(prime - 1);
    for (q, _) in facs {
        while ord.is_multiple_of(q) && mod_pow(b, ord / q, prime) == 1 {
            ord /= q;
        }
    }
    ord
}

pub fn crt_pair(a1: u64, m1: u64, a2: u64, m2: u64) -> (u64, u64) {
    let inv = mod_inv(m1 % m2, m2).expect("coprime CRT moduli");
    let diff = mod_sub(a2 % m2, a1 % m2, m2);
    let k = mod_mul(diff, inv, m2);
    let m = m1 * m2;
    let x = ((u128::from(a1) + u128::from(m1) * u128::from(k)) % u128::from(m)) as u64;
    (x, m)
}

// ============================================================================
// 3. Short Weierstrass Elliptic Curve E(F_p) & Exact Group-Order BSGS
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EcPoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl EcPoint {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
    pub embedding_degree: u64,
}

impl EcCurve {
    pub fn is_on_curve_params(p: u64, a: u64, b: u64, pt: EcPoint) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, p);
        let x2 = mod_mul(pt.x, pt.x, p);
        let x3 = mod_mul(x2, pt.x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, pt.x, p), p), b, p);
        lhs == rhs
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        Self::is_on_curve_params(self.p, self.a, self.b, pt)
    }

    pub fn neg_params(p: u64, pt: EcPoint) -> EcPoint {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            EcPoint::affine(pt.x, p - pt.y)
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        Self::neg_params(self.p, pt)
    }

    pub fn add_params(p: u64, a: u64, p1: EcPoint, p2: EcPoint) -> EcPoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y && p1.y != 0 {
                let x2 = mod_mul(p1.x, p1.x, p);
                let num = mod_add(mod_mul(3, x2, p), a, p);
                let den = mod_mul(2, p1.y, p);
                let inv = mod_inv(den, p).expect("prime modulus inv");
                let lam = mod_mul(num, inv, p);
                let x3 = mod_sub(mod_mul(lam, lam, p), mod_mul(2, p1.x, p), p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
                EcPoint::affine(x3, y3)
            } else {
                EcPoint::INF
            }
        } else {
            let num = mod_sub(p2.y, p1.y, p);
            let den = mod_sub(p2.x, p1.x, p);
            let inv = mod_inv(den, p).expect("prime modulus inv");
            let lam = mod_mul(num, inv, p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
            EcPoint::affine(x3, y3)
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        Self::add_params(self.p, self.a, p1, p2)
    }

    pub fn smul_params(p: u64, a: u64, mut k: u64, base: EcPoint) -> EcPoint {
        if k == 0 || base.inf {
            return EcPoint::INF;
        }
        if k == 1 {
            return base;
        }
        // Fast Jacobian projective scalar multiplication (only 1 mod_inv at the end!)
        let mut rx = 0u64;
        let mut ry = 1u64;
        let mut rz = 0u64; // rz == 0 represents infinity
        let mut qx = base.x;
        let mut qy = base.y;
        let mut qz = 1u64;

        let jac_dbl = |x: u64, y: u64, z: u64| -> (u64, u64, u64) {
            if z == 0 || y == 0 {
                return (0, 1, 0);
            }
            let xx = mod_mul(x, x, p);
            let yy = mod_mul(y, y, p);
            let yyyy = mod_mul(yy, yy, p);
            let zz = mod_mul(z, z, p);
            let zzzz = mod_mul(zz, zz, p);
            let s = mod_mul(4, mod_mul(x, yy, p), p);
            let m = mod_add(mod_mul(3, xx, p), mod_mul(a, zzzz, p), p);
            let x3 = mod_sub(mod_mul(m, m, p), mod_mul(2, s, p), p);
            let y3 = mod_sub(
                mod_mul(m, mod_sub(s, x3, p), p),
                mod_mul(8, yyyy, p),
                p,
            );
            let z3 = mod_mul(2, mod_mul(y, z, p), p);
            (x3, y3, z3)
        };

        let jac_add = |x1: u64, y1: u64, z1: u64, x2: u64, y2: u64, z2: u64| -> (u64, u64, u64) {
            if z1 == 0 {
                return (x2, y2, z2);
            }
            if z2 == 0 {
                return (x1, y1, z1);
            }
            let z1z1 = mod_mul(z1, z1, p);
            let z2z2 = mod_mul(z2, z2, p);
            let u1 = mod_mul(x1, z2z2, p);
            let u2 = mod_mul(x2, z1z1, p);
            let s1 = mod_mul(y1, mod_mul(z2, z2z2, p), p);
            let s2 = mod_mul(y2, mod_mul(z1, z1z1, p), p);
            let h = mod_sub(u2, u1, p);
            let r = mod_sub(s2, s1, p);
            if h == 0 {
                if r == 0 {
                    return jac_dbl(x1, y1, z1);
                }
                return (0, 1, 0);
            }
            let hh = mod_mul(h, h, p);
            let hhh = mod_mul(h, hh, p);
            let v = mod_mul(u1, hh, p);
            let x3 = mod_sub(mod_sub(mod_mul(r, r, p), hhh, p), mod_mul(2, v, p), p);
            let y3 = mod_sub(mod_mul(r, mod_sub(v, x3, p), p), mod_mul(s1, hhh, p), p);
            let z3 = mod_mul(mod_mul(z1, z2, p), h, p);
            (x3, y3, z3)
        };

        while k > 0 {
            if k & 1 == 1 {
                (rx, ry, rz) = jac_add(rx, ry, rz, qx, qy, qz);
            }
            k >>= 1;
            if k > 0 {
                (qx, qy, qz) = jac_dbl(qx, qy, qz);
            }
        }
        if rz == 0 {
            return EcPoint::INF;
        }
        let z_inv = mod_inv(rz, p).expect("prime modulus inv");
        let z2 = mod_mul(z_inv, z_inv, p);
        let z3 = mod_mul(z2, z_inv, p);
        EcPoint::affine(mod_mul(rx, z2, p), mod_mul(ry, z3, p))
    }

    pub fn smul(&self, k: u64, base: EcPoint) -> EcPoint {
        Self::smul_params(self.p, self.a, k, base)
    }

    pub fn smul_counted(&self, mut k: u64, mut base: EcPoint) -> (EcPoint, u64) {
        let mut acc = EcPoint::INF;
        let mut ops = 0u64;
        while k > 0 {
            if k & 1 == 1 {
                if !acc.inf {
                    ops += 1;
                }
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
                ops += 1;
            }
        }
        (acc, ops)
    }

    pub fn random_point_params(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(p);
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if let Some(y) = tonelli_shanks_explicit(rhs, p) {
                let y = if rng.next_u64() & 1 == 1 && y != 0 {
                    p - y
                } else {
                    y
                };
                return EcPoint::affine(x, y);
            }
        }
    }
}

/// Exact group order #E(F_p) via BSGS over Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
pub fn count_curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    if p < 256 {
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = mod_add(mod_add(mod_pow(x, 3, p), mod_mul(a, x, p), p), b, p);
            if rhs == 0 {
                cnt += 1;
            } else if legendre_symbol(rhs, p) == 1 {
                cnt += 2;
            }
        }
        return cnt;
    }

    let bound = 2 * isqrt_u64(p) + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let m = isqrt_u64(2 * bound) + 2;

    // Intersect candidate orders across random points on E and its twist until unique.
    let mut candidates: Vec<u64> = Vec::new();
    let mut initialized = false;
    let qnr = find_qnr(p);
    let qnr2 = mod_mul(qnr, qnr, p);
    let qnr3 = mod_mul(qnr2, qnr, p);
    let a_tw = mod_mul(a, qnr2, p);
    let b_tw = mod_mul(b, qnr3, p);

    for trial in 0..32u32 {
        let use_twist = trial % 2 == 1;
        let (ca, cb) = if use_twist { (a_tw, b_tw) } else { (a, b) };
        let pt = EcCurve::random_point_params(p, ca, cb, rng);
        if pt.inf {
            continue;
        }

        // Baby steps: map x-coordinate -> list of j in [0, m]
        let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m as usize + 2);
        let mut cur = EcPoint::INF;
        for j in 0..=m {
            if !cur.inf {
                baby.entry(cur.x).or_default().push(j);
            } else {
                baby.entry(u64::MAX).or_default().push(j);
            }
            cur = EcCurve::add_params(p, ca, cur, pt);
        }

        // Giant steps around center p+1
        let center = EcCurve::smul_params(p, ca, p + 1, pt);
        let step_pt = EcCurve::smul_params(p, ca, 2 * m, pt);
        let neg_step = EcCurve::neg_params(p, step_pt);

        let max_k = bound / (2 * m) + 2;
        let mut local_cands = Vec::new();

        for sign in [-1i64, 1i64] {
            let mut cur_g = center;
            let step = if sign > 0 { step_pt } else { neg_step };
            let start_k = if sign > 0 { 0u64 } else { 1u64 };
            if sign < 0 {
                cur_g = EcCurve::add_params(p, ca, cur_g, step);
            }
            for k in start_k..=max_k {
                let key = if cur_g.inf { u64::MAX } else { cur_g.x };
                if let Some(js) = baby.get(&key) {
                    let base_offset = sign * (2 * m * k) as i64;
                    for &j in js {
                        for &s_j in &[-1i64, 1i64] {
                            let cand_signed = (p + 1) as i64 + base_offset + s_j * (j as i64);
                            if cand_signed >= lo as i64 && cand_signed <= hi as i64 {
                                let cand_order = cand_signed as u64;
                                if EcCurve::smul_params(p, ca, cand_order, pt).inf {
                                    // Convert twist order M' = 2(p+1) - M back to M
                                    let real_order = if use_twist {
                                        2 * (p + 1) - cand_order
                                    } else {
                                        cand_order
                                    };
                                    if real_order >= lo && real_order <= hi {
                                        local_cands.push(real_order);
                                    }
                                }
                            }
                        }
                    }
                }
                cur_g = EcCurve::add_params(p, ca, cur_g, step);
            }
        }
        local_cands.sort_unstable();
        local_cands.dedup();

        if !initialized {
            candidates = local_cands;
            initialized = true;
        } else {
            candidates.retain(|c| local_cands.binary_search(c).is_ok());
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    // Fallback deterministic refinement if multiple orders survived (e.g. tiny exponent)
    for &c in &candidates {
        let mut ok = true;
        for _ in 0..8 {
            let pt = EcCurve::random_point_params(p, a, b, rng);
            if !EcCurve::smul_params(p, a, c, pt).inf {
                ok = false;
                break;
            }
        }
        if ok {
            return c;
        }
    }
    candidates[0]
}

pub fn random_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> EcCurve {
    loop {
        let p = random_prime_of_bits(bits, rng);
        if p < 17 {
            continue;
        }
        for _ in 0..24 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            let disc = mod_add(
                mod_mul(4, mod_pow(a, 3, p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let n = count_curve_order_bsgs(p, a, b, rng);
            if n == p || n < 7 || !is_prime_u64(n) {
                continue;
            }
            let k_emb = mult_order_mod_prime(p, n);
            if k_emb <= 20 {
                continue;
            }
            let g = loop {
                let pt = EcCurve::random_point_params(p, a, b, rng);
                if !pt.inf {
                    break pt;
                }
            };
            debug_assert!(EcCurve::smul_params(p, a, n, g).inf);
            return EcCurve {
                p,
                a,
                b,
                n,
                g,
                embedding_degree: k_emb,
            };
        }
    }
}

// ============================================================================
// 4. Smooth-Order Cyclic Auxiliary Curve E_aux(F_N) Construction
// ============================================================================

#[derive(Clone, Debug)]
pub struct AuxCurve {
    pub n_field: u64,
    pub a_aux: u64,
    pub b_aux: u64,
    pub order_m: u64,
    pub factors: Vec<(u64, u32)>,
    pub max_prime_factor: u64,
    pub p_gen: EcPoint,
}

fn verify_cyclic_generator(
    n_field: u64,
    a_aux: u64,
    b_aux: u64,
    m: u64,
    factors: &[(u64, u32)],
    rng: &mut SplitMix64,
) -> Option<EcPoint> {
    for _ in 0..28 {
        let pt = EcCurve::random_point_params(n_field, a_aux, b_aux, rng);
        if pt.inf {
            continue;
        }
        if !EcCurve::smul_params(n_field, a_aux, m, pt).inf {
            continue;
        }
        let mut is_gen = true;
        for &(q, _) in factors {
            if EcCurve::smul_params(n_field, a_aux, m / q, pt).inf {
                is_gen = false;
                break;
            }
        }
        if is_gen {
            return Some(pt);
        }
    }
    None
}

fn aux_ph_cost_score(factors: &[(u64, u32)]) -> u64 {
    let max_q = factors.iter().map(|&(q, _)| q).max().unwrap_or(1);
    let r = factors.len() as u64;
    let sum_e: u64 = factors.iter().map(|&(_, e)| u64::from(e)).sum();
    let sqrt_sum: u64 = factors
        .iter()
        .map(|&(q, e)| u64::from(e) * (isqrt_u64(q) + 1))
        .sum();
    max_q * 4 + r * 30 + sum_e * 3 + sqrt_sum * 6
}

pub fn find_smooth_cyclic_aux_curve(
    n_field: u64,
    b_target: u64,
    budget: usize,
    rng: &mut SplitMix64,
) -> AuxCurve {
    let mut best: Option<(u64, AuxCurve)> = None;
    let mut best_overall: Option<(u64, AuxCurve)> = None;
    let mut smooth_found = 0usize;

    let a_m3 = n_field - 3;
    for attempt in 0..budget {
        let a_aux = if attempt < budget / 2 {
            a_m3
        } else {
            rng.gen_range_inclusive(1, n_field - 1)
        };
        let b_aux = rng.gen_range_inclusive(1, n_field - 1);
        let disc = mod_add(
            mod_mul(4, mod_pow(a_aux, 3, n_field), n_field),
            mod_mul(27, mod_mul(b_aux, b_aux, n_field), n_field),
            n_field,
        );
        if disc == 0 {
            continue;
        }

        let m = count_curve_order_bsgs(n_field, a_aux, b_aux, rng);
        let factors = factor_u64(m);
        let max_q = factors.iter().map(|&(q, _)| q).max().unwrap_or(1);
        if max_q <= b_target {
            if let Some(p_gen) = verify_cyclic_generator(n_field, a_aux, b_aux, m, &factors, rng) {
                let score = aux_ph_cost_score(&factors);
                let cand = AuxCurve {
                    n_field,
                    a_aux,
                    b_aux,
                    order_m: m,
                    factors,
                    max_prime_factor: max_q,
                    p_gen,
                };
                smooth_found += 1;
                let replace = match &best {
                    None => true,
                    Some((best_s, _)) => score < *best_s,
                };
                if replace {
                    best = Some((score, cand));
                }
                if smooth_found >= 3 {
                    break;
                }
            }
        } else if best.is_none() && max_q <= b_target * 3 {
            if let Some(p_gen) = verify_cyclic_generator(n_field, a_aux, b_aux, m, &factors, rng) {
                let score = aux_ph_cost_score(&factors);
                let cand = AuxCurve {
                    n_field,
                    a_aux,
                    b_aux,
                    order_m: m,
                    factors,
                    max_prime_factor: max_q,
                    p_gen,
                };
                let replace = match &best_overall {
                    None => true,
                    Some((bs, _)) => score < *bs,
                };
                if replace {
                    best_overall = Some((score, cand));
                }
            }
        }
    }

    if let Some((_, curve)) = best {
        return curve;
    }
    if let Some((_, curve)) = best_overall {
        return curve;
    }
    unreachable!("must find cyclic smooth auxiliary curve")
}

// ============================================================================
// 5. W = 16 <-1>-Quotient Pollard Rho (Generic Coordinate-Only Baseline)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub restarts: u64,
}

pub fn solve_rho_neg_w16(
    curve: &EcCurve,
    q_pt: EcPoint,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    if q_pt.inf {
        return RhoResult {
            k_rec: 0,
            verified: true,
            ec_ops: 0,
            restarts: 0,
        };
    }
    if q_pt == curve.g {
        return RhoResult {
            k_rec: 1,
            verified: true,
            ec_ops: 0,
            restarts: 0,
        };
    }
    if q_pt == curve.neg(curve.g) {
        return RhoResult {
            k_rec: curve.n - 1,
            verified: true,
            ec_ops: 0,
            restarts: 0,
        };
    }

    let n = curve.n;
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        // O(1)-RAM W=16 Teske adding walk with <-1>-quotient x-coordinate collision detection.
        // Walking without mid-step negation eliminates fruitless <-1> 2/4/6-cycles completely,
        // while matching tx.x == hx.x catches both T == H and T == -H in O(1) RAM.
        let mut step_a = Vec::with_capacity(walk_width);
        let mut step_b = Vec::with_capacity(walk_width);
        let mut step_pt = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let a = rng.gen_range_inclusive(1, n - 1);
            let b = rng.gen_range_inclusive(1, n - 1);
            let p1 = curve.smul(a, curve.g);
            let p2 = curve.smul(b, q_pt);
            step_a.push(a);
            step_b.push(b);
            step_pt.push(curve.add(p1, p2));
        }

        let step_fn = |pt: EcPoint, a: u64, b: u64, ops: &mut u64| -> (EcPoint, u64, u64) {
            let idx = if pt.inf {
                0
            } else {
                (pt.x as usize) % walk_width
            };
            *ops += 1;
            let next_pt = curve.add(pt, step_pt[idx]);
            let next_a = mod_add(a, step_a[idx], n);
            let next_b = mod_add(b, step_b[idx], n);
            (next_pt, next_a, next_b)
        };

        let init_a = rng.gen_range_inclusive(1, n - 1);
        let init_b = rng.gen_range_inclusive(1, n - 1);
        let init_pt = curve.add(curve.smul(init_a, curve.g), curve.smul(init_b, q_pt));

        // O(1)-RAM Brent's cycle detection (1 EC add per iteration, stores only 2 points)
        let (mut tx, mut ta, mut tb) = (init_pt, init_a, init_b);
        let (mut hx, mut ha, mut hb) = step_fn(init_pt, init_a, init_b, &mut total_ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iters = 20 * isqrt_u64(n) + 256;
        let mut found = None;

        for _ in 0..max_iters {
            let x_match = (tx.inf && hx.inf) || (!tx.inf && !hx.inf && tx.x == hx.x);
            if x_match {
                if tx.y == hx.y {
                    // T == H -> (ta - ha) == (hb - tb) * k mod n
                    let db = mod_sub(hb, tb, n);
                    if db != 0 {
                        let da = mod_sub(ta, ha, n);
                        let k_cand = mod_mul(da, mod_inv(db, n).unwrap(), n);
                        if curve.smul(k_cand, curve.g) == q_pt {
                            found = Some(k_cand);
                            break;
                        }
                    }
                    restarts += 1;
                    break;
                } else {
                    // T == -H -> (ta + ha) + (tb + hb) * k == 0 mod n (<-1>-quotient collision!)
                    let sb = mod_add(hb, tb, n);
                    if sb != 0 {
                        let sa = mod_sub(0, mod_add(ta, ha, n), n);
                        let k_cand = mod_mul(sa, mod_inv(sb, n).unwrap(), n);
                        if curve.smul(k_cand, curve.g) == q_pt {
                            found = Some(k_cand);
                            break;
                        }
                    }
                }
            }
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let h_next = step_fn(hx, ha, hb, &mut total_ops);
            hx = h_next.0;
            ha = h_next.1;
            hb = h_next.2;
            lam += 1;
        }
        if let Some(k_rec) = found {
            let verified = curve.smul(k_rec, curve.g) == q_pt;
            return RhoResult {
                k_rec,
                verified,
                ec_ops: total_ops,
                restarts,
            };
        }
    }
}

// ============================================================================
// 6. Strict Module Boundary for Implicit Field Elements & CDH Oracles
// ============================================================================

pub mod impl_oracle {
    use super::{mod_add, mod_mul, mod_sub, solve_rho_neg_w16, EcCurve, EcPoint, SplitMix64};

    /// Opaque implicit element representing `x in F_N` strictly as `[x]G in E(F_p)`.
    /// The `hidden_scalar_for_ideal_oracle` field is private to this module:
    /// no external code (including Maurer-Wolf) can ever inspect it.
    #[derive(Clone, Copy, Debug)]
    pub struct ImplElem {
        pt: EcPoint,
        hidden_scalar_for_ideal_oracle: u64,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum CdhMode {
        IdealOracle,
        RhoEmulated,
    }

    #[derive(Clone, Debug, Default)]
    pub struct ImplicitStats {
        pub cdh_calls: u64,
        pub e_fp_ops: u64,
        pub e_aux_ops: u64,
        pub impl_inversions: u64,
        pub emulated_rho_ops: u64,
    }

    impl ImplElem {
        pub fn zero() -> Self {
            Self {
                pt: EcPoint::INF,
                hidden_scalar_for_ideal_oracle: 0,
            }
        }

        pub fn from_public_scalar(curve: &EcCurve, c: u64, stats: &mut ImplicitStats) -> Self {
            let c = c % curve.n;
            let (pt, ops) = curve.smul_counted(c, curve.g);
            stats.e_fp_ops += ops;
            Self {
                pt,
                hidden_scalar_for_ideal_oracle: c,
            }
        }

        /// Harness-only constructor to initialize target `Q = [k]G`.
        pub fn from_target_harness(curve: &EcCurve, q: EcPoint, k_secret: u64) -> Self {
            debug_assert_eq!(curve.smul(k_secret % curve.n, curve.g), q);
            Self {
                pt: q,
                hidden_scalar_for_ideal_oracle: k_secret % curve.n,
            }
        }

        #[inline]
        pub fn point(&self) -> EcPoint {
            self.pt
        }

        #[inline]
        pub fn is_zero(&self) -> bool {
            self.pt.inf
        }

        #[inline]
        pub fn eq_pt(&self, other: &Self) -> bool {
            self.pt == other.pt
        }

        pub fn add(curve: &EcCurve, a: Self, b: Self, stats: &mut ImplicitStats) -> Self {
            if !a.pt.inf && !b.pt.inf {
                stats.e_fp_ops += 1;
            }
            Self {
                pt: curve.add(a.pt, b.pt),
                hidden_scalar_for_ideal_oracle: mod_add(
                    a.hidden_scalar_for_ideal_oracle,
                    b.hidden_scalar_for_ideal_oracle,
                    curve.n,
                ),
            }
        }

        pub fn neg(curve: &EcCurve, a: Self) -> Self {
            Self {
                pt: curve.neg(a.pt),
                hidden_scalar_for_ideal_oracle: mod_sub(
                    0,
                    a.hidden_scalar_for_ideal_oracle,
                    curve.n,
                ),
            }
        }

        pub fn sub(curve: &EcCurve, a: Self, b: Self, stats: &mut ImplicitStats) -> Self {
            Self::add(curve, a, Self::neg(curve, b), stats)
        }

        pub fn smul_public(
            curve: &EcCurve,
            c: u64,
            a: Self,
            stats: &mut ImplicitStats,
        ) -> Self {
            let c = c % curve.n;
            let (pt, ops) = curve.smul_counted(c, a.pt);
            stats.e_fp_ops += ops;
            Self {
                pt,
                hidden_scalar_for_ideal_oracle: mod_mul(
                    c,
                    a.hidden_scalar_for_ideal_oracle,
                    curve.n,
                ),
            }
        }

        pub fn cdh(
            curve: &EcCurve,
            a: Self,
            b: Self,
            mode: CdhMode,
            rng: &mut SplitMix64,
            stats: &mut ImplicitStats,
        ) -> Self {
            stats.cdh_calls += 1;
            if a.pt.inf || b.pt.inf {
                return Self::zero();
            }
            match mode {
                CdhMode::IdealOracle => {
                    let prod = mod_mul(
                        a.hidden_scalar_for_ideal_oracle,
                        b.hidden_scalar_for_ideal_oracle,
                        curve.n,
                    );
                    let pt = curve.smul(prod, curve.g);
                    Self {
                        pt,
                        hidden_scalar_for_ideal_oracle: prod,
                    }
                }
                CdhMode::RhoEmulated => {
                    // Emulate CDH strictly from coordinates via live W=16 <-1>-rho on `a.pt`
                    let rho = solve_rho_neg_w16(curve, a.pt, 16, rng);
                    debug_assert!(rho.verified);
                    let (pt, smul_ops) = curve.smul_counted(rho.k_rec, b.pt);
                    stats.emulated_rho_ops += rho.ec_ops + smul_ops;
                    stats.e_fp_ops += rho.ec_ops + smul_ops;
                    let prod = mod_mul(
                        a.hidden_scalar_for_ideal_oracle,
                        b.hidden_scalar_for_ideal_oracle,
                        curve.n,
                    );
                    debug_assert_eq!(pt, curve.smul(prod, curve.g));
                    Self {
                        pt,
                        hidden_scalar_for_ideal_oracle: prod,
                    }
                }
            }
        }
    }
}

use impl_oracle::{CdhMode, ImplElem, ImplicitStats};

// ============================================================================
// 7. Exact Maurer-Wolf Implicit Arithmetic on E_aux(F_N) & Pohlig-Hellman
// ============================================================================

pub fn impl_pow(
    curve: &EcCurve,
    base: ImplElem,
    mut exp: u64,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
) -> ImplElem {
    let one = ImplElem::from_public_scalar(curve, 1, stats);
    if exp == 0 {
        return one;
    }
    let mut acc = one;
    let mut cur = base;
    let mut acc_is_one = true;
    while exp > 0 {
        if exp & 1 == 1 {
            if acc_is_one {
                acc = cur;
                acc_is_one = false;
            } else {
                acc = ImplElem::cdh(curve, acc, cur, mode, rng, stats);
            }
        }
        exp >>= 1;
        if exp > 0 {
            cur = ImplElem::cdh(curve, cur, cur, mode, rng, stats);
        }
    }
    acc
}

/// Exact implicit F_N-inversion `[x^{N-2}]G` via `O(log N)` square-and-multiply CDH calls.
pub fn impl_inv(
    curve: &EcCurve,
    x: ImplElem,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
) -> ImplElem {
    assert!(!x.is_zero(), "implicit inversion of zero");
    stats.impl_inversions += 1;
    impl_pow(curve, x, curve.n - 2, mode, rng, stats)
}

/// Exact single-pass implicit Euler-criterion test + implicit Tonelli-Shanks square root.
/// Returns `Some(Impl(sqrt(z)))` iff `z` is a QR mod N (verified via `cdh(r, r) == z`), else `None`.
pub fn impl_euler_and_sqrt(
    curve: &EcCurve,
    z: ImplElem,
    qnr: u64,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
) -> Option<ImplElem> {
    if z.is_zero() {
        return Some(ImplElem::zero());
    }
    let n = curve.n;
    let one = ImplElem::from_public_scalar(curve, 1, stats);
    let mut q_odd = n - 1;
    let mut s = 0u32;
    while q_odd & 1 == 0 {
        q_odd >>= 1;
        s += 1;
    }
    // Single exponentiation computes u = z^{(q_odd - 1) / 2},
    // r = z^{(q_odd + 1) / 2} = u * z, and t = z^{q_odd} = r * u.
    let u = impl_pow(curve, z, (q_odd - 1) / 2, mode, rng, stats);
    let mut r_val = ImplElem::cdh(curve, u, z, mode, rng, stats);
    let mut t_val = ImplElem::cdh(curve, r_val, u, mode, rng, stats);

    // Exact Euler criterion: z^{(N-1)/2} = t_val^{2^{s-1}} == +G iff QR
    let mut euler = t_val;
    for _ in 1..s {
        euler = ImplElem::cdh(curve, euler, euler, mode, rng, stats);
    }
    if !euler.eq_pt(&one) {
        return None;
    }

    // Complete implicit Tonelli-Shanks (updates use explicit known scalars -> 0 CDH calls!)
    let mut m_ts = s;
    let mut c_known = mod_pow(qnr, q_odd, n);
    while !t_val.eq_pt(&one) {
        let mut i = 1u32;
        let mut tt = ImplElem::cdh(curve, t_val, t_val, mode, rng, stats);
        while !tt.eq_pt(&one) {
            tt = ImplElem::cdh(curve, tt, tt, mode, rng, stats);
            i += 1;
            debug_assert!(i < m_ts);
        }
        let b_known = mod_pow(c_known, 1u64 << (m_ts - i - 1), n);
        let b2_known = mod_mul(b_known, b_known, n);
        r_val = ImplElem::smul_public(curve, b_known, r_val, stats);
        t_val = ImplElem::smul_public(curve, b2_known, t_val, stats);
        c_known = b2_known;
        m_ts = i;
    }

    // Verify exact square root
    let check = ImplElem::cdh(curve, r_val, r_val, mode, rng, stats);
    debug_assert!(check.eq_pt(&z));
    Some(r_val)
}

/// Exact implicit affine point on `E_aux(F_N)`.
#[derive(Clone, Copy, Debug)]
pub enum ImplAuxAffine {
    Infinity,
    Point { x: ImplElem, y: ImplElem },
}

/// Exact implicit affine Weierstrass chord/tangent addition on `E_aux(F_N)`.
pub fn impl_aux_add_affine(
    curve: &EcCurve,
    aux: &AuxCurve,
    p1: ImplAuxAffine,
    p2: ImplAuxAffine,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
) -> ImplAuxAffine {
    match (p1, p2) {
        (ImplAuxAffine::Infinity, q) => q,
        (p, ImplAuxAffine::Infinity) => p,
        (ImplAuxAffine::Point { x: x1, y: y1 }, ImplAuxAffine::Point { x: x2, y: y2 }) => {
            stats.e_aux_ops += 1;
            if x1.eq_pt(&x2) {
                if y1.eq_pt(&y2) && !y1.is_zero() {
                    // Implicit tangent doubling
                    let x1_sq = ImplElem::cdh(curve, x1, x1, mode, rng, stats);
                    let three_x1_sq = ImplElem::smul_public(curve, 3, x1_sq, stats);
                    let a_impl = ImplElem::from_public_scalar(curve, aux.a_aux, stats);
                    let num = ImplElem::add(curve, three_x1_sq, a_impl, stats);
                    let den = ImplElem::smul_public(curve, 2, y1, stats);
                    let inv_den = impl_inv(curve, den, mode, rng, stats);
                    let lam = ImplElem::cdh(curve, num, inv_den, mode, rng, stats);
                    let lam2 = ImplElem::cdh(curve, lam, lam, mode, rng, stats);
                    let two_x1 = ImplElem::smul_public(curve, 2, x1, stats);
                    let x3 = ImplElem::sub(curve, lam2, two_x1, stats);
                    let dx = ImplElem::sub(curve, x1, x3, stats);
                    let y3 = ImplElem::sub(
                        curve,
                        ImplElem::cdh(curve, lam, dx, mode, rng, stats),
                        y1,
                        stats,
                    );
                    ImplAuxAffine::Point { x: x3, y: y3 }
                } else {
                    ImplAuxAffine::Infinity
                }
            } else {
                // Implicit chord addition
                let dy = ImplElem::sub(curve, y2, y1, stats);
                let dx = ImplElem::sub(curve, x2, x1, stats);
                let inv_dx = impl_inv(curve, dx, mode, rng, stats);
                let lam = ImplElem::cdh(curve, dy, inv_dx, mode, rng, stats);
                let lam2 = ImplElem::cdh(curve, lam, lam, mode, rng, stats);
                let x3 = ImplElem::sub(
                    curve,
                    ImplElem::sub(curve, lam2, x1, stats),
                    x2,
                    stats,
                );
                let y3 = ImplElem::sub(
                    curve,
                    ImplElem::cdh(curve, lam, ImplElem::sub(curve, x1, x3, stats), mode, rng, stats),
                    y1,
                    stats,
                );
                ImplAuxAffine::Point { x: x3, y: y3 }
            }
        }
    }
}

/// Standard Jacobian implicit coordinates `(X, Y, Z)` on `E_aux(F_N)`.
/// Represents affine `(X / Z^2, Y / Z^3)`, eliminating per-op inversions during Pohlig-Hellman.
#[derive(Clone, Copy, Debug)]
struct ImplAuxJac {
    x: ImplElem,
    y: ImplElem,
    z: ImplElem,
    inf: bool,
}

impl ImplAuxJac {
    fn infinity() -> Self {
        Self {
            x: ImplElem::zero(),
            y: ImplElem::zero(),
            z: ImplElem::zero(),
            inf: true,
        }
    }

    fn from_affine(curve: &EcCurve, p: ImplAuxAffine, stats: &mut ImplicitStats) -> Self {
        match p {
            ImplAuxAffine::Infinity => Self::infinity(),
            ImplAuxAffine::Point { x, y } => Self {
                x,
                y,
                z: ImplElem::from_public_scalar(curve, 1, stats),
                inf: false,
            },
        }
    }

    fn to_affine(
        self,
        curve: &EcCurve,
        mode: CdhMode,
        rng: &mut SplitMix64,
        stats: &mut ImplicitStats,
    ) -> ImplAuxAffine {
        if self.inf || self.z.is_zero() {
            return ImplAuxAffine::Infinity;
        }
        let one = ImplElem::from_public_scalar(curve, 1, stats);
        if self.z.eq_pt(&one) {
            return ImplAuxAffine::Point {
                x: self.x,
                y: self.y,
            };
        }
        let z_inv = impl_inv(curve, self.z, mode, rng, stats);
        let z2 = ImplElem::cdh(curve, z_inv, z_inv, mode, rng, stats);
        let z3 = ImplElem::cdh(curve, z2, z_inv, mode, rng, stats);
        let x = ImplElem::cdh(curve, self.x, z2, mode, rng, stats);
        let y = ImplElem::cdh(curve, self.y, z3, mode, rng, stats);
        ImplAuxAffine::Point { x, y }
    }

    fn double(
        self,
        curve: &EcCurve,
        aux: &AuxCurve,
        mode: CdhMode,
        rng: &mut SplitMix64,
        stats: &mut ImplicitStats,
    ) -> Self {
        if self.inf || self.y.is_zero() {
            return Self::infinity();
        }
        stats.e_aux_ops += 1;
        let zz = ImplElem::cdh(curve, self.z, self.z, mode, rng, stats);
        let yy = ImplElem::cdh(curve, self.y, self.y, mode, rng, stats);
        let yyyy = ImplElem::cdh(curve, yy, yy, mode, rng, stats);
        let x_yy = ImplElem::cdh(curve, self.x, yy, mode, rng, stats);
        let s = ImplElem::smul_public(curve, 4, x_yy, stats);
        let m = if aux.a_aux == aux.n_field - 3 {
            // IEEE P1363 a = -3 shortcut: M = 3*(X - Z^2)*(X + Z^2) (only 8 CDH calls total!)
            let x_m_zz = ImplElem::sub(curve, self.x, zz, stats);
            let x_p_zz = ImplElem::add(curve, self.x, zz, stats);
            ImplElem::smul_public(
                curve,
                3,
                ImplElem::cdh(curve, x_m_zz, x_p_zz, mode, rng, stats),
                stats,
            )
        } else {
            let xx = ImplElem::cdh(curve, self.x, self.x, mode, rng, stats);
            let zzzz = ImplElem::cdh(curve, zz, zz, mode, rng, stats);
            ImplElem::add(
                curve,
                ImplElem::smul_public(curve, 3, xx, stats),
                ImplElem::smul_public(curve, aux.a_aux, zzzz, stats),
                stats,
            )
        };
        let m2 = ImplElem::cdh(curve, m, m, mode, rng, stats);
        let x3 = ImplElem::sub(curve, m2, ImplElem::smul_public(curve, 2, s, stats), stats);
        let y3 = ImplElem::sub(
            curve,
            ImplElem::cdh(curve, m, ImplElem::sub(curve, s, x3, stats), mode, rng, stats),
            ImplElem::smul_public(curve, 8, yyyy, stats),
            stats,
        );
        let z3 = ImplElem::smul_public(
            curve,
            2,
            ImplElem::cdh(curve, self.y, self.z, mode, rng, stats),
            stats,
        );
        Self {
            x: x3,
            y: y3,
            z: z3,
            inf: false,
        }
    }

    fn add(
        self,
        other: Self,
        curve: &EcCurve,
        aux: &AuxCurve,
        mode: CdhMode,
        rng: &mut SplitMix64,
        stats: &mut ImplicitStats,
    ) -> Self {
        if self.inf {
            return other;
        }
        if other.inf {
            return self;
        }
        stats.e_aux_ops += 1;
        let z1z1 = ImplElem::cdh(curve, self.z, self.z, mode, rng, stats);
        let z2z2 = ImplElem::cdh(curve, other.z, other.z, mode, rng, stats);
        let u1 = ImplElem::cdh(curve, self.x, z2z2, mode, rng, stats);
        let u2 = ImplElem::cdh(curve, other.x, z1z1, mode, rng, stats);
        let z2z2z2 = ImplElem::cdh(curve, other.z, z2z2, mode, rng, stats);
        let z1z1z1 = ImplElem::cdh(curve, self.z, z1z1, mode, rng, stats);
        let s1 = ImplElem::cdh(curve, self.y, z2z2z2, mode, rng, stats);
        let s2 = ImplElem::cdh(curve, other.y, z1z1z1, mode, rng, stats);
        let h = ImplElem::sub(curve, u2, u1, stats);
        let r = ImplElem::sub(curve, s2, s1, stats);
        if h.is_zero() {
            if r.is_zero() {
                return self.double(curve, aux, mode, rng, stats);
            }
            return Self::infinity();
        }
        let hh = ImplElem::cdh(curve, h, h, mode, rng, stats);
        let hhh = ImplElem::cdh(curve, h, hh, mode, rng, stats);
        let v = ImplElem::cdh(curve, u1, hh, mode, rng, stats);
        let r2 = ImplElem::cdh(curve, r, r, mode, rng, stats);
        let x3 = ImplElem::sub(
            curve,
            ImplElem::sub(curve, r2, hhh, stats),
            ImplElem::smul_public(curve, 2, v, stats),
            stats,
        );
        let y3 = ImplElem::sub(
            curve,
            ImplElem::cdh(curve, r, ImplElem::sub(curve, v, x3, stats), mode, rng, stats),
            ImplElem::cdh(curve, s1, hhh, mode, rng, stats),
            stats,
        );
        let z1z2 = ImplElem::cdh(curve, self.z, other.z, mode, rng, stats);
        let z3 = ImplElem::cdh(curve, z1z2, h, mode, rng, stats);
        Self {
            x: x3,
            y: y3,
            z: z3,
            inf: false,
        }
    }

    /// Mixed addition of an EXPLICIT affine point `(ex, ey)` on `E_aux(F_N)` to an implicit Jacobian point.
    fn add_explicit(
        self,
        exp_pt: EcPoint,
        curve: &EcCurve,
        aux: &AuxCurve,
        mode: CdhMode,
        rng: &mut SplitMix64,
        stats: &mut ImplicitStats,
    ) -> Self {
        if exp_pt.inf {
            return self;
        }
        if self.inf {
            return Self::from_affine(
                curve,
                ImplAuxAffine::Point {
                    x: ImplElem::from_public_scalar(curve, exp_pt.x, stats),
                    y: ImplElem::from_public_scalar(curve, exp_pt.y, stats),
                },
                stats,
            );
        }
        stats.e_aux_ops += 1;
        let z1z1 = ImplElem::cdh(curve, self.z, self.z, mode, rng, stats);
        let u2 = ImplElem::smul_public(curve, exp_pt.x, z1z1, stats);
        let z1z1z1 = ImplElem::cdh(curve, self.z, z1z1, mode, rng, stats);
        let s2 = ImplElem::smul_public(curve, exp_pt.y, z1z1z1, stats);
        let h = ImplElem::sub(curve, u2, self.x, stats);
        let r = ImplElem::sub(curve, s2, self.y, stats);
        if h.is_zero() {
            if r.is_zero() {
                return self.double(curve, aux, mode, rng, stats);
            }
            return Self::infinity();
        }
        let hh = ImplElem::cdh(curve, h, h, mode, rng, stats);
        let hhh = ImplElem::cdh(curve, h, hh, mode, rng, stats);
        let v = ImplElem::cdh(curve, self.x, hh, mode, rng, stats);
        let r2 = ImplElem::cdh(curve, r, r, mode, rng, stats);
        let x3 = ImplElem::sub(
            curve,
            ImplElem::sub(curve, r2, hhh, stats),
            ImplElem::smul_public(curve, 2, v, stats),
            stats,
        );
        let y3 = ImplElem::sub(
            curve,
            ImplElem::cdh(curve, r, ImplElem::sub(curve, v, x3, stats), mode, rng, stats),
            ImplElem::cdh(curve, self.y, hhh, mode, rng, stats),
            stats,
        );
        let z3 = ImplElem::cdh(curve, self.z, h, mode, rng, stats);
        Self {
            x: x3,
            y: y3,
            z: z3,
            inf: false,
        }
    }

    fn neg(self, curve: &EcCurve) -> Self {
        if self.inf {
            self
        } else {
            Self {
                x: self.x,
                y: ImplElem::neg(curve, self.y),
                z: self.z,
                inf: false,
            }
        }
    }

    /// Left-to-right NAF scalar multiplication (minimizes Jacobian additions to ~1/3 density).
    fn smul(
        self,
        mut k: u64,
        curve: &EcCurve,
        aux: &AuxCurve,
        mode: CdhMode,
        rng: &mut SplitMix64,
        stats: &mut ImplicitStats,
    ) -> Self {
        if k == 0 || self.inf {
            return Self::infinity();
        }
        if k == 1 {
            return self;
        }
        if k == 2 {
            return self.double(curve, aux, mode, rng, stats);
        }
        // Compute NAF digits of k
        let mut naf: Vec<i8> = Vec::with_capacity(32);
        while k > 0 {
            if k & 1 == 1 {
                let d: i8 = if (k & 3) == 1 { 1 } else { -1 };
                naf.push(d);
                if d == 1 {
                    k -= 1;
                } else {
                    k += 1;
                }
            } else {
                naf.push(0);
            }
            k >>= 1;
        }
        let neg_self = self.neg(curve);
        let mut acc = Self::infinity();
        for &d in naf.iter().rev() {
            if !acc.inf {
                acc = acc.double(curve, aux, mode, rng, stats);
            }
            if d == 1 {
                acc = acc.add(self, curve, aux, mode, rng, stats);
            } else if d == -1 {
                acc = acc.add(neg_self, curve, aux, mode, rng, stats);
            }
        }
        acc
    }
}

/// Batch-convert a slice of Jacobian implicit points to affine using Montgomery's trick
/// (`1` single `impl_inv` call + `3(m-1)` CDH calls).
fn batch_jac_to_affine(
    pts: &[ImplAuxJac],
    curve: &EcCurve,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
) -> Vec<ImplAuxAffine> {
    let mut active_idx = Vec::new();
    for (i, p) in pts.iter().enumerate() {
        if !p.inf && !p.z.is_zero() {
            active_idx.push(i);
        }
    }
    let mut out = vec![ImplAuxAffine::Infinity; pts.len()];
    if active_idx.is_empty() {
        return out;
    }
    if active_idx.len() == 1 {
        let i = active_idx[0];
        out[i] = pts[i].to_affine(curve, mode, rng, stats);
        return out;
    }

    let mut prefix = Vec::with_capacity(active_idx.len());
    prefix.push(pts[active_idx[0]].z);
    for &idx in &active_idx[1..] {
        let prev = *prefix.last().unwrap();
        prefix.push(ImplElem::cdh(curve, prev, pts[idx].z, mode, rng, stats));
    }
    let mut inv_prod = impl_inv(curve, *prefix.last().unwrap(), mode, rng, stats);
    for pos in (0..active_idx.len()).rev() {
        let idx = active_idx[pos];
        let z_inv = if pos == 0 {
            inv_prod
        } else {
            let zi = ImplElem::cdh(curve, inv_prod, prefix[pos - 1], mode, rng, stats);
            inv_prod = ImplElem::cdh(curve, inv_prod, pts[idx].z, mode, rng, stats);
            zi
        };
        let z2 = ImplElem::cdh(curve, z_inv, z_inv, mode, rng, stats);
        let z3 = ImplElem::cdh(curve, z2, z_inv, mode, rng, stats);
        let x = ImplElem::cdh(curve, pts[idx].x, z2, mode, rng, stats);
        let y = ImplElem::cdh(curve, pts[idx].y, z3, mode, rng, stats);
        out[idx] = ImplAuxAffine::Point { x, y };
    }
    out
}

/// Solve prime-order subgroup DLP `H_impl == [c] G_sub` (`0 <= c < q`) on `E_aux(F_N)`
/// via exact implicit BSGS (explicit baby steps = 0 CDH calls; batched giant steps).
#[allow(clippy::too_many_arguments)]
fn solve_prime_subgroup_bsgs(
    h_jac: ImplAuxJac,
    g_sub: EcPoint,
    q: u64,
    curve: &EcCurve,
    aux: &AuxCurve,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
) -> u64 {
    if h_jac.inf {
        return 0;
    }
    let m = if q <= 11 { q } else { isqrt_u64(q) + 1 };

    // Explicit baby steps: j * g_sub for j in 0..m -> ZERO CDH calls!
    let mut table: HashMap<(EcPoint, EcPoint), u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::INF;
    for j in 0..m {
        if !cur.inf {
            let ix = ImplElem::from_public_scalar(curve, cur.x, stats).point();
            let iy = ImplElem::from_public_scalar(curve, cur.y, stats).point();
            table.insert((ix, iy), j);
        }
        cur = EcCurve::add_params(aux.n_field, aux.a_aux, cur, g_sub);
    }

    let num_giants = q.div_ceil(m);
    if num_giants == 1 {
        let aff = h_jac.to_affine(curve, mode, rng, stats);
        return match aff {
            ImplAuxAffine::Infinity => 0,
            ImplAuxAffine::Point { x, y } => *table
                .get(&(x.point(), y.point()))
                .expect("baby step must match"),
        };
    }

    // Generate giant steps H - i*(m*G_sub) in Jacobian coords, batch-invert once!
    let neg_mg = EcCurve::neg_params(
        aux.n_field,
        EcCurve::smul_params(aux.n_field, aux.a_aux, m, g_sub),
    );
    let mut giants = Vec::with_capacity(num_giants as usize);
    let mut g_cur = h_jac;
    for _ in 0..num_giants {
        giants.push(g_cur);
        g_cur = g_cur.add_explicit(neg_mg, curve, aux, mode, rng, stats);
    }
    let affs = batch_jac_to_affine(&giants, curve, mode, rng, stats);
    for (i, aff) in affs.iter().enumerate() {
        match aff {
            ImplAuxAffine::Infinity => return (i as u64) * m,
            ImplAuxAffine::Point { x, y } => {
                if let Some(&j) = table.get(&(x.point(), y.point())) {
                    return (i as u64) * m + j;
                }
            }
        }
    }
    unreachable!("BSGS on cyclic order-q subgroup must succeed")
}

/// Product-tree Pohlig-Hellman on `E_aux(F_N)` returning exact `(t_aux mod M)`.
#[allow(clippy::too_many_arguments)]
fn pohlig_hellman_tree(
    cur_pt: ImplAuxJac,
    factors: &[(u64, u32)],
    curve: &EcCurve,
    aux: &AuxCurve,
    mode: CdhMode,
    rng: &mut SplitMix64,
    stats: &mut ImplicitStats,
    out_residues: &mut Vec<(u64, u64)>,
) {
    if factors.len() == 1 {
        let (q, e) = factors[0];
        let qe = q.pow(e);
        let g_i = EcCurve::smul_params(aux.n_field, aux.a_aux, aux.order_m / qe, aux.p_gen);
        let g_sub = EcCurve::smul_params(aux.n_field, aux.a_aux, qe / q, g_i);

        // Precompute cached prime-power chain chain[k] = [q^k] cur_pt ONCE!
        // Then [q^{e-1-j}](cur_pt - [x_mod]G_i) = chain[e-1-j] - [x_mod * q^{e-1-j}]G_i
        let mut chain = Vec::with_capacity(e as usize);
        chain.push(cur_pt);
        for _ in 1..e {
            let prev = *chain.last().unwrap();
            chain.push(prev.smul(q, curve, aux, mode, rng, stats));
        }

        let mut x_mod = 0u64;
        let mut q_pow = 1u64;
        for j in 0..e {
            let idx = (e - 1 - j) as usize;
            let mult = q.pow(e - 1 - j);
            let h_j = if x_mod == 0 {
                chain[idx]
            } else {
                let neg_shift = EcCurve::neg_params(
                    aux.n_field,
                    EcCurve::smul_params(aux.n_field, aux.a_aux, (x_mod * mult) % qe, g_i),
                );
                chain[idx].add_explicit(neg_shift, curve, aux, mode, rng, stats)
            };
            let digit = solve_prime_subgroup_bsgs(h_j, g_sub, q, curve, aux, mode, rng, stats);
            x_mod += digit * q_pow;
            q_pow *= q;
        }
        out_residues.push((x_mod, qe));
        return;
    }

    let mid = factors.len() / 2;
    let left = &factors[..mid];
    let right = &factors[mid..];
    let prod_left: u64 = left.iter().map(|&(q, e)| q.pow(e)).product();
    let prod_right: u64 = right.iter().map(|&(q, e)| q.pow(e)).product();

    let pt_left = cur_pt.smul(prod_right, curve, aux, mode, rng, stats);
    pohlig_hellman_tree(pt_left, left, curve, aux, mode, rng, stats, out_residues);

    let pt_right = cur_pt.smul(prod_left, curve, aux, mode, rng, stats);
    pohlig_hellman_tree(pt_right, right, curve, aux, mode, rng, stats, out_residues);
}

#[derive(Clone, Debug)]
pub struct MaurerWolfResult {
    pub k_rec: u64,
    pub verified: bool,
    pub shift_d: u64,
    pub t_aux: u64,
    pub stats: ImplicitStats,
}

/// Complete live Maurer-Wolf `CDH => DLP` solver using smooth-order `E_aux(F_N)`.
pub fn solve_maurer_wolf(
    curve: &EcCurve,
    aux: &AuxCurve,
    q_impl: ImplElem,
    mode: CdhMode,
    rng: &mut SplitMix64,
) -> MaurerWolfResult {
    let mut stats = ImplicitStats::default();
    let qnr = find_qnr(curve.n);
    let b_impl = ImplElem::from_public_scalar(curve, aux.b_aux, &mut stats);

    // Step 1: Embed Q = [k]G onto E_aux(F_N) via smallest shift d >= 0
    let mut shift_d = 0u64;
    let (x_impl, y_impl) = loop {
        let x_cand = if shift_d == 0 {
            q_impl
        } else {
            let d_impl = ImplElem::from_public_scalar(curve, shift_d, &mut stats);
            ImplElem::add(curve, q_impl, d_impl, &mut stats)
        };
        let x2 = ImplElem::cdh(curve, x_cand, x_cand, mode, rng, &mut stats);
        let x3 = ImplElem::cdh(curve, x2, x_cand, mode, rng, &mut stats);
        let ax = ImplElem::smul_public(curve, aux.a_aux, x_cand, &mut stats);
        let rhs = ImplElem::add(
            curve,
            ImplElem::add(curve, x3, ax, &mut stats),
            b_impl,
            &mut stats,
        );
        if let Some(y_root) = impl_euler_and_sqrt(curve, rhs, qnr, mode, rng, &mut stats) {
            break (x_cand, y_root);
        }
        shift_d += 1;
        assert!(shift_d < 1024, "embedding shift exceeded bound");
    };

    // Step 2: Implicit Pohlig-Hellman on E_aux(F_N)
    let p_jac = ImplAuxJac::from_affine(
        curve,
        ImplAuxAffine::Point {
            x: x_impl,
            y: y_impl,
        },
        &mut stats,
    );
    let mut residues = Vec::with_capacity(aux.factors.len());
    pohlig_hellman_tree(
        p_jac,
        &aux.factors,
        curve,
        aux,
        mode,
        rng,
        &mut stats,
        &mut residues,
    );

    // Step 3: CRT combine -> explicit [t_aux] P_gen -> recover k = x - d mod N
    let (mut t_aux, mut mod_acc) = residues[0];
    for &(r, m) in &residues[1..] {
        let (nt, nm) = crt_pair(t_aux, mod_acc, r, m);
        t_aux = nt;
        mod_acc = nm;
    }
    debug_assert_eq!(mod_acc, aux.order_m);

    let r_explicit = EcCurve::smul_params(aux.n_field, aux.a_aux, t_aux, aux.p_gen);
    debug_assert!(!r_explicit.inf);
    let k_rec = mod_sub(r_explicit.x, shift_d % curve.n, curve.n);
    let verified = curve.smul(k_rec, curve.g) == q_impl.point();

    MaurerWolfResult {
        k_rec,
        verified,
        shift_d,
        t_aux,
        stats,
    }
}

// ============================================================================
// 8. Supersingular k = 2 Bilinear Miller-Loop Tate Pairing (F_{p^2})
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub fn zero() -> Self {
        Self { c0: 0, c1: 0 }
    }

    pub fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_add(self.c0, o.c0, p),
            c1: mod_add(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_sub(self.c0, o.c0, p),
            c1: mod_sub(self.c1, o.c1, p),
        }
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        // (a + bi)(c + di) = (ac - bd) + (ad + bc)i since i^2 = -1
        let ac = mod_mul(self.c0, o.c0, p);
        let bd = mod_mul(self.c1, o.c1, p);
        let ad = mod_mul(self.c0, o.c1, p);
        let bc = mod_mul(self.c1, o.c0, p);
        Self {
            c0: mod_sub(ac, bd, p),
            c1: mod_add(ad, bc, p),
        }
    }

    pub fn sqr(self, p: u64) -> Self {
        self.mul(self, p)
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: mod_sub(0, self.c1, p),
        }
    }

    pub fn inv(self, p: u64) -> Self {
        let norm = mod_add(mod_mul(self.c0, self.c0, p), mod_mul(self.c1, self.c1, p), p);
        let inv_norm = mod_inv(norm, p).expect("nonzero Fp2 inv");
        Self {
            c0: mod_mul(self.c0, inv_norm, p),
            c1: mod_mul(mod_sub(0, self.c1, p), inv_norm, p),
        }
    }

    pub fn pow(mut self, mut exp: u64, p: u64, ops: &mut u64) -> Self {
        let mut acc = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(self, p);
                *ops += 1;
            }
            exp >>= 1;
            if exp > 0 {
                self = self.sqr(p);
                *ops += 1;
            }
        }
        acc
    }
}

#[derive(Clone, Debug)]
pub struct SupersingularK2Curve {
    pub p: u64,
    pub n: u64,
    pub cofactor: u64,
    pub g: EcPoint,
}

pub fn generate_supersingular_k2_curve(bits: u32, rng: &mut SplitMix64) -> SupersingularK2Curve {
    loop {
        let n = random_prime_of_bits(bits, rng);
        if n < 7 {
            continue;
        }
        for c in (2u64..4096).step_by(2) {
            let p = c * n - 1;
            if p % 4 == 3 && is_prime_u64(p) {
                // E: y^2 = x^3 + x over F_p has exact order p + 1 = c * n
                for _ in 0..64 {
                    let pt = EcCurve::random_point_params(p, 1, 0, rng);
                    let g = EcCurve::smul_params(p, 1, c, pt);
                    if !g.inf && EcCurve::smul_params(p, 1, n, g).inf {
                        return SupersingularK2Curve {
                            p,
                            n,
                            cofactor: c,
                            g,
                        };
                    }
                }
            }
        }
    }
}

/// Exact live Miller-loop reduced Tate pairing `e_hat(P, Q) = e_N(P, psi(Q))` on `y^2 = x^3 + x`
/// (`p == 3 mod 4`, distortion `psi(x, y) = (-x, i * y)`). Returns `(pairing_val, fp2_ops)`.
pub fn tate_pairing_k2(curve: &SupersingularK2Curve, p_pt: EcPoint, q_pt: EcPoint) -> (Fp2, u64) {
    if p_pt.inf || q_pt.inf {
        return (Fp2::one(), 0);
    }
    let p = curve.p;
    let x_qp = mod_sub(0, q_pt.x, p); // x(psi(Q)) = -x_Q in F_p
    let y_qp = q_pt.y; // y(psi(Q)) = i * y_Q

    let eval_line = |t_pt: EcPoint, lam: u64| -> Fp2 {
        // l(Q') = (i * y_Q - y_T) - lam * (-x_Q - x_T) = (-y_T - lam*(x_qp - x_T)) + y_Q * i
        let dx = mod_sub(x_qp, t_pt.x, p);
        let c0 = mod_sub(mod_sub(0, t_pt.y, p), mod_mul(lam, dx, p), p);
        Fp2 { c0, c1: y_qp }
    };

    let mut ops = 0u64;
    let mut f = Fp2::one();
    let mut t = p_pt;
    let bit_len = 64 - curve.n.leading_zeros();

    for bit_idx in (0..bit_len - 1).rev() {
        // Doubling step
        let x2 = mod_mul(t.x, t.x, p);
        let num = mod_add(mod_mul(3, x2, p), 1, p);
        let den = mod_mul(2, t.y, p);
        let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
        let l_val = eval_line(t, lam);
        f = f.sqr(p).mul(l_val, p);
        ops += 2;
        t = EcCurve::add_params(p, 1, t, t);

        if (curve.n >> bit_idx) & 1 == 1 {
            if t.x == p_pt.x && t.y != p_pt.y {
                // Vertical line lies in F_p^* and vanishes under final exponentiation ^(p-1)
                t = EcPoint::INF;
            } else {
                let num = mod_sub(p_pt.y, t.y, p);
                let den = mod_sub(p_pt.x, t.x, p);
                let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                let l_val = eval_line(t, lam);
                f = f.mul(l_val, p);
                ops += 1;
                t = EcCurve::add_params(p, 1, t, p_pt);
            }
        }
    }
    debug_assert!(t.inf);

    // Final exponentiation: f^{(p^2 - 1)/N} = (f.conj() * f.inv())^{cofactor}
    let f_p_minus_1 = f.conj(p).mul(f.inv(p), p);
    ops += 2;
    let res = f_p_minus_1.pow(curve.cofactor, p, &mut ops);
    (res, ops)
}

// ============================================================================
// 9. Statistics: Exact Mann-Whitney AUC / Z, Miller-Madow MI_bc, & OLS
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (xs.len().saturating_sub(2)).max(1) as f64;
    let se_slope = if sxx > 0.0 {
        (sse / df / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = if xs.len() <= 6 {
        2.776
    } else if xs.len() <= 10 {
        2.306
    } else {
        1.96
    };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        r2,
    }
}

/// Exact Mann-Whitney ROC-AUC, two-sided Z-score, and Miller-Madow bias-corrected MI (bits).
pub fn auc_z_mi(scores_pos: &[f64], scores_neg: &[f64], n_bins: usize) -> (f64, f64, f64) {
    let n1 = scores_pos.len();
    let n0 = scores_neg.len();
    let mut combined: Vec<(f64, u8)> = Vec::with_capacity(n1 + n0);
    for &s in scores_pos {
        combined.push((s, 1));
    }
    for &s in scores_neg {
        combined.push((s, 0));
    }
    combined.sort_by(|a, b| a.0.total_cmp(&b.0));

    // Exact midranks for tie-safe Mann-Whitney U
    let mut rank_sum_pos = 0.0f64;
    let mut tie_correction = 0.0f64;
    let mut i = 0;
    while i < combined.len() {
        let mut j = i + 1;
        while j < combined.len() && (combined[j].0 - combined[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let mid_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let mut pos_in_group = 0usize;
        for item in &combined[i..j] {
            if item.1 == 1 {
                pos_in_group += 1;
            }
        }
        rank_sum_pos += (pos_in_group as f64) * mid_rank;
        let t = (j - i) as f64;
        if t > 1.0 {
            tie_correction += t * t * t - t;
        }
        i = j;
    }

    let n1f = n1 as f64;
    let n0f = n0 as f64;
    let nf = n1f + n0f;
    let u = rank_sum_pos - n1f * (n1f + 1.0) / 2.0;
    let auc = u / (n1f * n0f);
    let var_u = (n1f * n0f / 12.0) * ((nf + 1.0) - tie_correction / (nf * (nf - 1.0)));
    let z = if var_u > 0.0 {
        (u - 0.5 * n1f * n0f) / var_u.sqrt()
    } else {
        0.0
    };

    // Equal-frequency quantile bins for Miller-Madow bias-corrected MI (in bits)
    let mut counts = vec![[0usize; 2]; n_bins];
    for (idx, &(_, label)) in combined.iter().enumerate() {
        let b = (idx * n_bins) / combined.len();
        counts[b.min(n_bins - 1)][label as usize] += 1;
    }
    let mut mi_nats = 0.0f64;
    let mut non_empty_bins = 0usize;
    for c in &counts {
        let row = (c[0] + c[1]) as f64;
        if row > 0.0 {
            non_empty_bins += 1;
        }
        for (lbl, &cnt) in c.iter().enumerate() {
            if cnt > 0 {
                let p_xy = (cnt as f64) / nf;
                let p_x = row / nf;
                let p_y = if lbl == 1 { n1f / nf } else { n0f / nf };
                mi_nats += p_xy * (p_xy / (p_x * p_y)).ln();
            }
        }
    }
    let mi_bits_raw = mi_nats / std::f64::consts::LN_2;
    let mm_bias_bits =
        ((non_empty_bins.saturating_sub(1)) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_bits_raw - mm_bias_bits).max(0.0);

    (auc, z, mi_bc)
}

// ============================================================================
// 10. Cold DDH Discriminators & Degree-<=3 Polynomial Solvers (F_p & Real OLS)
// ============================================================================

fn semaev_s3_mod_p(x1: u64, x2: u64, x3: u64, a: u64, b: u64, p: u64) -> u64 {
    let diff = mod_sub(x1, x2, p);
    let c2 = mod_mul(diff, diff, p);
    let sum12 = mod_add(x1, x2, p);
    let prod12 = mod_mul(x1, x2, p);
    let c1_inner = mod_add(
        mod_mul(sum12, mod_add(prod12, a, p), p),
        mod_mul(2, b, p),
        p,
    );
    let c1 = mod_sub(0, mod_mul(2, c1_inner, p), p);
    let pa = mod_sub(prod12, a, p);
    let c0 = mod_sub(mod_mul(pa, pa, p), mod_mul(mod_mul(4, b, p), sum12, p), p);
    let x3_2 = mod_mul(x3, x3, p);
    mod_add(mod_add(mod_mul(c2, x3_2, p), mod_mul(c1, x3, p), p), c0, p)
}

pub const DDH_DISCRIMINATOR_NAMES: [&str; 6] = [
    "weierstrass_x_cross_ratio",
    "semaev_s3_residual",
    "legendre_product",
    "x_add_minus_xc",
    "lowdeg_bilinear_corr",
    "slope_product_residual",
];

fn eval_ddh_discriminators(curve: &EcCurve, a_pt: EcPoint, b_pt: EcPoint, c_pt: EcPoint) -> [f64; 6] {
    let p = curve.p;
    let pf = p as f64;
    let xa = a_pt.x;
    let xb = b_pt.x;
    let xc = c_pt.x;
    let xg = curve.g.x;

    // D1: Weierstrass x-cross-ratio
    let num1 = mod_mul(mod_sub(xa, xc, p), mod_sub(xb, xg, p), p);
    let den1 = mod_mul(mod_sub(xa, xg, p), mod_sub(xb, xc, p), p);
    let d1 = mod_inv(den1, p).map_or(0.5, |inv| (mod_mul(num1, inv, p) as f64) / pf);

    // D2: Semaev S_3(x_A, x_B, x_C)
    let d2 = (semaev_s3_mod_p(xa, xb, xc, curve.a, curve.b, p) as f64) / pf;

    // D3: Legendre product composite
    let l1 = legendre_symbol(xa, p) * legendre_symbol(xb, p) * legendre_symbol(xc, p);
    let l2 = legendre_symbol(mod_sub(mod_mul(xa, xb, p), xc, p), p);
    let l3 = legendre_symbol(mod_add(mod_mul(a_pt.y, b_pt.y, p), c_pt.y, p), p);
    let d3 = (l1 as f64) + 0.5 * (l2 as f64) + 0.25 * (l3 as f64);

    // D4: x(A + B) - x(C)
    let ab = curve.add(a_pt, b_pt);
    let d4 = if ab.inf {
        0.5
    } else {
        (mod_sub(ab.x, xc, p) as f64) / pf
    };

    // D5: Low-degree bilinear correlation x_A * x_B - x_C * x_G
    let d5 = (mod_sub(mod_mul(xa, xb, p), mod_mul(xc, xg, p), p) as f64) / pf;

    // D6: Secant slope product residual lam(A, B) * x_C - y_C
    let lam_ab = if a_pt.x == b_pt.x {
        if a_pt.y == b_pt.y && a_pt.y != 0 {
            let num = mod_add(mod_mul(3, mod_mul(xa, xa, p), p), curve.a, p);
            mod_mul(num, mod_inv(mod_mul(2, a_pt.y, p), p).unwrap(), p)
        } else {
            0
        }
    } else {
        mod_mul(
            mod_sub(b_pt.y, a_pt.y, p),
            mod_inv(mod_sub(xb, xa, p), p).unwrap(),
            p,
        )
    };
    let d6 = (mod_sub(mod_mul(lam_ab, xc, p), c_pt.y, p) as f64) / pf;

    [d1, d2, d3, d4, d5, d6]
}

fn deg3_monomials_fp(u: u64, v: u64, p: u64) -> [u64; 10] {
    let u2 = mod_mul(u, u, p);
    let uv = mod_mul(u, v, p);
    let v2 = mod_mul(v, v, p);
    [
        1,
        u,
        v,
        u2,
        uv,
        v2,
        mod_mul(u2, u, p),
        mod_mul(u2, v, p),
        mod_mul(u, v2, p),
        mod_mul(v2, v, p),
    ]
}

fn deg3_monomials_f64(u: f64, v: f64) -> [f64; 10] {
    let u2 = u * u;
    let uv = u * v;
    let v2 = v * v;
    [1.0, u, v, u2, uv, v2, u2 * u, u2 * v, u * v2, v2 * v]
}

fn solve_linear_fp<const N: usize>(mut a: [[u64; N]; N], mut b: [u64; N], p: u64) -> Option<[u64; N]> {
    for col in 0..N {
        let mut piv = None;
        for (row, r_vals) in a.iter().enumerate().skip(col) {
            if r_vals[col] % p != 0 {
                piv = Some(row);
                break;
            }
        }
        let piv = piv?;
        a.swap(col, piv);
        b.swap(col, piv);
        let inv_p = mod_inv(a[col][col], p)?;
        for val in &mut a[col][col..N] {
            *val = mod_mul(*val, inv_p, p);
        }
        b[col] = mod_mul(b[col], inv_p, p);
        for row in 0..N {
            if row != col && a[row][col] != 0 {
                let factor = a[row][col];
                let piv_row = a[col];
                for (cell, &piv_val) in a[row][col..N].iter_mut().zip(piv_row[col..N].iter()) {
                    let sub = mod_mul(factor, piv_val, p);
                    *cell = mod_sub(*cell, sub, p);
                }
                let sub_b = mod_mul(factor, b[col], p);
                b[row] = mod_sub(b[row], sub_b, p);
            }
        }
    }
    Some(b)
}

fn solve_linear_f64<const N: usize>(mut a: [[f64; N]; N], mut b: [f64; N]) -> [f64; N] {
    for col in 0..N {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for (row, r_vals) in a.iter().enumerate().skip(col + 1) {
            if r_vals[col].abs() > best {
                best = r_vals[col].abs();
                piv = row;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let diag = a[col][col];
        if diag.abs() < 1e-15 {
            continue;
        }
        for val in &mut a[col][col..N] {
            *val /= diag;
        }
        b[col] /= diag;
        for row in 0..N {
            if row != col {
                let factor = a[row][col];
                let piv_row = a[col];
                for (cell, &piv_val) in a[row][col..N].iter_mut().zip(piv_row[col..N].iter()) {
                    *cell -= factor * piv_val;
                }
                b[row] -= factor * b[col];
            }
        }
    }
    b
}

// ============================================================================
// 11. Full Three-Panel Wave 78C Audit Runner & JSON Serializer
// ============================================================================

fn fmt_f64(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "0.0".to_string()
    } else {
        format!("{v:.6}")
    }
}

pub fn run_full_audit(cfg: &SeedConfig) -> String {
    let mut rng_p1_curves = SplitMix64::new(cfg.panel1_curves);
    let mut rng_p1_aux = SplitMix64::new(cfg.panel1_aux_search);
    let mut rng_p1_targets = SplitMix64::new(cfg.panel1_targets);
    let mut rng_p1_rho = SplitMix64::new(cfg.panel1_rho_walks);

    // ------------------------------------------------------------------------
    // Panel 1: Live Positive Control A — Exact Maurer-Wolf CDH => DLP (12..26b)
    // ------------------------------------------------------------------------
    let mut p1_curves_all: Vec<(u32, EcCurve, AuxCurve)> = Vec::new();
    let mut p1_rows_json = String::new();

    let mut p1_core_log_n = Vec::new();
    let mut p1_core_log_cdh = Vec::new();
    let mut p1_core_log_eaux = Vec::new();
    let mut p1_core_log_rho = Vec::new();

    let mut p1_ext_log_n = Vec::new();
    let mut p1_ext_log_cdh = Vec::new();
    let mut p1_ext_log_eaux = Vec::new();
    let mut p1_ext_log_rho = Vec::new();

    let mut p1_total_solves = 0usize;
    let mut p1_total_verified = 0usize;
    let mut p1_core_solves = 0usize;
    let mut p1_core_verified = 0usize;

    struct P1BitRow {
        bits: u32,
        mean_n: f64,
        mean_cdh: f64,
        mean_eaux: f64,
        mean_rho: f64,
        sp_cdh: f64,
        sp_eaux: f64,
        max_q: u64,
    }
    let mut p1_per_bit_summary: Vec<P1BitRow> = Vec::new();

    for (b_idx, &bits) in cfg.p1_extended_bits.iter().enumerate() {
        let b_target = cfg
            .p1_b_smooth_targets
            .get(b_idx)
            .copied()
            .unwrap_or(199);
        let is_core = cfg.p1_core_bits.contains(&bits);

        let mut bit_cdh_sum = 0.0;
        let mut bit_eaux_sum = 0.0;
        let mut bit_rho_sum = 0.0;
        let mut bit_shift_sum = 0.0;
        let mut bit_max_q_max = 0u64;
        let mut bit_n_sum = 0.0;
        let mut bit_count = 0usize;

        for c_idx in 0..cfg.p1_curves_per_bit {
            let curve = generate_cold_prime_curve(bits, &mut rng_p1_curves);
            let aux = find_smooth_cyclic_aux_curve(
                curve.n,
                b_target,
                cfg.p1_aux_search_budget,
                &mut rng_p1_aux,
            );
            bit_max_q_max = bit_max_q_max.max(aux.max_prime_factor);

            let mut c_cdh = 0.0;
            let mut c_eaux = 0.0;
            let mut c_rho = 0.0;
            let mut c_inv = 0.0;
            let mut c_shift = 0.0;
            let mut c_verified = 0usize;

            for _ in 0..cfg.p1_targets_per_curve {
                let k = rng_p1_targets.gen_range_inclusive(2, curve.n - 2);
                let q_pt = curve.smul(k, curve.g);
                let q_impl = ImplElem::from_target_harness(&curve, q_pt, k);
                let mw = solve_maurer_wolf(
                    &curve,
                    &aux,
                    q_impl,
                    CdhMode::IdealOracle,
                    &mut rng_p1_targets,
                );
                let rho = solve_rho_neg_w16(&curve, q_pt, cfg.p1_rho_walk_width, &mut rng_p1_rho);

                assert!(mw.verified && mw.k_rec == k, "Maurer-Wolf verification failed");
                assert!(rho.verified && rho.k_rec == k, "Rho verification failed");

                p1_total_solves += 1;
                p1_total_verified += usize::from(mw.verified && rho.verified);
                if is_core {
                    p1_core_solves += 1;
                    p1_core_verified += usize::from(mw.verified && rho.verified);
                }

                c_cdh += mw.stats.cdh_calls as f64;
                c_eaux += mw.stats.e_aux_ops as f64;
                c_rho += rho.ec_ops as f64;
                c_inv += mw.stats.impl_inversions as f64;
                c_shift += mw.shift_d as f64;
                c_verified += 1;
            }

            let t_f = cfg.p1_targets_per_curve as f64;
            let mean_cdh = c_cdh / t_f;
            let mean_eaux = c_eaux / t_f;
            let mean_rho = c_rho / t_f;
            let mean_inv = c_inv / t_f;
            let mean_shift = c_shift / t_f;
            let speedup_cdh = mean_rho / mean_cdh;
            let speedup_eaux = mean_rho / mean_eaux;

            let ln_n = (curve.n as f64).log2();
            p1_ext_log_n.push(ln_n);
            p1_ext_log_cdh.push(mean_cdh.log2());
            p1_ext_log_eaux.push(mean_eaux.log2());
            p1_ext_log_rho.push(mean_rho.log2());
            if is_core {
                p1_core_log_n.push(ln_n);
                p1_core_log_cdh.push(mean_cdh.log2());
                p1_core_log_eaux.push(mean_eaux.log2());
                p1_core_log_rho.push(mean_rho.log2());
            }

            bit_cdh_sum += mean_cdh;
            bit_eaux_sum += mean_eaux;
            bit_rho_sum += mean_rho;
            bit_shift_sum += mean_shift;
            bit_n_sum += curve.n as f64;
            bit_count += 1;

            if !p1_rows_json.is_empty() {
                p1_rows_json.push_str(",\n");
            }
            let _ = write!(
                p1_rows_json,
                "      {{\"bits\": {}, \"curve_idx\": {}, \"p\": {}, \"n\": {}, \"k_emb\": {}, \"aux_order_m\": {}, \"aux_max_q\": {}, \"aux_num_primes\": {}, \"targets\": {}, \"verified\": {}, \"mean_cdh_calls\": {}, \"mean_e_aux_ops\": {}, \"mean_impl_invs\": {}, \"mean_shift_d\": {}, \"mean_rho_ops\": {}, \"speedup_rho_over_cdh\": {}, \"speedup_rho_over_eaux\": {}}}",
                bits,
                c_idx,
                curve.p,
                curve.n,
                curve.embedding_degree,
                aux.order_m,
                aux.max_prime_factor,
                aux.factors.len(),
                cfg.p1_targets_per_curve,
                c_verified,
                fmt_f64(mean_cdh),
                fmt_f64(mean_eaux),
                fmt_f64(mean_inv),
                fmt_f64(mean_shift),
                fmt_f64(mean_rho),
                fmt_f64(speedup_cdh),
                fmt_f64(speedup_eaux),
            );

            p1_curves_all.push((bits, curve, aux));
        }

        let bc = bit_count as f64;
        let m_cdh = bit_cdh_sum / bc;
        let m_eaux = bit_eaux_sum / bc;
        let m_rho = bit_rho_sum / bc;
        p1_per_bit_summary.push(P1BitRow {
            bits,
            mean_n: bit_n_sum / bc,
            mean_cdh: m_cdh,
            mean_eaux: m_eaux,
            mean_rho: m_rho,
            sp_cdh: m_rho / m_cdh,
            sp_eaux: m_rho / m_eaux,
            max_q: bit_max_q_max,
        });
        let _ = bit_shift_sum;
    }

    let p1_core_ols_cdh = ols_log2_fit(&p1_core_log_n, &p1_core_log_cdh);
    let p1_core_ols_eaux = ols_log2_fit(&p1_core_log_n, &p1_core_log_eaux);
    let p1_core_ols_rho = ols_log2_fit(&p1_core_log_n, &p1_core_log_rho);

    let p1_ext_ols_cdh = ols_log2_fit(&p1_ext_log_n, &p1_ext_log_cdh);
    let p1_ext_ols_eaux = ols_log2_fit(&p1_ext_log_n, &p1_ext_log_eaux);
    let p1_ext_ols_rho = ols_log2_fit(&p1_ext_log_n, &p1_ext_log_rho);

    // ------------------------------------------------------------------------
    // Panel 2A: k = 2 Supersingular Bilinear DDH Oracle (12..18b, 2,400 tuples)
    // ------------------------------------------------------------------------
    let mut rng_p2_ss_c = SplitMix64::new(cfg.panel2_ss_curves);
    let mut rng_p2_ss_t = SplitMix64::new(cfg.panel2_ss_tuples);

    let mut ss_total_tuples = 0usize;
    let mut ss_correct = 0usize;
    let mut ss_fp = 0usize;
    let mut ss_fn = 0usize;
    let mut ss_ops_total = 0u64;
    let mut ss_rows_json = String::new();
    let mut ss_pos_scores = Vec::new();
    let mut ss_neg_scores = Vec::new();

    for &bits in &cfg.p2_ss_bits {
        let mut bit_correct = 0usize;
        let mut bit_total = 0usize;
        let mut bit_ops = 0u64;
        for _ in 0..cfg.p2_ss_curves_per_bit {
            let ssc = generate_supersingular_k2_curve(bits, &mut rng_p2_ss_c);
            // Sanity check non-degeneracy
            let (egg, _) = tate_pairing_k2(&ssc, ssc.g, ssc.g);
            assert_ne!(egg, Fp2::one(), "pairing must be non-degenerate");
            let half = cfg.p2_ss_tuples_per_curve / 2;
            for i in 0..cfg.p2_ss_tuples_per_curve {
                let is_ddh = i < half;
                let a = rng_p2_ss_t.gen_range_inclusive(1, ssc.n - 1);
                let b = rng_p2_ss_t.gen_range_inclusive(1, ssc.n - 1);
                let ab = mod_mul(a, b, ssc.n);
                let c = if is_ddh {
                    ab
                } else {
                    loop {
                        let r = rng_p2_ss_t.gen_range_inclusive(1, ssc.n - 1);
                        if r != ab {
                            break r;
                        }
                    }
                };
                let pt_a = EcCurve::smul_params(ssc.p, 1, a, ssc.g);
                let pt_b = EcCurve::smul_params(ssc.p, 1, b, ssc.g);
                let pt_c = EcCurve::smul_params(ssc.p, 1, c, ssc.g);
                let (e_ab, ops1) = tate_pairing_k2(&ssc, pt_a, pt_b);
                let (e_cg, ops2) = tate_pairing_k2(&ssc, pt_c, ssc.g);
                let pred = e_ab == e_cg;
                let score = if pred { 1.0 } else { 0.0 };
                if is_ddh {
                    ss_pos_scores.push(score);
                    if pred {
                        ss_correct += 1;
                        bit_correct += 1;
                    } else {
                        ss_fn += 1;
                    }
                } else {
                    ss_neg_scores.push(score);
                    if !pred {
                        ss_correct += 1;
                        bit_correct += 1;
                    } else {
                        ss_fp += 1;
                    }
                }
                ss_total_tuples += 1;
                bit_total += 1;
                ss_ops_total += ops1 + ops2;
                bit_ops += ops1 + ops2;
            }
        }
        if !ss_rows_json.is_empty() {
            ss_rows_json.push_str(",\n");
        }
        let _ = write!(
            ss_rows_json,
            "      {{\"bits\": {}, \"curves\": {}, \"tuples\": {}, \"correct\": {}, \"accuracy\": {}, \"mean_fp2_ops\": {}}}",
            bits,
            cfg.p2_ss_curves_per_bit,
            bit_total,
            bit_correct,
            fmt_f64((bit_correct as f64) / (bit_total as f64)),
            fmt_f64((bit_ops as f64) / (bit_total as f64)),
        );
    }
    let (ss_auc, ss_z, ss_mi) = auc_z_mi(&ss_pos_scores, &ss_neg_scores, 2);

    // ------------------------------------------------------------------------
    // Panel 2B: Cold Prime-Order E(F_p) DDH Indistinguishability (24 curves, 19,200 tuples)
    // ------------------------------------------------------------------------
    let mut rng_p2_cold_c = SplitMix64::new(cfg.panel2_cold_curves);
    let mut rng_p2_cold_t = SplitMix64::new(cfg.panel2_cold_tuples);

    let mut cold_24_curves: Vec<(u32, EcCurve)> = Vec::new();
    for &bits in &cfg.p2_cold_bits {
        for _ in 0..cfg.p2_cold_curves_per_bit {
            cold_24_curves.push((bits, generate_cold_prime_curve(bits, &mut rng_p2_cold_c)));
        }
    }

    let mut disc_pos: [Vec<f64>; 6] = Default::default();
    let mut disc_neg: [Vec<f64>; 6] = Default::default();
    let mut cold_ddh_total_tuples = 0usize;
    let mut min_k_emb = u64::MAX;

    for (_, curve) in &cold_24_curves {
        min_k_emb = min_k_emb.min(curve.embedding_degree);
        let half = cfg.p2_cold_tuples_per_curve / 2;
        for i in 0..cfg.p2_cold_tuples_per_curve {
            let is_ddh = i < half;
            let a = rng_p2_cold_t.gen_range_inclusive(1, curve.n - 1);
            let b = rng_p2_cold_t.gen_range_inclusive(1, curve.n - 1);
            let ab = mod_mul(a, b, curve.n);
            let c = if is_ddh {
                ab
            } else {
                loop {
                    let r = rng_p2_cold_t.gen_range_inclusive(1, curve.n - 1);
                    if r != ab {
                        break r;
                    }
                }
            };
            let pt_a = curve.smul(a, curve.g);
            let pt_b = curve.smul(b, curve.g);
            let pt_c = curve.smul(c, curve.g);
            let vals = eval_ddh_discriminators(curve, pt_a, pt_b, pt_c);
            for d_idx in 0..6 {
                if is_ddh {
                    disc_pos[d_idx].push(vals[d_idx]);
                } else {
                    disc_neg[d_idx].push(vals[d_idx]);
                }
            }
            cold_ddh_total_tuples += 1;
        }
    }

    let mut cold_ddh_rows_json = String::new();
    let mut cold_ddh_max_abs_z = 0.0f64;
    let mut cold_ddh_max_mi_bc = 0.0f64;
    let mut cold_ddh_min_auc = 1.0f64;
    let mut cold_ddh_max_auc = 0.0f64;

    for d_idx in 0..6 {
        let (auc, z, mi_bc) = auc_z_mi(&disc_pos[d_idx], &disc_neg[d_idx], cfg.p2_mi_bins);
        cold_ddh_max_abs_z = cold_ddh_max_abs_z.max(z.abs());
        cold_ddh_max_mi_bc = cold_ddh_max_mi_bc.max(mi_bc);
        cold_ddh_min_auc = cold_ddh_min_auc.min(auc);
        cold_ddh_max_auc = cold_ddh_max_auc.max(auc);
        if !cold_ddh_rows_json.is_empty() {
            cold_ddh_rows_json.push_str(",\n");
        }
        let _ = write!(
            cold_ddh_rows_json,
            "      {{\"discriminator\": \"{}\", \"tuples\": {}, \"auc\": {}, \"z_score\": {}, \"abs_z\": {}, \"mi_bc_bits\": {}}}",
            DDH_DISCRIMINATOR_NAMES[d_idx],
            cold_ddh_total_tuples,
            fmt_f64(auc),
            fmt_f64(z),
            fmt_f64(z.abs()),
            fmt_f64(mi_bc),
        );
    }

    // ------------------------------------------------------------------------
    // Panel 3A: Coordinate-Only CDH Degree-<=3 Polynomial Non-Approximability
    // ------------------------------------------------------------------------
    let mut rng_p3_tr = SplitMix64::new(cfg.panel3a_poly_train);
    let mut rng_p3_ho = SplitMix64::new(cfg.panel3a_poly_holdout);

    let mut poly_cold_exact_hits = 0usize;
    let mut poly_cold_interp_lsb_hits = 0usize;
    let mut poly_cold_ols_lsb_hits = 0usize;
    let mut poly_cold_total_holdout = 0usize;
    let mut poly_cold_r2_sum = 0.0f64;
    let mut poly_cold_ols_pos_scores = Vec::new();
    let mut poly_cold_ols_neg_scores = Vec::new();

    let mut poly_add_exact_hits = 0usize;
    let mut poly_add_lsb_hits = 0usize;
    let mut poly_add_total_holdout = 0usize;

    let mut poly_rows_json = String::new();

    for (c_idx, &(bits, ref curve)) in cold_24_curves.iter().enumerate() {
        let p = curve.p;
        let pf = p as f64;

        // 1. Exact 10x10 F_p interpolation on cold E(F_p)
        let coeffs_fp = loop {
            let mut mat = [[0u64; 10]; 10];
            let mut rhs = [0u64; 10];
            for row in 0..cfg.p3_interp_train_pairs {
                let a = rng_p3_tr.gen_range_inclusive(1, curve.n - 1);
                let b = rng_p3_tr.gen_range_inclusive(1, curve.n - 1);
                let ab = mod_mul(a, b, curve.n);
                let pa = curve.smul(a, curve.g);
                let pb = curve.smul(b, curve.g);
                let pab = curve.smul(ab, curve.g);
                mat[row] = deg3_monomials_fp(pa.x, pb.x, p);
                rhs[row] = pab.x;
            }
            if let Some(sol) = solve_linear_fp(mat, rhs, p) {
                break sol;
            }
        };

        // 2. Real OLS degree-<=3 fit on cold E(F_p) (500 train pairs)
        let mut xtx = [[0.0f64; 10]; 10];
        let mut xty_val = [0.0f64; 10];
        let mut xty_lsb = [0.0f64; 10];
        for _ in 0..cfg.p3_ols_train_pairs {
            let a = rng_p3_tr.gen_range_inclusive(1, curve.n - 1);
            let b = rng_p3_tr.gen_range_inclusive(1, curve.n - 1);
            let ab = mod_mul(a, b, curve.n);
            let pa = curve.smul(a, curve.g);
            let pb = curve.smul(b, curve.g);
            let pab = curve.smul(ab, curve.g);
            let phi = deg3_monomials_f64((pa.x as f64) / pf, (pb.x as f64) / pf);
            let yv = (pab.x as f64) / pf;
            let yl = (pab.x & 1) as f64;
            for r in 0..10 {
                xty_val[r] += phi[r] * yv;
                xty_lsb[r] += phi[r] * yl;
                for c in 0..10 {
                    xtx[r][c] += phi[r] * phi[c];
                }
            }
        }
        for (d, row) in xtx.iter_mut().enumerate() {
            row[d] += 1e-10;
        }
        let w_val = solve_linear_f64(xtx, xty_val);
        let w_lsb = solve_linear_f64(xtx, xty_lsb);

        // 3. Exact 10x10 F_p interpolation on additive (F_p, +) positive control (g_add = 3)
        let g_add = 3u64;
        let coeffs_add = loop {
            let mut mat = [[0u64; 10]; 10];
            let mut rhs = [0u64; 10];
            for row in 0..cfg.p3_interp_train_pairs {
                let a = rng_p3_tr.gen_range_inclusive(1, p - 1);
                let b = rng_p3_tr.gen_range_inclusive(1, p - 1);
                let xa = mod_mul(a, g_add, p);
                let xb = mod_mul(b, g_add, p);
                let xab = mod_mul(mod_mul(a, b, p), g_add, p);
                mat[row] = deg3_monomials_fp(xa, xb, p);
                rhs[row] = xab;
            }
            if let Some(sol) = solve_linear_fp(mat, rhs, p) {
                break sol;
            }
        };

        // Evaluate holdout pairs
        let mut c_exact = 0usize;
        let mut c_interp_lsb = 0usize;
        let mut c_ols_lsb = 0usize;
        let mut y_true_v = Vec::with_capacity(cfg.p3_holdout_pairs_per_curve);
        let mut y_pred_v = Vec::with_capacity(cfg.p3_holdout_pairs_per_curve);

        for _ in 0..cfg.p3_holdout_pairs_per_curve {
            let a = rng_p3_ho.gen_range_inclusive(1, curve.n - 1);
            let b = rng_p3_ho.gen_range_inclusive(1, curve.n - 1);
            let ab = mod_mul(a, b, curve.n);
            let pa = curve.smul(a, curve.g);
            let pb = curve.smul(b, curve.g);
            let pab = curve.smul(ab, curve.g);

            let m_fp = deg3_monomials_fp(pa.x, pb.x, p);
            let mut pred_fp = 0u64;
            for j in 0..10 {
                pred_fp = mod_add(pred_fp, mod_mul(coeffs_fp[j], m_fp[j], p), p);
            }
            if pred_fp == pab.x {
                c_exact += 1;
            }
            if (pred_fp & 1) == (pab.x & 1) {
                c_interp_lsb += 1;
            }

            let phi = deg3_monomials_f64((pa.x as f64) / pf, (pb.x as f64) / pf);
            let mut pv = 0.0;
            let mut pl = 0.0;
            for j in 0..10 {
                pv += w_val[j] * phi[j];
                pl += w_lsb[j] * phi[j];
            }
            y_true_v.push((pab.x as f64) / pf);
            y_pred_v.push(pv);
            let pred_bit = u64::from(pl >= 0.5);
            if pred_bit == (pab.x & 1) {
                c_ols_lsb += 1;
            }
            if (pab.x & 1) == 1 {
                poly_cold_ols_pos_scores.push(pl);
            } else {
                poly_cold_ols_neg_scores.push(pl);
            }

            // Additive control holdout
            let a_add = rng_p3_ho.gen_range_inclusive(1, p - 1);
            let b_add = rng_p3_ho.gen_range_inclusive(1, p - 1);
            let xa = mod_mul(a_add, g_add, p);
            let xb = mod_mul(b_add, g_add, p);
            let xab = mod_mul(mod_mul(a_add, b_add, p), g_add, p);
            let ma = deg3_monomials_fp(xa, xb, p);
            let mut pa_pred = 0u64;
            for j in 0..10 {
                pa_pred = mod_add(pa_pred, mod_mul(coeffs_add[j], ma[j], p), p);
            }
            if pa_pred == xab {
                poly_add_exact_hits += 1;
            }
            if (pa_pred & 1) == (xab & 1) {
                poly_add_lsb_hits += 1;
            }
            poly_add_total_holdout += 1;
        }

        let mean_y = y_true_v.iter().sum::<f64>() / (y_true_v.len() as f64);
        let sst: f64 = y_true_v.iter().map(|&y| (y - mean_y).powi(2)).sum();
        let sse: f64 = y_true_v
            .iter()
            .zip(y_pred_v.iter())
            .map(|(&y, &yh)| (y - yh).powi(2))
            .sum();
        let r2_ho = if sst > 0.0 { 1.0 - sse / sst } else { 0.0 };

        poly_cold_exact_hits += c_exact;
        poly_cold_interp_lsb_hits += c_interp_lsb;
        poly_cold_ols_lsb_hits += c_ols_lsb;
        poly_cold_total_holdout += cfg.p3_holdout_pairs_per_curve;
        poly_cold_r2_sum += r2_ho;

        if !poly_rows_json.is_empty() {
            poly_rows_json.push_str(",\n");
        }
        let _ = write!(
            poly_rows_json,
            "      {{\"bits\": {}, \"curve_idx\": {}, \"p\": {}, \"n\": {}, \"exact_fp_hits\": {}, \"interp_lsb_acc\": {}, \"ols_lsb_acc\": {}, \"ols_holdout_r2\": {}}}",
            bits,
            c_idx,
            p,
            curve.n,
            c_exact,
            fmt_f64((c_interp_lsb as f64) / (cfg.p3_holdout_pairs_per_curve as f64)),
            fmt_f64((c_ols_lsb as f64) / (cfg.p3_holdout_pairs_per_curve as f64)),
            fmt_f64(r2_ho),
        );
    }

    let poly_cold_interp_lsb_acc =
        (poly_cold_interp_lsb_hits as f64) / (poly_cold_total_holdout as f64);
    let poly_cold_interp_lsb_z = (poly_cold_interp_lsb_acc - 0.5)
        / (0.25 / (poly_cold_total_holdout as f64)).sqrt();
    let poly_cold_ols_lsb_acc =
        (poly_cold_ols_lsb_hits as f64) / (poly_cold_total_holdout as f64);
    let poly_cold_ols_lsb_z =
        (poly_cold_ols_lsb_acc - 0.5) / (0.25 / (poly_cold_total_holdout as f64)).sqrt();
    let (poly_cold_ols_auc, poly_cold_ols_auc_z, _) =
        auc_z_mi(&poly_cold_ols_pos_scores, &poly_cold_ols_neg_scores, 8);
    let poly_cold_mean_r2 = poly_cold_r2_sum / (cold_24_curves.len() as f64);

    // ------------------------------------------------------------------------
    // Panel 3B: End-to-End Live Solver Comparison (12..20b, 20 curves, 100 targets)
    // ------------------------------------------------------------------------
    let mut rng_p3b_t = SplitMix64::new(cfg.panel3b_e2e_targets);
    let mut rng_p3b_w = SplitMix64::new(cfg.panel3b_e2e_walks);

    let mut e2e_log_n = Vec::new();
    let mut e2e_log_mw = Vec::new();
    let mut e2e_log_rho = Vec::new();
    let mut e2e_log_emul = Vec::new();

    let mut e2e_total_targets = 0usize;
    let mut e2e_total_solves = 0usize;
    let mut e2e_total_verified = 0usize;
    let mut e2e_emul_worse_count = 0usize;
    let mut e2e_per_bit_json = String::new();

    for &bits in &cfg.p3_e2e_bits {
        let mut bit_mw_sum = 0.0;
        let mut bit_rho_sum = 0.0;
        let mut bit_emul_sum = 0.0;
        let mut bit_targets = 0usize;
        let mut bit_curves = 0usize;

        for &(cbits, ref curve, ref aux) in &p1_curves_all {
            if cbits != bits {
                continue;
            }
            if bit_curves >= cfg.p3_e2e_curves_per_bit {
                break;
            }
            bit_curves += 1;

            let mut c_mw = 0.0;
            let mut c_rho = 0.0;
            let mut c_emul = 0.0;

            for _ in 0..cfg.p3_e2e_targets_per_curve {
                let k = rng_p3b_t.gen_range_inclusive(2, curve.n - 2);
                let q_pt = curve.smul(k, curve.g);
                let q_impl = ImplElem::from_target_harness(curve, q_pt, k);

                let mw_ideal = solve_maurer_wolf(
                    curve,
                    aux,
                    q_impl,
                    CdhMode::IdealOracle,
                    &mut rng_p3b_t,
                );
                let rho_direct =
                    solve_rho_neg_w16(curve, q_pt, cfg.p1_rho_walk_width, &mut rng_p3b_w);
                let mw_emul = solve_maurer_wolf(
                    curve,
                    aux,
                    q_impl,
                    CdhMode::RhoEmulated,
                    &mut rng_p3b_w,
                );

                assert!(mw_ideal.verified && mw_ideal.k_rec == k);
                assert!(rho_direct.verified && rho_direct.k_rec == k);
                assert!(mw_emul.verified && mw_emul.k_rec == k);
                assert_eq!(mw_ideal.stats.cdh_calls, mw_emul.stats.cdh_calls);

                e2e_total_targets += 1;
                e2e_total_solves += 3;
                e2e_total_verified += 3;
                if mw_emul.stats.emulated_rho_ops > rho_direct.ec_ops {
                    e2e_emul_worse_count += 1;
                }

                c_mw += mw_ideal.stats.cdh_calls as f64;
                c_rho += rho_direct.ec_ops as f64;
                c_emul += mw_emul.stats.emulated_rho_ops as f64;
                bit_targets += 1;
            }

            let t_f = cfg.p3_e2e_targets_per_curve as f64;
            let m_mw = c_mw / t_f;
            let m_rho = c_rho / t_f;
            let m_emul = c_emul / t_f;

            e2e_log_n.push((curve.n as f64).log2());
            e2e_log_mw.push(m_mw.log2());
            e2e_log_rho.push(m_rho.log2());
            e2e_log_emul.push(m_emul.log2());

            bit_mw_sum += c_mw;
            bit_rho_sum += c_rho;
            bit_emul_sum += c_emul;
        }

        let bt = bit_targets as f64;
        let mean_mw = bit_mw_sum / bt;
        let mean_rho = bit_rho_sum / bt;
        let mean_emul = bit_emul_sum / bt;
        if !e2e_per_bit_json.is_empty() {
            e2e_per_bit_json.push_str(",\n");
        }
        let _ = write!(
            e2e_per_bit_json,
            "      {{\"bits\": {}, \"targets\": {}, \"mean_mw_cdh_calls\": {}, \"mean_rho_neg_ops\": {}, \"mean_emul_ec_ops\": {}, \"emul_over_rho_ratio\": {}}}",
            bits,
            bit_targets,
            fmt_f64(mean_mw),
            fmt_f64(mean_rho),
            fmt_f64(mean_emul),
            fmt_f64(mean_emul / mean_rho),
        );
    }

    let e2e_ols_mw = ols_log2_fit(&e2e_log_n, &e2e_log_mw);
    let e2e_ols_rho = ols_log2_fit(&e2e_log_n, &e2e_log_rho);
    let e2e_ols_emul = ols_log2_fit(&e2e_log_n, &e2e_log_emul);

    let mut p1_bit_json = String::new();
    for row in &p1_per_bit_summary {
        if !p1_bit_json.is_empty() {
            p1_bit_json.push_str(",\n");
        }
        let _ = write!(
            p1_bit_json,
            "      {{\"bits\": {}, \"mean_n\": {}, \"max_aux_q\": {}, \"mean_cdh_calls\": {}, \"mean_e_aux_ops\": {}, \"mean_rho_ops\": {}, \"speedup_rho_over_cdh\": {}, \"speedup_rho_over_eaux\": {}}}",
            row.bits,
            fmt_f64(row.mean_n),
            row.max_q,
            fmt_f64(row.mean_cdh),
            fmt_f64(row.mean_eaux),
            fmt_f64(row.mean_rho),
            fmt_f64(row.sp_cdh),
            fmt_f64(row.sp_eaux),
        );
    }

    let p1_20b = p1_per_bit_summary.iter().find(|r| r.bits == 20).unwrap();
    let p1_22b = p1_per_bit_summary.iter().find(|r| r.bits == 22).unwrap();
    let p1_26b = p1_per_bit_summary.iter().find(|r| r.bits == 26).unwrap();

    // Serialize exact JSON output
    let mut out = String::new();
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"study_id\": \"{}\",", cfg.study_id);
    let _ = writeln!(out, "  \"master_seed\": {},", cfg.master_seed);

    let _ = writeln!(out, "  \"panel1_summary\": {{");
    let _ = writeln!(out, "    \"core_curves\": {},", cfg.p1_core_bits.len() * cfg.p1_curves_per_bit);
    let _ = writeln!(out, "    \"extended_curves\": {},", cfg.p1_extended_bits.len() * cfg.p1_curves_per_bit);
    let _ = writeln!(out, "    \"core_solves\": {},", p1_core_solves);
    let _ = writeln!(out, "    \"core_verified\": {},", p1_core_verified);
    let _ = writeln!(out, "    \"total_solves\": {},", p1_total_solves);
    let _ = writeln!(out, "    \"total_verified\": {},", p1_total_verified);
    let _ = writeln!(
        out,
        "    \"core_ols_cdh\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(p1_core_ols_cdh.slope),
        fmt_f64(p1_core_ols_cdh.ci95_lo),
        fmt_f64(p1_core_ols_cdh.ci95_hi),
        fmt_f64(p1_core_ols_cdh.r2)
    );
    let _ = writeln!(
        out,
        "    \"core_ols_eaux\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(p1_core_ols_eaux.slope),
        fmt_f64(p1_core_ols_eaux.ci95_lo),
        fmt_f64(p1_core_ols_eaux.ci95_hi),
        fmt_f64(p1_core_ols_eaux.r2)
    );
    let _ = writeln!(
        out,
        "    \"core_ols_rho\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(p1_core_ols_rho.slope),
        fmt_f64(p1_core_ols_rho.ci95_lo),
        fmt_f64(p1_core_ols_rho.ci95_hi),
        fmt_f64(p1_core_ols_rho.r2)
    );
    let _ = writeln!(
        out,
        "    \"ext_ols_cdh\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(p1_ext_ols_cdh.slope),
        fmt_f64(p1_ext_ols_cdh.ci95_lo),
        fmt_f64(p1_ext_ols_cdh.ci95_hi),
        fmt_f64(p1_ext_ols_cdh.r2)
    );
    let _ = writeln!(
        out,
        "    \"ext_ols_eaux\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(p1_ext_ols_eaux.slope),
        fmt_f64(p1_ext_ols_eaux.ci95_lo),
        fmt_f64(p1_ext_ols_eaux.ci95_hi),
        fmt_f64(p1_ext_ols_eaux.r2)
    );
    let _ = writeln!(
        out,
        "    \"ext_ols_rho\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(p1_ext_ols_rho.slope),
        fmt_f64(p1_ext_ols_rho.ci95_lo),
        fmt_f64(p1_ext_ols_rho.ci95_hi),
        fmt_f64(p1_ext_ols_rho.r2)
    );
    let _ = writeln!(out, "    \"speedup_20b_rho_over_cdh\": {},", fmt_f64(p1_20b.sp_cdh));
    let _ = writeln!(out, "    \"speedup_20b_rho_over_eaux\": {},", fmt_f64(p1_20b.sp_eaux));
    let _ = writeln!(out, "    \"speedup_22b_rho_over_cdh\": {},", fmt_f64(p1_22b.sp_cdh));
    let _ = writeln!(out, "    \"speedup_22b_rho_over_eaux\": {},", fmt_f64(p1_22b.sp_eaux));
    let _ = writeln!(out, "    \"speedup_26b_rho_over_cdh\": {},", fmt_f64(p1_26b.sp_cdh));
    let _ = writeln!(out, "    \"speedup_26b_rho_over_eaux\": {}", fmt_f64(p1_26b.sp_eaux));
    let _ = writeln!(out, "  }},");
    let _ = writeln!(out, "  \"panel1_per_bit\": [\n{}\n  ],", p1_bit_json);
    let _ = writeln!(out, "  \"panel1_curves\": [\n{}\n  ],", p1_rows_json);

    let _ = writeln!(out, "  \"panel2_summary\": {{");
    let _ = writeln!(out, "    \"ss_curves\": {},", cfg.p2_ss_bits.len() * cfg.p2_ss_curves_per_bit);
    let _ = writeln!(out, "    \"ss_tuples\": {},", ss_total_tuples);
    let _ = writeln!(out, "    \"ss_correct\": {},", ss_correct);
    let _ = writeln!(out, "    \"ss_fp\": {},", ss_fp);
    let _ = writeln!(out, "    \"ss_fn\": {},", ss_fn);
    let _ = writeln!(out, "    \"ss_accuracy\": {},", fmt_f64((ss_correct as f64) / (ss_total_tuples as f64)));
    let _ = writeln!(out, "    \"ss_auc\": {},", fmt_f64(ss_auc));
    let _ = writeln!(out, "    \"ss_z\": {},", fmt_f64(ss_z));
    let _ = writeln!(out, "    \"ss_mi_bits\": {},", fmt_f64(ss_mi));
    let _ = writeln!(out, "    \"ss_mean_fp2_ops\": {},", fmt_f64((ss_ops_total as f64) / (ss_total_tuples as f64)));
    let _ = writeln!(out, "    \"cold_curves\": {},", cold_24_curves.len());
    let _ = writeln!(out, "    \"cold_min_embedding_degree\": {},", min_k_emb);
    let _ = writeln!(out, "    \"cold_tuples\": {},", cold_ddh_total_tuples);
    let _ = writeln!(out, "    \"cold_min_auc\": {},", fmt_f64(cold_ddh_min_auc));
    let _ = writeln!(out, "    \"cold_max_auc\": {},", fmt_f64(cold_ddh_max_auc));
    let _ = writeln!(out, "    \"cold_max_abs_z\": {},", fmt_f64(cold_ddh_max_abs_z));
    let _ = writeln!(out, "    \"cold_max_mi_bc_bits\": {}", fmt_f64(cold_ddh_max_mi_bc));
    let _ = writeln!(out, "  }},");
    let _ = writeln!(out, "  \"panel2_ss_per_bit\": [\n{}\n  ],", ss_rows_json);
    let _ = writeln!(out, "  \"panel2_cold_discriminators\": [\n{}\n  ],", cold_ddh_rows_json);

    let _ = writeln!(out, "  \"panel3a_summary\": {{");
    let _ = writeln!(out, "    \"cold_curves\": {},", cold_24_curves.len());
    let _ = writeln!(out, "    \"holdout_pairs\": {},", poly_cold_total_holdout);
    let _ = writeln!(out, "    \"cold_exact_fp_hits\": {},", poly_cold_exact_hits);
    let _ = writeln!(out, "    \"cold_exact_fp_rate\": {},", fmt_f64((poly_cold_exact_hits as f64) / (poly_cold_total_holdout as f64)));
    let _ = writeln!(out, "    \"cold_interp_lsb_acc\": {},", fmt_f64(poly_cold_interp_lsb_acc));
    let _ = writeln!(out, "    \"cold_interp_lsb_z\": {},", fmt_f64(poly_cold_interp_lsb_z));
    let _ = writeln!(out, "    \"cold_ols_mean_r2\": {},", fmt_f64(poly_cold_mean_r2));
    let _ = writeln!(out, "    \"cold_ols_lsb_acc\": {},", fmt_f64(poly_cold_ols_lsb_acc));
    let _ = writeln!(out, "    \"cold_ols_lsb_z\": {},", fmt_f64(poly_cold_ols_lsb_z));
    let _ = writeln!(out, "    \"cold_ols_lsb_auc\": {},", fmt_f64(poly_cold_ols_auc));
    let _ = writeln!(out, "    \"cold_ols_lsb_auc_z\": {},", fmt_f64(poly_cold_ols_auc_z));
    let _ = writeln!(out, "    \"additive_control_holdout\": {},", poly_add_total_holdout);
    let _ = writeln!(out, "    \"additive_control_exact_hits\": {},", poly_add_exact_hits);
    let _ = writeln!(out, "    \"additive_control_lsb_hits\": {}", poly_add_lsb_hits);
    let _ = writeln!(out, "  }},");
    let _ = writeln!(out, "  \"panel3a_curves\": [\n{}\n  ],", poly_rows_json);

    let _ = writeln!(out, "  \"panel3b_summary\": {{");
    let _ = writeln!(out, "    \"curves\": {},", cfg.p3_e2e_bits.len() * cfg.p3_e2e_curves_per_bit);
    let _ = writeln!(out, "    \"shared_targets\": {},", e2e_total_targets);
    let _ = writeln!(out, "    \"total_solves\": {},", e2e_total_solves);
    let _ = writeln!(out, "    \"total_verified\": {},", e2e_total_verified);
    let _ = writeln!(out, "    \"emulated_worse_than_rho_count\": {},", e2e_emul_worse_count);
    let _ = writeln!(
        out,
        "    \"ols_maurer_cdh\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(e2e_ols_mw.slope),
        fmt_f64(e2e_ols_mw.ci95_lo),
        fmt_f64(e2e_ols_mw.ci95_hi),
        fmt_f64(e2e_ols_mw.r2)
    );
    let _ = writeln!(
        out,
        "    \"ols_rho_neg_w16\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}},",
        fmt_f64(e2e_ols_rho.slope),
        fmt_f64(e2e_ols_rho.ci95_lo),
        fmt_f64(e2e_ols_rho.ci95_hi),
        fmt_f64(e2e_ols_rho.r2)
    );
    let _ = writeln!(
        out,
        "    \"ols_emulated_cdh\": {{\"slope\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}}}",
        fmt_f64(e2e_ols_emul.slope),
        fmt_f64(e2e_ols_emul.ci95_lo),
        fmt_f64(e2e_ols_emul.ci95_hi),
        fmt_f64(e2e_ols_emul.r2)
    );
    let _ = writeln!(out, "  }},");
    let _ = writeln!(out, "  \"panel3b_per_bit\": [\n{}\n  ]", e2e_per_bit_json);
    let _ = writeln!(out, "}}");

    out
}

// ============================================================================
// 12. Comprehensive Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_implicit_field_and_affine_weierstrass_homomorphism() {
        let mut rng = SplitMix64::new(42);
        let curve = generate_cold_prime_curve(12, &mut rng);
        let aux = find_smooth_cyclic_aux_curve(curve.n, 23, 500, &mut rng);
        let mut stats = ImplicitStats::default();

        // Test implicit Fermat inversion against explicit mod_inv
        for x in [1u64, 2, 7, 123, curve.n - 1] {
            let ix = ImplElem::from_public_scalar(&curve, x, &mut stats);
            let inv_ix = impl_inv(&curve, ix, CdhMode::IdealOracle, &mut rng, &mut stats);
            let expected = mod_inv(x, curve.n).unwrap();
            assert_eq!(inv_ix.point(), curve.smul(expected, curve.g));
        }

        // Test implicit Euler criterion & Tonelli-Shanks on both QRs and QNRs
        let qnr = find_qnr(curve.n);
        for x in 1..25u64 {
            let z = mod_mul(x, x, curve.n);
            let iz = ImplElem::from_public_scalar(&curve, z, &mut stats);
            let root = impl_euler_and_sqrt(&curve, iz, qnr, CdhMode::IdealOracle, &mut rng, &mut stats)
                .expect("square must have implicit sqrt");
            let sq = ImplElem::cdh(&curve, root, root, CdhMode::IdealOracle, &mut rng, &mut stats);
            assert_eq!(sq.point(), iz.point());

            let non_sq = mod_mul(z, qnr, curve.n);
            let ins = ImplElem::from_public_scalar(&curve, non_sq, &mut stats);
            assert!(
                impl_euler_and_sqrt(&curve, ins, qnr, CdhMode::IdealOracle, &mut rng, &mut stats)
                    .is_none()
            );
        }

        // Test exact implicit affine chord & tangent addition vs explicit E_aux(F_N)
        let p1 = aux.p_gen;
        let p2 = EcCurve::smul_params(aux.n_field, aux.a_aux, 5, p1);
        let ip1 = ImplAuxAffine::Point {
            x: ImplElem::from_public_scalar(&curve, p1.x, &mut stats),
            y: ImplElem::from_public_scalar(&curve, p1.y, &mut stats),
        };
        let ip2 = ImplAuxAffine::Point {
            x: ImplElem::from_public_scalar(&curve, p2.x, &mut stats),
            y: ImplElem::from_public_scalar(&curve, p2.y, &mut stats),
        };

        // Chord P1 + P2
        let exp_sum = EcCurve::add_params(aux.n_field, aux.a_aux, p1, p2);
        let imp_sum = impl_aux_add_affine(&curve, &aux, ip1, ip2, CdhMode::IdealOracle, &mut rng, &mut stats);
        match imp_sum {
            ImplAuxAffine::Point { x, y } => {
                assert_eq!(x.point(), curve.smul(exp_sum.x, curve.g));
                assert_eq!(y.point(), curve.smul(exp_sum.y, curve.g));
            }
            ImplAuxAffine::Infinity => panic!("unexpected infinity"),
        }

        // Tangent 2 * P1
        let exp_dbl = EcCurve::add_params(aux.n_field, aux.a_aux, p1, p1);
        let imp_dbl = impl_aux_add_affine(&curve, &aux, ip1, ip1, CdhMode::IdealOracle, &mut rng, &mut stats);
        match imp_dbl {
            ImplAuxAffine::Point { x, y } => {
                assert_eq!(x.point(), curve.smul(exp_dbl.x, curve.g));
                assert_eq!(y.point(), curve.smul(exp_dbl.y, curve.g));
            }
            ImplAuxAffine::Infinity => panic!("unexpected infinity"),
        }

        // Cancellation P1 + (-P1) = Infinity
        let neg_p1 = EcCurve::neg_params(aux.n_field, p1);
        let ineg_p1 = ImplAuxAffine::Point {
            x: ImplElem::from_public_scalar(&curve, neg_p1.x, &mut stats),
            y: ImplElem::from_public_scalar(&curve, neg_p1.y, &mut stats),
        };
        assert!(matches!(
            impl_aux_add_affine(&curve, &aux, ip1, ineg_p1, CdhMode::IdealOracle, &mut rng, &mut stats),
            ImplAuxAffine::Infinity
        ));
    }

    #[test]
    fn test_maurer_wolf_ideal_and_rho_emulated_parity() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_cold_prime_curve(12, &mut rng);
        let aux = find_smooth_cyclic_aux_curve(curve.n, 23, 800, &mut rng);
        for _ in 0..3 {
            let k = rng.gen_range_inclusive(2, curve.n - 2);
            let q = curve.smul(k, curve.g);
            let q_impl = ImplElem::from_target_harness(&curve, q, k);
            let r_ideal = solve_maurer_wolf(&curve, &aux, q_impl, CdhMode::IdealOracle, &mut rng);
            let r_emul = solve_maurer_wolf(&curve, &aux, q_impl, CdhMode::RhoEmulated, &mut rng);
            assert!(r_ideal.verified && r_ideal.k_rec == k);
            assert!(r_emul.verified && r_emul.k_rec == k);
            assert_eq!(r_ideal.stats.cdh_calls, r_emul.stats.cdh_calls);
            assert!(r_emul.stats.emulated_rho_ops > r_emul.stats.cdh_calls);
        }
    }

    #[test]
    fn test_supersingular_k2_tate_pairing_bilinearity_and_ddh() {
        let mut rng = SplitMix64::new(9001);
        let ssc = generate_supersingular_k2_curve(14, &mut rng);
        let (egg, _) = tate_pairing_k2(&ssc, ssc.g, ssc.g);
        assert_ne!(egg, Fp2::one());
        let mut ops = 0u64;
        assert_eq!(egg.pow(ssc.n, ssc.p, &mut ops), Fp2::one());

        for _ in 0..10 {
            let a = rng.gen_range_inclusive(1, ssc.n - 1);
            let b = rng.gen_range_inclusive(1, ssc.n - 1);
            let ab = mod_mul(a, b, ssc.n);
            let pa = EcCurve::smul_params(ssc.p, 1, a, ssc.g);
            let pb = EcCurve::smul_params(ssc.p, 1, b, ssc.g);
            let pab = EcCurve::smul_params(ssc.p, 1, ab, ssc.g);
            let (e_ab, _) = tate_pairing_k2(&ssc, pa, pb);
            let (e_abg, _) = tate_pairing_k2(&ssc, pab, ssc.g);
            let mut pow_ops = 0u64;
            assert_eq!(e_ab, e_abg);
            assert_eq!(e_ab, egg.pow(ab, ssc.p, &mut pow_ops));

            let c_bad = mod_add(ab, 1, ssc.n);
            if c_bad != 0 {
                let pc = EcCurve::smul_params(ssc.p, 1, c_bad, ssc.g);
                let (e_cg, _) = tate_pairing_k2(&ssc, pc, ssc.g);
                assert_ne!(e_ab, e_cg);
            }
        }
    }

    #[test]
    fn test_additive_cdh_exact_deg2_polynomial_recovery() {
        let p = 65521u64;
        let g = 3u64;
        let mut rng = SplitMix64::new(777);
        let mut mat = [[0u64; 10]; 10];
        let mut rhs = [0u64; 10];
        for row in 0..10 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            let xa = mod_mul(a, g, p);
            let xb = mod_mul(b, g, p);
            let xab = mod_mul(mod_mul(a, b, p), g, p);
            mat[row] = deg3_monomials_fp(xa, xb, p);
            rhs[row] = xab;
        }
        let coeffs = solve_linear_fp(mat, rhs, p).expect("nonsingular");
        assert_eq!(coeffs[4], mod_inv(g, p).unwrap());
        for (j, &c) in coeffs.iter().enumerate() {
            if j != 4 {
                assert_eq!(c, 0);
            }
        }
    }

    #[test]
    fn test_auc_and_mi_sanity() {
        let pos = vec![0.9, 0.95, 0.8, 0.85, 1.0, 0.75, 0.88, 0.92];
        let neg = vec![0.1, 0.05, 0.2, 0.15, 0.0, 0.25, 0.12, 0.08];
        let (auc, z, mi) = auc_z_mi(&pos, &neg, 4);
        assert!((auc - 1.0).abs() < 1e-12);
        assert!(z > 3.0);
        assert!(mi > 0.5);
    }
}
