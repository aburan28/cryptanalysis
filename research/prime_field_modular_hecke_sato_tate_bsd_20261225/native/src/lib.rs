#![forbid(unsafe_code)]

use std::cmp::Ordering;
use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Minimal SEEDS.json Parser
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

    pub fn next_range(&mut self, bound: u64) -> u64 {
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
pub struct SeedConfig {
    pub master_seed: u64,
    pub panel2_prime_harvest: u64,
    pub panel2_rho_control: u64,
    pub panel3_curve_harvest: u64,
    pub panel3_cold_lifts: u64,
    pub panel3_leakage_targets: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel4_s3_targets: u64,
    pub panel4_s3_factor_base: u64,
    pub modularity_p_max: usize,
    pub hecke_n_max: usize,
    pub sato_tate_p_max: usize,
    pub height_sweep_k_max: usize,
    pub planted_prime_bits: Vec<u32>,
    pub planted_37a1_k_min: usize,
    pub planted_37a1_k_max: usize,
    pub panel3_and_4_subgroup_bits: Vec<u32>,
    pub cold_lift_targets_per_curve: usize,
    pub leakage_targets_per_curve: usize,
    pub mi_bins: usize,
    pub rho_walk_width: usize,
    pub rho_seeds_per_curve: usize,
    pub s3_targets_per_curve: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{}\"", key);
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {}", key))
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{}\"", key);
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + pat.len()..];
    let lbr = rest.find('[').expect("missing [");
    let rbr = rest[lbr..].find(']').expect("missing ]");
    let inner = &rest[lbr + 1..lbr + rbr];
    inner
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u32>().expect("bad u32 array item"))
            }
        })
        .collect()
}

pub fn parse_seed_config(json: &str) -> SeedConfig {
    SeedConfig {
        master_seed: extract_u64(json, "master_seed"),
        panel2_prime_harvest: extract_u64(json, "panel2_prime_harvest"),
        panel2_rho_control: extract_u64(json, "panel2_rho_control"),
        panel3_curve_harvest: extract_u64(json, "panel3_curve_harvest"),
        panel3_cold_lifts: extract_u64(json, "panel3_cold_lifts"),
        panel3_leakage_targets: extract_u64(json, "panel3_leakage_targets"),
        panel4_rho_targets: extract_u64(json, "panel4_rho_targets"),
        panel4_rho_walks: extract_u64(json, "panel4_rho_walks"),
        panel4_s3_targets: extract_u64(json, "panel4_s3_targets"),
        panel4_s3_factor_base: extract_u64(json, "panel4_s3_factor_base"),
        modularity_p_max: extract_u64(json, "modularity_p_max") as usize,
        hecke_n_max: extract_u64(json, "hecke_n_max") as usize,
        sato_tate_p_max: extract_u64(json, "sato_tate_p_max") as usize,
        height_sweep_k_max: extract_u64(json, "height_sweep_k_max") as usize,
        planted_prime_bits: extract_u32_array(json, "planted_prime_bits"),
        planted_37a1_k_min: extract_u64(json, "planted_37a1_k_min") as usize,
        planted_37a1_k_max: extract_u64(json, "planted_37a1_k_max") as usize,
        panel3_and_4_subgroup_bits: extract_u32_array(json, "panel3_and_4_subgroup_bits"),
        cold_lift_targets_per_curve: extract_u64(json, "cold_lift_targets_per_curve") as usize,
        leakage_targets_per_curve: extract_u64(json, "leakage_targets_per_curve") as usize,
        mi_bins: extract_u64(json, "mi_bins") as usize,
        rho_walk_width: extract_u64(json, "rho_walk_width") as usize,
        rho_seeds_per_curve: extract_u64(json, "rho_seeds_per_curve") as usize,
        s3_targets_per_curve: extract_u64(json, "s3_targets_per_curve") as usize,
    }
}

// ============================================================================
// 2. Counted Prime-Field Arithmetic & Exact Primality
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub fmul: u64,
    pub finv: u64,
    pub gae: u64,
}

impl OpsCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fmul += 1;
    mod_mul(a, b, p)
}

#[inline]
pub fn mod_from_i128(v: i128, p: u64) -> u64 {
    let pm = p as i128;
    let r = v % pm;
    if r < 0 {
        (r + pm) as u64
    } else {
        r as u64
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_pow_c(mut base: u64, mut exp: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_c(res, base, p, ops);
        }
        if exp > 1 {
            base = mod_mul_c(base, base, p, ops);
        }
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut old_r, mut r) = (p as i128, a as i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    if old_r != 1 {
        return None;
    }
    let inv = if old_t < 0 { old_t + p as i128 } else { old_t };
    Some(inv as u64)
}

pub fn mod_inv_c(a: u64, p: u64, ops: &mut OpsCounter) -> Option<u64> {
    ops.finv += 1;
    mod_inv(a, p)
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
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            return x;
        }
        x = nx;
    }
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
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn sieve_primes(limit: usize) -> Vec<usize> {
    if limit < 2 {
        return vec![];
    }
    let mut is_p = vec![true; limit + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= limit {
        if is_p[i] {
            let mut j = i * i;
            while j <= limit {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=limit).filter(|&x| is_p[x]).collect()
}

pub fn legendre_u64(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks_c(n: u64, p: u64, ops: &mut OpsCounter) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    let leg = mod_pow_c(n, (p - 1) >> 1, p, ops);
    if leg != 1 {
        return None;
    }
    if p & 3 == 3 {
        return Some(mod_pow_c(n, (p + 1) >> 2, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_c(z, (p - 1) >> 1, p, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_c(z, q, p, ops);
    let mut t = mod_pow_c(n, q, p, ops);
    let mut r = mod_pow_c(n, (q + 1) >> 1, p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul_c(t, t, p, ops);
        while t2 != 1 {
            t2 = mod_mul_c(t2, t2, p, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mod_mul_c(b, b, p, ops);
        }
        m = i;
        c = mod_mul_c(b, b, p, ops);
        t = mod_mul_c(t, c, p, ops);
        r = mod_mul_c(r, b, p, ops);
    }
    Some(r)
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let mut dummy = OpsCounter::default();
    tonelli_shanks_c(n, p, &mut dummy)
}

// ============================================================================
// 3. Classical LMFDB Curve Models & Exact Minimal <-> Short Weierstrass
// ============================================================================

/// Minimal Weierstrass model y^2 + a3*y = x^3 + a2*x^2 + a4*x + a6 (with a1 = 0).
#[derive(Clone, Copy, Debug)]
pub struct GlobalCurveQ {
    pub label: &'static str,
    pub rank: usize,
    pub is_cm: bool,
    pub torsion_order: u64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
    pub bad_primes: &'static [u64],
}

impl GlobalCurveQ {
    pub fn b2(&self) -> i128 {
        4 * (self.a2 as i128)
    }
    pub fn b4(&self) -> i128 {
        2 * (self.a4 as i128)
    }
    pub fn b6(&self) -> i128 {
        (self.a3 as i128) * (self.a3 as i128) + 4 * (self.a6 as i128)
    }
    pub fn c4(&self) -> i128 {
        let b2 = self.b2();
        b2 * b2 - 24 * self.b4()
    }
    pub fn c6(&self) -> i128 {
        let b2 = self.b2();
        -b2 * b2 * b2 + 36 * b2 * self.b4() - 216 * self.b6()
    }
    pub fn discriminant(&self) -> i128 {
        let c4 = self.c4();
        let c6 = self.c6();
        (c4 * c4 * c4 - c6 * c6) / 1728
    }

    pub fn is_good_prime(&self, p: u64) -> bool {
        if p <= 3 {
            return false;
        }
        for &bp in self.bad_primes {
            if p == bp {
                return false;
            }
        }
        (self.discriminant() % (p as i128)) != 0
    }

    /// Short Weierstrass model Y^2 = X^3 + A*X + B over F_p (for p > 3, p nmid Delta).
    /// Exact bijection from minimal model: X = 36*x + 3*b2, Y = 108*(2*y + a3).
    pub fn reduce_short(&self, p: u64) -> ShortCurveFp {
        let a = mod_from_i128(-27 * self.c4(), p);
        let b = mod_from_i128(-54 * self.c6(), p);
        ShortCurveFp { p, a, b }
    }

    pub fn min_to_short_fp(&self, x: u64, y: u64, p: u64) -> PointFp {
        let big_x = mod_add(
            mod_mul(36 % p, x % p, p),
            mod_from_i128(3 * self.b2(), p),
            p,
        );
        let two_y_plus_a3 = mod_add(
            mod_add(y % p, y % p, p),
            mod_from_i128(self.a3 as i128, p),
            p,
        );
        let big_y = mod_mul(108 % p, two_y_plus_a3, p);
        PointFp::Affine(big_x, big_y)
    }

    pub fn short_to_min_fp(&self, pt: PointFp, p: u64) -> Option<(u64, u64)> {
        match pt {
            PointFp::Inf => None,
            PointFp::Affine(big_x, big_y) => {
                let inv36 = mod_inv(36 % p, p)?;
                let inv108 = mod_inv(108 % p, p)?;
                let inv2 = mod_inv(2, p)?;
                let x = mod_mul(
                    mod_sub(big_x, mod_from_i128(3 * self.b2(), p), p),
                    inv36,
                    p,
                );
                let two_y_plus_a3 = mod_mul(big_y, inv108, p);
                let two_y = mod_sub(two_y_plus_a3, mod_from_i128(self.a3 as i128, p), p);
                let y = mod_mul(two_y, inv2, p);
                Some((x, y))
            }
        }
    }

    pub fn is_on_min_fp(&self, x: u64, y: u64, p: u64) -> bool {
        let lhs = mod_add(
            mod_mul(y, y, p),
            mod_mul(mod_from_i128(self.a3 as i128, p), y, p),
            p,
        );
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(
            mod_add(x3, mod_mul(mod_from_i128(self.a2 as i128, p), x2, p), p),
            mod_add(
                mod_mul(mod_from_i128(self.a4 as i128, p), x, p),
                mod_from_i128(self.a6 as i128, p),
                p,
            ),
            p,
        );
        lhs == rhs
    }
}

pub const CURVE_11A1: GlobalCurveQ = GlobalCurveQ {
    label: "11a1",
    rank: 0,
    is_cm: false,
    torsion_order: 5,
    a2: -1,
    a3: 1,
    a4: -10,
    a6: -20,
    bad_primes: &[2, 3, 11],
};

pub const CURVE_37A1: GlobalCurveQ = GlobalCurveQ {
    label: "37a1",
    rank: 1,
    is_cm: false,
    torsion_order: 1,
    a2: 0,
    a3: 1,
    a4: -1,
    a6: 0,
    bad_primes: &[2, 3, 37],
};

pub const CURVE_389A1: GlobalCurveQ = GlobalCurveQ {
    label: "389a1",
    rank: 2,
    is_cm: false,
    torsion_order: 1,
    a2: 1,
    a3: 1,
    a4: -2,
    a6: 0,
    bad_primes: &[2, 3, 389],
};

pub const CURVE_5077A1: GlobalCurveQ = GlobalCurveQ {
    label: "5077a1",
    rank: 3,
    is_cm: false,
    torsion_order: 1,
    a2: 0,
    a3: 1,
    a4: -7,
    a6: 6,
    bad_primes: &[2, 3, 5077],
};

pub const CURVE_32A1_CM: GlobalCurveQ = GlobalCurveQ {
    label: "32a1_cm_j1728",
    rank: 0,
    is_cm: true,
    torsion_order: 4,
    a2: 0,
    a3: 0,
    a4: -1,
    a6: 0,
    bad_primes: &[2, 3],
};

pub const CURVE_CM_J0: GlobalCurveQ = GlobalCurveQ {
    label: "cm_j0_x3p1",
    rank: 0,
    is_cm: true,
    torsion_order: 6,
    a2: 0,
    a3: 0,
    a4: 0,
    a6: 1,
    bad_primes: &[2, 3],
};

// ============================================================================
// 4. Short-Weierstrass EC Arithmetic over F_p & Exact Point Counting
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortCurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl ShortCurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let a2 = mod_mul(self.a, self.a, self.p);
        let a3 = mod_mul(a2, self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(
            mod_mul(4 % self.p, a3, self.p),
            mod_mul(27 % self.p, b2, self.p),
            self.p,
        );
        disc != 0
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => PointFp::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add_c(&self, p1: PointFp, p2: PointFp, ops: &mut OpsCounter) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
                ops.gae += 1;
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    // Double
                    let x1_sq = mod_mul_c(x1, x1, self.p, ops);
                    let num = mod_add(
                        mod_add(mod_add(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let inv = match mod_inv_c(den, self.p, ops) {
                        Some(v) => v,
                        None => return PointFp::Inf,
                    };
                    let lam = mod_mul_c(num, inv, self.p, ops);
                    let lam2 = mod_mul_c(lam, lam, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x1, self.p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    PointFp::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = match mod_inv_c(den, self.p, ops) {
                        Some(v) => v,
                        None => return PointFp::Inf,
                    };
                    let lam = mod_mul_c(num, inv, self.p, ops);
                    let lam2 = mod_mul_c(lam, lam, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    PointFp::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        let mut dummy = OpsCounter::default();
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn mul_c(&self, pt: PointFp, mut k: u64, ops: &mut OpsCounter) -> PointFp {
        let mut res = PointFp::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_c(res, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(base, base, ops);
            }
        }
        res
    }

    pub fn mul(&self, pt: PointFp, k: u64) -> PointFp {
        let mut dummy = OpsCounter::default();
        self.mul_c(pt, k, &mut dummy)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        loop {
            let x = rng.next_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if rhs == 0 {
                return PointFp::Affine(x, 0);
            }
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 { y } else { self.p - y };
                return PointFp::Affine(x, y);
            }
        }
    }

    /// Exact point count via Legendre symbol sum (fast for p <= 5,000).
    pub fn count_points_exact_legendre(&self) -> u64 {
        let mut sum: i64 = 0;
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            sum += legendre_u64(rhs, self.p);
        }
        ((self.p as i64) + 1 + sum) as u64
    }

    /// Exact Shanks-Mestre BSGS point counting inside Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)].
    pub fn count_points_bsgs(&self) -> u64 {
        if self.p <= 1500 {
            return self.count_points_exact_legendre();
        }
        let p = self.p;
        let bound = isqrt_u64(4 * p);
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let mut rng = SplitMix64::new(p.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ self.a ^ (self.b << 1));

        // Find non-residue d for quadratic twist E^d: y^2 = x^3 + A*d^2*x + B*d^3
        let mut d = 2u64;
        while legendre_u64(d, p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        let twist = ShortCurveFp {
            p,
            a: mod_mul(self.a, d2, p),
            b: mod_mul(self.b, d3, p),
        };

        let mut candidates: Vec<u64> = Vec::new();
        let mut initialized = false;

        for round in 0..40 {
            let use_twist = round % 2 == 1;
            let cur = if use_twist { &twist } else { self };
            let pt = cur.random_point(&mut rng);
            let hits = bsgs_orders_in_interval(cur, pt, lo, hi);
            let mapped: Vec<u64> = if use_twist {
                hits.into_iter().map(|m_tw| 2 * (p + 1) - m_tw).collect()
            } else {
                hits
            };
            if !initialized {
                candidates = mapped;
                candidates.sort_unstable();
                candidates.dedup();
                initialized = true;
            } else {
                candidates.retain(|c| mapped.contains(c));
            }
            if candidates.len() == 1 {
                let ord = candidates[0];
                // Independent verification on 3 random points
                let mut ok = true;
                for _ in 0..3 {
                    let vpt = self.random_point(&mut rng);
                    if self.mul(vpt, ord) != PointFp::Inf {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    return ord;
                }
            }
        }
        // Fallback for extremely rare tiny-order edge case
        self.count_points_exact_legendre()
    }
}

fn bsgs_orders_in_interval(curve: &ShortCurveFp, pt: PointFp, lo: u64, hi: u64) -> Vec<u64> {
    let span = hi - lo + 1;
    let m = (isqrt_u64(span) + 1).max(2);
    let num_giants = span.div_ceil(m) + 1;
    let mut hits = Vec::new();
    let mut neg_baby: HashMap<PointFp, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let mut c2 = PointFp::Inf;
    for j in 0..m {
        neg_baby.entry(curve.neg(c2)).or_default().push(j);
        c2 = curve.add(c2, pt);
    }
    let pos_step = c2; // +[m]pt
    let mut g2 = curve.mul(pt, lo);
    for i in 0..num_giants {
        if let Some(js) = neg_baby.get(&g2) {
            for &j in js {
                let ord = lo + i * m + j;
                if ord >= lo && ord <= hi && curve.mul(pt, ord) == PointFp::Inf {
                    hits.push(ord);
                }
            }
        }
        g2 = curve.add(g2, pos_step);
    }
    hits.sort_unstable();
    hits.dedup();
    hits
}

// ============================================================================
// 5. Zero-Dependency Arbitrary-Precision BigInt & BigRat for E(Q) Mordell-Weil
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>, // little-endian base 2^32, normalized (no trailing 0s; 0 has empty limbs & neg=false)
}

impl BigInt {
    pub fn zero() -> Self {
        Self { neg: false, limbs: Vec::new() }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let lo = mag as u32;
        let hi = (mag >> 32) as u32;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { neg, limbs }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let lo = v as u32;
        let hi = (v >> 32) as u32;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { neg: false, limbs }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_neg(&self) -> bool {
        self.neg && !self.is_zero()
    }

    pub fn abs(&self) -> Self {
        Self { neg: false, limbs: self.limbs.clone() }
    }

    pub fn neg(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self { neg: !self.neg, limbs: self.limbs.clone() }
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn log2_abs(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let n = self.limbs.len();
        if n == 1 {
            return (self.limbs[0] as f64).log2();
        }
        let top = self.limbs[n - 1] as f64;
        let next = self.limbs[n - 2] as f64;
        let val = top * 4294967296.0 + next;
        val.log2() + ((n - 2) * 32) as f64
    }

    fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        Ordering::Equal
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u64;
            let bv = *b.get(i).unwrap_or(&0) as u64;
            let s = av + bv + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    // Assumes a >= b
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_mag(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &other.limbs),
                    };
                    res.normalize();
                    res
                }
                Ordering::Less => {
                    let mut res = Self {
                        neg: other.neg,
                        limbs: Self::sub_mag(&other.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &av) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            let a64 = av as u64;
            for (j, &bv) in other.limbs.iter().enumerate() {
                let prod = a64 * (bv as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        let mut res = Self { neg: self.neg != other.neg, limbs: out };
        res.normalize();
        res
    }

    fn shl1_mag(a: &mut Vec<u32>, bit: u32) {
        let mut carry = bit;
        for limb in a.iter_mut() {
            let next = *limb >> 31;
            *limb = (*limb << 1) | carry;
            carry = next;
        }
        if carry != 0 {
            a.push(carry);
        }
    }

    fn get_bit_mag(a: &[u32], idx: usize) -> u32 {
        let limb_idx = idx / 32;
        let bit_idx = idx % 32;
        if limb_idx < a.len() {
            (a[limb_idx] >> bit_idx) & 1
        } else {
            0
        }
    }

    fn set_bit_mag(a: &mut Vec<u32>, idx: usize) {
        let limb_idx = idx / 32;
        let bit_idx = idx % 32;
        if limb_idx >= a.len() {
            a.resize(limb_idx + 1, 0);
        }
        a[limb_idx] |= 1u32 << bit_idx;
    }

    pub fn div_rem_abs(&self, other: &Self) -> (Self, Self) {
        assert!(!other.is_zero(), "division by zero");
        if Self::cmp_mag(&self.limbs, &other.limbs) == Ordering::Less {
            return (Self::zero(), self.abs());
        }
        let nbits = self.bit_len();
        let mut q = Vec::new();
        let mut r = Vec::new();
        for i in (0..nbits).rev() {
            let bit = Self::get_bit_mag(&self.limbs, i);
            Self::shl1_mag(&mut r, bit);
            while r.last() == Some(&0) {
                r.pop();
            }
            if Self::cmp_mag(&r, &other.limbs) != Ordering::Less {
                r = Self::sub_mag(&r, &other.limbs);
                Self::set_bit_mag(&mut q, i);
            }
        }
        let mut q_int = Self { neg: false, limbs: q };
        let mut r_int = Self { neg: false, limbs: r };
        q_int.normalize();
        r_int.normalize();
        (q_int, r_int)
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.abs();
        let mut b = other.abs();
        while !b.is_zero() {
            let (_, r) = a.div_rem_abs(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn div_exact(&self, other: &Self) -> Self {
        let (q, r) = self.div_rem_abs(other);
        assert!(r.is_zero(), "non-exact BigInt division");
        if q.is_zero() {
            q
        } else {
            Self { neg: self.neg != other.neg, limbs: q.limbs }
        }
    }

    pub fn to_mod_u64(&self, p: u64) -> u64 {
        let mut acc = 0u128;
        let pm = p as u128;
        for &limb in self.limbs.iter().rev() {
            acc = ((acc << 32) | (limb as u128)) % pm;
        }
        let r = acc as u64;
        if self.neg && r != 0 {
            p - r
        } else {
            r
        }
    }

    pub fn to_i128_opt(&self) -> Option<i128> {
        if self.limbs.len() > 3 {
            return None;
        }
        let mut mag = 0u128;
        for (i, &l) in self.limbs.iter().enumerate() {
            mag |= (l as u128) << (32 * i);
        }
        if mag > i128::MAX as u128 {
            return None;
        }
        let v = mag as i128;
        Some(if self.neg { -v } else { v })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt, // always > 0, gcd(|num|, den) = 1
}

impl BigRat {
    pub fn from_i64(n: i64) -> Self {
        Self { num: BigInt::from_i64(n), den: BigInt::from_i64(1) }
    }

    pub fn new(num: BigInt, den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat zero denominator");
        if num.is_zero() {
            return Self::from_i64(0);
        }
        let (n, d) = if den.is_neg() {
            (num.neg(), den.neg())
        } else {
            (num, den)
        };
        let g = n.gcd(&d);
        Self { num: n.div_exact(&g), den: d.div_exact(&g) }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn add(&self, other: &Self) -> Self {
        let num = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self::new(num, den)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let num = self.num.mul(&other.den).sub(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self::new(num, den)
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self::new(self.num.mul(&other.num), self.den.mul(&other.den))
    }

    pub fn div(&self, other: &Self) -> Self {
        assert!(!other.is_zero(), "BigRat div by zero");
        Self::new(self.num.mul(&other.den), self.den.mul(&other.num))
    }

    pub fn naive_height_bits(&self) -> f64 {
        let h_num = self.num.log2_abs();
        let h_den = self.den.log2_abs();
        h_num.max(h_den)
    }

    pub fn to_mod_u64(&self, p: u64) -> Option<u64> {
        let dm = self.den.to_mod_u64(p);
        let inv = mod_inv(dm, p)?;
        let nm = self.num.to_mod_u64(p);
        Some(mod_mul(nm, inv, p))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PointQ {
    Inf,
    Affine(BigRat, BigRat),
}

impl GlobalCurveQ {
    pub fn is_on_curve_q(&self, pt: &PointQ) -> bool {
        match pt {
            PointQ::Inf => true,
            PointQ::Affine(x, y) => {
                let a2 = BigRat::from_i64(self.a2);
                let a3 = BigRat::from_i64(self.a3);
                let a4 = BigRat::from_i64(self.a4);
                let a6 = BigRat::from_i64(self.a6);
                let lhs = y.mul(y).add(&a3.mul(y));
                let x2 = x.mul(x);
                let x3 = x2.mul(x);
                let rhs = x3.add(&a2.mul(&x2)).add(&a4.mul(x)).add(&a6);
                lhs == rhs
            }
        }
    }

    pub fn neg_q(&self, pt: &PointQ) -> PointQ {
        match pt {
            PointQ::Inf => PointQ::Inf,
            PointQ::Affine(x, y) => {
                let a3 = BigRat::from_i64(self.a3);
                let ny = BigRat::from_i64(0).sub(y).sub(&a3);
                PointQ::Affine(x.clone(), ny)
            }
        }
    }

    pub fn add_q(&self, p1: &PointQ, p2: &PointQ) -> PointQ {
        match (p1, p2) {
            (PointQ::Inf, q) => q.clone(),
            (q, PointQ::Inf) => q.clone(),
            (PointQ::Affine(x1, y1), PointQ::Affine(x2, y2)) => {
                let a2 = BigRat::from_i64(self.a2);
                let a3 = BigRat::from_i64(self.a3);
                let a4 = BigRat::from_i64(self.a4);
                if x1 == x2 {
                    let two_y1_a3 = y1.add(y1).add(&a3);
                    if y1 != y2 || two_y1_a3.is_zero() {
                        return PointQ::Inf;
                    }
                    let num = BigRat::from_i64(3)
                        .mul(&x1.mul(x1))
                        .add(&BigRat::from_i64(2).mul(&a2).mul(x1))
                        .add(&a4);
                    let lam = num.div(&two_y1_a3);
                    let x3 = lam.mul(&lam).sub(&a2).sub(x1).sub(x1);
                    let y3 = lam.mul(&x1.sub(&x3)).sub(y1).sub(&a3);
                    PointQ::Affine(x3, y3)
                } else {
                    let lam = y2.sub(y1).div(&x2.sub(x1));
                    let x3 = lam.mul(&lam).sub(&a2).sub(x1).sub(x2);
                    let y3 = lam.mul(&x1.sub(&x3)).sub(y1).sub(&a3);
                    PointQ::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul_q(&self, pt: &PointQ, mut k: usize) -> PointQ {
        let mut res = PointQ::Inf;
        let mut base = pt.clone();
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_q(&res, &base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_q(&base, &base);
            }
        }
        res
    }

    pub fn reduce_point_q_to_min_fp(&self, pt: &PointQ, p: u64) -> Option<(u64, u64)> {
        match pt {
            PointQ::Inf => None,
            PointQ::Affine(x, y) => Some((x.to_mod_u64(p)?, y.to_mod_u64(p)?)),
        }
    }
}

// ============================================================================
// 6. Exact Euclidean Rational Reconstruction & Global Lift Verifier
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RationalReconResult {
    pub reconstructed: Option<(i128, i128)>, // (u, v) with v > 0, |u|, |v| <= sqrt(p/2)
    pub euclid_steps: u64,
    pub min_conv_bits: f64,
}

pub fn rational_reconstruct(a: u64, p: u64) -> RationalReconResult {
    let a = a % p;
    if a == 0 {
        return RationalReconResult {
            reconstructed: Some((0, 1)),
            euclid_steps: 1,
            min_conv_bits: 0.0,
        };
    }
    let bound = isqrt_u64(p / 2) as i128;
    let (mut r0, mut r1) = (p as i128, a as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    let mut steps = 0u64;
    let mut min_bits = (p as f64).log2();

    while r1 > bound {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        let nt = t0 - q * t1;
        r0 = r1;
        r1 = nr;
        t0 = t1;
        t1 = nt;
        steps += 1;
        if r1 > 0 && t1 != 0 {
            let mb = (r1.unsigned_abs().max(t1.unsigned_abs()) as f64).log2();
            if mb < min_bits {
                min_bits = mb;
            }
        }
    }
    if r1 > 0 && t1 != 0 {
        let mb = (r1.unsigned_abs().max(t1.unsigned_abs()) as f64).log2();
        if mb < min_bits {
            min_bits = mb;
        }
    }
    let reconstructed = if r1 <= bound && t1 != 0 && t1.abs() <= bound {
        let (u, v) = if t1 < 0 { (-r1, -t1) } else { (r1, t1) };
        if gcd_u64(u.unsigned_abs() as u64, v as u64) == 1 {
            // Exact modular consistency check: u == a * v (mod p)
            let lhs = mod_from_i128(u, p);
            let rhs = mod_mul(a, (v as u64) % p, p);
            if lhs == rhs {
                Some((u, v))
            } else {
                None
            }
        } else {
            None
        }
    } else {
        None
    };

    RationalReconResult {
        reconstructed,
        euclid_steps: steps.max(1),
        min_conv_bits: min_bits,
    }
}

/// Checks if a minimal-model F_p point (x_fp, y_fp) admits a small-height rational lift
/// (u/v, y_q) on E(Q) with |u|, |v| <= sqrt(p/2).
pub fn try_global_rational_lift(
    curve_q: &GlobalCurveQ,
    x_fp: u64,
    y_fp: u64,
    p: u64,
) -> (Option<(i128, i128, i128, i128)>, RationalReconResult) {
    let rr = rational_reconstruct(x_fp, p);
    let (u, v) = match rr.reconstructed {
        Some(uv) => uv,
        None => return (None, rr),
    };
    // Test if y^2 + a3*y = (u/v)^3 + a2*(u/v)^2 + a4*(u/v) + a6 has a rational root y in Q.
    // Multiply by 4*v^4: (2*v^2*y + a3*v^2)^2 = 4*v*(u^3 + a2*u^2*v + a4*u*v^2 + a6*v^3) + a3^2*v^4 = D.
    let u2 = u * u;
    let u3 = u2 * u;
    let v2 = v * v;
    let v3 = v2 * v;
    let v4 = v2 * v2;
    let poly = u3
        + (curve_q.a2 as i128) * u2 * v
        + (curve_q.a4 as i128) * u * v2
        + (curve_q.a6 as i128) * v3;
    let disc = 4 * v * poly + (curve_q.a3 as i128) * (curve_q.a3 as i128) * v4;
    if disc < 0 {
        return (None, rr);
    }
    let s = isqrt_u128(disc as u128);
    if s * s != disc as u128 {
        return (None, rr);
    }
    let s_i = s as i128;
    let y_den = 2 * v2;
    let y_den_mod = (y_den as u64) % p;
    if y_den_mod == 0 {
        return (None, rr);
    }
    let inv_y_den = match mod_inv(y_den_mod, p) {
        Some(inv) => inv,
        None => return (None, rr),
    };
    for &sign in &[1i128, -1i128] {
        let y_num = sign * s_i - (curve_q.a3 as i128) * v2;
        let y_mod = mod_mul(mod_from_i128(y_num, p), inv_y_den, p);
        if y_mod == y_fp {
            let g = gcd_u64(y_num.unsigned_abs() as u64, y_den as u64) as i128;
            return (Some((u, v, y_num / g, y_den / g)), rr);
        }
    }
    (None, rr)
}

// ============================================================================
// 7. Panel 1: Exact Modularity f_11(q) & Sato-Tate vs CM Dichotomy
// ============================================================================

/// Exact q-expansion coefficients a_0..=a_{n_max} of f_11(q) = q * prod_{m>=1} (1 - q^m)^2 (1 - q^{11m})^2.
pub fn compute_f11_q_expansion(n_max: usize) -> Vec<i64> {
    let mut c = vec![0i64; n_max + 1];
    if n_max >= 1 {
        c[1] = 1;
    }
    for m in 1..=n_max {
        for _ in 0..2 {
            for i in (m..=n_max).rev() {
                c[i] -= c[i - m];
            }
        }
    }
    let max_m11 = n_max / 11;
    for m in 1..=max_m11 {
        let step = 11 * m;
        for _ in 0..2 {
            for i in (step..=n_max).rev() {
                c[i] -= c[i - step];
            }
        }
    }
    c
}

#[derive(Clone, Debug)]
pub struct SatoTateCurveStats {
    pub label: String,
    pub rank: usize,
    pub is_cm: bool,
    pub num_primes: usize,
    pub ks_vs_sato_tate: f64,
    pub ks_abs_vs_sato_tate: f64,
    pub moment_x2: f64,
    pub moment_x4: f64,
    pub zero_trace_frac: f64,
    pub mean_x: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub modularity_primes_tested: usize,
    pub modularity_exact_matches: usize,
    pub hecke_coprime_pairs_tested: usize,
    pub hecke_coprime_exact_matches: usize,
    pub hecke_prime_sq_tested: usize,
    pub hecke_prime_sq_exact_matches: usize,
    pub bad_prime_11_sq_holds: bool,
    pub first_12_primes_sample: Vec<(u64, i64, u64)>, // (p, a_p, #E(F_p))
    pub sato_tate_curves: Vec<SatoTateCurveStats>,
    pub cm_vs_noncm_zero_spike_z: f64,
    pub cm_vs_noncm_ks_gap: f64,
}

pub fn sato_tate_cdf(x: f64) -> f64 {
    let xc = x.clamp(-1.0, 1.0);
    0.5 + (xc * (1.0 - xc * xc).max(0.0).sqrt() + xc.asin()) / std::f64::consts::PI
}

pub fn sato_tate_abs_cdf(u: f64) -> f64 {
    let uc = u.clamp(0.0, 1.0);
    2.0 * (uc * (1.0 - uc * uc).max(0.0).sqrt() + uc.asin()) / std::f64::consts::PI
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Report {
    let coeffs = compute_f11_q_expansion(cfg.hecke_n_max);
    let primes_1000 = sieve_primes(cfg.modularity_p_max);

    let mut mod_tested = 0usize;
    let mut mod_matches = 0usize;
    let mut sample = Vec::new();
    for &p_us in &primes_1000 {
        let p = p_us as u64;
        if !CURVE_11A1.is_good_prime(p) {
            continue;
        }
        let short_e = CURVE_11A1.reduce_short(p);
        let np = short_e.count_points_exact_legendre();
        let ap_curve = (p as i64) + 1 - (np as i64);
        let ap_form = coeffs[p_us];
        mod_tested += 1;
        if ap_curve == ap_form {
            mod_matches += 1;
        }
        if sample.len() < 12 {
            sample.push((p, ap_form, np));
        }
    }

    // Hecke multiplicativity for all coprime pairs 1 <= m <= n with m*n <= hecke_n_max
    let mut coprime_tested = 0usize;
    let mut coprime_matches = 0usize;
    for m in 1..=cfg.hecke_n_max {
        let max_n = cfg.hecke_n_max / m;
        for n in m..=max_n {
            if gcd_u64(m as u64, n as u64) == 1 {
                coprime_tested += 1;
                if coeffs[m * n] == coeffs[m] * coeffs[n] {
                    coprime_matches += 1;
                }
            }
        }
    }

    // Prime-square Hecke identity a_{p^2} == a_p^2 - p for all good primes p^2 <= hecke_n_max
    let mut psq_tested = 0usize;
    let mut psq_matches = 0usize;
    for &p_us in &primes_1000 {
        if p_us * p_us > cfg.hecke_n_max {
            break;
        }
        if p_us == 11 {
            continue;
        }
        psq_tested += 1;
        if coeffs[p_us * p_us] == coeffs[p_us] * coeffs[p_us] - (p_us as i64) {
            psq_matches += 1;
        }
    }
    let bad_prime_11_sq_holds = coeffs[121] == coeffs[11] * coeffs[11];

    // Sato-Tate semicircle vs CM dichotomy across p <= sato_tate_p_max
    let primes_st = sieve_primes(cfg.sato_tate_p_max);
    let curves_st = [
        CURVE_11A1,
        CURVE_37A1,
        CURVE_389A1,
        CURVE_5077A1,
        CURVE_32A1_CM,
        CURVE_CM_J0,
    ];
    let mut st_stats = Vec::new();
    for curve in &curves_st {
        let mut xs = Vec::with_capacity(primes_st.len());
        let mut zero_cnt = 0usize;
        for &p_us in &primes_st {
            let p = p_us as u64;
            if !curve.is_good_prime(p) {
                continue;
            }
            let short_e = curve.reduce_short(p);
            let np = short_e.count_points_exact_legendre();
            let ap = (p as i64) + 1 - (np as i64);
            if ap == 0 {
                zero_cnt += 1;
            }
            let xp = (ap as f64) / (2.0 * (p as f64).sqrt());
            xs.push(xp);
        }
        xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
        let n = xs.len();
        let n_f = n as f64;
        let mut ks = 0.0f64;
        let mut sum_x = 0.0f64;
        let mut sum_x2 = 0.0f64;
        let mut sum_x4 = 0.0f64;
        for (i, &x) in xs.iter().enumerate() {
            let f = sato_tate_cdf(x);
            let d1 = ((i + 1) as f64 / n_f - f).abs();
            let d2 = (i as f64 / n_f - f).abs();
            ks = ks.max(d1).max(d2);
            sum_x += x;
            let x2 = x * x;
            sum_x2 += x2;
            sum_x4 += x2 * x2;
        }
        let mut abs_xs: Vec<f64> = xs.iter().map(|x| x.abs()).collect();
        abs_xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
        let mut ks_abs = 0.0f64;
        for (i, &u) in abs_xs.iter().enumerate() {
            let f = sato_tate_abs_cdf(u);
            let d1 = ((i + 1) as f64 / n_f - f).abs();
            let d2 = (i as f64 / n_f - f).abs();
            ks_abs = ks_abs.max(d1).max(d2);
        }
        st_stats.push(SatoTateCurveStats {
            label: curve.label.to_string(),
            rank: curve.rank,
            is_cm: curve.is_cm,
            num_primes: n,
            ks_vs_sato_tate: ks,
            ks_abs_vs_sato_tate: ks_abs,
            moment_x2: sum_x2 / n_f,
            moment_x4: sum_x4 / n_f,
            zero_trace_frac: (zero_cnt as f64) / n_f,
            mean_x: sum_x / n_f,
        });
    }

    // Separation Z-score between CM and non-CM zero-trace proportion (pooled across CM vs non-CM)
    let noncm_n: f64 = st_stats.iter().filter(|s| !s.is_cm).map(|s| s.num_primes as f64).sum();
    let noncm_z: f64 = st_stats.iter().filter(|s| !s.is_cm).map(|s| s.zero_trace_frac * s.num_primes as f64).sum();
    let cm_n: f64 = st_stats.iter().filter(|s| s.is_cm).map(|s| s.num_primes as f64).sum();
    let cm_z: f64 = st_stats.iter().filter(|s| s.is_cm).map(|s| s.zero_trace_frac * s.num_primes as f64).sum();
    let p_noncm = noncm_z / noncm_n;
    let p_cm = cm_z / cm_n;
    let se = ((p_noncm * (1.0 - p_noncm)) / noncm_n + (p_cm * (1.0 - p_cm)) / cm_n).sqrt();
    let z_sep = (p_cm - p_noncm) / se.max(1e-12);
    let min_cm_ks = st_stats.iter().filter(|s| s.is_cm).map(|s| s.ks_abs_vs_sato_tate).fold(f64::INFINITY, f64::min);
    let max_noncm_ks = st_stats.iter().filter(|s| !s.is_cm).map(|s| s.ks_abs_vs_sato_tate).fold(0.0f64, f64::max);

    Panel1Report {
        modularity_primes_tested: mod_tested,
        modularity_exact_matches: mod_matches,
        hecke_coprime_pairs_tested: coprime_tested,
        hecke_coprime_exact_matches: coprime_matches,
        hecke_prime_sq_tested: psq_tested,
        hecke_prime_sq_exact_matches: psq_matches,
        bad_prime_11_sq_holds,
        first_12_primes_sample: sample,
        sato_tate_curves: st_stats,
        cm_vs_noncm_zero_spike_z: z_sep,
        cm_vs_noncm_ks_gap: min_cm_ks - max_noncm_ks,
    }
}

// ============================================================================
// 8. ECDLP Solvers: W=16 <-1>-Pollard Rho & m=2 Semaev S_3 Index Calculus
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcdlpSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub gae: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub s3_roots_verified: u64,
}

#[inline]
fn canon_neg_point(pt: PointFp, a: u64, b: u64, p: u64, n: u64) -> (PointFp, u64, u64) {
    match pt {
        PointFp::Inf => (PointFp::Inf, a, b),
        PointFp::Affine(x, y) => {
            if y > p - y {
                let na = if a == 0 { 0 } else { n - a };
                let nb = if b == 0 { 0 } else { n - b };
                (PointFp::Affine(x, p - y), na, nb)
            } else {
                (PointFp::Affine(x, y), a, b)
            }
        }
    }
}

/// W=16 <-1>-equivalence Pollard rho using Brent cycle detection + deterministic canonical 2-cycle escape (O(1) RAM).
pub fn solve_pollard_rho_w16_neg(
    curve: &ShortCurveFp,
    g: PointFp,
    q: PointFp,
    n: u64,
    walk_width: usize,
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let mut ops = OpsCounter::default();
    let p = curve.p;
    let w = walk_width.max(4);
    let max_steps = (isqrt_u64(n) * 10 + 128).max(256);

    let mut rng = SplitMix64::new(seed);
    let mut step_pts = Vec::with_capacity(w);
    let mut step_a = Vec::with_capacity(w);
    let mut step_b = Vec::with_capacity(w);
    // Build W=16 step table ONCE with weight>=4 independence (prevents 3-step negation cycles)
    let g2 = curve.add_c(g, g, &mut ops);
    let q2 = curve.add_c(q, q, &mut ops);
    let base0 = curve.add_c(g, q, &mut ops);
    let base1 = curve.add_c(g2, q, &mut ops);
    let base2 = curve.add_c(g, q2, &mut ops);
    step_pts.push(base0);
    step_a.push(1);
    step_b.push(1);
    step_pts.push(base1);
    step_a.push(2 % n);
    step_b.push(1);
    step_pts.push(base2);
    step_a.push(1);
    step_b.push(2 % n);
    for i in 3..w {
        let dbl = curve.add_c(step_pts[i - 2], step_pts[i - 2], &mut ops);
        let sp = curve.add_c(dbl, step_pts[i - 1], &mut ops);
        let sa = mod_add(mod_add(step_a[i - 2], step_a[i - 2], n), step_a[i - 1], n);
        let sb = mod_add(mod_add(step_b[i - 2], step_b[i - 2], n), step_b[i - 1], n);
        if sp == PointFp::Inf {
            step_pts.push(base0);
            step_a.push(1);
            step_b.push(1);
        } else {
            step_pts.push(sp);
            step_a.push(sa);
            step_b.push(sb);
        }
    }

    for restart in 0u64..64 {
        // Perturb 2 entries on retries (2 EC ops instead of rebuilding table)
        if restart > 0 {
            let idx_g = (restart as usize) % w;
            let idx_q = ((restart as usize) + 5) % w;
            step_pts[idx_g] = curve.add_c(step_pts[idx_g], g, &mut ops);
            step_a[idx_g] = mod_add(step_a[idx_g], 1, n);
            step_pts[idx_q] = curve.add_c(step_pts[idx_q], q, &mut ops);
            step_b[idx_q] = mod_add(step_b[idx_q], 1, n);
        }

        let start_idx = (rng.next_u64() as usize) % w;
        let (mut cur, mut a, mut b) = canon_neg_point(
            step_pts[start_idx],
            step_a[start_idx],
            step_b[start_idx],
            p,
            n,
        );
        let mut prev_pt = PointFp::Inf;
        let mut prev_a = 0u64;
        let mut prev_b = 0u64;

        let mut power = 1u64;
        let mut lam = 0u64;
        let mut tort_pt = cur;
        let mut tort_a = a;
        let mut tort_b = b;

        for _step in 0..max_steps {
            let x_cur = match cur {
                PointFp::Inf => break,
                PointFp::Affine(x, _) => x,
            };
            let idx = ((x_cur.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ restart.wrapping_mul(0xbf58_476d_1ce4_e5b9)) >> 40) as usize % w;
            let next_raw = curve.add_c(cur, step_pts[idx], &mut ops);
            let na_raw = mod_add(a, step_a[idx], n);
            let nb_raw = mod_add(b, step_b[idx], n);
            let (next_pt, next_a, next_b) = canon_neg_point(next_raw, na_raw, nb_raw, p, n);

            if next_pt == prev_pt && prev_pt != PointFp::Inf {
                let (min_pt, min_a, min_b) = match (cur, prev_pt) {
                    (PointFp::Affine(x1, _), PointFp::Affine(x2, _)) if x1 < x2 => (cur, a, b),
                    _ => (prev_pt, prev_a, prev_b),
                };
                let dbl_raw = curve.add_c(min_pt, min_pt, &mut ops);
                let da_raw = mod_add(min_a, min_a, n);
                let db_raw = mod_add(min_b, min_b, n);
                let (jp, ja, jb) = canon_neg_point(dbl_raw, da_raw, db_raw, p, n);
                prev_pt = PointFp::Inf;
                prev_a = 0;
                prev_b = 0;
                cur = jp;
                a = ja;
                b = jb;
            } else {
                prev_pt = cur;
                prev_a = a;
                prev_b = b;
                cur = next_pt;
                a = next_a;
                b = next_b;
            }

            lam += 1;
            if cur == tort_pt {
                let da = mod_sub(a, tort_a, n);
                let db = mod_sub(tort_b, b, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_cand = mod_mul(da, inv_db, n);
                        if curve.mul(g, k_cand) == q {
                            return EcdlpSolveResult {
                                k_rec: k_cand,
                                verified: true,
                                gae: ops.gae,
                                fmul: ops.fmul,
                                finv: ops.finv,
                                ops30: ops.ops30(),
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                s3_roots_verified: 0,
                            };
                        }
                        let k_neg = if k_cand == 0 { 0 } else { n - k_cand };
                        if curve.mul(g, k_neg) == q {
                            return EcdlpSolveResult {
                                k_rec: k_neg,
                                verified: true,
                                gae: ops.gae,
                                fmul: ops.fmul,
                                finv: ops.finv,
                                ops30: ops.ops30(),
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                s3_roots_verified: 0,
                            };
                        }
                    }
                }
                break; // Degenerate cycle -> restart with fresh walk
            }

            if lam == power {
                tort_pt = cur;
                tort_a = a;
                tort_b = b;
                power <<= 1;
                lam = 0;
            }
        }
    }

    EcdlpSolveResult {
        k_rec: 0,
        verified: false,
        gae: ops.gae,
        fmul: ops.fmul,
        finv: ops.finv,
        ops30: ops.ops30(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        s3_roots_verified: 0,
    }
}

pub fn eval_s3_short(x1: u64, x2: u64, x3: u64, a: u64, b: u64, p: u64) -> u64 {
    let diff = mod_sub(x1, x2, p);
    let c2 = mod_mul(diff, diff, p);
    let x1_plus_x2 = mod_add(x1, x2, p);
    let x1_x2 = mod_mul(x1, x2, p);
    let inner = mod_add(mod_mul(x1_plus_x2, mod_add(x1_x2, a, p), p), mod_add(b, b, p), p);
    let c1_neg = mod_add(inner, inner, p);
    let c1 = if c1_neg == 0 { 0 } else { p - c1_neg };
    let t0 = mod_sub(x1_x2, a, p);
    let four_b = mod_mul(4 % p, b, p);
    let c0 = mod_sub(mod_mul(t0, t0, p), mod_mul(four_b, x1_plus_x2, p), p);
    let x3_sq = mod_mul(x3, x3, p);
    mod_add(mod_add(mod_mul(c2, x3_sq, p), mod_mul(c1, x3, p), p), c0, p)
}

/// m=2 Semaev S_3 Index Calculus solver on prime-order E(F_p) with factor base size B = ceil(sqrt(N)).
pub fn solve_s3_ic_m2(
    curve: &ShortCurveFp,
    g: PointFp,
    q: PointFp,
    n: u64,
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let mut ops = OpsCounter::default();
    let p = curve.p;
    let b_size = (isqrt_u64(n) + 1) as usize;
    let mut rng = SplitMix64::new(seed);

    // Build pseudorandom (non-AP!) factor base F = { [s_j]G } in O(B) EC additions
    let mut fb_vec: Vec<(u64, u64)> = Vec::with_capacity(b_size); // (x, s_j)
    let mut fb_map: HashMap<u64, u64> = HashMap::with_capacity(b_size * 2);
    let mut offsets_pt = Vec::with_capacity(16);
    let mut offsets_s = Vec::with_capacity(16);
    for _ in 0..16 {
        let os = 1 + rng.next_range(n - 2);
        offsets_pt.push(curve.mul_c(g, os, &mut ops));
        offsets_s.push(os);
    }
    let mut cur_s = offsets_s[0];
    let mut cur_pt = offsets_pt[0];

    while fb_vec.len() < b_size {
        if let PointFp::Affine(x, _) = cur_pt {
            if let std::collections::hash_map::Entry::Vacant(e) = fb_map.entry(x) {
                e.insert(cur_s);
                fb_vec.push((x, cur_s));
            }
        }
        let idx = (rng.next_u64() as usize) & 15;
        cur_pt = curve.add_c(cur_pt, offsets_pt[idx], &mut ops);
        cur_s = mod_add(cur_s, offsets_s[idx], n);
    }

    let four_b = mod_mul(4 % p, curve.b, p);
    let two_b = mod_add(curve.b, curve.b, p);
    let inv2 = mod_inv(2, p).unwrap();
    let mut roots_verified = 0u64;

    for trial in 0u64..128 {
        let shift = if trial == 0 { 0 } else { rng.next_range(n) };
        let qt = if shift == 0 {
            q
        } else {
            curve.add_c(q, curve.mul_c(g, shift, &mut ops), &mut ops)
        };
        let xq = match qt {
            PointFp::Inf => {
                let k_rec = if shift == 0 { 0 } else { n - shift };
                if curve.mul(g, k_rec) == q {
                    return EcdlpSolveResult {
                        k_rec,
                        verified: true,
                        gae: ops.gae,
                        fmul: ops.fmul,
                        finv: ops.finv,
                        ops30: ops.ops30(),
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        s3_roots_verified: roots_verified,
                    };
                }
                continue;
            }
            PointFp::Affine(x, _) => x,
        };
        if let Some(&sj) = fb_map.get(&xq) {
            for &cand in &[mod_sub(sj, shift, n), mod_sub(n - sj, shift, n)] {
                if curve.mul(g, cand) == q {
                    return EcdlpSolveResult {
                        k_rec: cand,
                        verified: true,
                        gae: ops.gae,
                        fmul: ops.fmul,
                        finv: ops.finv,
                        ops30: ops.ops30(),
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        s3_roots_verified: roots_verified,
                    };
                }
            }
        }

        // Full batch evaluation of S_3(x_j, X, x_q) = 0 across the entire factor base
        let mut found_k: Option<u64> = None;
        for &(x1, s1) in &fb_vec {
            if x1 == xq {
                continue;
            }
            let diff = mod_sub(x1, xq, p);
            let c2 = mod_mul_c(diff, diff, p, &mut ops);
            let x1_plus_xq = mod_add(x1, xq, p);
            let x1_xq = mod_mul_c(x1, xq, p, &mut ops);
            let inner = mod_add(
                mod_mul_c(x1_plus_xq, mod_add(x1_xq, curve.a, p), p, &mut ops),
                two_b,
                p,
            );
            let neg_half_c1 = inner; // -c1 / 2
            let t0_val = mod_sub(x1_xq, curve.a, p);
            let c0 = mod_sub(
                mod_mul_c(t0_val, t0_val, p, &mut ops),
                mod_mul_c(four_b, x1_plus_xq, p, &mut ops),
                p,
            );
            // Discriminant / 4 = neg_half_c1^2 - c2 * c0
            let disc4 = mod_sub(
                mod_mul_c(neg_half_c1, neg_half_c1, p, &mut ops),
                mod_mul_c(c2, c0, p, &mut ops),
                p,
            );
            if let Some(sqrt_d) = tonelli_shanks_c(disc4, p, &mut ops) {
                if let Some(inv_c2) = mod_inv_c(c2, p, &mut ops) {
                    let r1 = mod_mul_c(mod_add(neg_half_c1, sqrt_d, p), inv_c2, p, &mut ops);
                    let r2 = mod_mul_c(mod_sub(neg_half_c1, sqrt_d, p), inv_c2, p, &mut ops);
                    let _ = inv2;
                    for &r in &[r1, r2] {
                        assert_eq!(
                            eval_s3_short(x1, r, xq, curve.a, curve.b, p),
                            0,
                            "S_3 algebraic root mismatch"
                        );
                        roots_verified += 1;
                        if found_k.is_none() {
                            if let Some(&s2) = fb_map.get(&r) {
                                let cands = [
                                    mod_sub(mod_add(s1, s2, n), shift, n),
                                    mod_sub(mod_sub(s1, s2, n), shift, n),
                                    mod_sub(mod_sub(s2, s1, n), shift, n),
                                    mod_sub(mod_sub(0, mod_add(s1, s2, n), n), shift, n),
                                ];
                                for &k_rec in &cands {
                                    if curve.mul(g, k_rec) == q {
                                        found_k = Some(k_rec);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if let Some(k_rec) = found_k {
            return EcdlpSolveResult {
                k_rec,
                verified: true,
                gae: ops.gae,
                fmul: ops.fmul,
                finv: ops.finv,
                ops30: ops.ops30(),
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                s3_roots_verified: roots_verified,
            };
        }
    }

    EcdlpSolveResult {
        k_rec: 0,
        verified: false,
        gae: ops.gae,
        fmul: ops.fmul,
        finv: ops.finv,
        ops30: ops.ops30(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        s3_roots_verified: roots_verified,
    }
}

// ============================================================================
// 9. Panel 2: Planted Small-Height Global Mordell-Weil Lift & Height Explosion
// ============================================================================

#[derive(Clone, Debug)]
pub struct HeightSweepRow {
    pub k: usize,
    pub num_bits: usize,
    pub den_bits: usize,
    pub naive_height_bits: f64,
    pub lifted_16b: bool,
    pub lifted_20b: bool,
    pub lifted_24b: bool,
}

#[derive(Clone, Debug)]
pub struct PlantedControlRow {
    pub curve_label: String,
    pub rank: usize,
    pub prime_bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub target_desc: String,
    pub height_bits: f64,
    pub threshold_bits: f64,
    pub lift_recovered: bool,
    pub lift_ops30: u64,
    pub rho_verified: bool,
    pub rho_ops30: u64,
    pub speedup_vs_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub primes_37a1: Vec<(u32, u64, u64)>, // (bits, p, N)
    pub height_sweep_37a1: Vec<HeightSweepRow>,
    pub height_quad_c: f64,
    pub height_quad_d: f64,
    pub height_quad_r2: f64,
    pub cliff_first_fail_k_16b: usize,
    pub cliff_first_fail_k_20b: usize,
    pub cliff_first_fail_k_24b: usize,
    pub planted_controls: Vec<PlantedControlRow>,
    pub planted_tiny_total: usize,
    pub planted_tiny_recovered: usize,
    pub min_tiny_speedup: f64,
    pub max_tiny_speedup: f64,
    pub median_tiny_speedup: f64,
}

fn harvest_prime_order_reduction(
    curve_q: &GlobalCurveQ,
    target_subgroup_bits: u32,
    rng: &mut SplitMix64,
    used_primes: &[u64],
) -> (u64, u64, ShortCurveFp, PointFp) {
    let cofactor = curve_q.torsion_order; // 5 for 11a1, 1 for 37a1/389a1/5077a1
    let n_lo = 1u64 << (target_subgroup_bits - 1);
    let n_hi = (1u64 << target_subgroup_bits) - 1;
    let p_center_lo = (cofactor * n_lo).saturating_sub(2 * isqrt_u64(cofactor * n_lo) + 16);
    let p_center_hi = cofactor * n_hi + 2 * isqrt_u64(cofactor * n_hi) + 16;
    let span = (p_center_hi - p_center_lo).max(16);

    loop {
        let mut p = p_center_lo + rng.next_range(span);
        p |= 1;
        if p <= 5 || used_primes.contains(&p) || !is_prime_u64(p) || !curve_q.is_good_prime(p) {
            continue;
        }
        let short_e = curve_q.reduce_short(p);
        if !short_e.is_nonsingular() {
            continue;
        }
        let ord = short_e.count_points_bsgs();
        if !ord.is_multiple_of(cofactor) {
            continue;
        }
        let n = ord / cofactor;
        if n < n_lo || n > n_hi || !is_prime_u64(n) {
            continue;
        }
        // Pick a generator G of exact prime order N
        loop {
            let raw = short_e.random_point(rng);
            let g = if cofactor == 1 {
                raw
            } else {
                short_e.mul(raw, cofactor)
            };
            if g != PointFp::Inf && short_e.mul(g, n) == PointFp::Inf {
                return (p, n, short_e, g);
            }
        }
    }
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64, f64) {
    // Returns (slope, intercept, r2, ci95_low, ci95_high)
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
    let slope = sxy / sxx.max(1e-18);
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (slope * x + intercept);
        rss += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    let df = (xs.len().saturating_sub(2)).max(1) as f64;
    let se_slope = ((rss / df) / sxx.max(1e-18)).sqrt();
    // Exact t_{0.975, df} lookup for df in [14..=18] and normal approx above
    let t_crit = match xs.len().saturating_sub(2) {
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        _ => 1.96,
    };
    (slope, intercept, r2, slope - t_crit * se_slope, slope + t_crit * se_slope)
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Report {
    let mut rng_p = SplitMix64::new(cfg.panel2_prime_harvest);
    let mut rng_rho = SplitMix64::new(cfg.panel2_rho_control);

    // Harvest 16b, 20b, 24b prime-order primes for 37a1, 389a1, 5077a1
    let mut primes_37 = Vec::new();
    let mut primes_389 = Vec::new();
    let mut primes_5077 = Vec::new();
    for &bits in &cfg.planted_prime_bits {
        let (p37, n37, e37, _) = harvest_prime_order_reduction(&CURVE_37A1, bits, &mut rng_p, &[]);
        primes_37.push((bits, p37, n37, e37));
        let (p389, n389, e389, _) = harvest_prime_order_reduction(&CURVE_389A1, bits, &mut rng_p, &[]);
        primes_389.push((bits, p389, n389, e389));
        let (p5077, n5077, e5077, _) = harvest_prime_order_reduction(&CURVE_5077A1, bits, &mut rng_p, &[]);
        primes_5077.push((bits, p5077, n5077, e5077));
    }

    // 1. Quadratic Neron-Tate height sweep on 37a1 (P0 = (0,0), k = 1..16)
    let p0_37 = PointQ::Affine(BigRat::from_i64(0), BigRat::from_i64(0));
    assert!(CURVE_37A1.is_on_curve_q(&p0_37));

    let mut mults_37 = Vec::with_capacity(cfg.height_sweep_k_max + 1);
    mults_37.push(PointQ::Inf);
    let mut acc = PointQ::Inf;
    for _k in 1..=cfg.height_sweep_k_max {
        acc = CURVE_37A1.add_q(&acc, &p0_37);
        assert!(CURVE_37A1.is_on_curve_q(&acc), "37a1 [k]P0 off curve!");
        mults_37.push(acc.clone());
    }

    let mut sweep_rows = Vec::new();
    let mut xs_k2 = Vec::new();
    let mut ys_h = Vec::new();
    let mut cliff16 = cfg.height_sweep_k_max + 1;
    let mut cliff20 = cfg.height_sweep_k_max + 1;
    let mut cliff24 = cfg.height_sweep_k_max + 1;

    for (k, pt_q) in mults_37.iter().enumerate().skip(1) {
        let (nb, db, h_bits) = match pt_q {
            PointQ::Affine(x, _) => (x.num.bit_len(), x.den.bit_len(), x.naive_height_bits()),
            PointQ::Inf => (0, 0, 0.0),
        };
        xs_k2.push((k * k) as f64);
        ys_h.push(h_bits);

        let check_prime = |p: u64| -> bool {
            let Some((xm, ym)) = CURVE_37A1.reduce_point_q_to_min_fp(pt_q, p) else {
                return false;
            };
            let (lifted, _) = try_global_rational_lift(&CURVE_37A1, xm, ym, p);
            if let (Some((u, v, _, _)), PointQ::Affine(xq, _)) = (lifted, pt_q) {
                xq.num.to_i128_opt() == Some(u) && xq.den.to_i128_opt() == Some(v)
            } else {
                false
            }
        };
        let l16 = check_prime(primes_37[0].1);
        let l20 = check_prime(primes_37[1].1);
        let l24 = check_prime(primes_37[2].1);
        if !l16 && cliff16 > cfg.height_sweep_k_max {
            cliff16 = k;
        }
        if !l20 && cliff20 > cfg.height_sweep_k_max {
            cliff20 = k;
        }
        if !l24 && cliff24 > cfg.height_sweep_k_max {
            cliff24 = k;
        }
        sweep_rows.push(HeightSweepRow {
            k,
            num_bits: nb,
            den_bits: db,
            naive_height_bits: h_bits,
            lifted_16b: l16,
            lifted_20b: l20,
            lifted_24b: l24,
        });
    }
    let (quad_c, quad_d, quad_r2, _, _) = fit_ols(&xs_k2, &ys_h);

    // 2. Planted small-height rational lift controls vs matched W=16 <-1>-rho across 37a1, 389a1, 5077a1
    let mut planted = Vec::new();
    let mut tiny_total = 0usize;
    let mut tiny_recovered = 0usize;
    let mut tiny_speedups = Vec::new();

    // 37a1 (r=1): k in 2..=8 across 16b, 20b, 24b
    for &(bits, p, n, short_e) in &primes_37 {
        let (gx_m, gy_m) = CURVE_37A1.reduce_point_q_to_min_fp(&p0_37, p).unwrap();
        let g_short = CURVE_37A1.min_to_short_fp(gx_m, gy_m, p);
        let thresh_bits = 0.5 * ((p as f64) / 2.0).log2();
        for (k, pt_q) in mults_37
            .iter()
            .enumerate()
            .take(cfg.planted_37a1_k_max + 1)
            .skip(cfg.planted_37a1_k_min)
        {
            let h_bits = match pt_q {
                PointQ::Affine(x, _) => x.naive_height_bits(),
                PointQ::Inf => 0.0,
            };
            let Some((xm, ym)) = CURVE_37A1.reduce_point_q_to_min_fp(pt_q, p) else {
                continue;
            };
            let q_short = CURVE_37A1.min_to_short_fp(xm, ym, p);
            let (lifted, rr) = try_global_rational_lift(&CURVE_37A1, xm, ym, p);
            let exact_ok = match (lifted, pt_q) {
                (Some((u, v, _, _)), PointQ::Affine(xq, _)) => {
                    xq.num.to_i128_opt() == Some(u) && xq.den.to_i128_opt() == Some(v)
                }
                _ => false,
            };
            // Cost of short->min conversion (2 muls) + Euclidean rational reconstruction (2 ops/step) + rational curve check (12 ops)
            let lift_ops30 = 2 + 2 * rr.euclid_steps + 12;
            let rho = solve_pollard_rho_w16_neg(
                &short_e,
                g_short,
                q_short,
                n,
                cfg.rho_walk_width,
                rng_rho.next_u64(),
            );
            assert!(rho.verified && rho.k_rec == k as u64, "37a1 planted rho mismatch");
            let speedup = (rho.ops30 as f64) / (lift_ops30 as f64);
            if h_bits < 0.45 * (p as f64).log2() {
                tiny_total += 1;
                if exact_ok {
                    tiny_recovered += 1;
                    tiny_speedups.push(speedup);
                }
            }
            planted.push(PlantedControlRow {
                curve_label: "37a1".to_string(),
                rank: 1,
                prime_bits: bits,
                p,
                n_order: n,
                target_desc: format!("[{}]P0", k),
                height_bits: h_bits,
                threshold_bits: thresh_bits,
                lift_recovered: exact_ok,
                lift_ops30,
                rho_verified: rho.verified,
                rho_ops30: rho.ops30,
                speedup_vs_rho: speedup,
            });
        }
    }

    // 389a1 (r=2): P1=(0,0), P2=(-1,1) -> planted tiny-height combinations [2]P1, [3]P1, P1+P2, [2]P1+P2 across 16b, 20b, 24b
    let p1_389 = PointQ::Affine(BigRat::from_i64(0), BigRat::from_i64(0));
    let p2_389 = PointQ::Affine(BigRat::from_i64(-1), BigRat::from_i64(1));
    assert!(CURVE_389A1.is_on_curve_q(&p1_389) && CURVE_389A1.is_on_curve_q(&p2_389));
    let targets_389 = vec![
        ("[2]P1", CURVE_389A1.mul_q(&p1_389, 2)),
        ("[3]P1", CURVE_389A1.mul_q(&p1_389, 3)),
        ("P1+P2", CURVE_389A1.add_q(&p1_389, &p2_389)),
        ("2P1+P2", CURVE_389A1.add_q(&CURVE_389A1.mul_q(&p1_389, 2), &p2_389)),
    ];
    for (_, pt_q) in &targets_389 {
        assert!(CURVE_389A1.is_on_curve_q(pt_q));
    }
    for &(bits, p, n, short_e) in &primes_389 {
        let (gx_m, gy_m) = CURVE_389A1.reduce_point_q_to_min_fp(&p1_389, p).unwrap();
        let g_short = CURVE_389A1.min_to_short_fp(gx_m, gy_m, p);
        let thresh_bits = 0.5 * ((p as f64) / 2.0).log2();
        for (desc, pt_q) in &targets_389 {
            let h_bits = match pt_q {
                PointQ::Affine(x, _) => x.naive_height_bits(),
                PointQ::Inf => 0.0,
            };
            let Some((xm, ym)) = CURVE_389A1.reduce_point_q_to_min_fp(pt_q, p) else {
                continue;
            };
            let q_short = CURVE_389A1.min_to_short_fp(xm, ym, p);
            let (lifted, rr) = try_global_rational_lift(&CURVE_389A1, xm, ym, p);
            let exact_ok = match (lifted, pt_q) {
                (Some((u, v, _, _)), PointQ::Affine(xq, _)) => {
                    xq.num.to_i128_opt() == Some(u) && xq.den.to_i128_opt() == Some(v)
                }
                _ => false,
            };
            let lift_ops30 = 2 + 2 * rr.euclid_steps + 12;
            let rho = solve_pollard_rho_w16_neg(
                &short_e,
                g_short,
                q_short,
                n,
                cfg.rho_walk_width,
                rng_rho.next_u64(),
            );
            assert!(rho.verified, "389a1 planted rho failed");
            let speedup = (rho.ops30 as f64) / (lift_ops30 as f64);
            if h_bits < 0.45 * (p as f64).log2() {
                tiny_total += 1;
                if exact_ok {
                    tiny_recovered += 1;
                    tiny_speedups.push(speedup);
                }
            }
            planted.push(PlantedControlRow {
                curve_label: "389a1".to_string(),
                rank: 2,
                prime_bits: bits,
                p,
                n_order: n,
                target_desc: (*desc).to_string(),
                height_bits: h_bits,
                threshold_bits: thresh_bits,
                lift_recovered: exact_ok,
                lift_ops30,
                rho_verified: rho.verified,
                rho_ops30: rho.ops30,
                speedup_vs_rho: speedup,
            });
        }
    }

    // 5077a1 (r=3): P1=(0,2), P2=(1,0), P3=(2,0)
    let p1_5077 = PointQ::Affine(BigRat::from_i64(0), BigRat::from_i64(2));
    let p2_5077 = PointQ::Affine(BigRat::from_i64(1), BigRat::from_i64(0));
    let p3_5077 = PointQ::Affine(BigRat::from_i64(2), BigRat::from_i64(0));
    assert!(
        CURVE_5077A1.is_on_curve_q(&p1_5077)
            && CURVE_5077A1.is_on_curve_q(&p2_5077)
            && CURVE_5077A1.is_on_curve_q(&p3_5077)
    );
    let targets_5077 = vec![
        ("[2]P1", CURVE_5077A1.mul_q(&p1_5077, 2)),
        ("P1+P2", CURVE_5077A1.add_q(&p1_5077, &p2_5077)),
        ("P1+P3", CURVE_5077A1.add_q(&p1_5077, &p3_5077)),
        ("P1+P2+P3", CURVE_5077A1.add_q(&CURVE_5077A1.add_q(&p1_5077, &p2_5077), &p3_5077)),
    ];
    for (_, pt_q) in &targets_5077 {
        assert!(CURVE_5077A1.is_on_curve_q(pt_q));
    }
    for &(bits, p, n, short_e) in &primes_5077 {
        let (gx_m, gy_m) = CURVE_5077A1.reduce_point_q_to_min_fp(&p1_5077, p).unwrap();
        let g_short = CURVE_5077A1.min_to_short_fp(gx_m, gy_m, p);
        let thresh_bits = 0.5 * ((p as f64) / 2.0).log2();
        for (desc, pt_q) in &targets_5077 {
            let h_bits = match pt_q {
                PointQ::Affine(x, _) => x.naive_height_bits(),
                PointQ::Inf => 0.0,
            };
            let Some((xm, ym)) = CURVE_5077A1.reduce_point_q_to_min_fp(pt_q, p) else {
                continue;
            };
            let q_short = CURVE_5077A1.min_to_short_fp(xm, ym, p);
            let (lifted, rr) = try_global_rational_lift(&CURVE_5077A1, xm, ym, p);
            let exact_ok = match (lifted, pt_q) {
                (Some((u, v, _, _)), PointQ::Affine(xq, _)) => {
                    xq.num.to_i128_opt() == Some(u) && xq.den.to_i128_opt() == Some(v)
                }
                _ => false,
            };
            let lift_ops30 = 2 + 2 * rr.euclid_steps + 12;
            let rho = solve_pollard_rho_w16_neg(
                &short_e,
                g_short,
                q_short,
                n,
                cfg.rho_walk_width,
                rng_rho.next_u64(),
            );
            assert!(rho.verified, "5077a1 planted rho failed");
            let speedup = (rho.ops30 as f64) / (lift_ops30 as f64);
            if h_bits < 0.45 * (p as f64).log2() {
                tiny_total += 1;
                if exact_ok {
                    tiny_recovered += 1;
                    tiny_speedups.push(speedup);
                }
            }
            planted.push(PlantedControlRow {
                curve_label: "5077a1".to_string(),
                rank: 3,
                prime_bits: bits,
                p,
                n_order: n,
                target_desc: (*desc).to_string(),
                height_bits: h_bits,
                threshold_bits: thresh_bits,
                lift_recovered: exact_ok,
                lift_ops30,
                rho_verified: rho.verified,
                rho_ops30: rho.ops30,
                speedup_vs_rho: speedup,
            });
        }
    }

    tiny_speedups.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    let min_sp = tiny_speedups.first().copied().unwrap_or(0.0);
    let max_sp = tiny_speedups.last().copied().unwrap_or(0.0);
    let med_sp = if tiny_speedups.is_empty() {
        0.0
    } else {
        tiny_speedups[tiny_speedups.len() / 2]
    };

    Panel2Report {
        primes_37a1: primes_37.iter().map(|&(b, p, n, _)| (b, p, n)).collect(),
        height_sweep_37a1: sweep_rows,
        height_quad_c: quad_c,
        height_quad_d: quad_d,
        height_quad_r2: quad_r2,
        cliff_first_fail_k_16b: cliff16,
        cliff_first_fail_k_20b: cliff20,
        cliff_first_fail_k_24b: cliff24,
        planted_controls: planted,
        planted_tiny_total: tiny_total,
        planted_tiny_recovered: tiny_recovered,
        min_tiny_speedup: min_sp,
        max_tiny_speedup: max_sp,
        median_tiny_speedup: med_sp,
    }
}

// ============================================================================
// 10. Panels 3 & 4: 80-Curve BSD-Rank Cohort Audit & Live ECDLP Benchmarks
// ============================================================================

#[derive(Clone, Debug)]
pub struct CohortCurve {
    pub family: String,
    pub rank: i32, // 0, 1, 2, 3, or -1 for cold_random
    pub subgroup_bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub cofactor: u64,
    pub ap: i64,
    pub xp: f64,
    pub short_curve: ShortCurveFp,
    pub generator: PointFp,
    pub global_q: Option<GlobalCurveQ>,
}

pub fn harvest_80_curves(cfg: &SeedConfig) -> Vec<CohortCurve> {
    let mut rng = SplitMix64::new(cfg.panel3_curve_harvest);
    let mut out = Vec::with_capacity(80);
    let global_families = [CURVE_11A1, CURVE_37A1, CURVE_389A1, CURVE_5077A1];

    for gq in &global_families {
        let mut used = Vec::new();
        for &bits in &cfg.panel3_and_4_subgroup_bits {
            let (p, n, short_e, g) = harvest_prime_order_reduction(gq, bits, &mut rng, &used);
            used.push(p);
            let full_ord = n * gq.torsion_order;
            let ap = (p as i64) + 1 - (full_ord as i64);
            let xp = (ap as f64) / (2.0 * (p as f64).sqrt());
            out.push(CohortCurve {
                family: gq.label.to_string(),
                rank: gq.rank as i32,
                subgroup_bits: bits,
                p,
                n_order: n,
                cofactor: gq.torsion_order,
                ap,
                xp,
                short_curve: short_e,
                generator: g,
                global_q: Some(*gq),
            });
        }
    }

    // 5th family: cold_random prime-order E(F_p)
    let mut used_rand = Vec::new();
    for &bits in &cfg.panel3_and_4_subgroup_bits {
        let n_lo = 1u64 << (bits - 1);
        let n_hi = (1u64 << bits) - 1;
        let span = (n_hi - n_lo).max(16);
        let (p, n, short_e, g) = loop {
            let mut p = n_lo + rng.next_range(span);
            p |= 1;
            if p <= 5 || used_rand.contains(&p) || !is_prime_u64(p) {
                continue;
            }
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let short_e = ShortCurveFp { p, a, b };
            if !short_e.is_nonsingular() {
                continue;
            }
            let ord = short_e.count_points_bsgs();
            if ord < n_lo || ord > n_hi || !is_prime_u64(ord) {
                continue;
            }
            let g = short_e.random_point(&mut rng);
            if g != PointFp::Inf && short_e.mul(g, ord) == PointFp::Inf {
                break (p, ord, short_e, g);
            }
        };
        used_rand.push(p);
        let ap = (p as i64) + 1 - (n as i64);
        let xp = (ap as f64) / (2.0 * (p as f64).sqrt());
        out.push(CohortCurve {
            family: "cold_random".to_string(),
            rank: -1,
            subgroup_bits: bits,
            p,
            n_order: n,
            cofactor: 1,
            ap,
            xp,
            short_curve: short_e,
            generator: g,
            global_q: None,
        });
    }
    out
}

pub fn compute_roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
    let mut n_pos = 0.0f64;
    let mut n_neg = 0.0f64;
    for &(_, l) in &pairs {
        if l == 1 {
            n_pos += 1.0;
        } else {
            n_neg += 1.0;
        }
    }
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    // Average-rank Mann-Whitney U for exact tie handling
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-12 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, l) in &pairs[i..j] {
            if l == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) * 0.5) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information (bits) between continuous/discrete feature and binary label.
pub fn compute_mi_bc_bits(scores: &[f64], labels: &[u8], num_bins: usize) -> f64 {
    let n = scores.len();
    if n == 0 {
        return 0.0;
    }
    let mut sorted = scores.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    // Quantile cutpoints
    let mut cuts = Vec::with_capacity(num_bins - 1);
    for b in 1..num_bins {
        let idx = (b * n) / num_bins;
        cuts.push(sorted[idx.min(n - 1)]);
    }
    let mut counts = vec![[0usize; 2]; num_bins];
    let mut tot_y = [0usize; 2];
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        let mut bin = 0usize;
        for &c in &cuts {
            if s > c {
                bin += 1;
            }
        }
        let yi = (y & 1) as usize;
        counts[bin][yi] += 1;
        tot_y[yi] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0f64;
    let mut non_empty_x = 0usize;
    let mut non_empty_xy = 0usize;
    for row in &counts {
        let nx = row[0] + row[1];
        if nx > 0 {
            non_empty_x += 1;
        }
        for yi in 0..2 {
            let nxy = row[yi];
            if nxy > 0 {
                non_empty_xy += 1;
                let pxy = (nxy as f64) / nf;
                let px = (nx as f64) / nf;
                let py = (tot_y[yi] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let non_empty_y = usize::from(tot_y[0] > 0) + usize::from(tot_y[1] > 0);
    // Miller-Madow correction in bits: (|XY| - |X| - |Y| + 1) / (2 * N * ln 2)
    let df = (non_empty_xy as isize - non_empty_x as isize - non_empty_y as isize + 1).max(0) as f64;
    let bias = df / (2.0 * nf * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        0.0
    } else {
        sxy / (sxx * syy).sqrt()
    }
}

#[derive(Clone, Debug)]
pub struct FamilyColdLiftStats {
    pub family: String,
    pub rank: i32,
    pub targets_tested: usize,
    pub valid_lifts: usize,
    pub lift_rate: f64,
}

#[derive(Clone, Debug)]
pub struct LeakageMetricRow {
    pub feature: String,
    pub target_bit: String,
    pub auc: f64,
    pub mi_bc_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub total_curves: usize,
    pub total_cold_lift_targets: usize,
    pub total_cold_lifts: usize,
    pub overall_cold_lift_rate: f64,
    pub family_cold_lifts: Vec<FamilyColdLiftStats>,
    pub total_leakage_targets: usize,
    pub leakage_metrics: Vec<LeakageMetricRow>,
    pub max_abs_auc_dev: f64,
    pub max_mi_bc_bits: f64,
}

pub fn run_panel3(cfg: &SeedConfig, cohort: &[CohortCurve]) -> Panel3Report {
    let mut rng_lift = SplitMix64::new(cfg.panel3_cold_lifts);
    let mut rng_leak = SplitMix64::new(cfg.panel3_leakage_targets);

    // Panel 3A: 8,000 cold random targets (100/curve across 80 curves)
    let family_names = ["11a1", "37a1", "389a1", "5077a1", "cold_random"];
    let mut fam_tested: HashMap<&str, usize> = HashMap::new();
    let mut fam_lifts: HashMap<&str, usize> = HashMap::new();
    let mut fam_rank: HashMap<&str, i32> = HashMap::new();
    let mut total_tested = 0usize;
    let mut total_lifts = 0usize;

    for c in cohort {
        let fname = c.family.as_str();
        fam_rank.insert(fname, c.rank);
        for _ in 0..cfg.cold_lift_targets_per_curve {
            let k = 2 + rng_lift.next_range(c.n_order - 3);
            let q = c.short_curve.mul(c.generator, k);
            total_tested += 1;
            *fam_tested.entry(fname).or_insert(0) += 1;
            let lifted_ok = if let Some(gq) = &c.global_q {
                if let Some((xm, ym)) = gq.short_to_min_fp(q, c.p) {
                    let (lift, _) = try_global_rational_lift(gq, xm, ym, c.p);
                    lift.is_some()
                } else {
                    false
                }
            } else {
                // For cold_random, test rational lift onto its integer representative y^2 = x^3 + A*x + B
                let pseudo_q = GlobalCurveQ {
                    label: "cold_random",
                    rank: 0,
                    is_cm: false,
                    torsion_order: 1,
                    a2: 0,
                    a3: 0,
                    a4: c.short_curve.a as i64,
                    a6: c.short_curve.b as i64,
                    bad_primes: &[],
                };
                match q {
                    PointFp::Affine(x, y) => try_global_rational_lift(&pseudo_q, x, y, c.p).0.is_some(),
                    PointFp::Inf => false,
                }
            };
            if lifted_ok {
                total_lifts += 1;
                *fam_lifts.entry(fname).or_insert(0) += 1;
            }
        }
    }

    let mut family_cold_lifts = Vec::new();
    for &fname in &family_names {
        let t = *fam_tested.get(fname).unwrap_or(&0);
        let l = *fam_lifts.get(fname).unwrap_or(&0);
        family_cold_lifts.push(FamilyColdLiftStats {
            family: fname.to_string(),
            rank: *fam_rank.get(fname).unwrap_or(&-1),
            targets_tested: t,
            valid_lifts: l,
            lift_rate: (l as f64) / (t.max(1) as f64),
        });
    }

    // Panel 3B: 16,000 cold targets (200/curve across 80 curves)
    let total_leak = cohort.len() * cfg.leakage_targets_per_curve;
    let mut feat_rank = Vec::with_capacity(total_leak);
    let mut feat_xp = Vec::with_capacity(total_leak);
    let mut feat_abs_xp = Vec::with_capacity(total_leak);
    let mut feat_rr_bits = Vec::with_capacity(total_leak);
    let mut label_lsb = Vec::with_capacity(total_leak);
    let mut label_half = Vec::with_capacity(total_leak);

    for c in cohort {
        for _ in 0..cfg.leakage_targets_per_curve {
            let k = 2 + rng_leak.next_range(c.n_order - 3);
            let q = c.short_curve.mul(c.generator, k);
            let x_for_rr = if let Some(gq) = &c.global_q {
                gq.short_to_min_fp(q, c.p).map(|(x, _)| x).unwrap_or(0)
            } else {
                match q {
                    PointFp::Affine(x, _) => x,
                    PointFp::Inf => 0,
                }
            };
            let rr = rational_reconstruct(x_for_rr, c.p);
            feat_rank.push(c.rank as f64);
            feat_xp.push(c.xp);
            feat_abs_xp.push(c.xp.abs());
            feat_rr_bits.push(rr.min_conv_bits / (c.p as f64).log2());
            label_lsb.push((k & 1) as u8);
            label_half.push(u8::from(k > c.n_order / 2));
        }
    }

    let features: [(&str, &[f64]); 4] = [
        ("bsd_rank_r", &feat_rank),
        ("norm_trace_xp", &feat_xp),
        ("abs_trace_xp", &feat_abs_xp),
        ("rr_residual_bits_norm", &feat_rr_bits),
    ];
    let targets: [(&str, &[u8]); 2] = [("k_lsb", &label_lsb), ("k_upper_half", &label_half)];

    let mut leakage_metrics = Vec::new();
    let mut max_auc_dev = 0.0f64;
    let mut max_mi = 0.0f64;
    for &(fname, fvals) in &features {
        for &(tname, tvals) in &targets {
            let auc = compute_roc_auc(fvals, tvals);
            let mi = compute_mi_bc_bits(fvals, tvals, cfg.mi_bins);
            max_auc_dev = max_auc_dev.max((auc - 0.5).abs());
            max_mi = max_mi.max(mi);
            leakage_metrics.push(LeakageMetricRow {
                feature: fname.to_string(),
                target_bit: tname.to_string(),
                auc,
                mi_bc_bits: mi,
            });
        }
    }

    Panel3Report {
        total_curves: cohort.len(),
        total_cold_lift_targets: total_tested,
        total_cold_lifts: total_lifts,
        overall_cold_lift_rate: (total_lifts as f64) / (total_tested.max(1) as f64),
        family_cold_lifts,
        total_leakage_targets: total_leak,
        leakage_metrics,
        max_abs_auc_dev: max_auc_dev,
        max_mi_bc_bits: max_mi,
    }
}

#[derive(Clone, Debug)]
pub struct CurveBenchRow {
    pub family: String,
    pub rank: i32,
    pub subgroup_bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub xp: f64,
    pub rho_mean_gae: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_s: f64,
    pub rho_mean_ms: f64,
    pub rho_verified: usize,
    pub s3_gae: u64,
    pub s3_ops30: u64,
    pub s3_ms: f64,
    pub s3_verified: bool,
    pub s3_roots_verified: u64,
    pub rho_beats_s3: bool,
}

#[derive(Clone, Debug)]
pub struct FamilyBenchSummary {
    pub family: String,
    pub rank: i32,
    pub num_curves: usize,
    pub rho_solves: usize,
    pub rho_verified: usize,
    pub s3_solves: usize,
    pub s3_verified: usize,
    pub rho_gae_ols_slope: f64,
    pub rho_gae_ols_ci_lo: f64,
    pub rho_gae_ols_ci_hi: f64,
    pub rho_gae_ols_r2: f64,
    pub s3_ops30_ols_slope: f64,
    pub mean_s_rho: f64,
    pub std_s_rho: f64,
    pub ratio_vs_cold_random: f64,
    pub mean_s3_over_rho_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct PairwiseZRow {
    pub fam_a: String,
    pub fam_b: String,
    pub mean_a: f64,
    pub mean_b: f64,
    pub ratio_a_over_b: f64,
    pub welch_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub curve_rows: Vec<CurveBenchRow>,
    pub family_summaries: Vec<FamilyBenchSummary>,
    pub pairwise_z: Vec<PairwiseZRow>,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub total_s3_solves: usize,
    pub total_s3_verified: usize,
    pub total_s3_roots_verified: u64,
    pub rho_beats_s3_count: usize,
    pub max_abs_welch_z: f64,
    pub corr_rank_vs_s_rho: f64,
    pub corr_abs_xp_vs_s_rho: f64,
}

pub fn run_panel4(cfg: &SeedConfig, cohort: &[CohortCurve]) -> Panel4Report {
    let mut rng_rt = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_rw = SplitMix64::new(cfg.panel4_rho_walks);
    let mut rng_st = SplitMix64::new(cfg.panel4_s3_targets);
    let mut rng_sf = SplitMix64::new(cfg.panel4_s3_factor_base);

    let mut curve_rows = Vec::with_capacity(cohort.len());
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_s3_solves = 0usize;
    let mut total_s3_verified = 0usize;
    let mut total_s3_roots = 0u64;
    let mut rho_beats_s3_count = 0usize;

    // Per-family pooled per-solve S_rho values for Welch Z
    let mut fam_solve_s: HashMap<String, Vec<f64>> = HashMap::new();

    for c in cohort {
        let sqrt_n = (c.n_order as f64).sqrt();
        let mut gae_sum = 0.0;
        let mut ops_sum = 0.0;
        let mut ms_sum = 0.0;
        let mut ver_cnt = 0usize;
        for _ in 0..cfg.rho_seeds_per_curve {
            let k = 2 + rng_rt.next_range(c.n_order - 3);
            let q = c.short_curve.mul(c.generator, k);
            let res = solve_pollard_rho_w16_neg(
                &c.short_curve,
                c.generator,
                q,
                c.n_order,
                cfg.rho_walk_width,
                rng_rw.next_u64(),
            );
            assert!(res.verified && res.k_rec == k, "Panel 4 rho verification failed");
            total_rho_solves += 1;
            if res.verified {
                total_rho_verified += 1;
                ver_cnt += 1;
            }
            gae_sum += res.gae as f64;
            ops_sum += res.ops30 as f64;
            ms_sum += res.wall_ms;
            fam_solve_s
                .entry(c.family.clone())
                .or_default()
                .push((res.gae as f64) / sqrt_n);
        }
        let seeds_f = cfg.rho_seeds_per_curve as f64;
        let rho_mean_gae = gae_sum / seeds_f;
        let rho_mean_ops30 = ops_sum / seeds_f;
        let rho_mean_ms = ms_sum / seeds_f;
        let rho_mean_s = rho_mean_gae / sqrt_n;

        // m=2 Semaev S_3 IC solve
        let k_s3 = 2 + rng_st.next_range(c.n_order - 3);
        let q_s3 = c.short_curve.mul(c.generator, k_s3);
        let s3 = solve_s3_ic_m2(
            &c.short_curve,
            c.generator,
            q_s3,
            c.n_order,
            rng_sf.next_u64(),
        );
        assert!(s3.verified && s3.k_rec == k_s3, "Panel 4 S_3 IC verification failed");
        total_s3_solves += 1;
        if s3.verified {
            total_s3_verified += 1;
        }
        total_s3_roots += s3.s3_roots_verified;
        let beats = rho_mean_ops30 < (s3.ops30 as f64);
        if beats {
            rho_beats_s3_count += 1;
        }

        curve_rows.push(CurveBenchRow {
            family: c.family.clone(),
            rank: c.rank,
            subgroup_bits: c.subgroup_bits,
            p: c.p,
            n_order: c.n_order,
            xp: c.xp,
            rho_mean_gae,
            rho_mean_ops30,
            rho_mean_s,
            rho_mean_ms,
            rho_verified: ver_cnt,
            s3_gae: s3.gae,
            s3_ops30: s3.ops30,
            s3_ms: s3.wall_ms,
            s3_verified: s3.verified,
            s3_roots_verified: s3.s3_roots_verified,
            rho_beats_s3: beats,
        });
    }

    let family_order = [
        ("11a1", 0),
        ("37a1", 1),
        ("389a1", 2),
        ("5077a1", 3),
        ("cold_random", -1),
    ];

    let cold_vals = fam_solve_s.get("cold_random").unwrap();
    let cold_mean_s = cold_vals.iter().sum::<f64>() / (cold_vals.len() as f64);

    let mut family_summaries = Vec::new();
    for &(fname, rank) in &family_order {
        let rows: Vec<&CurveBenchRow> = curve_rows.iter().filter(|r| r.family == fname).collect();
        let xs: Vec<f64> = rows.iter().map(|r| (r.n_order as f64).log2()).collect();
        let ys_rho: Vec<f64> = rows.iter().map(|r| r.rho_mean_gae.log2()).collect();
        let ys_s3: Vec<f64> = rows.iter().map(|r| (r.s3_ops30 as f64).log2()).collect();
        let (slope, _, r2, ci_lo, ci_hi) = fit_ols(&xs, &ys_rho);
        let (s3_slope, _, _, _, _) = fit_ols(&xs, &ys_s3);

        let svals = fam_solve_s.get(fname).unwrap();
        let mean_s = svals.iter().sum::<f64>() / (svals.len() as f64);
        let var_s = svals
            .iter()
            .map(|&v| (v - mean_s) * (v - mean_s))
            .sum::<f64>()
            / ((svals.len() - 1) as f64);
        let mean_s3_over_rho = rows
            .iter()
            .map(|r| (r.s3_ops30 as f64) / r.rho_mean_ops30)
            .sum::<f64>()
            / (rows.len() as f64);

        family_summaries.push(FamilyBenchSummary {
            family: fname.to_string(),
            rank,
            num_curves: rows.len(),
            rho_solves: rows.len() * cfg.rho_seeds_per_curve,
            rho_verified: rows.iter().map(|r| r.rho_verified).sum(),
            s3_solves: rows.len(),
            s3_verified: rows.iter().filter(|r| r.s3_verified).count(),
            rho_gae_ols_slope: slope,
            rho_gae_ols_ci_lo: ci_lo,
            rho_gae_ols_ci_hi: ci_hi,
            rho_gae_ols_r2: r2,
            s3_ops30_ols_slope: s3_slope,
            mean_s_rho: mean_s,
            std_s_rho: var_s.sqrt(),
            ratio_vs_cold_random: mean_s / cold_mean_s,
            mean_s3_over_rho_ops30: mean_s3_over_rho,
        });
    }

    // All 10 pairwise Welch two-sample Z-scores across the 5 families (n = 64 solves/family)
    let mut pairwise_z = Vec::new();
    let mut max_abs_z = 0.0f64;
    for i in 0..family_order.len() {
        for j in (i + 1)..family_order.len() {
            let fa = family_order[i].0;
            let fb = family_order[j].0;
            let va = fam_solve_s.get(fa).unwrap();
            let vb = fam_solve_s.get(fb).unwrap();
            let ma = va.iter().sum::<f64>() / (va.len() as f64);
            let mb = vb.iter().sum::<f64>() / (vb.len() as f64);
            let vara = va.iter().map(|&x| (x - ma) * (x - ma)).sum::<f64>() / ((va.len() - 1) as f64);
            let varb = vb.iter().map(|&x| (x - mb) * (x - mb)).sum::<f64>() / ((vb.len() - 1) as f64);
            let se = (vara / (va.len() as f64) + varb / (vb.len() as f64)).sqrt();
            let z = (ma - mb) / se.max(1e-12);
            max_abs_z = max_abs_z.max(z.abs());
            pairwise_z.push(PairwiseZRow {
                fam_a: fa.to_string(),
                fam_b: fb.to_string(),
                mean_a: ma,
                mean_b: mb,
                ratio_a_over_b: ma / mb,
                welch_z: z,
            });
        }
    }

    // Correlations across the 64 global curves (rank vs S_rho) and all 80 curves (|x_p| vs S_rho)
    let ranks_global: Vec<f64> = curve_rows.iter().filter(|r| r.rank >= 0).map(|r| r.rank as f64).collect();
    let s_global: Vec<f64> = curve_rows.iter().filter(|r| r.rank >= 0).map(|r| r.rho_mean_s).collect();
    let abs_xp_all: Vec<f64> = curve_rows.iter().map(|r| r.xp.abs()).collect();
    let s_all: Vec<f64> = curve_rows.iter().map(|r| r.rho_mean_s).collect();

    Panel4Report {
        curve_rows,
        family_summaries,
        pairwise_z,
        total_rho_solves,
        total_rho_verified,
        total_s3_solves,
        total_s3_verified,
        total_s3_roots_verified: total_s3_roots,
        rho_beats_s3_count,
        max_abs_welch_z: max_abs_z,
        corr_rank_vs_s_rho: pearson_r(&ranks_global, &s_global),
        corr_abs_xp_vs_s_rho: pearson_r(&abs_xp_all, &s_all),
    }
}

// ============================================================================
// 11. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lmfdb_discriminants_and_bijection() {
        assert_eq!(CURVE_11A1.discriminant(), -161051);
        assert_eq!(CURVE_37A1.discriminant(), 37);
        assert_eq!(CURVE_389A1.discriminant(), 389);
        assert_eq!(CURVE_5077A1.discriminant(), 5077);

        let p = 1009u64;
        for c in &[CURVE_11A1, CURVE_37A1, CURVE_389A1, CURVE_5077A1] {
            let se = c.reduce_short(p);
            assert!(se.is_nonsingular());
            let mut rng = SplitMix64::new(42);
            for _ in 0..20 {
                let pt = se.random_point(&mut rng);
                let (xm, ym) = c.short_to_min_fp(pt, p).unwrap();
                assert!(c.is_on_min_fp(xm, ym, p));
                let back = c.min_to_short_fp(xm, ym, p);
                assert_eq!(back, pt);
            }
        }
    }

    #[test]
    fn test_f11_modularity_and_hecke() {
        let a = compute_f11_q_expansion(200);
        assert_eq!(a[1], 1);
        assert_eq!(a[2], -2);
        assert_eq!(a[3], -1);
        assert_eq!(a[4], 2);
        assert_eq!(a[5], 1);
        assert_eq!(a[7], -2);
        assert_eq!(a[11], 1);
        assert_eq!(a[13], 4);
        for &p in &sieve_primes(200) {
            if !CURVE_11A1.is_good_prime(p as u64) {
                continue;
            }
            let np = CURVE_11A1.reduce_short(p as u64).count_points_exact_legendre();
            assert_eq!(a[p], (p as i64) + 1 - (np as i64));
        }
    }

    #[test]
    fn test_bsgs_point_count_matches_legendre() {
        for &p in &[1511u64, 1523, 2003, 2503, 3001, 4001] {
            for c in &[CURVE_11A1, CURVE_37A1, CURVE_389A1, CURVE_5077A1] {
                let se = c.reduce_short(p);
                assert_eq!(se.count_points_bsgs(), se.count_points_exact_legendre());
            }
        }
    }

    #[test]
    fn test_bigint_mordell_weil_and_rational_reconstruction() {
        let p0 = PointQ::Affine(BigRat::from_i64(0), BigRat::from_i64(0));
        let p2 = CURVE_37A1.mul_q(&p0, 2);
        let p5 = CURVE_37A1.mul_q(&p0, 5);
        assert!(CURVE_37A1.is_on_curve_q(&p2));
        assert!(CURVE_37A1.is_on_curve_q(&p5));
        // On 37a1: [2](0,0) = (1, 0), [3](0,0) = (-1, -1), [4](0,0) = (2, -3), [5](0,0) = (1/4, -5/8)
        assert_eq!(p2, PointQ::Affine(BigRat::from_i64(1), BigRat::from_i64(0)));
        assert_eq!(
            p5,
            PointQ::Affine(
                BigRat::new(BigInt::from_i64(1), BigInt::from_i64(4)),
                BigRat::new(BigInt::from_i64(-5), BigInt::from_i64(8))
            )
        );
        let p = 65537u64;
        let (xm, ym) = CURVE_37A1.reduce_point_q_to_min_fp(&p5, p).unwrap();
        let (lifted, _) = try_global_rational_lift(&CURVE_37A1, xm, ym, p);
        assert_eq!(lifted, Some((1, 4, -5, 8)));
    }

    #[test]
    fn test_rho_and_s3_solvers_verified() {
        let mut rng = SplitMix64::new(123456);
        let (p, n, se, g) = harvest_prime_order_reduction(&CURVE_37A1, 14, &mut rng, &[]);
        let _ = p;
        let k = 4219u64 % n;
        let q = se.mul(g, k);
        let rho = solve_pollard_rho_w16_neg(&se, g, q, n, 16, 999);
        assert!(rho.verified && rho.k_rec == k);
        let s3 = solve_s3_ic_m2(&se, g, q, n, 888);
        assert!(s3.verified && s3.k_rec == k && s3.s3_roots_verified > 0);
    }

    #[test]
    fn test_roc_auc_and_mi_null_vs_signal() {
        let scores = vec![0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9];
        let labels = vec![0, 0, 0, 0, 1, 1, 1, 1];
        assert!((compute_roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let const_scores = vec![1.0; 8];
        assert!((compute_roc_auc(&const_scores, &labels) - 0.5).abs() < 1e-12);
        assert!(compute_mi_bc_bits(&const_scores, &labels, 4) < 1e-12);
    }
}
