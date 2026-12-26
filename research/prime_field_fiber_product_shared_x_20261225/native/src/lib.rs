#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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
        if bound <= 1 {
            return 0;
        }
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
            let j = self.next_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Seed manifest configuration loaded from `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1_anomalous_gen: u64,
    pub panel1_supersingular_gen: u64,
    pub panel1_target_curve_gen: u64,
    pub panel2_shared_x_sample: u64,
    pub panel2_mi_perm_null: u64,
    pub panel2_aux_rel_harvest: u64,
    pub panel2_jac_h_harvest: u64,
    pub panel2_pos_control: u64,
    pub panel3_sieve_trials: u64,
    pub panel3_rho_targets: u64,
    pub panel3_rho_walks: u64,
    pub bits_anomalous: Vec<u32>,
    pub bits_supersingular: Vec<u32>,
    pub max_shared_x_points_per_pair: usize,
    pub mi_moduli: Vec<usize>,
    pub mi_perm_replicates: usize,
    pub aux_relations_per_pair: usize,
    pub jac_h_divisors_per_pair: usize,
    pub pos_control_relations_per_pair: usize,
    pub m1_probe_trials: usize,
    pub m2_probe_trials: usize,
    pub m3_probe_trials: usize,
    pub e2e_max_trials: usize,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
}

impl Default for SeedsConfig {
    fn default() -> Self {
        Self {
            study_id: "PRIME-FIBER-PRODUCT-SHARED-X-20261225".to_string(),
            master_seed: 202_612_255_102,
            panel1_anomalous_gen: 202_612_255_111,
            panel1_supersingular_gen: 202_612_255_112,
            panel1_target_curve_gen: 202_612_255_113,
            panel2_shared_x_sample: 202_612_255_121,
            panel2_mi_perm_null: 202_612_255_122,
            panel2_aux_rel_harvest: 202_612_255_123,
            panel2_jac_h_harvest: 202_612_255_124,
            panel2_pos_control: 202_612_255_125,
            panel3_sieve_trials: 202_612_255_131,
            panel3_rho_targets: 202_612_255_132,
            panel3_rho_walks: 202_612_255_133,
            bits_anomalous: vec![12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 16, 16, 17, 17, 18],
            bits_supersingular: vec![12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 16, 16, 17, 17, 18],
            max_shared_x_points_per_pair: 1000,
            mi_moduli: vec![2, 3, 4, 8],
            mi_perm_replicates: 20,
            aux_relations_per_pair: 2000,
            jac_h_divisors_per_pair: 1000,
            pos_control_relations_per_pair: 500,
            m1_probe_trials: 4000,
            m2_probe_trials: 2000,
            m3_probe_trials: 1000,
            e2e_max_trials: 250_000,
            rho_walk_width: 16,
            rho_targets_per_curve: 4,
        }
    }
}

fn parse_u64_field(json: &str, key: &str) -> Option<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle)?;
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().ok()
}

fn parse_u32_array_field(json: &str, key: &str) -> Option<Vec<u32>> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle)?;
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[')?;
    let rb = rest[lb..].find(']')?;
    let body = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(t.parse::<u32>().ok()?);
        }
    }
    Some(out)
}

impl SeedsConfig {
    pub fn from_json_str(json: &str) -> Self {
        let mut cfg = Self::default();
        if let Some(v) = parse_u64_field(json, "master_seed") {
            cfg.master_seed = v;
        }
        if let Some(v) = parse_u64_field(json, "panel1_anomalous_gen") {
            cfg.panel1_anomalous_gen = v;
        }
        if let Some(v) = parse_u64_field(json, "panel1_supersingular_gen") {
            cfg.panel1_supersingular_gen = v;
        }
        if let Some(v) = parse_u64_field(json, "panel1_target_curve_gen") {
            cfg.panel1_target_curve_gen = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2_shared_x_sample") {
            cfg.panel2_shared_x_sample = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2_mi_perm_null") {
            cfg.panel2_mi_perm_null = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2_aux_rel_harvest") {
            cfg.panel2_aux_rel_harvest = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2_jac_h_harvest") {
            cfg.panel2_jac_h_harvest = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2_pos_control") {
            cfg.panel2_pos_control = v;
        }
        if let Some(v) = parse_u64_field(json, "panel3_sieve_trials") {
            cfg.panel3_sieve_trials = v;
        }
        if let Some(v) = parse_u64_field(json, "panel3_rho_targets") {
            cfg.panel3_rho_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel3_rho_walks") {
            cfg.panel3_rho_walks = v;
        }
        if let Some(v) = parse_u32_array_field(json, "anomalous") {
            cfg.bits_anomalous = v;
        }
        if let Some(v) = parse_u32_array_field(json, "supersingular") {
            cfg.bits_supersingular = v;
        }
        if let Some(v) = parse_u64_field(json, "max_shared_x_points_per_pair") {
            cfg.max_shared_x_points_per_pair = v as usize;
        }
        if let Some(v) = parse_u32_array_field(json, "mi_moduli") {
            cfg.mi_moduli = v.into_iter().map(|x| x as usize).collect();
        }
        if let Some(v) = parse_u64_field(json, "mi_perm_replicates") {
            cfg.mi_perm_replicates = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "aux_relations_per_pair") {
            cfg.aux_relations_per_pair = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "jac_h_divisors_per_pair") {
            cfg.jac_h_divisors_per_pair = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "pos_control_relations_per_pair") {
            cfg.pos_control_relations_per_pair = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "m1_probe_trials") {
            cfg.m1_probe_trials = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "m2_probe_trials") {
            cfg.m2_probe_trials = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "m3_probe_trials") {
            cfg.m3_probe_trials = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "e2e_max_trials") {
            cfg.e2e_max_trials = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "rho_walk_width") {
            cfg.rho_walk_width = v as usize;
        }
        if let Some(v) = parse_u64_field(json, "rho_targets_per_curve") {
            cfg.rho_targets_per_curve = v as usize;
        }
        cfg
    }
}

// ============================================================================
// Prime & Field Arithmetic
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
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

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = (a % m) as i128;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a);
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

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
    let a = (a % m) as i128;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a);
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
    Some(t as u128)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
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
    while (d & 1) == 0 {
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

/// Exact Legendre symbol `(a / p)` for odd prime `p`.
#[inline]
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    // Fast Jacobi symbol (identical to Legendre for odd prime p).
    let mut n = p;
    let mut k = a;
    let mut t = 1i8;
    while k != 0 {
        while (k & 1) == 0 {
            k >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut k, &mut n);
        if (k & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        k %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Canonical Tonelli-Shanks square root returning `y <= (p - 1) / 2`.
pub fn sqrt_mod_canonical(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    let y = if (p & 3) == 3 {
        mod_pow(a, (p + 1) >> 2, p)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while legendre(z, p) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = mod_pow(z, q, p);
        let mut t = mod_pow(a, q, p);
        let mut r = mod_pow(a, (q + 1) >> 1, p);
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
        r
    };
    let canon = y.min(p - y);
    debug_assert_eq!(mod_mul(canon, canon, p), a);
    Some(canon)
}

/// Exact polynomial GCD over `F_p[x]`: checks `gcd(x^3 + a1 x + b1, x^3 + a2 x + b2) == 1`.
pub fn poly_gcd_cubics_is_one(a1: u64, b1: u64, a2: u64, b2: u64, p: u64) -> bool {
    fn trim(v: &mut Vec<u64>) {
        while v.last() == Some(&0) {
            v.pop();
        }
    }
    fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
        trim(&mut a);
        let db = b.len() - 1;
        let inv_lc = mod_inv(b[db], p).expect("nonzero leading coeff");
        while a.len() >= b.len() {
            let shift = a.len() - b.len();
            let factor = mod_mul(*a.last().unwrap(), inv_lc, p);
            for (i, &bi) in b.iter().enumerate() {
                let sub = mod_mul(factor, bi, p);
                a[shift + i] = mod_sub(a[shift + i], sub, p);
            }
            trim(&mut a);
        }
        a
    }
    let mut u = vec![b1 % p, a1 % p, 0, 1];
    let mut v = vec![b2 % p, a2 % p, 0, 1];
    trim(&mut u);
    trim(&mut v);
    while !v.is_empty() {
        let r = poly_rem(u, &v, p);
        u = v;
        v = r;
    }
    u.len() == 1
}

/// Quadratic extension `F_{p^2} = F_p[i]/(i^2 + 1)` for `p == 3 mod 4`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { re: 0, im: 0 };
    pub const ONE: Self = Self { re: 1, im: 0 };

    pub fn new(re: u64, im: u64, p: u64) -> Self {
        Self {
            re: re % p,
            im: im % p,
        }
    }

    pub fn add(self, other: Self, p: u64) -> Self {
        Self {
            re: mod_add(self.re, other.re, p),
            im: mod_add(self.im, other.im, p),
        }
    }

    pub fn sub(self, other: Self, p: u64) -> Self {
        Self {
            re: mod_sub(self.re, other.re, p),
            im: mod_sub(self.im, other.im, p),
        }
    }

    pub fn mul(self, other: Self, p: u64) -> Self {
        let ac = mod_mul(self.re, other.re, p);
        let bd = mod_mul(self.im, other.im, p);
        let ad = mod_mul(self.re, other.im, p);
        let bc = mod_mul(self.im, other.re, p);
        Self {
            re: mod_sub(ac, bd, p),
            im: mod_add(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64) -> Self {
        let a2 = mod_mul(self.re, self.re, p);
        let b2 = mod_mul(self.im, self.im, p);
        let ab = mod_mul(self.re, self.im, p);
        Self {
            re: mod_sub(a2, b2, p),
            im: mod_add(ab, ab, p),
        }
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            re: self.re,
            im: if self.im == 0 { 0 } else { p - self.im },
        }
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let norm = mod_add(mod_mul(self.re, self.re, p), mod_mul(self.im, self.im, p), p);
        let inv_norm = mod_inv(norm, p)?;
        let c = self.conj(p);
        Some(Self {
            re: mod_mul(c.re, inv_norm, p),
            im: mod_mul(c.im, inv_norm, p),
        })
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        acc
    }
}

// ============================================================================
// Short Weierstrass Elliptic Curves over F_p
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Self = Self {
        inf: true,
        x: 0,
        y: 0,
    };

    pub fn affine(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

impl Curve {
    pub fn eval_rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_smooth(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let d = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        d != 0
    }

    pub fn j_invariant(&self) -> Option<u64> {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let denom = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        let inv_d = mod_inv(denom, self.p)?;
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        Some(mod_mul(num, inv_d, self.p))
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        mod_mul(pt.y, pt.y, self.p) == self.eval_rhs(pt.x)
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, self.p - pt.y)
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
        let den = mod_add(pt.y, pt.y, self.p);
        let inv_den = match mod_inv(den, self.p) {
            Some(v) => v,
            None => return Point::INF,
        };
        let lam = mod_mul(num, inv_den, self.p);
        let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(pt.x, pt.x, self.p), self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(pt.x, x3, self.p), self.p), pt.y, self.p);
        Point::affine(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            }
            return Point::INF;
        }
        let dy = mod_sub(p2.y, p1.y, self.p);
        let dx = mod_sub(p2.x, p1.x, self.p);
        let inv_dx = match mod_inv(dx, self.p) {
            Some(v) => v,
            None => return Point::INF,
        };
        let lam = mod_mul(dy, inv_dx, self.p);
        let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(p1.x, p2.x, self.p), self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
        Point::affine(x3, y3)
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn scalar_mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    pub fn find_affine_point(&self, start_x: u64) -> Point {
        for off in 0..self.p {
            let x = (start_x + off) % self.p;
            let rhs = self.eval_rhs(x);
            if let Some(y) = sqrt_mod_canonical(rhs, self.p) {
                if y != 0 {
                    return Point::affine(x, y);
                }
            }
        }
        panic!("no non-2-torsion affine point on curve");
    }

    /// Exact affine + infinity point count via exhaustive Legendre sum over all `x in F_p`.
    pub fn exact_point_count(&self) -> u64 {
        let mut sum: i64 = 0;
        for x in 0..self.p {
            sum += i64::from(legendre(self.eval_rhs(x), self.p));
        }
        (self.p as i64 + 1 + sum) as u64
    }

    /// Fast BSGS check returning `Some(N)` if `#E(F_p) = N` is strictly prime (for `p >= 37`).
    pub fn fast_prime_order(&self, rng: &mut SplitMix64) -> Option<u64> {
        let pt = self.find_affine_point(rng.next_range(self.p));
        let bound = (2.0 * (self.p as f64).sqrt()).ceil() as u64 + 1;
        let lo = (self.p + 1).saturating_sub(bound);
        let hi = self.p + 1 + bound;
        let m = ((hi - lo) as f64).sqrt().ceil() as u64 + 1;

        let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::INF;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let step = cur; // +[m]P
        let mut gamma = self.scalar_mul(pt, lo);
        let mut found: Option<u64> = None;
        let max_i = (hi - lo) / m + 2;
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&self.neg(gamma)) {
                let cand = lo + i * m + j;
                if cand >= lo
                    && cand <= hi
                    && is_prime_u64(cand)
                    && self.scalar_mul(pt, cand).inf
                {
                    if found.is_some() && found != Some(cand) {
                        return None;
                    }
                    found = Some(cand);
                }
            }
            gamma = self.add(gamma, step);
        }
        found
    }
}

// ============================================================================
// Weak-Curve Oracles: Smart-Satoh-Araki (Anomalous) & MOV Tate Pairing (SS)
// ============================================================================

/// Renes-Costello-Batina (2016) Algorithm 1 complete projective addition over `Z / p^2 Z`.
#[derive(Clone, Copy, Debug)]
struct ProjP2 {
    x: u128,
    y: u128,
    z: u128,
}

#[inline]
fn add_p2(a: u128, b: u128, p2: u128) -> u128 {
    let s = a + b;
    if s >= p2 { s - p2 } else { s }
}

#[inline]
fn sub_p2(a: u128, b: u128, p2: u128) -> u128 {
    if a >= b { a - b } else { p2 - (b - a) }
}

#[inline]
fn mul_p2(a: u128, b: u128, p2: u128) -> u128 {
    (a * b) % p2
}

fn rcb_add_p2(p1: ProjP2, p2_pt: ProjP2, a: u128, b3: u128, m: u128) -> ProjP2 {
    let t0 = mul_p2(p1.x, p2_pt.x, m);
    let t1 = mul_p2(p1.y, p2_pt.y, m);
    let t2 = mul_p2(p1.z, p2_pt.z, m);

    let t3a = add_p2(p1.x, p1.y, m);
    let t4a = add_p2(p2_pt.x, p2_pt.y, m);
    let t3 = sub_p2(mul_p2(t3a, t4a, m), add_p2(t0, t1, m), m);

    let t4b = add_p2(p1.x, p1.z, m);
    let t5b = add_p2(p2_pt.x, p2_pt.z, m);
    let t4 = sub_p2(mul_p2(t4b, t5b, m), add_p2(t0, t2, m), m);

    let t5c = add_p2(p1.y, p1.z, m);
    let x3c = add_p2(p2_pt.y, p2_pt.z, m);
    let t5 = sub_p2(mul_p2(t5c, x3c, m), add_p2(t1, t2, m), m);

    let z3a = add_p2(mul_p2(b3, t2, m), mul_p2(a, t4, m), m);
    let x3 = sub_p2(t1, z3a, m);
    let z3 = add_p2(t1, z3a, m);
    let mut y3 = mul_p2(x3, z3, m);

    let t1_3 = add_p2(add_p2(t0, t0, m), t0, m);
    let t2_a = mul_p2(a, t2, m);
    let t4_b3 = mul_p2(b3, t4, m);
    let t1_new = add_p2(t1_3, t2_a, m);
    let t2_new = mul_p2(a, sub_p2(t0, t2_a, m), m);
    let t4_new = add_p2(t4_b3, t2_new, m);
    let t0_y = mul_p2(t1_new, t4_new, m);
    y3 = add_p2(y3, t0_y, m);

    let x3_out = sub_p2(mul_p2(t3, x3, m), mul_p2(t5, t4_new, m), m);
    let z3_out = add_p2(mul_p2(t5, z3, m), mul_p2(t3, t1_new, m), m);

    ProjP2 {
        x: x3_out,
        y: y3,
        z: z3_out,
    }
}

fn rcb_scalar_mul_p2(pt: ProjP2, mut k: u64, a: u128, b3: u128, m: u128) -> ProjP2 {
    let mut acc = ProjP2 { x: 0, y: 1, z: 0 };
    let mut base = pt;
    while k > 0 {
        if (k & 1) == 1 {
            acc = rcb_add_p2(acc, base, a, b3, m);
        }
        base = rcb_add_p2(base, base, a, b3, m);
        k >>= 1;
    }
    acc
}

#[derive(Clone, Debug)]
pub struct SsaOracle {
    pub curve: Curve,
    pub gen: Point,
    pub a_lift: u128,
    pub b_lift: u128,
    pub b3_lift: u128,
    pub p2: u128,
    pub inv_psi_gen: u64,
}

impl SsaOracle {
    pub fn new(curve: Curve, gen: Point) -> Self {
        let p = curve.p as u128;
        let p2 = p * p;
        let a_lift = curve.a as u128;
        for shift in 0u128..8 {
            let b_lift = (curve.b as u128 + shift * p) % p2;
            let b3_lift = (3 * b_lift) % p2;
            let oracle = Self {
                curve,
                gen,
                a_lift,
                b_lift,
                b3_lift,
                p2,
                inv_psi_gen: 1,
            };
            let psi_g = oracle.psi_p(gen);
            if psi_g != 0 {
                let inv_psi_gen = mod_inv(psi_g, curve.p).expect("nonzero psi_p(G)");
                return Self {
                    inv_psi_gen,
                    ..oracle
                };
            }
        }
        panic!("failed to find non-canonical Z/p^2Z lift for anomalous curve");
    }

    fn hensel_lift(&self, pt: Point) -> ProjP2 {
        let x = pt.x as u128;
        let y0 = pt.y as u128;
        let rhs = add_p2(
            add_p2(mul_p2(mul_p2(x, x, self.p2), x, self.p2), mul_p2(self.a_lift, x, self.p2), self.p2),
            self.b_lift,
            self.p2,
        );
        let y0_sq = mul_p2(y0, y0, self.p2);
        let diff = sub_p2(rhs, y0_sq, self.p2);
        let two_y0 = add_p2(y0, y0, self.p2);
        let inv_2y = mod_inv_u128(two_y0, self.p2).expect("2*y0 invertible mod p^2");
        let y_lift = add_p2(y0, mul_p2(diff, inv_2y, self.p2), self.p2);
        debug_assert_eq!(mul_p2(y_lift, y_lift, self.p2), rhs);
        ProjP2 {
            x,
            y: y_lift,
            z: 1,
        }
    }

    fn psi_p(&self, pt: Point) -> u64 {
        if pt.inf {
            return 0;
        }
        let p = self.curve.p as u128;
        let lifted = self.hensel_lift(pt);
        let p_times = rcb_scalar_mul_p2(lifted, self.curve.p, self.a_lift, self.b3_lift, self.p2);
        assert_eq!(p_times.x % p, 0, "p*R must reduce to O mod p");
        assert_eq!(p_times.z % p, 0, "p*R z-coord must vanish mod p");
        let inv_y = mod_inv_u128(p_times.y, self.p2).expect("Y invertible mod p^2");
        let neg_x = sub_p2(0, p_times.x, self.p2);
        let ratio = mul_p2(neg_x, inv_y, self.p2);
        assert_eq!(ratio % p, 0, "formal group parameter t = -X/Y must be divisible by p");
        ((ratio / p) % p) as u64
    }

    /// 1-query exact Smart-Satoh-Araki discrete log `k in [0, p - 1]` with `[k]G == R`.
    pub fn dlog(&self, pt: Point) -> u64 {
        if pt.inf {
            return 0;
        }
        let psi_r = self.psi_p(pt);
        mod_mul(psi_r, self.inv_psi_gen, self.curve.p)
    }
}

/// MOV modified reduced Tate pairing oracle on supersingular `E_aux: y^2 = x^3 - x` (`p == 3 mod 4`, `p + 1 = 4q`).
#[derive(Clone, Debug)]
pub struct MovOracle {
    pub curve: Curve,
    pub q: u64,
    pub gen_q: Point,
    pub pairing_gen: Fp2,
    pub bsgs_m: u64,
    pub baby: HashMap<Fp2, u64>,
    pub giant_step: Fp2,
}

impl MovOracle {
    /// Unconditionally denominator-eliminated modified Tate pairing `e_q(P, phi(Q))` in `mu_q subset F_{p^2}^*`.
    pub fn modified_tate_pairing(curve: Curve, q: u64, p_pt: Point, q_pt: Point) -> Fp2 {
        let p = curve.p;
        if p_pt.inf || q_pt.inf || q_pt.y == 0 {
            return Fp2::ONE;
        }
        let neg_xq = if q_pt.x == 0 { 0 } else { p - q_pt.x };
        let yq = q_pt.y;

        let bit_len = 64 - q.leading_zeros();
        let mut t = p_pt;
        let mut f = Fp2::ONE;

        for bit_idx in (0..bit_len - 1).rev() {
            // Double T: tangent line l_{T,T} evaluated at phi(Q) = (-x_Q, i*y_Q).
            let x2 = mod_mul(t.x, t.x, p);
            let num = mod_add(mod_mul(3, x2, p), curve.a, p);
            let den = mod_add(t.y, t.y, p);
            let lam = mod_mul(num, mod_inv(den, p).expect("2*y_T != 0"), p);
            let dx = mod_sub(neg_xq, t.x, p);
            let re_part = mod_sub(0, mod_add(t.y, mod_mul(lam, dx, p), p), p);
            let line = Fp2::new(re_part, yq, p);
            f = f.sq(p).mul(line, p);
            t = curve.double(t);

            if ((q >> bit_idx) & 1) == 1 {
                if !t.inf && t.x == p_pt.x && t.y != p_pt.y {
                    // T == -P (final step): chord line is vertical (in F_p^*), killed by final exp.
                    t = Point::INF;
                } else {
                    let dy = mod_sub(p_pt.y, t.y, p);
                    let dx_tp = mod_sub(p_pt.x, t.x, p);
                    let lam_a = mod_mul(dy, mod_inv(dx_tp, p).expect("x_P != x_T"), p);
                    let dx_q = mod_sub(neg_xq, t.x, p);
                    let re_a = mod_sub(0, mod_add(t.y, mod_mul(lam_a, dx_q, p), p), p);
                    let line_a = Fp2::new(re_a, yq, p);
                    f = f.mul(line_a, p);
                    t = curve.add(t, p_pt);
                }
            }
        }
        debug_assert!(t.inf, "Miller loop must end at O");
        // Final exponentiation: (p^2 - 1) / q = 4 * (p - 1).
        // f^(p - 1) = conj(f) * inv(f), then raise to 4th power.
        let f_inv = f.inv(p).expect("Miller output nonzero");
        let f_pm1 = f.conj(p).mul(f_inv, p);
        f_pm1.sq(p).sq(p)
    }

    pub fn new(curve: Curve, q: u64, gen_q: Point) -> Self {
        let p = curve.p;
        let pairing_gen = Self::modified_tate_pairing(curve, q, gen_q, gen_q);
        assert_ne!(pairing_gen, Fp2::ONE, "MOV pairing must be non-degenerate on G_q");
        assert_eq!(pairing_gen.pow(q, p), Fp2::ONE, "MOV pairing image must have order q");

        let bsgs_m = (q as f64).sqrt().ceil() as u64 + 1;
        let mut baby = HashMap::with_capacity(bsgs_m as usize + 1);
        let mut cur = Fp2::ONE;
        for j in 0..bsgs_m {
            baby.insert(cur, j);
            cur = cur.mul(pairing_gen, p);
        }
        let giant_step = cur.inv(p).expect("giant step invertible");
        Self {
            curve,
            q,
            gen_q,
            pairing_gen,
            bsgs_m,
            baby,
            giant_step,
        }
    }

    /// Exact full group decomposition `R = T_2 + [k_q] G_q`, returning `(t2_id, t2_point, k_q)`.
    pub fn decompose_and_dlog(&self, r_pt: Point) -> (u8, Point, u64) {
        let t2 = self.curve.scalar_mul(r_pt, self.q);
        let t2_id = if t2.inf {
            0
        } else if t2.x == 0 {
            1
        } else if t2.x == 1 {
            2
        } else {
            3
        };
        let s_pt = self.curve.sub(r_pt, t2);
        if s_pt.inf {
            return (t2_id, t2, 0);
        }
        let target = Self::modified_tate_pairing(self.curve, self.q, self.gen_q, s_pt);
        let mut gamma = target;
        let max_i = self.q / self.bsgs_m + 2;
        for i in 0..=max_i {
            if let Some(&j) = self.baby.get(&gamma) {
                let k = i * self.bsgs_m + j;
                if k < self.q {
                    return (t2_id, t2, k);
                }
            }
            gamma = gamma.mul(self.giant_step, self.curve.p);
        }
        panic!("MOV BSGS failed to recover discrete log in mu_q");
    }
}

// ============================================================================
// Curve Pair Corpus Generation
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AuxFamily {
    Anomalous,
    Supersingular,
}

impl AuxFamily {
    pub fn as_str(&self) -> &'static str {
        match self {
            AuxFamily::Anomalous => "anomalous",
            AuxFamily::Supersingular => "supersingular",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CurvePair {
    pub pair_id: usize,
    pub family: AuxFamily,
    pub bits: u32,
    pub p: u64,
    pub e_target: Curve,
    pub n_target: u64,
    pub gen_target: Point,
    pub e_aux: Curve,
    pub n_aux: u64,
    pub aux_cyclic_order: u64,
    pub gen_aux: Point,
    pub cm_discriminant: i64,
}

fn find_anomalous_curve_for_prime(p: u64, j_raw: i128) -> Option<Curve> {
    let p_i = p as i128;
    let j_mod = ((j_raw % p_i) + p_i) % p_i;
    let j_p = j_mod as u64;
    if j_p == 0 || j_p == 1728 % p {
        return None;
    }
    let denom = mod_sub(1728 % p, j_p, p);
    let inv_d = mod_inv(denom, p)?;
    let k = mod_mul(j_p, inv_d, p);
    let a0 = mod_mul(3, k, p);
    let b0 = mod_mul(2, k, p);
    let c0 = Curve { p, a: a0, b: b0 };
    if !c0.is_smooth() {
        return None;
    }
    let pt0 = c0.find_affine_point(1);
    if c0.scalar_mul(pt0, p).inf && c0.exact_point_count() == p {
        return Some(c0);
    }
    // Quadratic twist by least non-residue d.
    let mut d = 2u64;
    while legendre(d, p) != -1 {
        d += 1;
    }
    let d2 = mod_mul(d, d, p);
    let d3 = mod_mul(d2, d, p);
    let c1 = Curve {
        p,
        a: mod_mul(a0, d2, p),
        b: mod_mul(b0, d3, p),
    };
    if !c1.is_smooth() {
        return None;
    }
    let pt1 = c1.find_affine_point(1);
    if c1.scalar_mul(pt1, p).inf && c1.exact_point_count() == p {
        return Some(c1);
    }
    None
}

fn generate_target_curve(
    p: u64,
    e_aux: Curve,
    n_aux: u64,
    rng: &mut SplitMix64,
) -> (Curve, u64, Point) {
    for _ in 0..50_000 {
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        let c = Curve { p, a, b };
        if !c.is_smooth() {
            continue;
        }
        let j = match c.j_invariant() {
            Some(v) => v,
            None => continue,
        };
        if j == 0 || j == 1728 % p {
            continue;
        }
        if !poly_gcd_cubics_is_one(c.a, c.b, e_aux.a, e_aux.b, p) {
            continue;
        }
        if let Some(n) = c.fast_prime_order(rng) {
            if n != p && gcd_u64(n, n_aux) == 1 {
                let g = c.find_affine_point(1 + rng.next_range(p - 1));
                if !g.inf && c.scalar_mul(g, n).inf {
                    return (c, n, g);
                }
            }
        }
    }
    panic!("failed to generate prime-order target curve for p = {p}");
}

pub fn generate_corpus(cfg: &SeedsConfig) -> Vec<CurvePair> {
    let mut rng_anom = SplitMix64::new(cfg.panel1_anomalous_gen);
    let mut rng_ss = SplitMix64::new(cfg.panel1_supersingular_gen);
    let mut rng_tgt = SplitMix64::new(cfg.panel1_target_curve_gen);

    let cm_table: [(i64, i128); 5] = [
        (-7, -3_375),
        (-11, -32_768),
        (-19, -884_736),
        (-43, -884_736_000),
        (-67, -147_197_952_000),
    ];

    let mut used_primes: HashSet<u64> = HashSet::new();
    let mut pairs = Vec::with_capacity(cfg.bits_anomalous.len() + cfg.bits_supersingular.len());
    let mut next_id = 0usize;

    // Family A: 16 Prime-Order E x Anomalous E_aux pairs
    for (idx, &bits) in cfg.bits_anomalous.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let mut chosen: Option<(u64, Curve, i64)> = None;
        for attempt in 0..cm_table.len() {
            let (disc, j_raw) = cm_table[(idx + attempt) % cm_table.len()];
            let abs_d = (-disc) as u64;
            let v_min = (((4 * lo).saturating_sub(1)) as f64 / (abs_d as f64))
                .sqrt()
                .ceil() as u64;
            let v_max = (((4 * hi).saturating_sub(1)) as f64 / (abs_d as f64))
                .sqrt()
                .floor() as u64;
            let mut cands = Vec::new();
            let mut v = if (v_min & 1) == 0 { v_min + 1 } else { v_min };
            while v <= v_max {
                let num = 1u128 + (abs_d as u128) * (v as u128) * (v as u128);
                if num.is_multiple_of(4) {
                    let p = (num / 4) as u64;
                    if p >= lo && p <= hi && is_prime_u64(p) && !used_primes.contains(&p) {
                        cands.push(p);
                    }
                }
                v += 2;
            }
            rng_anom.shuffle(&mut cands);
            for p in cands {
                if let Some(c_aux) = find_anomalous_curve_for_prime(p, j_raw) {
                    chosen = Some((p, c_aux, disc));
                    break;
                }
            }
            if chosen.is_some() {
                break;
            }
        }
        let (p, e_aux, disc) = chosen.expect("found anomalous prime and curve");
        used_primes.insert(p);
        let gen_aux = e_aux.find_affine_point(1 + rng_anom.next_range(p - 1));
        let (e_target, n_target, gen_target) =
            generate_target_curve(p, e_aux, p, &mut rng_tgt);
        pairs.push(CurvePair {
            pair_id: next_id,
            family: AuxFamily::Anomalous,
            bits,
            p,
            e_target,
            n_target,
            gen_target,
            e_aux,
            n_aux: p,
            aux_cyclic_order: p,
            gen_aux,
            cm_discriminant: disc,
        });
        next_id += 1;
    }

    // Family B: 16 Prime-Order E x Supersingular k=2 E_aux (y^2 = x^3 - x, p == 3 mod 4, p+1 = 4q)
    for &bits in &cfg.bits_supersingular {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let mut p_chosen = None;
        for _ in 0..50_000 {
            let span = hi - lo + 1;
            let mut p = lo + rng_ss.next_range(span);
            p |= 3; // force p == 3 mod 4
            if p > hi {
                p -= 4;
            }
            if p < lo || used_primes.contains(&p) || !is_prime_u64(p) {
                continue;
            }
            let q = (p + 1) / 4;
            if q > 3 && is_prime_u64(q) {
                p_chosen = Some((p, q));
                break;
            }
        }
        let (p, q) = p_chosen.expect("found supersingular p = 4q - 1");
        used_primes.insert(p);
        let e_aux = Curve { p, a: p - 1, b: 0 };
        // Find generator of prime-order-q subgroup E_aux[q] = 2 E_aux(F_p).
        let mut gen_aux = Point::INF;
        for _ in 0..1000 {
            let pt = e_aux.find_affine_point(1 + rng_ss.next_range(p - 1));
            let gq = e_aux.double(pt);
            if !gq.inf && e_aux.scalar_mul(gq, q).inf {
                gen_aux = gq;
                break;
            }
        }
        assert!(!gen_aux.inf, "found order-q generator on supersingular E_aux");
        let (e_target, n_target, gen_target) =
            generate_target_curve(p, e_aux, p + 1, &mut rng_tgt);
        pairs.push(CurvePair {
            pair_id: next_id,
            family: AuxFamily::Supersingular,
            bits,
            p,
            e_target,
            n_target,
            gen_target,
            e_aux,
            n_aux: p + 1,
            aux_cyclic_order: q,
            gen_aux,
            cm_discriminant: -4,
        });
        next_id += 1;
    }

    pairs
}

// ============================================================================
// Panel 1: Exact Kani-Rosen V_4 Point-Count & Weak-Curve Oracle Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1PairResult {
    pub pair_id: usize,
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub a1: u64,
    pub b1: u64,
    pub n_target: u64,
    pub a2: u64,
    pub b2: u64,
    pub n_aux: u64,
    pub aux_cyclic_order: u64,
    pub gcd_f1_f2_is_one: bool,
    pub e_aff: u64,
    pub e_aux_aff: u64,
    pub h_aff: u64,
    pub c_aff: u64,
    pub e_proj: u64,
    pub e_aux_proj: u64,
    pub h_proj: u64,
    pub c_proj: u64,
    pub kani_rosen_exact: bool,
    pub exhaustive_enum_verified: bool,
    pub shared_x_count: u64,
    pub shared_x_density: f64,
    pub oracle_queries: usize,
    pub oracle_verified: usize,
}

#[derive(Clone, Debug)]
pub struct SharedXData {
    pub shared_x_list: Vec<u64>,
    pub is_shared_x: Vec<bool>,
}

pub fn run_panel1_for_pair(pair: &CurvePair) -> (Panel1PairResult, SharedXData) {
    let p = pair.p;
    let gcd_ok = poly_gcd_cubics_is_one(
        pair.e_target.a,
        pair.e_target.b,
        pair.e_aux.a,
        pair.e_aux.b,
        p,
    );
    assert!(gcd_ok, "gcd(f1, f2) must be 1");

    let mut e_aff = 0u64;
    let mut e_aux_aff = 0u64;
    let mut h_aff = 0u64;
    let mut c_aff = 0u64;
    let mut shared_x_list = Vec::with_capacity((p / 4 + 64) as usize);
    let mut is_shared_x = vec![false; p as usize];

    for x in 0..p {
        let v1 = pair.e_target.eval_rhs(x);
        let v2 = pair.e_aux.eval_rhs(x);
        let c1 = legendre(v1, p);
        let c2 = legendre(v2, p);
        let ne = (1 + i64::from(c1)) as u64;
        let na = (1 + i64::from(c2)) as u64;
        let nh = (1 + i64::from(c1) * i64::from(c2)) as u64;
        let nc = ne * na;
        e_aff += ne;
        e_aux_aff += na;
        h_aff += nh;
        c_aff += nc;
        if c1 == 1 && c2 == 1 {
            shared_x_list.push(x);
            is_shared_x[x as usize] = true;
        }
    }

    // Explicit affine point enumeration cross-check on 12..15b.
    let mut exhaustive_enum_verified = false;
    if pair.bits <= 15 {
        let mut enum_c = 0u64;
        let mut enum_h = 0u64;
        for x in 0..p {
            let v1 = pair.e_target.eval_rhs(x);
            let v2 = pair.e_aux.eval_rhs(x);
            let y1_cnt = match sqrt_mod_canonical(v1, p) {
                None => 0u64,
                Some(0) => 1,
                Some(_) => 2,
            };
            let y2_cnt = match sqrt_mod_canonical(v2, p) {
                None => 0u64,
                Some(0) => 1,
                Some(_) => 2,
            };
            let yh_cnt = match sqrt_mod_canonical(mod_mul(v1, v2, p), p) {
                None => 0u64,
                Some(0) => 1,
                Some(_) => 2,
            };
            enum_c += y1_cnt * y2_cnt;
            enum_h += yh_cnt;
        }
        assert_eq!(enum_c, c_aff, "exhaustive affine C count matches Legendre sum");
        assert_eq!(enum_h, h_aff, "exhaustive affine H count matches Legendre sum");
        exhaustive_enum_verified = true;
    }

    // Projective point counts (smooth normalization: 1 inf on E, 1 inf on E_aux, 2 inf on H, 2 inf on C~).
    let e_proj = e_aff + 1;
    let e_aux_proj = e_aux_aff + 1;
    let h_proj = h_aff + 2;
    let c_proj = c_aff + 2;

    assert_eq!(e_proj, pair.n_target, "#E(F_p) must match N_target");
    assert_eq!(e_aux_proj, pair.n_aux, "#E_aux(F_p) must match N_aux");

    let kani_rosen_exact = c_proj + 2 * (p + 1) == e_proj + e_aux_proj + h_proj;
    assert!(kani_rosen_exact, "Projective Kani-Rosen V4 identity must hold identically");

    let res = Panel1PairResult {
        pair_id: pair.pair_id,
        family: pair.family.as_str().to_string(),
        bits: pair.bits,
        p,
        a1: pair.e_target.a,
        b1: pair.e_target.b,
        n_target: pair.n_target,
        a2: pair.e_aux.a,
        b2: pair.e_aux.b,
        n_aux: pair.n_aux,
        aux_cyclic_order: pair.aux_cyclic_order,
        gcd_f1_f2_is_one: gcd_ok,
        e_aff,
        e_aux_aff,
        h_aff,
        c_aff,
        e_proj,
        e_aux_proj,
        h_proj,
        c_proj,
        kani_rosen_exact,
        exhaustive_enum_verified,
        shared_x_count: shared_x_list.len() as u64,
        shared_x_density: (shared_x_list.len() as f64) / (p as f64),
        oracle_queries: 0,
        oracle_verified: 0,
    };

    (
        res,
        SharedXData {
            shared_x_list,
            is_shared_x,
        },
    )
}

// ============================================================================
// Panel 2: Cross-Quotient Correlation, Relation Transfer, Jac(H) & Pos Controls
// ============================================================================

/// Build exact O(1) lookup table `x -> k_E` for canonical `y_1 <= (p - 1) / 2` on prime-order `E(F_p)`.
pub fn build_exact_dlog_table(curve: Curve, gen: Point, n: u64) -> Vec<u32> {
    let mut table = vec![0u32; curve.p as usize];
    let half = (curve.p - 1) / 2;
    let mut cur = gen;
    for k in 1..n {
        if !cur.inf && cur.y <= half {
            table[cur.x as usize] = k as u32;
        }
        cur = curve.add(cur, gen);
    }
    assert!(cur.inf, "exact dlog walk must close at N*G = O");
    table
}

/// Empirical mutual information `I(X; Y)` in bits for discrete symbols in `0..m`.
pub fn mutual_info_bits(xs: &[usize], ys: &[usize], m: usize) -> f64 {
    let n = xs.len();
    if n == 0 {
        return 0.0;
    }
    let mut joint = vec![0usize; m * m];
    let mut mx = vec![0usize; m];
    let mut my = vec![0usize; m];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * m + y] += 1;
        mx[x] += 1;
        my[y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    for a in 0..m {
        if mx[a] == 0 {
            continue;
        }
        let px = (mx[a] as f64) / nf;
        for b in 0..m {
            let c = joint[a * m + b];
            if c == 0 {
                continue;
            }
            let py = (my[b] as f64) / nf;
            let pxy = (c as f64) / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    mi.max(0.0)
}

pub fn mi_and_perm_z(
    k1: &[u64],
    k2: &[u64],
    m: usize,
    replicates: usize,
    rng: &mut SplitMix64,
) -> (f64, f64, f64, f64) {
    let xs: Vec<usize> = k1.iter().map(|&v| (v as usize) % m).collect();
    let ys: Vec<usize> = k2.iter().map(|&v| (v as usize) % m).collect();
    let mi_obs = mutual_info_bits(&xs, &ys, m);

    let mut perm_ys = ys.clone();
    let mut null_vals = Vec::with_capacity(replicates);
    for _ in 0..replicates {
        rng.shuffle(&mut perm_ys);
        null_vals.push(mutual_info_bits(&xs, &perm_ys, m));
    }
    let mean = null_vals.iter().sum::<f64>() / (replicates as f64);
    let var = null_vals
        .iter()
        .map(|&v| (v - mean) * (v - mean))
        .sum::<f64>()
        / ((replicates.saturating_sub(1)).max(1) as f64);
    let std = var.sqrt().max(1e-12);
    let z = (mi_obs - mean) / std;
    (mi_obs, mean, std, z)
}

pub fn pearson_and_circular_corr(k1: &[u64], n1: u64, k2: &[u64], n2: u64) -> (f64, f64) {
    let n = k1.len() as f64;
    if k1.is_empty() {
        return (0.0, 0.0);
    }
    let u: Vec<f64> = k1.iter().map(|&v| (v as f64) / (n1 as f64)).collect();
    let v: Vec<f64> = k2.iter().map(|&v| (v as f64) / (n2 as f64)).collect();
    let mu = u.iter().sum::<f64>() / n;
    let mv = v.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut vu = 0.0;
    let mut vv = 0.0;
    let mut re_diff = 0.0;
    let mut im_diff = 0.0;
    let mut re_sum = 0.0;
    let mut im_sum = 0.0;
    let two_pi = 2.0 * std::f64::consts::PI;
    for (&ui, &vi) in u.iter().zip(v.iter()) {
        let du = ui - mu;
        let dv = vi - mv;
        cov += du * dv;
        vu += du * du;
        vv += dv * dv;
        let td = two_pi * (ui - vi);
        re_diff += td.cos();
        im_diff += td.sin();
        let ts = two_pi * (ui + vi);
        re_sum += ts.cos();
        im_sum += ts.sin();
    }
    let pearson = if vu > 0.0 && vv > 0.0 {
        cov / (vu * vv).sqrt()
    } else {
        0.0
    };
    let circ_diff = (re_diff * re_diff + im_diff * im_diff).sqrt() / n;
    let circ_sum = (re_sum * re_sum + im_sum * im_sum).sqrt() / n;
    (pearson, circ_diff.max(circ_sum))
}

#[derive(Clone, Debug)]
pub struct MiModStat {
    pub modulus: usize,
    pub mi_bits: f64,
    pub null_mean: f64,
    pub null_std: f64,
    pub z_score: f64,
}

#[derive(Clone, Debug)]
pub struct PosControlResult {
    pub kind: String,
    pub sample_size: usize,
    pub mi_m8_bits: f64,
    pub mi_m8_z: f64,
    pub pearson_r: f64,
    pub relations_tested: usize,
    pub relations_transferred: usize,
    pub transfer_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2PairResult {
    pub pair_id: usize,
    pub family: String,
    pub bits: u32,
    pub n_target: u64,
    pub sample_size: usize,
    pub oracle_verified: usize,
    pub mi_stats: Vec<MiModStat>,
    pub pearson_r: f64,
    pub circular_corr: f64,
    pub aux_rels_harvested: usize,
    pub aux_rels_transferred_e: usize,
    pub aux_rel_expected_hits_4n: f64,
    pub aux_rel_expected_hits_vieta_8n: f64,
    pub vieta_qr_ctrl_tested: usize,
    pub vieta_qr_ctrl_hits: usize,
    pub jac_h_divisors_harvested: usize,
    pub jac_h_transferred_e: usize,
    pub jac_h_expected_hits: f64,
    pub pos_iso_same_x: PosControlResult,
    pub pos_iso_weierstrass_u: PosControlResult,
}

#[inline]
fn signed_3_rel_hits(k1: u64, k2: u64, k3: u64, n: u64) -> bool {
    let s1 = (k1 + k2) % n;
    let d1 = if k1 >= k2 { k1 - k2 } else { n - (k2 - k1) };
    let nk3 = if k3 == 0 { 0 } else { n - k3 };
    s1 == k3 || s1 == nk3 || d1 == k3 || d1 == nk3
}

#[inline]
fn signed_4_rel_hits(k1: u64, k2: u64, k3: u64, k4: u64, n: u64) -> bool {
    let sub_mod = |a: u64, b: u64| if a >= b { a - b } else { n - (b - a) };
    let add_mod = |a: u64, b: u64| {
        let s = a + b;
        if s >= n { s - n } else { s }
    };
    for &s2 in &[k2, sub_mod(0, k2)] {
        let a12 = add_mod(k1, s2);
        for &s3 in &[k3, sub_mod(0, k3)] {
            let a123 = add_mod(a12, s3);
            if a123 == k4 || add_mod(a123, k4) == 0 {
                return true;
            }
        }
    }
    false
}

/// Harvest exact smooth 4-point principal divisors `div(Y - g(x))` on `H: Y^2 = f1(x) f2(x)`
/// supported strictly on `pi_H(C(F_p))`, checking whether `P_1 +/- P_2 +/- P_3 +/- P_4 = O` on `E(F_p)`.
fn harvest_jac_h_transfer(
    pair: &CurvePair,
    shared_x: &[u64],
    is_shared_x: &[bool],
    dlog_e_table: &[u32],
    target_count: usize,
    rng: &mut SplitMix64,
) -> (usize, usize) {
    let p = pair.p;
    let a1 = pair.e_target.a;
    let b1 = pair.e_target.b;
    let a2 = pair.e_aux.a;
    let b2 = pair.e_aux.b;
    // F(x) = (x^3 + a1 x + b1)(x^3 + a2 x + b2) = x^6 + c4 x^4 + c3 x^3 + c2 x^2 + c1 x + c0
    let c4 = mod_add(a1, a2, p);
    let c3 = mod_add(b1, b2, p);
    let c2 = mod_mul(a1, a2, p);
    let c1 = mod_add(mod_mul(a1, b2, p), mod_mul(a2, b1, p), p);
    let c0 = mod_mul(b1, b2, p);

    // Precompute canonical Y_i = y1_i * y2_i mod p for sampled shared_x points.
    let y_h: Vec<u64> = shared_x
        .iter()
        .map(|&x| {
            let y1 = sqrt_mod_canonical(pair.e_target.eval_rhs(x), p).unwrap();
            let y2 = sqrt_mod_canonical(pair.e_aux.eval_rhs(x), p).unwrap();
            mod_mul(y1, y2, p)
        })
        .collect();

    let eval_f = |x: u64| -> u64 {
        mod_mul(pair.e_target.eval_rhs(x), pair.e_aux.eval_rhs(x), p)
    };

    let m = shared_x.len();
    let mut harvested = 0usize;
    let mut hits = 0usize;
    let mut seen: HashSet<[u64; 4]> = HashSet::with_capacity(target_count + 16);
    let max_attempts = target_count * 120;

    for _ in 0..max_attempts {
        if harvested >= target_count {
            break;
        }
        let i1 = rng.next_range(m as u64) as usize;
        let i2 = rng.next_range(m as u64) as usize;
        if i1 == i2 {
            continue;
        }
        let x1 = shared_x[i1];
        let x2 = shared_x[i2];
        let flip1 = (rng.next_u64() & 1) == 1;
        let flip2 = (rng.next_u64() & 1) == 1;
        let yy1 = if flip1 && y_h[i1] != 0 { p - y_h[i1] } else { y_h[i1] };
        let yy2 = if flip2 && y_h[i2] != 0 { p - y_h[i2] } else { y_h[i2] };

        let x1_3 = mod_mul(mod_mul(x1, x1, p), x1, p);
        let x2_3 = mod_mul(mod_mul(x2, x2, p), x2, p);
        let rhs1 = mod_sub(yy1, x1_3, p);
        let rhs2 = mod_sub(yy2, x2_3, p);
        let dx = mod_sub(x1, x2, p);
        let inv_dx = match mod_inv(dx, p) {
            Some(v) => v,
            None => continue,
        };
        let ga1 = mod_mul(mod_sub(rhs1, rhs2, p), inv_dx, p);
        let ga0 = mod_sub(rhs1, mod_mul(ga1, x1, p), p);

        // D(x) = F(x) - (x^3 + ga1 x + ga0)^2 = d4 x^4 + d3 x^3 + d2 x^2 + d1 x + d0
        let d4 = mod_sub(c4, mod_add(ga1, ga1, p), p);
        if d4 == 0 {
            continue;
        }
        let d3 = mod_sub(c3, mod_add(ga0, ga0, p), p);
        let d2 = mod_sub(c2, mod_mul(ga1, ga1, p), p);
        let d1 = mod_sub(c1, mod_mul(2, mod_mul(ga1, ga0, p), p), p);
        let d0 = mod_sub(c0, mod_mul(ga0, ga0, p), p);

        // Exact division of D(x) by (x - x1)(x - x2) = x^2 - s1 x + p1 -> q2 x^2 + q1 x + q0.
        let s1 = mod_add(x1, x2, p);
        let p1 = mod_mul(x1, x2, p);
        let q2 = d4;
        let q1 = mod_add(d3, mod_mul(q2, s1, p), p);
        let q0 = mod_sub(mod_add(d2, mod_mul(q1, s1, p), p), mod_mul(q2, p1, p), p);
        // Verify exact divisibility remainder == 0.
        let rem1 = mod_sub(mod_add(d1, mod_mul(q0, s1, p), p), mod_mul(q1, p1, p), p);
        let rem0 = mod_sub(d0, mod_mul(q0, p1, p), p);
        debug_assert_eq!(rem1, 0);
        debug_assert_eq!(rem0, 0);

        let disc = mod_sub(mod_mul(q1, q1, p), mod_mul(4, mod_mul(q2, q0, p), p), p);
        if disc == 0 || legendre(disc, p) != 1 {
            continue;
        }
        let root_d = match sqrt_mod_canonical(disc, p) {
            Some(r) => r,
            None => continue,
        };
        let inv_2q2 = match mod_inv(mod_add(q2, q2, p), p) {
            Some(v) => v,
            None => continue,
        };
        let neg_q1 = mod_sub(0, q1, p);
        let x3 = mod_mul(mod_add(neg_q1, root_d, p), inv_2q2, p);
        let x4 = mod_mul(mod_sub(neg_q1, root_d, p), inv_2q2, p);
        if x3 == x4 || x3 == x1 || x3 == x2 || x4 == x1 || x4 == x2 {
            continue;
        }
        if !is_shared_x[x3 as usize] || !is_shared_x[x4 as usize] {
            continue;
        }
        // Verify exact curve equation F(x_i) == g(x_i)^2 for all 4 roots.
        let eval_g = |x: u64| -> u64 {
            let x3v = mod_mul(mod_mul(x, x, p), x, p);
            mod_add(mod_add(x3v, mod_mul(ga1, x, p), p), ga0, p)
        };
        let mut xs4 = [x1, x2, x3, x4];
        xs4.sort_unstable();
        if !seen.insert(xs4) {
            continue;
        }
        for &rx in &xs4 {
            let gx = eval_g(rx);
            assert_eq!(mod_mul(gx, gx, p), eval_f(rx), "Jac(H) 4-divisor verification failed");
        }

        harvested += 1;
        let k1 = dlog_e_table[xs4[0] as usize] as u64;
        let k2 = dlog_e_table[xs4[1] as usize] as u64;
        let k3 = dlog_e_table[xs4[2] as usize] as u64;
        let k4 = dlog_e_table[xs4[3] as usize] as u64;
        if signed_4_rel_hits(k1, k2, k3, k4, pair.n_target) {
            hits += 1;
        }
    }

    (harvested, hits)
}

fn run_positive_control(
    pair: &CurvePair,
    sample_x: &[u64],
    k_e: &[u64],
    kind: &str,
    rel_target: usize,
    mi_reps: usize,
    rng: &mut SplitMix64,
) -> PosControlResult {
    let p = pair.p;
    let n = pair.n_target;
    let e = pair.e_target;

    // Construct isomorphic curve and map every sampled point via explicit isomorphism phi.
    let mut k_iso = Vec::with_capacity(sample_x.len());
    if kind == "iso_same_x" {
        let c = 2 + rng.next_range(p - 3);
        let c2 = mod_mul(c, c, p);
        for (&x, &ke) in sample_x.iter().zip(k_e.iter()) {
            let y1 = sqrt_mod_canonical(e.eval_rhs(x), p).unwrap();
            let y2 = mod_mul(c, y1, p);
            assert_eq!(mod_mul(y2, y2, p), mod_mul(c2, e.eval_rhs(x), p));
            k_iso.push(ke);
        }
    } else {
        // iso_weierstrass_u: y2^2 = x^3 + A1 u^4 x + B1 u^6, phi(x, y1) = (u^2 x, u^3 y1).
        let mut u = 2 + rng.next_range(p - 3);
        while mod_mul(u, u, p) == 1 {
            u = 2 + rng.next_range(p - 3);
        }
        let u2 = mod_mul(u, u, p);
        let u3 = mod_mul(u2, u, p);
        let u4 = mod_mul(u2, u2, p);
        let u6 = mod_mul(u4, u2, p);
        let e_u = Curve {
            p,
            a: mod_mul(e.a, u4, p),
            b: mod_mul(e.b, u6, p),
        };
        for (&x, &ke) in sample_x.iter().zip(k_e.iter()) {
            let y1 = sqrt_mod_canonical(e.eval_rhs(x), p).unwrap();
            let px = mod_mul(u2, x, p);
            let py = mod_mul(u3, y1, p);
            assert!(e_u.is_on_curve(Point::affine(px, py)));
            k_iso.push(ke);
        }
    }

    let (mi8, _mu, _sd, z8) = mi_and_perm_z(k_e, &k_iso, 8, mi_reps, rng);
    let (pearson_r, _circ) = pearson_and_circular_corr(k_e, n, &k_iso, n);

    // Harvest exact 3-point relations on E_iso and check transfer to E.
    let mut iso_map: HashMap<u64, usize> = HashMap::with_capacity(k_iso.len() * 2);
    for (idx, &k) in k_iso.iter().enumerate() {
        iso_map.insert(k, idx);
    }
    let mut tested = 0usize;
    let mut transferred = 0usize;
    'outer: for i in 0..k_iso.len() {
        for j in (i + 1)..k_iso.len() {
            let s = (k_iso[i] + k_iso[j]) % n;
            let s_neg = if s == 0 { 0 } else { n - s };
            if let Some(&k_idx) = iso_map.get(&s).or_else(|| iso_map.get(&s_neg)) {
                if k_idx != i && k_idx != j {
                    tested += 1;
                    if signed_3_rel_hits(k_e[i], k_e[j], k_e[k_idx], n) {
                        transferred += 1;
                    }
                    if tested >= rel_target {
                        break 'outer;
                    }
                }
            }
        }
    }

    PosControlResult {
        kind: kind.to_string(),
        sample_size: sample_x.len(),
        mi_m8_bits: mi8,
        mi_m8_z: z8,
        pearson_r,
        relations_tested: tested,
        relations_transferred: transferred,
        transfer_rate: if tested > 0 {
            (transferred as f64) / (tested as f64)
        } else {
            0.0
        },
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2_for_pair(
    pair: &CurvePair,
    shared: &SharedXData,
    dlog_e_table: &[u32],
    cfg: &SeedsConfig,
    rng_sample: &mut SplitMix64,
    rng_mi: &mut SplitMix64,
    rng_rel: &mut SplitMix64,
    rng_jach: &mut SplitMix64,
    rng_pos: &mut SplitMix64,
) -> Panel2PairResult {
    let p = pair.p;
    let mut sample_x = shared.shared_x_list.clone();
    if sample_x.len() > cfg.max_shared_x_points_per_pair {
        rng_sample.shuffle(&mut sample_x);
        sample_x.truncate(cfg.max_shared_x_points_per_pair);
        sample_x.sort_unstable();
    }

    let n_pts = sample_x.len();
    let mut k_e = Vec::with_capacity(n_pts);
    let mut k_aux = Vec::with_capacity(n_pts);
    let mut aux_pts = Vec::with_capacity(n_pts);
    let mut aux_t2 = Vec::with_capacity(n_pts);
    let mut oracle_verified = 0usize;

    match pair.family {
        AuxFamily::Anomalous => {
            let ssa = SsaOracle::new(pair.e_aux, pair.gen_aux);
            for &x in &sample_x {
                let ke = dlog_e_table[x as usize] as u64;
                assert!(ke > 0 && ke < pair.n_target);
                let y2 = sqrt_mod_canonical(pair.e_aux.eval_rhs(x), p).unwrap();
                let r_pt = Point::affine(x, y2);
                let ka = ssa.dlog(r_pt);
                assert_eq!(pair.e_aux.scalar_mul(pair.gen_aux, ka), r_pt, "SSA verification failed");
                oracle_verified += 1;
                k_e.push(ke);
                k_aux.push(ka);
                aux_pts.push(r_pt);
                aux_t2.push(0u8);
            }
        }
        AuxFamily::Supersingular => {
            let mov = MovOracle::new(pair.e_aux, pair.aux_cyclic_order, pair.gen_aux);
            for &x in &sample_x {
                let ke = dlog_e_table[x as usize] as u64;
                assert!(ke > 0 && ke < pair.n_target);
                let y2 = sqrt_mod_canonical(pair.e_aux.eval_rhs(x), p).unwrap();
                let r_pt = Point::affine(x, y2);
                let (t2_id, t2_pt, kq) = mov.decompose_and_dlog(r_pt);
                let reconstructed = pair.e_aux.add(t2_pt, pair.e_aux.scalar_mul(pair.gen_aux, kq));
                assert_eq!(reconstructed, r_pt, "MOV verification failed");
                oracle_verified += 1;
                k_e.push(ke);
                k_aux.push(kq);
                aux_pts.push(r_pt);
                aux_t2.push(t2_id);
            }
        }
    }

    // (2a) Mutual information across m in {2, 3, 4, 8} + Pearson & circular correlation
    let mut mi_stats = Vec::with_capacity(cfg.mi_moduli.len());
    for &m in &cfg.mi_moduli {
        let (mi_bits, null_mean, null_std, z_score) =
            mi_and_perm_z(&k_e, &k_aux, m, cfg.mi_perm_replicates, rng_mi);
        mi_stats.push(MiModStat {
            modulus: m,
            mi_bits,
            null_mean,
            null_std,
            z_score,
        });
    }
    let (pearson_r, circular_corr) =
        pearson_and_circular_corr(&k_e, pair.n_target, &k_aux, pair.aux_cyclic_order);

    // (2b) Harvest 2,000 exact 3-point relations on E_aux and check transfer to E(F_p)
    let mut aux_index: HashMap<(u8, u64), usize> = HashMap::with_capacity(n_pts * 2);
    for i in 0..n_pts {
        aux_index.insert((aux_t2[i], k_aux[i]), i);
    }
    let q_aux = pair.aux_cyclic_order;
    let mut order: Vec<usize> = (0..n_pts).collect();
    rng_rel.shuffle(&mut order);

    let mut aux_rels_harvested = 0usize;
    let mut aux_rels_transferred_e = 0usize;
    let mut seen_triples: HashSet<[usize; 3]> = HashSet::with_capacity(cfg.aux_relations_per_pair + 16);

    'rel_loop: for a_pos in 0..n_pts {
        let i = order[a_pos];
        for &j in &order[(a_pos + 1)..n_pts] {
            // In E_aux = (Z/2)^2 x Z/q, 2-torsion adds by XOR (0^x=x, 1^2=3, etc.!).
            // Wait: verify exact 2-torsion group addition using actual EC add on R_i + R_j!
            let t2_sum = aux_t2[i] ^ aux_t2[j];
            let k_sum = (k_aux[i] + k_aux[j]) % q_aux;
            let k_sum_neg = if k_sum == 0 { 0 } else { q_aux - k_sum };
            let cand = aux_index
                .get(&(t2_sum, k_sum))
                .or_else(|| aux_index.get(&(t2_sum, k_sum_neg)));
            if let Some(&k_idx) = cand {
                if k_idx != i && k_idx != j {
                    let mut tri = [i, j, k_idx];
                    tri.sort_unstable();
                    if !seen_triples.insert(tri) {
                        continue;
                    }
                    // Verify exact group relation in E_aux(F_p)
                    let r_sum = pair.e_aux.add(aux_pts[i], aux_pts[j]);
                    let r_k = aux_pts[k_idx];
                    assert!(
                        r_sum == r_k || r_sum == pair.e_aux.neg(r_k),
                        "harvested E_aux relation must verify in group arithmetic"
                    );
                    aux_rels_harvested += 1;
                    if signed_3_rel_hits(k_e[i], k_e[j], k_e[k_idx], pair.n_target) {
                        aux_rels_transferred_e += 1;
                    }
                    if aux_rels_harvested >= cfg.aux_relations_per_pair {
                        break 'rel_loop;
                    }
                }
            }
        }
    }
    let aux_rel_expected_hits_4n = (aux_rels_harvested as f64) * 4.0 / (pair.n_target as f64);
    let aux_rel_expected_hits_vieta_8n = (aux_rels_harvested as f64) * 8.0 / (pair.n_target as f64);

    // Matched Vieta-QR-only control (no E_aux used): sample random shared-x triples
    // conditioned solely on Legendre(x1 + x2 + x3, p) == +1 to isolate the exact 2x
    // depressed-Weierstrass Vieta artifact (x1 + x2 + x3 = lambda^2).
    let mut vieta_qr_ctrl_tested = 0usize;
    let mut vieta_qr_ctrl_hits = 0usize;
    let max_vieta_attempts = aux_rels_harvested * 8;
    for _ in 0..max_vieta_attempts {
        if vieta_qr_ctrl_tested >= aux_rels_harvested {
            break;
        }
        let i = rng_rel.next_range(n_pts as u64) as usize;
        let j = rng_rel.next_range(n_pts as u64) as usize;
        let k = rng_rel.next_range(n_pts as u64) as usize;
        if i == j || j == k || i == k {
            continue;
        }
        let xsum = mod_add(mod_add(sample_x[i], sample_x[j], p), sample_x[k], p);
        if legendre(xsum, p) != 1 {
            continue;
        }
        vieta_qr_ctrl_tested += 1;
        if signed_3_rel_hits(k_e[i], k_e[j], k_e[k], pair.n_target) {
            vieta_qr_ctrl_hits += 1;
        }
    }

    // (2c) Genus-2 quotient Jac(H) 4-point principal divisor cross-transfer
    let (jac_h_divisors_harvested, jac_h_transferred_e) = harvest_jac_h_transfer(
        pair,
        &sample_x,
        &shared.is_shared_x,
        dlog_e_table,
        cfg.jac_h_divisors_per_pair,
        rng_jach,
    );
    let jac_h_expected_hits = (jac_h_divisors_harvested as f64) * 8.0 / (pair.n_target as f64);

    // (2d) Positive Controls (iso_same_x and iso_weierstrass_u)
    let pos_iso_same_x = run_positive_control(
        pair,
        &sample_x,
        &k_e,
        "iso_same_x",
        cfg.pos_control_relations_per_pair,
        cfg.mi_perm_replicates,
        rng_pos,
    );
    let pos_iso_weierstrass_u = run_positive_control(
        pair,
        &sample_x,
        &k_e,
        "iso_weierstrass_u",
        cfg.pos_control_relations_per_pair,
        cfg.mi_perm_replicates,
        rng_pos,
    );

    Panel2PairResult {
        pair_id: pair.pair_id,
        family: pair.family.as_str().to_string(),
        bits: pair.bits,
        n_target: pair.n_target,
        sample_size: n_pts,
        oracle_verified,
        mi_stats,
        pearson_r,
        circular_corr,
        aux_rels_harvested,
        aux_rels_transferred_e,
        aux_rel_expected_hits_4n,
        aux_rel_expected_hits_vieta_8n,
        vieta_qr_ctrl_tested,
        vieta_qr_ctrl_hits,
        jac_h_divisors_harvested,
        jac_h_transferred_e,
        jac_h_expected_hits,
        pos_iso_same_x,
        pos_iso_weierstrass_u,
    }
}

// ============================================================================
// Panel 3: Shared-x Factor-Base Sieve vs Unfiltered E(F_p) vs W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3PairResult {
    pub pair_id: usize,
    pub family: String,
    pub bits: u32,
    pub n_target: u64,
    pub fb_e_size_l1: usize,
    pub fb_c_size_l1: usize,
    pub m1_hit_ratio_c_over_e: f64,
    pub m2_hit_ratio_c_over_e: f64,
    pub m3_hit_ratio_c_over_e: f64,
    pub e2e_fb_e_size: usize,
    pub e2e_fb_c_size: usize,
    pub e2e_e_rels: usize,
    pub e2e_c_rels: usize,
    pub e2e_e_trials: usize,
    pub e2e_c_trials: usize,
    pub e2e_e_total_ops: u64,
    pub e2e_c_total_ops: u64,
    pub e2e_e_wall_ms: f64,
    pub e2e_c_wall_ms: f64,
    pub e2e_trials_per_rel_ratio_c_over_e: f64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_s: f64,
    pub rho_wall_ms: f64,
    pub rho_restarts: usize,
}

/// Matched Teske `W = 16` cycle-free Pollard rho (Brent cycle detection + deterministic restart).
pub fn pollard_rho_w16(
    curve: Curve,
    gen: Point,
    target: Point,
    n: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, usize) {
    let mut total_ops = 0u64;
    let mut restarts = 0usize;

    for attempt in 0..32usize {
        if attempt > 0 {
            restarts += 1;
        }
        // Build W = 16 precomputed adding steps M_j = [a_j]G + [b_j]Q
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        let mut step_p = Vec::with_capacity(width);
        for _ in 0..width {
            let aj = 1 + rng.next_range(n - 1);
            let bj = 1 + rng.next_range(n - 1);
            let pj = curve.add(curve.scalar_mul(gen, aj), curve.scalar_mul(target, bj));
            // Charge amortized 2 group ops per table entry (same convention as Wave 50B).
            total_ops += 2;
            step_a.push(aj);
            step_b.push(bj);
            step_p.push(pj);
        }

        let mask = (width - 1) as u64;
        let step_fn = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = if pt.inf { 0 } else { (pt.x.wrapping_mul(0x9e37_79b9) >> 16) & mask } as usize;
            let np = curve.add(pt, step_p[idx]);
            let na = (a + step_a[idx]) % n;
            let nb = (b + step_b[idx]) % n;
            (np, na, nb)
        };

        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(gen, a0), curve.scalar_mul(target, b0));

        let mut tort = (p0, a0, b0);
        let mut hare = step_fn(p0, a0, b0);
        total_ops += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (40.0 * (n as f64).sqrt()).ceil() as u64 + 256;
        let mut steps = 0u64;

        while tort.0 != hare.0 && steps < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2);
            total_ops += 1;
            lam += 1;
            steps += 1;
        }

        if tort.0 == hare.0 {
            let da = if tort.1 >= hare.1 {
                tort.1 - hare.1
            } else {
                n - (hare.1 - tort.1)
            };
            let db = if hare.2 >= tort.2 {
                hare.2 - tort.2
            } else {
                n - (tort.2 - hare.2)
            };
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let x_rec = mod_mul(da, inv_db, n);
                    if curve.scalar_mul(gen, x_rec) == target {
                        return (x_rec, total_ops, restarts);
                    }
                }
            }
        }
    }
    panic!("Pollard rho W=16 failed to solve target within 32 restarts");
}

fn collect_fb_window(curve: Curve, is_shared_x: &[bool], limit_x: u64) -> (Vec<Point>, Vec<Point>) {
    let mut fb_e = Vec::new();
    let mut fb_c = Vec::new();
    let cap = limit_x.min(curve.p - 1);
    for x in 1..=cap {
        if let Some(y) = sqrt_mod_canonical(curve.eval_rhs(x), curve.p) {
            if y != 0 {
                let pt = Point::affine(x, y);
                fb_e.push(pt);
                if is_shared_x[x as usize] {
                    fb_c.push(pt);
                }
            }
        }
    }
    (fb_e, fb_c)
}

fn build_pair_sum_xset(curve: Curve, fb: &[Point]) -> (HashSet<u64>, u64) {
    let mut set = HashSet::with_capacity(fb.len() * fb.len() + 16);
    let mut ops = 0u64;
    for i in 0..fb.len() {
        for j in i..fb.len() {
            let s1 = curve.add(fb[i], fb[j]);
            ops += 1;
            if !s1.inf {
                set.insert(s1.x);
            }
            if i != j {
                let s2 = curve.sub(fb[i], fb[j]);
                ops += 1;
                if !s2.inf {
                    set.insert(s2.x);
                }
            }
        }
    }
    (set, ops)
}

fn run_e2e_m2_collection(
    curve: Curve,
    gen: Point,
    q_pt: Point,
    n: u64,
    fb: &[Point],
    max_trials: usize,
    rng: &mut SplitMix64,
) -> (usize, usize, u64, f64) {
    let t0 = Instant::now();
    let (pair_xset, build_ops) = build_pair_sum_xset(curve, fb);
    let target_rels = fb.len() + 4;
    let mut rels = 0usize;
    let mut trials = 0usize;

    // Cycle-free scalar-blind linear stride R_{t+1} = R_t + step_pt (full period N, 1 EC op/trial).
    let a0 = 1 + rng.next_range(n - 1);
    let b0 = 1 + rng.next_range(n - 1);
    let mut cur = curve.add(curve.scalar_mul(gen, a0), curve.scalar_mul(q_pt, b0));
    let mut step_pt = Point::INF;
    while step_pt.inf {
        let as_ = 1 + rng.next_range(n - 1);
        let bs_ = 1 + rng.next_range(n - 1);
        step_pt = curve.add(curve.scalar_mul(gen, as_), curve.scalar_mul(q_pt, bs_));
    }
    let mut seen_x: HashSet<u64> = HashSet::with_capacity(target_rels + 16);

    while rels < target_rels && trials < max_trials {
        cur = curve.add(cur, step_pt);
        trials += 1;
        if !cur.inf && pair_xset.contains(&cur.x) && seen_x.insert(cur.x) {
            rels += 1;
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    (rels, trials, build_ops + trials as u64, wall_ms)
}

pub fn run_panel3_for_pair(
    pair: &CurvePair,
    shared: &SharedXData,
    dlog_e_table: &[u32],
    cfg: &SeedsConfig,
    rng_sieve: &mut SplitMix64,
    rng_rho_tgt: &mut SplitMix64,
    rng_rho_walk: &mut SplitMix64,
) -> Panel3PairResult {
    let e = pair.e_target;
    let n = pair.n_target;
    let nf = n as f64;

    // (1) m = 1 smoothness probe on [1..L1], L1 = floor(2.5 * sqrt(N))
    let l1 = ((2.5 * nf.sqrt()).floor() as u64).clamp(24, pair.p - 1);
    let (fb_e1, fb_c1) = collect_fb_window(e, &shared.is_shared_x, l1);
    let set_e1: HashSet<u64> = fb_e1.iter().map(|pt| pt.x).collect();
    let set_c1: HashSet<u64> = fb_c1.iter().map(|pt| pt.x).collect();
    let mut hits_e1 = 0usize;
    let mut hits_c1 = 0usize;
    let q_probe = e.scalar_mul(pair.gen_target, 1 + rng_sieve.next_range(n - 1));
    let mut walk_pt = q_probe;
    let walk_step = e.scalar_mul(pair.gen_target, 1 + rng_sieve.next_range(n - 1));
    for _ in 0..cfg.m1_probe_trials {
        walk_pt = e.add(walk_pt, walk_step);
        if !walk_pt.inf && set_e1.contains(&walk_pt.x) {
            hits_e1 += 1;
            if set_c1.contains(&walk_pt.x) {
                hits_c1 += 1;
            }
        }
    }
    let m1_ratio = if hits_e1 > 0 {
        (hits_c1 as f64) / (hits_e1 as f64)
    } else {
        (fb_c1.len() as f64) / (fb_e1.len().max(1) as f64)
    };

    // (2) m = 2 smoothness probe on unsaturated window L2 = floor(0.45 * sqrt(N))
    let l2_probe = ((0.45 * nf.sqrt()).floor() as u64).clamp(16, pair.p - 1);
    let (fb_e2p, fb_c2p) = collect_fb_window(e, &shared.is_shared_x, l2_probe);
    let (pairs_e2, _) = build_pair_sum_xset(e, &fb_e2p);
    let (pairs_c2, _) = build_pair_sum_xset(e, &fb_c2p);
    let mut hits_e2 = 0usize;
    let mut hits_c2 = 0usize;
    for _ in 0..cfg.m2_probe_trials {
        walk_pt = e.add(walk_pt, walk_step);
        if !walk_pt.inf {
            if pairs_e2.contains(&walk_pt.x) {
                hits_e2 += 1;
            }
            if pairs_c2.contains(&walk_pt.x) {
                hits_c2 += 1;
            }
        }
    }
    let m2_ratio = if hits_e2 > 0 {
        (hits_c2 as f64) / (hits_e2 as f64)
    } else {
        0.0
    };

    // (3) m = 3 smoothness probe on unsaturated window L3 = floor(0.95 * N^(1/3))
    let l3_probe = ((0.95 * nf.cbrt()).floor() as u64).clamp(12, pair.p - 1);
    let (fb_e3p, fb_c3p) = collect_fb_window(e, &shared.is_shared_x, l3_probe);
    let logs_e3: Vec<u64> = fb_e3p.iter().map(|pt| dlog_e_table[pt.x as usize] as u64).collect();
    let logs_c3: Vec<u64> = fb_c3p.iter().map(|pt| dlog_e_table[pt.x as usize] as u64).collect();

    let build_triple_set = |logs: &[u64]| -> HashSet<u64> {
        let mut s = HashSet::with_capacity(logs.len().pow(3).min(65536) + 16);
        let add_m = |a: u64, b: u64| {
            let v = a + b;
            if v >= n { v - n } else { v }
        };
        let sub_m = |a: u64, b: u64| if a >= b { a - b } else { n - (b - a) };
        for i in 0..logs.len() {
            for j in i..logs.len() {
                let p_ij = add_m(logs[i], logs[j]);
                let m_ij = sub_m(logs[i], logs[j]);
                for &lk in &logs[j..] {
                    for &base in &[p_ij, m_ij] {
                        let v1 = add_m(base, lk);
                        let v2 = sub_m(base, lk);
                        s.insert(v1.min(n - v1));
                        s.insert(v2.min(n - v2));
                    }
                }
            }
        }
        s
    };
    let tri_e3 = build_triple_set(&logs_e3);
    let tri_c3 = build_triple_set(&logs_c3);
    let mut hits_e3 = 0usize;
    let mut hits_c3 = 0usize;
    for _ in 0..cfg.m3_probe_trials {
        let rk = 1 + rng_sieve.next_range(n - 1);
        let key = rk.min(n - rk);
        if tri_e3.contains(&key) {
            hits_e3 += 1;
        }
        if tri_c3.contains(&key) {
            hits_c3 += 1;
        }
    }
    let m3_ratio = if hits_e3 > 0 {
        (hits_c3 as f64) / (hits_e3 as f64)
    } else {
        0.0
    };

    // (4) End-to-End m=2 relation collection on matched x-window L_e2e = floor(1.5 * N^(1/3))
    let l_e2e = ((1.5 * nf.cbrt()).floor() as u64).clamp(12, pair.p - 1);
    let (fb_e_e2e, fb_c_e2e) = collect_fb_window(e, &shared.is_shared_x, l_e2e);
    let (e2e_e_rels, e2e_e_trials, e2e_e_total_ops, e2e_e_wall_ms) = run_e2e_m2_collection(
        e,
        pair.gen_target,
        q_probe,
        n,
        &fb_e_e2e,
        cfg.e2e_max_trials,
        rng_sieve,
    );
    let (e2e_c_rels, e2e_c_trials, e2e_c_total_ops, e2e_c_wall_ms) = run_e2e_m2_collection(
        e,
        pair.gen_target,
        q_probe,
        n,
        &fb_c_e2e,
        cfg.e2e_max_trials,
        rng_sieve,
    );
    let tpr_e = (e2e_e_trials as f64) / (e2e_e_rels.max(1) as f64);
    let tpr_c = (e2e_c_trials as f64) / (e2e_c_rels.max(1) as f64);
    let tpr_ratio = tpr_c / tpr_e.max(1e-9);

    // (5) Matched W=16 cycle-free Pollard rho (4 scalar-blind targets per curve)
    let t_rho = Instant::now();
    let mut rho_ops_sum = 0u64;
    let mut rho_verified = 0usize;
    let mut rho_restarts = 0usize;
    for _ in 0..cfg.rho_targets_per_curve {
        let secret = 2 + rng_rho_tgt.next_range(n - 3);
        let q_tgt = e.scalar_mul(pair.gen_target, secret);
        let (x_rec, ops, rest) = pollard_rho_w16(
            e,
            pair.gen_target,
            q_tgt,
            n,
            cfg.rho_walk_width,
            rng_rho_walk,
        );
        assert_eq!(e.scalar_mul(pair.gen_target, x_rec), q_tgt, "Pollard rho verification failed");
        assert_eq!(x_rec, secret, "Pollard rho recovered exact secret");
        rho_verified += 1;
        rho_ops_sum += ops;
        rho_restarts += rest;
    }
    let rho_wall_ms = t_rho.elapsed().as_secs_f64() * 1000.0;
    let rho_mean_ops = (rho_ops_sum as f64) / (cfg.rho_targets_per_curve as f64);
    let rho_s = rho_mean_ops / nf.sqrt();

    Panel3PairResult {
        pair_id: pair.pair_id,
        family: pair.family.as_str().to_string(),
        bits: pair.bits,
        n_target: n,
        fb_e_size_l1: fb_e1.len(),
        fb_c_size_l1: fb_c1.len(),
        m1_hit_ratio_c_over_e: m1_ratio,
        m2_hit_ratio_c_over_e: m2_ratio,
        m3_hit_ratio_c_over_e: m3_ratio,
        e2e_fb_e_size: fb_e_e2e.len(),
        e2e_fb_c_size: fb_c_e2e.len(),
        e2e_e_rels,
        e2e_c_rels,
        e2e_e_trials,
        e2e_c_trials,
        e2e_e_total_ops,
        e2e_c_total_ops,
        e2e_e_wall_ms,
        e2e_c_wall_ms,
        e2e_trials_per_rel_ratio_c_over_e: tpr_ratio,
        rho_targets: cfg.rho_targets_per_curve,
        rho_verified,
        rho_mean_ops,
        rho_s,
        rho_wall_ms,
        rho_restarts,
    }
}

/// Ordinary least-squares power-law fit `log2(y) = a + b * log2(x)` returning `(slope b, projected_y_at_2_pow_30)`.
pub fn fit_power_law_ops30(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.max(1.0).log2()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&xi, &yi) in lx.iter().zip(ly.iter()) {
        num += (xi - mx) * (yi - my);
        den += (xi - mx) * (xi - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let ops30 = 2.0f64.powf(intercept + slope * 30.0);
    (slope, ops30)
}

// ============================================================================
// Unit Tests (fast < 1 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kani_rosen_point_count_anomalous_and_supersingular() {
        // Anomalous: D = -7, v = 13 -> p = (1 + 7*169)/4 = 296 (not int), v = 15 -> 394, v = 11 -> 212, v = 19 -> 632, v = 23 -> 926, v = 25 -> 1094, v = 29 -> 1472, v = 31 -> 1682, v = 35 -> 2144... wait: for v odd, 1 + 7v^2 == 1 + 7 = 8 == 0 mod 4 always!
        // Let's check v = 9 -> (1 + 7*81)/4 = 142 (even), wait: 1 + 7*(2k+1)^2 = 1 + 7(4k^2+4k+1) = 8 + 28(k^2+k) -> (1+7v^2)/4 = 2 + 7k(k+1) which is ALWAYS EVEN for D=-7!!
        // Wait: 7*v^2 mod 8 = 7, +1 = 8 -> /4 = 2 mod 2 -> ALWAYS EVEN!
        // Let's test D = -11! 1 + 11*(2k+1)^2 = 12 + 44(k^2+k) -> /4 = 3 + 11k(k+1) -> ALWAYS ODD!!
        // v = 3 -> (1 + 99)/4 = 25, v = 5 -> (1 + 275)/4 = 69, v = 7 -> (1 + 539)/4 = 135, v = 9 -> (1 + 891)/4 = 223 (PRIME!)
        let p = 223u64;
        assert!(is_prime_u64(p));
        let e_aux = find_anomalous_curve_for_prime(p, -32_768).expect("anomalous curve over F_223");
        assert_eq!(e_aux.exact_point_count(), p);

        let mut rng = SplitMix64::new(42);
        let (e_tgt, n_tgt, g_tgt) = generate_target_curve(p, e_aux, p, &mut rng);
        let g_aux = e_aux.find_affine_point(1);
        let pair = CurvePair {
            pair_id: 0,
            family: AuxFamily::Anomalous,
            bits: 8,
            p,
            e_target: e_tgt,
            n_target: n_tgt,
            gen_target: g_tgt,
            e_aux,
            n_aux: p,
            aux_cyclic_order: p,
            gen_aux: g_aux,
            cm_discriminant: -11,
        };
        let (p1, _sh) = run_panel1_for_pair(&pair);
        assert!(p1.kani_rosen_exact);
        assert!(p1.exhaustive_enum_verified);

        // Verify Smart-Satoh-Araki 1-query DLP on EVERY affine point of E_aux(F_223)!
        let ssa = SsaOracle::new(e_aux, g_aux);
        let mut cur = g_aux;
        for k in 1..p {
            let rec = ssa.dlog(cur);
            assert_eq!(rec, k, "SSA exact match for k={k}");
            cur = e_aux.add(cur, g_aux);
        }
        assert!(cur.inf);
    }

    #[test]
    fn test_mov_tate_pairing_exhaustive_small_supersingular() {
        // p = 4*59 - 1 = 235 (no), q = 67 -> p = 267 (no), q = 71 -> p = 283 (PRIME, 283 == 3 mod 4, (283+1)/4 = 71 prime!)
        let p = 283u64;
        let q = 71u64;
        assert!(is_prime_u64(p) && is_prime_u64(q));
        let e_aux = Curve { p, a: p - 1, b: 0 };
        assert_eq!(e_aux.exact_point_count(), p + 1);
        let pt = e_aux.find_affine_point(2);
        let gen_q = e_aux.double(pt);
        assert!(!gen_q.inf && e_aux.scalar_mul(gen_q, q).inf);

        let mov = MovOracle::new(e_aux, q, gen_q);
        // Verify MOV decomposition on EVERY affine point of E_aux(F_283)!
        let mut checked = 0usize;
        for x in 0..p {
            if let Some(y) = sqrt_mod_canonical(e_aux.eval_rhs(x), p) {
                let ys: &[u64] = if y == 0 { &[0] } else { &[y, p - y] };
                for &yy in ys {
                    let r = Point::affine(x, yy);
                    let (_id, t2, kq) = mov.decompose_and_dlog(r);
                    let recon = e_aux.add(t2, e_aux.scalar_mul(gen_q, kq));
                    assert_eq!(recon, r, "MOV reconstruction mismatch at ({x}, {yy})");
                    checked += 1;
                }
            }
        }
        assert_eq!(checked as u64, p); // p affine points + 1 infinity = p + 1
    }

    #[test]
    fn test_pollard_rho_w16_exact_recovery() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(12345);
        let e_dummy = Curve { p, a: 1, b: 1 };
        let (e, n, g) = generate_target_curve(p, e_dummy, 2, &mut rng);
        for s in [7u64, 123, n - 5, n / 2] {
            let q = e.scalar_mul(g, s);
            let (rec, ops, _rest) = pollard_rho_w16(e, g, q, n, 16, &mut rng);
            assert_eq!(rec, s);
            assert!(ops > 0);
        }
    }

    #[test]
    fn test_poly_gcd_cubics() {
        let p = 101u64;
        // (x - 1)(x^2 + x + 1) = x^3 - 1 and (x - 1)(x^2 + x + 2) = x^3 + x - 2 share root x = 1.
        assert!(!poly_gcd_cubics_is_one(0, p - 1, 1, p - 2, p));
        // x^3 + 1 and x^3 + 2 have gcd = 1.
        assert!(poly_gcd_cubics_is_one(0, 1, 0, 2, p));
    }
}
