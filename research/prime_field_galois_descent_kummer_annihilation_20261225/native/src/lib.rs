#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// Deterministic PRNG (SplitMix64) & Minimal Zero-Dep JSON Seed Parser
// ============================================================================

#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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

    pub fn gen_range_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound > 1);
        1 + self.gen_range(bound - 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub p1_bit_rungs: Vec<u32>,
    pub p1_curves_per_rung: Vec<usize>,
    pub c1a_curve_seed: u64,
    pub c1a_hom_pairs: usize,
    pub c1a_hom_seed: u64,
    pub c1a_rec_trials: usize,
    pub c1a_rec_seed: u64,
    pub c1b_curve_seed: u64,
    pub c1b_hom_pairs: usize,
    pub c1b_hom_seed: u64,
    pub c1b_rec_trials: usize,
    pub c1b_rec_seed: u64,
    pub p2_bit_rungs: Vec<u32>,
    pub p2_curves_per_rung: Vec<usize>,
    pub p2_curve_seed: u64,
    pub p2_points_2a: usize,
    pub p2_points_2a_seed: u64,
    pub p2_points_2b: usize,
    pub p2_points_2b_seed: u64,
    pub p3_torus_primes: Vec<u64>,
    pub p3_points: usize,
    pub p3_hom_pairs: usize,
    pub p3_hom_seed: u64,
    pub p3_corr_seed: u64,
    pub p3_fwht_null_perms: usize,
    pub p3_fwht_null_seed: u64,
    pub p3_quartic_points: usize,
    pub p3_quartic_seed: u64,
    pub p3_rel_probes: usize,
    pub p3_rel_seed: u64,
    pub p3_e2e_targets: usize,
    pub p3_e2e_target_seed: u64,
    pub p3_rho_seed: u64,
    pub p3_ic_tor_seed: u64,
    pub p3_ic_rand_seed: u64,
}

fn find_json_section<'a>(src: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{}\"", key);
    let pos = src.find(&needle).unwrap_or_else(|| panic!("missing JSON section {}", key));
    let rest = &src[pos + needle.len()..];
    let brace = rest.find('{').unwrap_or_else(|| panic!("missing object for {}", key));
    let body = &rest[brace..];
    let mut depth = 0i32;
    for (idx, ch) in body.char_indices() {
        if ch == '{' {
            depth += 1;
        } else if ch == '}' {
            depth -= 1;
            if depth == 0 {
                return &body[..=idx];
            }
        }
    }
    panic!("unterminated JSON section {}", key);
}

fn parse_json_u64(section: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = section.find(&needle).unwrap_or_else(|| panic!("missing JSON key {}", key));
    let rest = &section[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {}", key))
}

fn parse_json_u64_array(section: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\"", key);
    let pos = section.find(&needle).unwrap_or_else(|| panic!("missing JSON array {}", key));
    let rest = &section[pos + needle.len()..];
    let lbr = rest.find('[').expect("missing [");
    let rbr = rest[lbr + 1..].find(']').expect("missing ]");
    let inner = &rest[lbr + 1..lbr + 1 + rbr];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad array int"))
        .collect()
}

impl SeedsConfig {
    pub fn from_json(src: &str) -> Self {
        let s1 = find_json_section(src, "panel1_controls");
        let s2 = find_json_section(src, "panel2_prime_annihilation");
        let s3 = find_json_section(src, "panel3_torus_and_ic");
        Self {
            p1_bit_rungs: parse_json_u64_array(s1, "bit_rungs")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            p1_curves_per_rung: parse_json_u64_array(s1, "curves_per_rung")
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            c1a_curve_seed: parse_json_u64(s1, "control_1a_curve_seed"),
            c1a_hom_pairs: parse_json_u64(s1, "control_1a_hom_pairs_per_curve") as usize,
            c1a_hom_seed: parse_json_u64(s1, "control_1a_hom_seed"),
            c1a_rec_trials: parse_json_u64(s1, "control_1a_recovery_trials_per_curve") as usize,
            c1a_rec_seed: parse_json_u64(s1, "control_1a_recovery_seed"),
            c1b_curve_seed: parse_json_u64(s1, "control_1b_curve_seed"),
            c1b_hom_pairs: parse_json_u64(s1, "control_1b_hom_pairs_per_curve") as usize,
            c1b_hom_seed: parse_json_u64(s1, "control_1b_hom_seed"),
            c1b_rec_trials: parse_json_u64(s1, "control_1b_recovery_trials_per_curve") as usize,
            c1b_rec_seed: parse_json_u64(s1, "control_1b_recovery_seed"),
            p2_bit_rungs: parse_json_u64_array(s2, "bit_rungs")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            p2_curves_per_rung: parse_json_u64_array(s2, "curves_per_rung")
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            p2_curve_seed: parse_json_u64(s2, "curve_seed"),
            p2_points_2a: parse_json_u64(s2, "points_2a_per_curve") as usize,
            p2_points_2a_seed: parse_json_u64(s2, "points_2a_seed"),
            p2_points_2b: parse_json_u64(s2, "points_2b_per_curve") as usize,
            p2_points_2b_seed: parse_json_u64(s2, "points_2b_seed"),
            p3_torus_primes: parse_json_u64_array(s3, "allowed_torus_primes"),
            p3_points: parse_json_u64(s3, "points_per_curve") as usize,
            p3_hom_pairs: parse_json_u64(s3, "hom_pairs_per_curve") as usize,
            p3_hom_seed: parse_json_u64(s3, "hom_seed"),
            p3_corr_seed: parse_json_u64(s3, "corr_seed"),
            p3_fwht_null_perms: parse_json_u64(s3, "fwht_null_perms") as usize,
            p3_fwht_null_seed: parse_json_u64(s3, "fwht_null_seed"),
            p3_quartic_points: parse_json_u64(s3, "quartic_halving_points_per_curve") as usize,
            p3_quartic_seed: parse_json_u64(s3, "quartic_seed"),
            p3_rel_probes: parse_json_u64(s3, "relation_probes_per_curve") as usize,
            p3_rel_seed: parse_json_u64(s3, "relation_seed"),
            p3_e2e_targets: parse_json_u64(s3, "e2e_targets_per_curve") as usize,
            p3_e2e_target_seed: parse_json_u64(s3, "e2e_target_seed"),
            p3_rho_seed: parse_json_u64(s3, "rho_seed"),
            p3_ic_tor_seed: parse_json_u64(s3, "ic_tor_seed"),
            p3_ic_rand_seed: parse_json_u64(s3, "ic_rand_seed"),
        }
    }
}

// ============================================================================
// Exact Arithmetic: F_p, OpCounter, Miller-Rabin, Jacobi, Tonelli-Shanks, U256
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.muls + 30 * self.invs
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    (if s >= p as u128 { s - p as u128 } else { s }) as u64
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
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.muls += 1;
    fp_mul(a, b, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "division by zero mod p");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "not invertible mod p");
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.invs += 1;
    fp_inv(a, p)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn lcm_u64(a: u64, b: u64) -> u64 {
    if a == 0 || b == 0 {
        return 0;
    }
    (a / gcd_u64(a, b)).saturating_mul(b)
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
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &witnesses {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn jacobi(mut a: u64, mut n: u64) -> i8 {
    assert!(n % 2 == 1 && n >= 3);
    a %= n;
    let mut res: i8 = 1;
    while a != 0 {
        while a.is_multiple_of(2) {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                res = -res;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            res = -res;
        }
        a %= n;
    }
    if n == 1 {
        res
    } else {
        0
    }
}

pub fn legendre_fp(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        0
    } else {
        jacobi(a, p)
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_fp(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_fp(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_mul(t, t, p);
        while tmp != 1 {
            tmp = fp_mul(tmp, tmp, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct U256(pub [u64; 4]); // little-endian limbs

impl U256 {
    pub fn from_u64(x: u64) -> Self {
        Self([x, 0, 0, 0])
    }

    pub fn mul_u64(self, rhs: u64) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let prod = self.0[i] as u128 * rhs as u128 + carry;
            *slot = prod as u64;
            carry = prod >> 64;
        }
        assert_eq!(carry, 0, "U256 overflow in mul_u64");
        Self(out)
    }

    pub fn sub_u64(self, rhs: u64) -> Self {
        let mut out = self.0;
        let mut borrow = rhs as u128;
        for limb in &mut out {
            if (*limb as u128) >= borrow {
                *limb = (*limb as u128 - borrow) as u64;
                borrow = 0;
                break;
            } else {
                let val = (*limb as u128) + (1u128 << 64) - borrow;
                *limb = val as u64;
                borrow = 1;
            }
        }
        assert_eq!(borrow, 0, "U256 underflow");
        Self(out)
    }

    pub fn div_rem_u64(self, d: u64) -> (Self, u64) {
        assert!(d > 0);
        let mut out = [0u64; 4];
        let mut rem = 0u128;
        for i in (0..4).rev() {
            let cur = (rem << 64) | (self.0[i] as u128);
            out[i] = (cur / d as u128) as u64;
            rem = cur % d as u128;
        }
        (Self(out), rem as u64)
    }

    pub fn pow_u64(base: u64, exp: u32) -> Self {
        let mut acc = Self::from_u64(1);
        for _ in 0..exp {
            acc = acc.mul_u64(base);
        }
        acc
    }

    pub fn bit(&self, idx: u32) -> bool {
        let limb = (idx / 64) as usize;
        let sh = idx % 64;
        limb < 4 && ((self.0[limb] >> sh) & 1) == 1
    }

    pub fn bit_len(&self) -> u32 {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return (i as u32) * 64 + (64 - self.0[i].leading_zeros());
            }
        }
        0
    }
}

pub fn gen_prime_bits(bits: u32, rng: &mut Rng) -> u64 {
    assert!((8..=30).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let cand = (rng.next_u64() & mask) | lo | 1;
        if cand > 3 && is_prime(cand) {
            return cand;
        }
    }
}

pub fn gen_prime_bits_mod3_eq1(bits: u32, rng: &mut Rng) -> u64 {
    loop {
        let p = gen_prime_bits(bits, rng);
        if p % 3 == 1 {
            return p;
        }
    }
}

pub fn find_torus_prime(p: u64, allowed: &[u64]) -> Option<u64> {
    let norm_ord = (p as u128) * (p as u128) + (p as u128) + 1;
    allowed
        .iter()
        .find(|&&r| norm_ord.is_multiple_of(r as u128) && !(p - 1).is_multiple_of(r))
        .copied()
}

// ============================================================================
// Short Weierstrass Elliptic Curve E / F_p : y^2 = x^3 + A x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Point = Point {
        inf: true,
        x: 0,
        y: 0,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = fp_mul(fp_mul(a, a, p), a, p);
        let b2 = fp_mul(b, b, p);
        let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn eval_rhs(&self, x: u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        fp_add(fp_add(x3, fp_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        fp_mul(pt.y, pt.y, self.p) == self.eval_rhs(pt.x)
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf {
            pt
        } else {
            Point::new(pt.x, fp_neg(pt.y, self.p))
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            let num = fp_add(fp_mul(3, fp_mul(p1.x, p1.x, p), p), self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let lam = fp_mul(num, fp_inv(den, p), p);
            let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
            Point::new(x3, y3)
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let den = fp_sub(p2.x, p1.x, p);
            let lam = fp_mul(num, fp_inv(den, p), p);
            let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
            Point::new(x3, y3)
        }
    }

    pub fn add_c(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            let x2 = fp_mul_c(p1.x, p1.x, p, c);
            let three_x2 = fp_add(fp_add(x2, x2, p), x2, p);
            let num = fp_add(three_x2, self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
            let lam2 = fp_mul_c(lam, lam, p, c);
            let x3 = fp_sub(fp_sub(lam2, p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, c), p1.y, p);
            Point::new(x3, y3)
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let den = fp_sub(p2.x, p1.x, p);
            let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
            let lam2 = fp_mul_c(lam, lam, p, c);
            let x3 = fp_sub(fp_sub(lam2, p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, c), p1.y, p);
            Point::new(x3, y3)
        }
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn mul_c(&self, mut pt: Point, mut k: u64, c: &mut OpCounter) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, pt, c);
            }
            pt = self.add_c(pt, pt, c);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut Rng) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.eval_rhs(x);
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let y = if y != 0 && (rng.next_u64() & 1) == 1 {
                    fp_neg(y, self.p)
                } else {
                    y
                };
                return Point::new(x, y);
            }
        }
    }

    pub fn quadratic_twist(&self) -> Curve {
        let mut d = 2u64;
        while legendre_fp(d, self.p) != -1 {
            d += 1;
        }
        let d2 = fp_mul(d, d, self.p);
        let d3 = fp_mul(d2, d, self.p);
        Curve {
            p: self.p,
            a: fp_mul(self.a, d2, self.p),
            b: fp_mul(self.b, d3, self.p),
        }
    }

    /// Exact point order via BSGS inside the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
    fn point_order_in_hasse(&self, pt: Point) -> u64 {
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
        let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;
        // Baby steps: j*P for j = 0..m
        let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 2);
        let mut cur = Point::INF;
        for j in 0..=m {
            baby.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let m_pt = self.mul(pt, m);
        let neg_m_pt = self.neg(m_pt);
        let base = self.mul(pt, p + 1);
        // Check base + i*(m*P) = j*P => (p + 1 + i*m - j)*P = O
        // and base - i*(m*P) = j*P => (p + 1 - i*m - j)*P = O
        let max_i = bound / m + 2;
        let mut cand_orders = Vec::new();
        let mut pos = base;
        let mut neg = base;
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&pos) {
                let n = p + 1 + i * m - j;
                if self.mul(pt, n).inf {
                    cand_orders.push(n);
                }
            }
            if i > 0 {
                if let Some(&j) = baby.get(&neg) {
                    let sub = i * m + j;
                    if p + 1 > sub {
                        let n = p + 1 - sub;
                        if self.mul(pt, n).inf {
                            cand_orders.push(n);
                        }
                    }
                }
            }
            pos = self.add(pos, m_pt);
            neg = self.add(neg, neg_m_pt);
        }
        // Reduce the smallest candidate multiple to exact order of pt
        let mut ord = *cand_orders.iter().min().expect("Hasse BSGS must find a multiple");
        let mut d = 2u64;
        let mut tmp = ord;
        while d * d <= tmp {
            while tmp.is_multiple_of(d) {
                if self.mul(pt, ord / d).inf {
                    ord /= d;
                }
                tmp /= d;
            }
            d += 1;
        }
        if tmp > 1 && self.mul(pt, ord / tmp).inf {
            ord /= tmp;
        }
        ord
    }

    /// Exact Shanks-Mestre point count #E(F_p) using E and its quadratic twist E^d.
    pub fn exact_order(&self) -> u64 {
        let p = self.p;
        let two_sqrt = (2.0 * (p as f64).sqrt()).floor() as u64;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let twist = self.quadratic_twist();
        let mut rng = Rng::new(p.wrapping_mul(0x9e37_79b9) ^ self.a.wrapping_mul(0x517c_c1b7) ^ self.b);
        let mut lcm_e = 1u64;
        let mut lcm_t = 1u64;
        let mut candidates: Vec<u64> = Vec::new();
        for round in 0..24 {
            let pe = self.random_point(&mut rng);
            let oe = self.point_order_in_hasse(pe);
            lcm_e = lcm_u64(lcm_e, oe);

            let pt = twist.random_point(&mut rng);
            let ot = twist.point_order_in_hasse(pt);
            lcm_t = lcm_u64(lcm_t, ot);

            candidates.clear();
            let first = lo.div_ceil(lcm_e) * lcm_e;
            let mut n = first;
            while n <= hi {
                let n_twist = 2 * p + 2 - n;
                if n_twist.is_multiple_of(lcm_t) {
                    candidates.push(n);
                }
                n = n.saturating_add(lcm_e);
                if n == u64::MAX {
                    break;
                }
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
            if round > 12 && p < 5000 {
                return self.brute_force_order();
            }
        }
        // Fallback exact count for tiny edge cases where E and E^d have non-cyclic small exponent
        self.brute_force_order()
    }

    pub fn brute_force_order(&self) -> u64 {
        let mut cnt = 1u64; // point at infinity
        for x in 0..self.p {
            let rhs = self.eval_rhs(x);
            if rhs == 0 {
                cnt += 1;
            } else if legendre_fp(rhs, self.p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }
}

// ============================================================================
// Exact Polynomials over F_p[x] & DDF / Cantor-Zassenhaus Factorization
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>, // c[i] is coeff of x^i, trimmed so top coeff != 0 (empty = 0)
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn one() -> Self {
        Self { c: vec![1] }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = fp_add(fp_mul(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = fp_inv(*self.c.last().unwrap(), p);
        Self::from_coeffs(self.c.iter().map(|&v| fp_mul(v, inv, p)).collect(), p)
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = if i < self.c.len() { self.c[i] } else { 0 };
            let b = if i < rhs.c.len() { rhs.c[i] } else { 0 };
            *slot = fp_add(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = if i < self.c.len() { self.c[i] } else { 0 };
            let b = if i < rhs.c.len() { rhs.c[i] } else { 0 };
            *slot = fp_sub(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            for (j, &b) in rhs.c.iter().enumerate() {
                out[i + j] = fp_add(out[i + j], fp_mul(a, b, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn div_rem(&self, rhs: &Self, p: u64) -> (Self, Self) {
        assert!(!rhs.is_zero(), "poly division by zero");
        if self.deg() < rhs.deg() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.c.clone();
        let d_rhs = rhs.c.len() - 1;
        let inv_lc = fp_inv(rhs.c[d_rhs], p);
        let mut q = vec![0u64; self.c.len() - d_rhs];
        for i in (d_rhs..self.c.len()).rev() {
            let coeff = rem[i];
            if coeff != 0 {
                let factor = fp_mul(coeff, inv_lc, p);
                q[i - d_rhs] = factor;
                for j in 0..=d_rhs {
                    let sub = fp_mul(factor, rhs.c[j], p);
                    rem[i - d_rhs + j] = fp_sub(rem[i - d_rhs + j], sub, p);
                }
            }
        }
        (Self::from_coeffs(q, p), Self::from_coeffs(rem, p))
    }

    pub fn rem(&self, rhs: &Self, p: u64) -> Self {
        self.div_rem(rhs, p).1
    }

    pub fn gcd(mut a: Self, mut b: Self, p: u64) -> Self {
        while !b.is_zero() {
            let r = a.rem(&b, p);
            a = b;
            b = r;
        }
        a.make_monic(p)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut res = Self::one();
        let mut base = self.rem(modulus, p);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base, p).rem(modulus, p);
            }
            base = base.mul(&base, p).rem(modulus, p);
            exp >>= 1;
        }
        res
    }

    pub fn pow_mod_u256(&self, exp: U256, modulus: &Self, p: u64) -> Self {
        let mut res = Self::one();
        let mut base = self.rem(modulus, p);
        let bl = exp.bit_len();
        for i in 0..bl {
            if exp.bit(i) {
                res = res.mul(&base, p).rem(modulus, p);
            }
            base = base.mul(&base, p).rem(modulus, p);
        }
        res
    }
}

pub fn is_cubic_irreducible(curve: &Curve) -> bool {
    let p = curve.p;
    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    let x = Poly::from_coeffs(vec![0, 1], p);
    let xp = x.pow_mod(p, &f, p);
    let diff = xp.sub(&x, p);
    Poly::gcd(diff, f, p).deg() == 0
}

fn edf_split(f: &Poly, d: usize, p: u64, rng: &mut Rng) -> Vec<Poly> {
    let deg = f.deg() as usize;
    if deg == d {
        return vec![f.make_monic(p)];
    }
    let exp = U256::pow_u64(p, d as u32).sub_u64(1).div_rem_u64(2).0;
    loop {
        let mut coeffs = Vec::with_capacity(deg);
        for _ in 0..deg {
            coeffs.push(rng.gen_range(p));
        }
        let a = Poly::from_coeffs(coeffs, p);
        if a.deg() <= 0 {
            continue;
        }
        let g1 = Poly::gcd(a.clone(), f.clone(), p);
        if g1.deg() > 0 && (g1.deg() as usize) < deg {
            let q = f.div_rem(&g1, p).0.make_monic(p);
            let mut left = edf_split(&g1, d, p, rng);
            left.extend(edf_split(&q, d, p, rng));
            return left;
        }
        let b = a.pow_mod_u256(exp, f, p).sub(&Poly::one(), p);
        let g = Poly::gcd(b, f.clone(), p);
        if g.deg() > 0 && (g.deg() as usize) < deg {
            let q = f.div_rem(&g, p).0.make_monic(p);
            let mut left = edf_split(&g, d, p, rng);
            left.extend(edf_split(&q, d, p, rng));
            return left;
        }
    }
}

/// Exact DDF + Cantor-Zassenhaus factorization of a monic squarefree polynomial over F_p[x].
pub fn factor_squarefree(poly: &Poly, p: u64, rng: &mut Rng) -> Vec<Poly> {
    let mut f = poly.make_monic(p);
    let mut factors = Vec::new();
    let x = Poly::from_coeffs(vec![0, 1], p);
    let mut x_pow = x.clone();
    let mut d = 1usize;
    while (f.deg() as usize) >= 2 * d {
        x_pow = x_pow.pow_mod(p, &f, p);
        let g = Poly::gcd(x_pow.sub(&x, p), f.clone(), p);
        if g.deg() > 0 {
            let split = edf_split(&g, d, p, rng);
            factors.extend(split);
            f = f.div_rem(&g, p).0.make_monic(p);
            x_pow = x_pow.rem(&f, p);
        }
        d += 1;
    }
    if f.deg() > 0 {
        factors.push(f.make_monic(p));
    }
    // Verify exact factorization product
    let mut prod = Poly::one();
    for fac in &factors {
        prod = prod.mul(fac, p);
    }
    assert_eq!(prod, poly.make_monic(p), "factorization product mismatch");
    factors.sort_by_key(|fac| (fac.deg(), fac.c.clone()));
    factors
}

pub fn roots_fp(poly: &Poly, p: u64, rng: &mut Rng) -> Vec<u64> {
    let f = poly.make_monic(p);
    let x = Poly::from_coeffs(vec![0, 1], p);
    let g = Poly::gcd(x.pow_mod(p, &f, p).sub(&x, p), f, p);
    if g.deg() <= 0 {
        return Vec::new();
    }
    let linear = edf_split(&g, 1, p, rng);
    let mut roots: Vec<u64> = linear
        .into_iter()
        .map(|lin| {
            assert_eq!(lin.deg(), 1);
            let r = fp_neg(lin.c[0], p);
            assert_eq!(poly.eval(r, p), 0, "root verification failed");
            r
        })
        .collect();
    roots.sort_unstable();
    roots
}

// ============================================================================
// Cubic Extension Field L_2 = F_p[theta] / (theta^3 + A*theta + B)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct L2Elem {
    pub c: [u64; 3], // c[0] + c[1]*theta + c[2]*theta^2
}

impl L2Elem {
    pub const ONE: L2Elem = L2Elem { c: [1, 0, 0] };

    pub fn from_fp(v: u64, p: u64) -> Self {
        Self { c: [v % p, 0, 0] }
    }

    pub fn x_minus_theta(x: u64, p: u64) -> Self {
        Self {
            c: [x % p, p - 1, 0],
        }
    }

    pub fn mul(self, rhs: Self, curve: &Curve) -> Self {
        let p = curve.p;
        let a = self.c;
        let b = rhs.c;
        let t0 = fp_mul(a[0], b[0], p);
        let t1 = fp_add(fp_mul(a[0], b[1], p), fp_mul(a[1], b[0], p), p);
        let t2 = fp_add(
            fp_add(fp_mul(a[0], b[2], p), fp_mul(a[1], b[1], p), p),
            fp_mul(a[2], b[0], p),
            p,
        );
        let t3 = fp_add(fp_mul(a[1], b[2], p), fp_mul(a[2], b[1], p), p);
        let t4 = fp_mul(a[2], b[2], p);
        // theta^3 = -A*theta - B, theta^4 = -A*theta^2 - B*theta
        let c0 = fp_sub(t0, fp_mul(t3, curve.b, p), p);
        let c1 = fp_sub(
            fp_sub(t1, fp_mul(t3, curve.a, p), p),
            fp_mul(t4, curve.b, p),
            p,
        );
        let c2 = fp_sub(t2, fp_mul(t4, curve.a, p), p);
        Self { c: [c0, c1, c2] }
    }

    pub fn mul_c(self, rhs: Self, curve: &Curve, c: &mut OpCounter) -> Self {
        let p = curve.p;
        let a = self.c;
        let b = rhs.c;
        let t0 = fp_mul_c(a[0], b[0], p, c);
        let t1 = fp_add(fp_mul_c(a[0], b[1], p, c), fp_mul_c(a[1], b[0], p, c), p);
        let t2 = fp_add(
            fp_add(fp_mul_c(a[0], b[2], p, c), fp_mul_c(a[1], b[1], p, c), p),
            fp_mul_c(a[2], b[0], p, c),
            p,
        );
        let t3 = fp_add(fp_mul_c(a[1], b[2], p, c), fp_mul_c(a[2], b[1], p, c), p);
        let t4 = fp_mul_c(a[2], b[2], p, c);
        let c0 = fp_sub(t0, fp_mul_c(t3, curve.b, p, c), p);
        let c1 = fp_sub(
            fp_sub(t1, fp_mul_c(t3, curve.a, p, c), p),
            fp_mul_c(t4, curve.b, p, c),
            p,
        );
        let c2 = fp_sub(t2, fp_mul_c(t4, curve.a, p, c), p);
        Self { c: [c0, c1, c2] }
    }

    pub fn pow_u128(self, mut exp: u128, curve: &Curve) -> Self {
        let mut res = Self::ONE;
        let mut base = self;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(base, curve);
            }
            base = base.mul(base, curve);
            exp >>= 1;
        }
        res
    }

    pub fn pow_u128_c(self, mut exp: u128, curve: &Curve, c: &mut OpCounter) -> Self {
        let mut res = Self::ONE;
        let mut base = self;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul_c(base, curve, c);
            }
            base = base.mul_c(base, curve, c);
            exp >>= 1;
        }
        res
    }

    /// Exact Frobenius norm N_{L_2/F_p}(alpha) = alpha^(p^2 + p + 1).
    pub fn norm_frob(self, curve: &Curve) -> u64 {
        let p = curve.p as u128;
        let exp = p * p + p + 1;
        let n = self.pow_u128(exp, curve);
        assert_eq!(n.c[1], 0, "Frobenius norm must lie in F_p");
        assert_eq!(n.c[2], 0, "Frobenius norm must lie in F_p");
        n.c[0]
    }

    /// Exact 3x3 multiplication-matrix determinant norm N_{L_2/F_p}(alpha).
    pub fn norm_det(self, curve: &Curve) -> u64 {
        let p = curve.p;
        let col0 = self.c;
        let col1 = self.mul(L2Elem { c: [0, 1, 0] }, curve).c;
        let col2 = self.mul(L2Elem { c: [0, 0, 1] }, curve).c;
        let m0 = fp_sub(fp_mul(col1[1], col2[2], p), fp_mul(col1[2], col2[1], p), p);
        let m1 = fp_sub(fp_mul(col1[0], col2[2], p), fp_mul(col1[2], col2[0], p), p);
        let m2 = fp_sub(fp_mul(col1[0], col2[1], p), fp_mul(col1[1], col2[0], p), p);
        let t0 = fp_mul(col0[0], m0, p);
        let t1 = fp_mul(col0[1], m1, p);
        let t2 = fp_mul(col0[2], m2, p);
        fp_add(fp_sub(t0, t1, p), t2, p)
    }
}

// ============================================================================
// General Simple Field Factor K = F_p[theta]/(f(theta)) & Quadratic Tower M = K[y]/(y^2 - alpha)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ExtField {
    pub p: u64,
    pub modulus: Poly, // monic irreducible of degree d in {1, 2, 3, 4}
    pub deg: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExtElem {
    pub c: Vec<u64>, // fixed length = field.deg
}

impl ExtField {
    pub fn new(p: u64, modulus: Poly) -> Self {
        let m = modulus.make_monic(p);
        let deg = m.deg() as usize;
        assert!((1..=4).contains(&deg));
        Self { p, modulus: m, deg }
    }

    pub fn zero(&self) -> ExtElem {
        ExtElem { c: vec![0; self.deg] }
    }

    pub fn one(&self) -> ExtElem {
        let mut c = vec![0; self.deg];
        c[0] = 1;
        ExtElem { c }
    }

    pub fn from_fp(&self, v: u64) -> ExtElem {
        let mut c = vec![0; self.deg];
        c[0] = v % self.p;
        ExtElem { c }
    }

    pub fn theta(&self) -> ExtElem {
        if self.deg == 1 {
            // theta + c0 = 0 => theta = -c0
            self.from_fp(fp_neg(self.modulus.c[0], self.p))
        } else {
            let mut c = vec![0; self.deg];
            c[1] = 1;
            ExtElem { c }
        }
    }

    fn reduce_poly(&self, poly: &Poly) -> ExtElem {
        let r = poly.rem(&self.modulus, self.p);
        let mut c = vec![0; self.deg];
        for (i, &v) in r.c.iter().enumerate() {
            c[i] = v;
        }
        ExtElem { c }
    }

    pub fn add(&self, a: &ExtElem, b: &ExtElem) -> ExtElem {
        ExtElem {
            c: (0..self.deg)
                .map(|i| fp_add(a.c[i], b.c[i], self.p))
                .collect(),
        }
    }

    pub fn sub(&self, a: &ExtElem, b: &ExtElem) -> ExtElem {
        ExtElem {
            c: (0..self.deg)
                .map(|i| fp_sub(a.c[i], b.c[i], self.p))
                .collect(),
        }
    }

    pub fn neg(&self, a: &ExtElem) -> ExtElem {
        ExtElem {
            c: a.c.iter().map(|&v| fp_neg(v, self.p)).collect(),
        }
    }

    pub fn mul(&self, a: &ExtElem, b: &ExtElem) -> ExtElem {
        let pa = Poly::from_coeffs(a.c.clone(), self.p);
        let pb = Poly::from_coeffs(b.c.clone(), self.p);
        self.reduce_poly(&pa.mul(&pb, self.p))
    }

    pub fn pow_u256(&self, base: &ExtElem, exp: U256) -> ExtElem {
        let mut res = self.one();
        let mut cur = base.clone();
        let bl = exp.bit_len();
        for i in 0..bl {
            if exp.bit(i) {
                res = self.mul(&res, &cur);
            }
            cur = self.mul(&cur, &cur);
        }
        res
    }

    pub fn inv(&self, a: &ExtElem) -> ExtElem {
        // Extended Euclidean on polynomials over F_p
        let mut r0 = self.modulus.clone();
        let mut r1 = Poly::from_coeffs(a.c.clone(), self.p);
        assert!(!r1.is_zero(), "ExtElem division by zero");
        let mut t0 = Poly::zero();
        let mut t1 = Poly::one();
        while !r1.is_zero() {
            let (q, rem) = r0.div_rem(&r1, self.p);
            let nt = t0.sub(&q.mul(&t1, self.p), self.p);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = nt;
        }
        assert_eq!(r0.deg(), 0, "ExtField modulus not irreducible");
        let inv_lc = fp_inv(r0.c[0], self.p);
        let scaled = Poly::from_coeffs(
            t0.c.iter().map(|&v| fp_mul(v, inv_lc, self.p)).collect(),
            self.p,
        );
        self.reduce_poly(&scaled)
    }

    pub fn is_square(&self, a: &ExtElem) -> bool {
        if a.c.iter().all(|&v| v == 0) {
            return true;
        }
        let exp = U256::pow_u64(self.p, self.deg as u32)
            .sub_u64(1)
            .div_rem_u64(2)
            .0;
        self.pow_u256(a, exp) == self.one()
    }

    pub fn sqrt(&self, a: &ExtElem, rng: &mut Rng) -> Option<ExtElem> {
        if a.c.iter().all(|&v| v == 0) {
            return Some(self.zero());
        }
        if !self.is_square(a) {
            return None;
        }
        if self.deg == 1 {
            return tonelli_shanks(a.c[0], self.p).map(|r| self.from_fp(r));
        }
        // Tonelli-Shanks in K = F_{p^d}
        let mut q = U256::pow_u64(self.p, self.deg as u32).sub_u64(1);
        let mut s = 0u32;
        while (q.0[0] & 1) == 0 {
            q = q.div_rem_u64(2).0;
            s += 1;
        }
        // Find non-square z in K
        let z = loop {
            let cand = ExtElem {
                c: (0..self.deg).map(|_| rng.gen_range(self.p)).collect(),
            };
            if !cand.c.iter().all(|&v| v == 0) && !self.is_square(&cand) {
                break cand;
            }
        };
        let mut m = s;
        let mut c = self.pow_u256(&z, q);
        let mut t = self.pow_u256(a, q);
        let q_plus_1_half = {
            // (q + 1) / 2 where q is odd => (q - 1)/2 + 1
            let half = q.sub_u64(1).div_rem_u64(2).0;
            // add 1
            let mut limbs = half.0;
            let mut carry = 1u128;
            for limb in &mut limbs {
                let sum = *limb as u128 + carry;
                *limb = sum as u64;
                carry = sum >> 64;
            }
            U256(limbs)
        };
        let mut r = self.pow_u256(a, q_plus_1_half);
        let one = self.one();
        while t != one {
            let mut i = 1u32;
            let mut tmp = self.mul(&t, &t);
            while tmp != one {
                tmp = self.mul(&tmp, &tmp);
                i += 1;
            }
            let mut b = c.clone();
            for _ in 0..(m - i - 1) {
                b = self.mul(&b, &b);
            }
            m = i;
            c = self.mul(&b, &b);
            t = self.mul(&t, &c);
            r = self.mul(&r, &b);
        }
        assert_eq!(self.mul(&r, &r), *a, "ExtField sqrt verification failed");
        Some(r)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QuadElem {
    pub u: ExtElem,
    pub v: ExtElem, // u + v * y where y^2 = alpha
}

impl QuadElem {
    pub fn one(k: &ExtField) -> Self {
        Self {
            u: k.one(),
            v: k.zero(),
        }
    }

    pub fn mul(&self, rhs: &Self, k: &ExtField, alpha: &ExtElem) -> Self {
        let uu = k.mul(&self.u, &rhs.u);
        let vv = k.mul(&self.v, &rhs.v);
        let u_out = k.add(&uu, &k.mul(&vv, alpha));
        let v_out = k.add(&k.mul(&self.u, &rhs.v), &k.mul(&self.v, &rhs.u));
        Self { u: u_out, v: v_out }
    }

    pub fn pow_u256(&self, exp: U256, k: &ExtField, alpha: &ExtElem) -> Self {
        let mut res = Self::one(k);
        let mut cur = self.clone();
        let bl = exp.bit_len();
        for i in 0..bl {
            if exp.bit(i) {
                res = res.mul(&cur, k, alpha);
            }
            cur = cur.mul(&cur, k, alpha);
        }
        res
    }
}

/// Simple factor of the 3-torsion etale algebra A_3 = L_3[y] / (y^2 - (theta^3 + A*theta + B)).
#[derive(Clone, Debug)]
pub enum A3Factor {
    /// alpha_i = theta^3 + A*theta + B is a square in K_i = F_p[theta]/(f_i(theta)), with y_i in K_i.
    Split {
        field: ExtField,
        theta: ExtElem,
        y_t: ExtElem,
        lam_t: ExtElem,
        has_cubic_quotient: bool,
        cubic_exp: U256,
    },
    /// alpha_i is non-square in K_i, so M_i = K_i[y]/(y^2 - alpha_i) ~= F_{p^(2*deg)}.
    Quadratic {
        field: ExtField,
        theta: ExtElem,
        alpha: ExtElem,
        slope_coeff: ExtElem, // (3*theta^2 + A) / (2*alpha) in K_i
        cubic_exp: U256,
    },
}

impl A3Factor {
    pub fn total_deg(&self) -> usize {
        match self {
            A3Factor::Split { field, .. } => field.deg,
            A3Factor::Quadratic { field, .. } => 2 * field.deg,
        }
    }

    pub fn has_nontrivial_cubic_quotient(&self) -> bool {
        match self {
            A3Factor::Split {
                has_cubic_quotient, ..
            } => *has_cubic_quotient,
            A3Factor::Quadratic { .. } => true, // 3 | (p^2 - 1) | (p^(2r) - 1) for every p > 3
        }
    }

    /// Evaluates delta_{3, T_i}(P) in K_i^*/(K_i^*)^3 or M_i^*/(M_i^*)^3 and returns whether it equals 1.
    /// Also returns a canonical tag (0 if 1, nonzero otherwise).
    pub fn eval_delta3_is_one(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        match self {
            A3Factor::Split {
                field,
                theta,
                y_t,
                lam_t,
                has_cubic_quotient,
                cubic_exp,
            } => {
                if !*has_cubic_quotient {
                    return true;
                }
                let xp = field.from_fp(pt.x);
                let yp = field.from_fp(pt.y);
                if xp == *theta && yp == *y_t {
                    // At T itself: uniformizer identity gives (2*y_T)^(-(p^d - 1)/3)
                    let two_y = field.add(y_t, y_t);
                    let inv_two_y = field.inv(&two_y);
                    return field.pow_u256(&inv_two_y, *cubic_exp) == field.one();
                }
                let dx = field.sub(&xp, theta);
                let val = field.sub(&field.sub(&yp, &field.mul(lam_t, &dx)), y_t);
                field.pow_u256(&val, *cubic_exp) == field.one()
            }
            A3Factor::Quadratic {
                field,
                theta,
                alpha,
                slope_coeff,
                cubic_exp,
            } => {
                let xp = field.from_fp(pt.x);
                let yp = field.from_fp(pt.y);
                let dx = field.sub(&xp, theta);
                // l_T(P) = y_P - (1 + slope_coeff * (x_P - theta)) * y
                let v_pos = field.add(&field.one(), &field.mul(slope_coeff, &dx));
                let elem = QuadElem {
                    u: yp,
                    v: field.neg(&v_pos),
                };
                elem.pow_u256(*cubic_exp, field, alpha) == QuadElem::one(field)
            }
        }
    }
}

pub fn build_psi3_etale_factors(curve: &Curve, rng: &mut Rng) -> (Vec<usize>, Vec<A3Factor>) {
    let p = curve.p;
    // psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2
    let c0 = fp_neg(fp_mul(curve.a, curve.a, p), p);
    let c1 = fp_mul(12 % p, curve.b, p);
    let c2 = fp_mul(6 % p, curve.a, p);
    let c3 = 0u64;
    let c4 = 3 % p;
    let psi3 = Poly::from_coeffs(vec![c0, c1, c2, c3, c4], p);
    let irreducibles = factor_squarefree(&psi3, p, rng);
    let deg_pattern: Vec<usize> = irreducibles.iter().map(|f| f.deg() as usize).collect();

    let mut factors = Vec::new();
    for f in irreducibles {
        let field = ExtField::new(p, f);
        let theta = field.theta();
        let t2 = field.mul(&theta, &theta);
        let t3 = field.mul(&t2, &theta);
        let a_el = field.from_fp(curve.a);
        let b_el = field.from_fp(curve.b);
        let alpha = field.add(&field.add(&t3, &field.mul(&a_el, &theta)), &b_el);
        assert!(
            alpha.c.iter().any(|&v| v != 0),
            "3-torsion cannot have y = 0"
        );
        let three_t2_a = field.add(&field.mul(&field.from_fp(3 % p), &t2), &a_el);

        if let Some(y_t) = field.sqrt(&alpha, rng) {
            let two_y = field.add(&y_t, &y_t);
            let lam_t = field.mul(&three_t2_a, &field.inv(&two_y));
            let pm1 = U256::pow_u64(p, field.deg as u32).sub_u64(1);
            let (q, rem) = pm1.div_rem_u64(3);
            factors.push(A3Factor::Split {
                field,
                theta,
                y_t,
                lam_t,
                has_cubic_quotient: rem == 0,
                cubic_exp: q,
            });
        } else {
            let two_alpha = field.add(&alpha, &alpha);
            let slope_coeff = field.mul(&three_t2_a, &field.inv(&two_alpha));
            let pm1 = U256::pow_u64(p, (2 * field.deg) as u32).sub_u64(1);
            let (q, rem) = pm1.div_rem_u64(3);
            assert_eq!(rem, 0, "3 must divide p^(2*d) - 1 for every prime p > 3");
            factors.push(A3Factor::Quadratic {
                field,
                theta,
                alpha,
                slope_coeff,
                cubic_exp: q,
            });
        }
    }
    (deg_pattern, factors)
}

// ============================================================================
// Panel 1: Positive Controls (2-Descent & 3-Descent)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Control1ARow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub hom_pairs: usize,
    pub hom_exact: usize,
    pub rec_trials: usize,
    pub rec_exact: usize,
    pub quartic_checked: usize,
    pub quartic_roots0: usize,
    pub quartic_roots4: usize,
    pub quartic_delta2_matches: usize,
}

#[derive(Clone, Debug)]
pub struct Control1BRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub hom_pairs: usize,
    pub hom_exact: usize,
    pub rec_trials: usize,
    pub rec_exact: usize,
    pub a3_engine_nontrivial: bool,
}

pub fn eval_delta2_full_torsion(pt: Point, e1: u64, e2: u64, e3: u64, p: u64) -> (i8, i8) {
    if pt.inf {
        return (1, 1);
    }
    if pt.x == e1 {
        let c1 = legendre_fp(fp_mul(fp_sub(e1, e2, p), fp_sub(e1, e3, p), p), p);
        let c2 = legendre_fp(fp_sub(e1, e2, p), p);
        (c1, c2)
    } else if pt.x == e2 {
        let c1 = legendre_fp(fp_sub(e2, e1, p), p);
        let c2 = legendre_fp(fp_mul(fp_sub(e2, e1, p), fp_sub(e2, e3, p), p), p);
        (c1, c2)
    } else if pt.x == e3 {
        let c1 = legendre_fp(fp_sub(e3, e1, p), p);
        let c2 = legendre_fp(fp_sub(e3, e2, p), p);
        (c1, c2)
    } else {
        (
            legendre_fp(fp_sub(pt.x, e1, p), p),
            legendre_fp(fp_sub(pt.x, e2, p), p),
        )
    }
}

pub fn eval_delta3_rational(pt: Point, x_t: u64, y_t: u64, lam_t: u64, p: u64) -> u64 {
    if pt.inf {
        return 1;
    }
    let exp = (p - 1) / 3;
    if pt.x == x_t && pt.y == y_t {
        let two_y = fp_add(y_t, y_t, p);
        return fp_pow(fp_inv(two_y, p), exp, p);
    }
    let dx = fp_sub(pt.x, x_t, p);
    let val = fp_sub(fp_sub(pt.y, fp_mul(lam_t, dx, p), p), y_t, p);
    assert_ne!(val, 0, "tangent at T only vanishes at T");
    fp_pow(val, exp, p)
}

pub fn halving_quartic(curve: &Curve, x0: u64) -> Poly {
    let p = curve.p;
    // g_{x0}(u) = u^4 - 4 x0 u^3 - 2 A u^2 - (8 B + 4 A x0) u + (A^2 - 4 B x0)
    let c4 = 1u64;
    let c3 = fp_neg(fp_mul(4 % p, x0, p), p);
    let c2 = fp_neg(fp_mul(2 % p, curve.a, p), p);
    let c1 = fp_neg(
        fp_add(
            fp_mul(8 % p, curve.b, p),
            fp_mul(4 % p, fp_mul(curve.a, x0, p), p),
            p,
        ),
        p,
    );
    let c0 = fp_sub(
        fp_mul(curve.a, curve.a, p),
        fp_mul(4 % p, fp_mul(curve.b, x0, p), p),
        p,
    );
    Poly::from_coeffs(vec![c0, c1, c2, c3, c4], p)
}

pub fn run_control_1a(cfg: &SeedsConfig) -> Vec<Control1ARow> {
    let mut c_rng = Rng::new(cfg.c1a_curve_seed);
    let mut h_rng = Rng::new(cfg.c1a_hom_seed);
    let mut r_rng = Rng::new(cfg.c1a_rec_seed);
    let mut q_rng = Rng::new(cfg.c1a_rec_seed ^ 0xa5a5_5a5a);
    let mut rows = Vec::new();

    for (&bits, &count) in cfg.p1_bit_rungs.iter().zip(cfg.p1_curves_per_rung.iter()) {
        for _ in 0..count {
            let (curve, e1, e2, e3) = loop {
                let p = gen_prime_bits(bits, &mut c_rng);
                let e1 = c_rng.gen_range(p);
                let e2 = c_rng.gen_range(p);
                let e3 = fp_neg(fp_add(e1, e2, p), p);
                if e1 == e2 || e1 == e3 || e2 == e3 {
                    continue;
                }
                let a = fp_add(
                    fp_add(fp_mul(e1, e2, p), fp_mul(e1, e3, p), p),
                    fp_mul(e2, e3, p),
                    p,
                );
                let b = fp_neg(fp_mul(fp_mul(e1, e2, p), e3, p), p);
                if let Some(curve) = Curve::new(p, a, b) {
                    break (curve, e1, e2, e3);
                }
            };
            let order = curve.exact_order();
            assert_eq!(order % 4, 0, "full 2-torsion implies 4 | #E");

            // Homomorphism audit
            let mut hom_exact = 0usize;
            for idx in 0..cfg.c1a_hom_pairs {
                let p1 = if idx == 0 {
                    Point::new(e1, 0)
                } else if idx == 1 {
                    Point::new(e2, 0)
                } else if idx == 2 {
                    Point::new(e3, 0)
                } else {
                    curve.random_point(&mut h_rng)
                };
                let p2 = if idx == 0 {
                    Point::new(e2, 0)
                } else {
                    curve.random_point(&mut h_rng)
                };
                let d1 = eval_delta2_full_torsion(p1, e1, e2, e3, curve.p);
                let d2 = eval_delta2_full_torsion(p2, e1, e2, e3, curve.p);
                let d12 = eval_delta2_full_torsion(curve.add(p1, p2), e1, e2, e3, curve.p);
                if d12 == (d1.0 * d2.0, d1.1 * d2.1) {
                    hom_exact += 1;
                }
            }

            // O(1) parity recovery without using #E
            let base = loop {
                let pt = curve.random_point(&mut r_rng);
                if eval_delta2_full_torsion(pt, e1, e2, e3, curve.p) != (1, 1) {
                    break pt;
                }
            };
            let mut rec_exact = 0usize;
            for _ in 0..cfg.c1a_rec_trials {
                let k = 1 + r_rng.gen_range(curve.p.saturating_sub(2).max(16));
                let q = curve.mul(base, k);
                let dq = eval_delta2_full_torsion(q, e1, e2, e3, curve.p);
                let pred_even = dq == (1, 1);
                if pred_even == (k.is_multiple_of(2)) {
                    rec_exact += 1;
                }
            }

            // Halving quartic contrast check (64 points per curve)
            let q_check = 64usize;
            let mut roots0 = 0usize;
            let mut roots4 = 0usize;
            let mut matches = 0usize;
            for _ in 0..q_check {
                let pt = loop {
                    let c = curve.random_point(&mut q_rng);
                    if c.y != 0 {
                        break c;
                    }
                };
                let d = eval_delta2_full_torsion(pt, e1, e2, e3, curve.p);
                let g = halving_quartic(&curve, pt.x);
                let rts = roots_fp(&g, curve.p, &mut q_rng);
                if rts.is_empty() {
                    roots0 += 1;
                    if d != (1, 1) {
                        matches += 1;
                    }
                } else if rts.len() == 4 {
                    roots4 += 1;
                    if d == (1, 1) {
                        matches += 1;
                    }
                }
            }

            rows.push(Control1ARow {
                bits,
                p: curve.p,
                a: curve.a,
                b: curve.b,
                order,
                hom_pairs: cfg.c1a_hom_pairs,
                hom_exact,
                rec_trials: cfg.c1a_rec_trials,
                rec_exact,
                quartic_checked: q_check,
                quartic_roots0: roots0,
                quartic_roots4: roots4,
                quartic_delta2_matches: matches,
            });
        }
    }
    rows
}

pub fn run_control_1b(cfg: &SeedsConfig) -> Vec<Control1BRow> {
    let mut c_rng = Rng::new(cfg.c1b_curve_seed);
    let mut h_rng = Rng::new(cfg.c1b_hom_seed);
    let mut r_rng = Rng::new(cfg.c1b_rec_seed);
    let mut a3_rng = Rng::new(cfg.c1b_rec_seed ^ 0x3333_cccc);
    let mut rows = Vec::new();

    for (&bits, &count) in cfg.p1_bit_rungs.iter().zip(cfg.p1_curves_per_rung.iter()) {
        for _ in 0..count {
            let (curve, x_t, y_t, lam_t) = loop {
                let p = gen_prime_bits_mod3_eq1(bits, &mut c_rng);
                let lam = c_rng.gen_range_nonzero(p);
                let yt = c_rng.gen_range_nonzero(p);
                let xt = fp_mul(fp_mul(lam, lam, p), fp_inv(3, p), p);
                let a = fp_sub(
                    fp_mul(2, fp_mul(lam, yt, p), p),
                    fp_mul(3, fp_mul(xt, xt, p), p),
                    p,
                );
                let x3 = fp_mul(fp_mul(xt, xt, p), xt, p);
                let b = fp_sub(fp_sub(fp_mul(yt, yt, p), x3, p), fp_mul(a, xt, p), p);
                if let Some(curve) = Curve::new(p, a, b) {
                    let t_pt = Point::new(xt, yt);
                    if curve.is_on_curve(t_pt) && curve.mul(t_pt, 3).inf {
                        break (curve, xt, yt, lam);
                    }
                }
            };
            let order = curve.exact_order();
            assert_eq!(order % 3, 0, "rational 3-torsion implies 3 | #E");
            let t_pt = Point::new(x_t, y_t);

            let mut hom_exact = 0usize;
            for idx in 0..cfg.c1b_hom_pairs {
                let p1 = if idx == 0 {
                    t_pt
                } else if idx == 1 {
                    curve.neg(t_pt)
                } else {
                    curve.random_point(&mut h_rng)
                };
                let p2 = if idx == 0 {
                    t_pt
                } else {
                    curve.random_point(&mut h_rng)
                };
                let d1 = eval_delta3_rational(p1, x_t, y_t, lam_t, curve.p);
                let d2 = eval_delta3_rational(p2, x_t, y_t, lam_t, curve.p);
                let d12 = eval_delta3_rational(curve.add(p1, p2), x_t, y_t, lam_t, curve.p);
                if d12 == fp_mul(d1, d2, curve.p) {
                    hom_exact += 1;
                }
            }

            let base = loop {
                let pt = curve.random_point(&mut r_rng);
                if eval_delta3_rational(pt, x_t, y_t, lam_t, curve.p) != 1 {
                    break pt;
                }
            };
            let omega = eval_delta3_rational(base, x_t, y_t, lam_t, curve.p);
            let omega2 = fp_mul(omega, omega, curve.p);
            assert_ne!(omega, 1);
            assert_eq!(fp_mul(omega2, omega, curve.p), 1);

            let mut rec_exact = 0usize;
            for _ in 0..cfg.c1b_rec_trials {
                let k = 1 + r_rng.gen_range(curve.p.saturating_sub(2).max(16));
                let q = curve.mul(base, k);
                let dq = eval_delta3_rational(q, x_t, y_t, lam_t, curve.p);
                let pred = if dq == 1 {
                    0
                } else if dq == omega {
                    1
                } else if dq == omega2 {
                    2
                } else {
                    99
                };
                if pred == (k % 3) {
                    rec_exact += 1;
                }
            }

            // Cross-check general A_3 engine sees nontrivial 3-descent on base
            let (_degs, a3_factors) = build_psi3_etale_factors(&curve, &mut a3_rng);
            let a3_nontrivial = a3_factors.iter().any(|fac| !fac.eval_delta3_is_one(base));

            rows.push(Control1BRow {
                bits,
                p: curve.p,
                a: curve.a,
                b: curve.b,
                order,
                hom_pairs: cfg.c1b_hom_pairs,
                hom_exact,
                rec_trials: cfg.c1b_rec_trials,
                rec_exact,
                a3_engine_nontrivial: a3_nontrivial,
            });
        }
    }
    rows
}

// ============================================================================
// Panel 2: Prime-Order E(F_p) Exact 2-Descent (L_2) & 3-Descent (L_3) Annihilation
// ============================================================================

#[derive(Clone, Debug)]
pub struct PrimeCurveInst {
    pub bits: u32,
    pub curve: Curve,
    pub order: u64,
    pub gen: Point,
    pub torus_prime: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub torus_prime: u64,
    pub f_irreducible: bool,
    pub p2a_points: usize,
    pub p2a_norm_exact: usize,
    pub p2a_chi_l2_one: usize,
    pub p2a_entropy_bits: f64,
    pub p2a_mi_bits: f64,
    pub psi3_deg_pattern: String,
    pub a3_nontrivial_factors: usize,
    pub p2b_points: usize,
    pub p2b_all_factors_one: usize,
}

pub fn generate_prime_curves(cfg: &SeedsConfig) -> Vec<PrimeCurveInst> {
    let mut rng = Rng::new(cfg.p2_curve_seed);
    let mut curves = Vec::new();
    for (&bits, &count) in cfg.p2_bit_rungs.iter().zip(cfg.p2_curves_per_rung.iter()) {
        for _ in 0..count {
            let inst = loop {
                let p = gen_prime_bits(bits, &mut rng);
                let Some(r_tor) = find_torus_prime(p, &cfg.p3_torus_primes) else {
                    continue;
                };
                let mut found = None;
                for _ in 0..40 {
                    let a = rng.gen_range(p);
                    let b = rng.gen_range_nonzero(p);
                    let Some(curve) = Curve::new(p, a, b) else {
                        continue;
                    };
                    if !is_cubic_irreducible(&curve) {
                        continue;
                    }
                    let n = curve.exact_order();
                    if n > 3 && n != p && is_prime(n) && gcd_u64(6, n) == 1 {
                        let gen = loop {
                            let pt = curve.random_point(&mut rng);
                            if !pt.inf {
                                assert!(curve.mul(pt, n).inf);
                                break pt;
                            }
                        };
                        found = Some(PrimeCurveInst {
                            bits,
                            curve,
                            order: n,
                            gen,
                            torus_prime: r_tor,
                        });
                        break;
                    }
                }
                if let Some(inst) = found {
                    break inst;
                }
            };
            curves.push(inst);
        }
    }
    curves
}

pub fn run_panel2(cfg: &SeedsConfig, curves: &[PrimeCurveInst]) -> Vec<Panel2Row> {
    let mut rng2a = Rng::new(cfg.p2_points_2a_seed);
    let mut rng2b = Rng::new(cfg.p2_points_2b_seed);
    let mut rows = Vec::new();

    for inst in curves {
        let curve = &inst.curve;
        let p = curve.p;
        let f_irred = is_cubic_irreducible(curve);
        let p128 = p as u128;
        let exp2 = (p128 * p128 * p128 - 1) / 2;

        let mut norm_exact = 0usize;
        let mut chi_one = 0usize;
        let mut counts_chi_k = [[0usize; 2]; 2]; // [chi_is_one][k % 2]
        for _ in 0..cfg.p2_points_2a {
            let k = rng2a.gen_range_nonzero(inst.order);
            let pt = curve.mul(inst.gen, k);
            let alpha = L2Elem::x_minus_theta(pt.x, p);
            let nf = alpha.norm_frob(curve);
            let nd = alpha.norm_det(curve);
            let y2 = fp_mul(pt.y, pt.y, p);
            if nf == y2 && nd == y2 {
                norm_exact += 1;
            }
            let chi = alpha.pow_u128(exp2, curve);
            let is_one = chi == L2Elem::ONE;
            if is_one {
                chi_one += 1;
                counts_chi_k[1][(k & 1) as usize] += 1;
            } else {
                counts_chi_k[0][(k & 1) as usize] += 1;
            }
        }
        let n_tot = cfg.p2_points_2a as f64;
        let p1 = chi_one as f64 / n_tot;
        let p0 = 1.0 - p1;
        let mut ent = 0.0;
        if p1 > 0.0 {
            ent -= p1 * p1.log2();
        }
        if p0 > 0.0 {
            ent -= p0 * p0.log2();
        }
        let mi = discrete_mi_2d(&counts_chi_k);

        let (deg_pattern, a3_factors) = build_psi3_etale_factors(curve, &mut rng2b);
        let deg_str = deg_pattern
            .iter()
            .map(|d| d.to_string())
            .collect::<Vec<_>>()
            .join("+");
        let nontrivial_factors = a3_factors
            .iter()
            .filter(|f| f.has_nontrivial_cubic_quotient())
            .count();

        let mut p2b_one = 0usize;
        for _ in 0..cfg.p2_points_2b {
            let k = rng2b.gen_range_nonzero(inst.order);
            let pt = curve.mul(inst.gen, k);
            if a3_factors.iter().all(|fac| fac.eval_delta3_is_one(pt)) {
                p2b_one += 1;
            }
        }

        rows.push(Panel2Row {
            bits: inst.bits,
            p,
            a: curve.a,
            b: curve.b,
            order: inst.order,
            torus_prime: inst.torus_prime,
            f_irreducible: f_irred,
            p2a_points: cfg.p2_points_2a,
            p2a_norm_exact: norm_exact,
            p2a_chi_l2_one: chi_one,
            p2a_entropy_bits: ent,
            p2a_mi_bits: mi,
            psi3_deg_pattern: deg_str,
            a3_nontrivial_factors: nontrivial_factors,
            p2b_points: cfg.p2_points_2b,
            p2b_all_factors_one: p2b_one,
        });
    }
    rows
}

fn discrete_mi_2d(counts: &[[usize; 2]; 2]) -> f64 {
    let tot: usize = counts.iter().flatten().sum();
    if tot == 0 {
        return 0.0;
    }
    let nf = tot as f64;
    let row_sums = [counts[0][0] + counts[0][1], counts[1][0] + counts[1][1]];
    let col_sums = [counts[0][0] + counts[1][0], counts[0][1] + counts[1][1]];
    let mut mi = 0.0;
    for i in 0..2 {
        for j in 0..2 {
            let c = counts[i][j];
            if c > 0 {
                let pxy = c as f64 / nf;
                let px = row_sums[i] as f64 / nf;
                let py = col_sums[j] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi.max(0.0)
}

fn discrete_mi_table(counts: &[Vec<usize>]) -> f64 {
    let tot: usize = counts.iter().flat_map(|r| r.iter()).sum();
    if tot == 0 {
        return 0.0;
    }
    let nf = tot as f64;
    let rows = counts.len();
    let cols = counts[0].len();
    let row_sums: Vec<usize> = counts.iter().map(|r| r.iter().sum()).collect();
    let col_sums: Vec<usize> = (0..cols)
        .map(|j| (0..rows).map(|i| counts[i][j]).sum())
        .collect();
    let mut mi = 0.0;
    for i in 0..rows {
        for j in 0..cols {
            let c = counts[i][j];
            if c > 0 {
                let pxy = c as f64 / nf;
                let px = row_sums[i] as f64 / nf;
                let py = col_sums[j] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi.max(0.0)
}

pub fn fwht_in_place(a: &mut [f64]) {
    let n = a.len();
    assert!(n.is_power_of_two());
    let mut len = 1usize;
    while len < n {
        let step = len * 2;
        for i in (0..n).step_by(step) {
            for j in 0..len {
                let u = a[i + j];
                let v = a[i + j + len];
                a[i + j] = u + v;
                a[i + j + len] = u - v;
            }
        }
        len = step;
    }
}

// ============================================================================
// Panel 3: Higher L_2^* Torus Characters, 2-Covering Quartics, B_tor/B_smooth & E2E Solves
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub verified: bool,
    pub ops30: u64,
    pub muls: u64,
    pub invs: u64,
    pub steps: u64,
    pub peak_bytes: usize,
    pub wall_us: u64,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub torus_prime: u64,
    pub entropy_bits: f64,
    pub max_entropy_bits: f64,
    pub hom_pairs: usize,
    pub hom_failures: usize,
    pub hom_fail_rate: f64,
    pub expected_fail_rate: f64,
    pub r3_audited: bool,
    pub r3_hom_fail_rate: f64,
    pub pearson_r: f64,
    pub mi_mod2_bits: f64,
    pub mi_mod2_null_mean: f64,
    pub fwht_peak: f64,
    pub fwht_null_mean: f64,
    pub fwht_null_std: f64,
    pub fwht_z: f64,
    pub quartic_halving_checked: usize,
    pub quartic_unique_root_exact: usize,
    pub nonsq_quartic_c4_qnr: bool,
    pub nonsq_quartic_exact_count: u64,
    pub rel_base_size: usize,
    pub rel_probes: usize,
    pub rel_hits_tor: usize,
    pub rel_hits_smooth: usize,
    pub rel_hits_rand: usize,
    pub rho_ops30_mean: f64,
    pub rho_peak_bytes: usize,
    pub ic_tor_ops30_mean: f64,
    pub ic_rand_ops30_mean: f64,
    pub e2e_verified_count: usize,
    pub e2e_total_count: usize,
}

fn find_torus_root_gen(curve: &Curve, r: u64, rng: &mut Rng) -> L2Elem {
    let p128 = curve.p as u128;
    let exp = (p128 * p128 * p128 - 1) / (r as u128);
    loop {
        let elem = L2Elem {
            c: [
                rng.gen_range(curve.p),
                rng.gen_range(curve.p),
                rng.gen_range(curve.p),
            ],
        };
        if elem.c == [0, 0, 0] {
            continue;
        }
        let z = elem.pow_u128(exp, curve);
        if z != L2Elem::ONE {
            assert_eq!(z.pow_u128(r as u128, curve), L2Elem::ONE);
            assert_eq!(z.norm_frob(curve), 1, "torus generator must have norm 1");
            return z;
        }
    }
}

fn torus_char_index(chi: L2Elem, table: &[L2Elem]) -> usize {
    for (i, &v) in table.iter().enumerate() {
        if v == chi {
            return i;
        }
    }
    panic!("character value not in mu_r(L_2)");
}

/// Build an explicit genus-1 quartic C_a : v^2 = c4*u^4 + c3*u^3 + c2*u^2 + c1*u + c0
/// via projective Mobius pullback x = (alpha*u + beta) / (gamma*u + delta) where c4 is a QNR in F_p,
/// so C_a has 0 points at infinity over F_p yet exact affine point count #C_a(F_p) == #E(F_p).
pub fn count_nonsquare_quartic_model(curve: &Curve, rng: &mut Rng) -> (bool, u64) {
    let p = curve.p;
    // Choose x_inf in F_p such that f(x_inf) = x_inf^3 + A*x_inf + B is a quadratic NON-residue in F_p.
    // Set x = x_inf + 1/u = (x_inf * u + 1) / u.
    // Pulling back y^2 = f(x) and clearing u^4 gives:
    // v^2 = u^4 * f(x_inf + 1/u) = f(x_inf)*u^4 + f'(x_inf)*u^3 + 3*x_inf*u^2 + u.
    // Check: when u -> infinity, leading coeff is c4 = f(x_inf) (QNR -> 0 F_p-points at infinity!),
    // when u = 0, v^2 = 0 -> (0, 0) corresponds to O on E(F_p)!
    // And for every u != 0, x = x_inf + 1/u sweeps F_p \ {x_inf}, where f(x_inf) was QNR so x = x_inf
    // had 0 points on E(F_p) anyway! Hence affine #C_a(F_p) == #E(F_p) EXACTLY!
    let x_inf = loop {
        let cand = rng.gen_range(p);
        if legendre_fp(curve.eval_rhs(cand), p) == -1 {
            break cand;
        }
    };
    let c4 = curve.eval_rhs(x_inf);
    let c3 = fp_add(fp_mul(3, fp_mul(x_inf, x_inf, p), p), curve.a, p);
    let c2 = fp_mul(3, x_inf, p);
    let c1 = 1u64;
    let c0 = 0u64;
    assert_eq!(legendre_fp(c4, p), -1);

    let mut affine_cnt = 0u64;
    for u in 0..p {
        let mut val = c4;
        val = fp_add(fp_mul(val, u, p), c3, p);
        val = fp_add(fp_mul(val, u, p), c2, p);
        val = fp_add(fp_mul(val, u, p), c1, p);
        val = fp_add(fp_mul(val, u, p), c0, p);
        if val == 0 {
            affine_cnt += 1;
        } else if jacobi(val, p) == 1 {
            affine_cnt += 2;
        }
    }
    (true, affine_cnt)
}

/// Cycle-free W = 16 r-adding Pollard rho with Brent cycle detection and O(1) RAM.
pub fn solve_pollard_rho_w16(
    curve: &Curve,
    order: u64,
    g: Point,
    q: Point,
    seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let mut rng = Rng::new(seed);
    let mut steps_total = 0u64;

    // 16 fixed step tuples built in 14 EC additions (O(1) setup, 768 B RAM)
    let mut a_tab = [0u64; 16];
    let mut b_tab = [0u64; 16];
    let mut r_tab = [Point::INF; 16];
    a_tab[0] = 1;
    b_tab[0] = 0;
    r_tab[0] = g;
    a_tab[1] = 0;
    b_tab[1] = 1;
    r_tab[1] = q;
    for i in 2..16 {
        let j1 = rng.gen_range(i as u64) as usize;
        let j2 = rng.gen_range(i as u64) as usize;
        a_tab[i] = fp_add(a_tab[j1], a_tab[j2], order);
        b_tab[i] = fp_add(b_tab[j1], b_tab[j2], order);
        r_tab[i] = curve.add_c(r_tab[j1], r_tab[j2], &mut c);
    }

    let step = |pt: Point, a: u64, b: u64, ctr: &mut OpCounter| -> (Point, u64, u64) {
        let idx = if pt.inf { 0 } else { (pt.x as usize) & 15 };
        let np = curve.add_c(pt, r_tab[idx], ctr);
        let na = fp_add(a, a_tab[idx], order);
        let nb = fp_add(b, b_tab[idx], order);
        (np, na, nb)
    };

    let mut recovered = None;
    for restart in 0..16 {
        let s1 = (restart * 3 + 5) % 16;
        let s2 = (restart * 5 + 11) % 16;
        let a0 = fp_add(a_tab[s1], a_tab[s2], order);
        let b0 = fp_add(b_tab[s1], b_tab[s2], order);
        let p0 = curve.add_c(r_tab[s1], r_tab[s2], &mut c);

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(p0, a0, b0, &mut c);
        steps_total += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step(hare_p, hare_a, hare_b, &mut c);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            steps_total += 1;
            if steps_total > 20 * order {
                break;
            }
        }
        if tort_p == hare_p {
            let db = fp_sub(hare_b, tort_b, order);
            if db != 0 {
                let da = fp_sub(tort_a, hare_a, order);
                let k = fp_mul(da, fp_inv(db, order), order);
                if curve.mul(g, k) == q {
                    recovered = Some(k);
                    break;
                }
            }
        }
    }

    let peak_bytes = std::mem::size_of_val(&a_tab)
        + std::mem::size_of_val(&b_tab)
        + std::mem::size_of_val(&r_tab)
        + 128;
    SolveStats {
        verified: recovered.is_some(),
        ops30: c.ops30(),
        muls: c.muls,
        invs: c.invs,
        steps: steps_total,
        peak_bytes,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Genuine m = 2 Index Calculus solver with factor base size K = floor(N^(1/3)):
/// - When `torus_prime` is `Some(r)`, Phase 1 builds B_tor = { P : chi_r(x(P)-theta) == 1 },
///   charging every EC op AND every L_2 character exponentiation to `ops30`.
/// - When `torus_prime` is `None`, Phase 1 builds unfiltered B_rand of the exact same size K.
pub fn solve_m2_ic(
    curve: &Curve,
    order: u64,
    g: Point,
    q: Point,
    torus_prime: Option<u64>,
    seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let mut rng = Rng::new(seed);
    let k_size = ((0.12 * (order as f64).cbrt()).floor() as usize).max(2);
    let p = curve.p;
    let p128 = p as u128;
    let exp_r = torus_prime.map(|r| (p128 * p128 * p128 - 1) / (r as u128));

    let mut base_pts: Vec<(Point, u64)> = Vec::with_capacity(k_size);
    let mut base_map: HashMap<u64, (u64, u64)> = HashMap::with_capacity(k_size * 2); // x -> (y, scalar)
    let mut steps = 0u64;

    // Phase 1: Factor-base construction with i.i.d. uniform scalars (zero AP bias)
    while base_pts.len() < k_size {
        let cur_s = rng.gen_range_nonzero(order);
        let cur_p = curve.mul_c(g, cur_s, &mut c);
        if !cur_p.inf && !base_map.contains_key(&cur_p.x) {
            let accept = if let Some(er) = exp_r {
                let chi = L2Elem::x_minus_theta(cur_p.x, p).pow_u128_c(er, curve, &mut c);
                chi == L2Elem::ONE
            } else {
                true
            };
            if accept {
                base_map.insert(cur_p.x, (cur_p.y, cur_s));
                base_pts.push((cur_p, cur_s));
            }
        }
        steps += 1;
    }

    // Phase 2: m = 2 target relation search R = a*G + b*Q = sigma_1*P_i + sigma_2*P_j
    let recovered: Option<u64> = 'search: loop {
        let a = rng.gen_range_nonzero(order);
        let b = rng.gen_range_nonzero(order);
        let r_pt = curve.add_c(curve.mul_c(g, a, &mut c), curve.mul_c(q, b, &mut c), &mut c);
        if r_pt.inf {
            continue;
        }
        // Check direct m = 1 hit first
        if let Some(&(by, bs)) = base_map.get(&r_pt.x) {
            let signed_s = if by == r_pt.y { bs } else { fp_neg(bs, order) };
            let k = fp_mul(fp_sub(signed_s, a, order), fp_inv(b, order), order);
            if curve.mul(g, k) == q {
                break 'search Some(k);
            }
        }
        // Check m = 2 hits: R - P_j in +-B and R + P_j in +-B
        for &(pj, sj) in &base_pts {
            steps += 1;
            let diff = curve.add_c(r_pt, curve.neg(pj), &mut c);
            if !diff.inf {
                if let Some(&(by, bs)) = base_map.get(&diff.x) {
                    let s1 = if by == diff.y { bs } else { fp_neg(bs, order) };
                    let rhs_s = fp_add(s1, sj, order);
                    let k = fp_mul(fp_sub(rhs_s, a, order), fp_inv(b, order), order);
                    if curve.mul(g, k) == q {
                        break 'search Some(k);
                    }
                }
            }
            steps += 1;
            let sum = curve.add_c(r_pt, pj, &mut c);
            if !sum.inf {
                if let Some(&(by, bs)) = base_map.get(&sum.x) {
                    let s1 = if by == sum.y { bs } else { fp_neg(bs, order) };
                    let rhs_s = fp_sub(s1, sj, order);
                    let k = fp_mul(fp_sub(rhs_s, a, order), fp_inv(b, order), order);
                    if curve.mul(g, k) == q {
                        break 'search Some(k);
                    }
                }
            }
        }
    };

    let peak_bytes = base_pts.len() * std::mem::size_of::<(Point, u64)>()
        + base_map.capacity() * (std::mem::size_of::<u64>() * 3);
    SolveStats {
        verified: recovered.is_some(),
        ops30: c.ops30(),
        muls: c.muls,
        invs: c.invs,
        steps,
        peak_bytes,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

pub fn run_panel3(cfg: &SeedsConfig, curves: &[PrimeCurveInst]) -> (Vec<Panel3CurveRow>, Panel3Summary) {
    let mut hom_rng = Rng::new(cfg.p3_hom_seed);
    let mut corr_rng = Rng::new(cfg.p3_corr_seed);
    let mut fwht_rng = Rng::new(cfg.p3_fwht_null_seed);
    let mut q_rng = Rng::new(cfg.p3_quartic_seed);
    let mut rel_rng = Rng::new(cfg.p3_rel_seed);
    let mut tgt_rng = Rng::new(cfg.p3_e2e_target_seed);

    let mut rows = Vec::new();
    let mut all_pearson_z = Vec::new();
    let mut all_mi_diff = Vec::new();
    let mut all_mi_null_var = Vec::new();
    let mut all_fwht_z = Vec::new();

    let mut total_tor_hits = 0usize;
    let mut total_smooth_hits = 0usize;
    let mut total_rand_hits = 0usize;
    let mut total_probes = 0usize;
    let mut per_curve_tor_diff = Vec::new();
    let mut per_curve_smooth_diff = Vec::new();

    let mut rho_pts_ols: Vec<(f64, f64)> = Vec::new();
    let mut ic_tor_pts_ols: Vec<(f64, f64)> = Vec::new();
    let mut ic_rand_pts_ols: Vec<(f64, f64)> = Vec::new();
    let mut rho_beats_ic_tor_curves = 0usize;
    let mut total_e2e_targets = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_ic_tor_verified = 0usize;
    let mut total_ic_rand_verified = 0usize;
    let mut max_rho_peak_bytes = 0usize;
    let mut total_hom_pairs = 0usize;
    let mut total_hom_failures = 0usize;
    let mut total_r3_curves = 0usize;
    let mut sum_r3_fail_rate = 0.0f64;
    let mut total_quartic_checked = 0usize;
    let mut total_quartic_unique = 0usize;
    let mut total_nonsq_quartics_exact = 0usize;

    for (c_idx, inst) in curves.iter().enumerate() {
        let curve = &inst.curve;
        let p = curve.p;
        let n = inst.order;
        let r = inst.torus_prime;
        let p128 = p as u128;
        let exp_r = (p128 * p128 * p128 - 1) / (r as u128);

        // Build canonical mu_r(L_2) lookup table
        let zeta = find_torus_root_gen(curve, r, &mut corr_rng);
        let mut mu_r = Vec::with_capacity(r as usize);
        let mut cur = L2Elem::ONE;
        for _ in 0..r {
            mu_r.push(cur);
            cur = cur.mul(zeta, curve);
        }

        // 3A-1: Homomorphism failure rate across hom_pairs_per_curve pairs
        let mut hom_fail = 0usize;
        for _ in 0..cfg.p3_hom_pairs {
            let p1 = curve.mul(inst.gen, hom_rng.gen_range_nonzero(n));
            let p2 = curve.mul(inst.gen, hom_rng.gen_range_nonzero(n));
            let p12 = curve.add(p1, p2);
            if p12.inf {
                continue;
            }
            let c1 = L2Elem::x_minus_theta(p1.x, p).pow_u128(exp_r, curve);
            let c2 = L2Elem::x_minus_theta(p2.x, p).pow_u128(exp_r, curve);
            let c12 = L2Elem::x_minus_theta(p12.x, p).pow_u128(exp_r, curve);
            if c12 != c1.mul(c2, curve) {
                hom_fail += 1;
            }
        }
        total_hom_pairs += cfg.p3_hom_pairs;
        total_hom_failures += hom_fail;

        // Also audit r = 3 whenever p == 1 (mod 3)
        let (r3_audited, r3_fail_rate) = if p % 3 == 1 {
            let exp3 = (p128 * p128 * p128 - 1) / 3;
            let mut fail3 = 0usize;
            for _ in 0..cfg.p3_hom_pairs {
                let p1 = curve.mul(inst.gen, hom_rng.gen_range_nonzero(n));
                let p2 = curve.mul(inst.gen, hom_rng.gen_range_nonzero(n));
                let p12 = curve.add(p1, p2);
                if p12.inf {
                    continue;
                }
                let c1 = L2Elem::x_minus_theta(p1.x, p).pow_u128(exp3, curve);
                let c2 = L2Elem::x_minus_theta(p2.x, p).pow_u128(exp3, curve);
                let c12 = L2Elem::x_minus_theta(p12.x, p).pow_u128(exp3, curve);
                if c12 != c1.mul(c2, curve) {
                    fail3 += 1;
                }
            }
            let fr = fail3 as f64 / cfg.p3_hom_pairs as f64;
            total_r3_curves += 1;
            sum_r3_fail_rate += fr;
            (true, fr)
        } else {
            (false, 0.0)
        };

        // 3A-2: Contiguous 512-point block [k0 + j]G for Entropy, Pearson, MI, and exact 512-pt FWHT
        let m = cfg.p3_points;
        let k0 = 1 + corr_rng.gen_range(n - (m as u64) - 2);
        let mut pt = curve.mul(inst.gen, k0);
        let mut char_idx = Vec::with_capacity(m);
        let mut scalars = Vec::with_capacity(m);
        let mut hist = vec![0usize; r as usize];
        let mut mi_tbl = vec![vec![0usize; 2]; r as usize];
        for j in 0..m {
            let k = k0 + j as u64;
            let chi = L2Elem::x_minus_theta(pt.x, p).pow_u128(exp_r, curve);
            let idx = torus_char_index(chi, &mu_r);
            char_idx.push(idx);
            scalars.push(k);
            hist[idx] += 1;
            mi_tbl[idx][(k & 1) as usize] += 1;
            pt = curve.add(pt, inst.gen);
        }

        let mf = m as f64;
        let ent = hist
            .iter()
            .filter(|&&c| c > 0)
            .map(|&c| {
                let pr = c as f64 / mf;
                -pr * pr.log2()
            })
            .sum::<f64>();

        // Pearson correlation between char_idx and scalar k/N
        let mean_x = char_idx.iter().map(|&x| x as f64).sum::<f64>() / mf;
        let mean_y = scalars.iter().map(|&k| k as f64 / n as f64).sum::<f64>() / mf;
        let mut num = 0.0;
        let mut dx2 = 0.0;
        let mut dy2 = 0.0;
        for j in 0..m {
            let dx = char_idx[j] as f64 - mean_x;
            let dy = scalars[j] as f64 / n as f64 - mean_y;
            num += dx * dy;
            dx2 += dx * dx;
            dy2 += dy * dy;
        }
        let pearson_r = if dx2 > 0.0 && dy2 > 0.0 {
            num / (dx2 * dy2).sqrt()
        } else {
            0.0
        };
        all_pearson_z.push(pearson_r * (mf - 1.0).sqrt());

        // Discrete MI(chi_r; k mod 2) and permutation null
        let mi_obs = discrete_mi_table(&mi_tbl);
        let mut mi_null_vals = Vec::with_capacity(cfg.p3_fwht_null_perms);

        // Exact 512-point FWHT on centered indicator (chi_r == 1)
        let mut vec_obs: Vec<f64> = char_idx
            .iter()
            .map(|&idx| if idx == 0 { 1.0 - 1.0 / (r as f64) } else { -1.0 / (r as f64) })
            .collect();
        fwht_in_place(&mut vec_obs);
        let fwht_peak = vec_obs[1..]
            .iter()
            .map(|v| v.abs())
            .fold(0.0f64, f64::max);

        // Matched random permutations for both FWHT peak null and MI null
        let mut perm = char_idx.clone();
        let mut null_peaks = Vec::with_capacity(cfg.p3_fwht_null_perms);
        for _ in 0..cfg.p3_fwht_null_perms {
            for i in (1..m).rev() {
                let j = fwht_rng.gen_range((i + 1) as u64) as usize;
                perm.swap(i, j);
            }
            let mut v: Vec<f64> = perm
                .iter()
                .map(|&idx| if idx == 0 { 1.0 - 1.0 / (r as f64) } else { -1.0 / (r as f64) })
                .collect();
            fwht_in_place(&mut v);
            let pk = v[1..].iter().map(|val| val.abs()).fold(0.0f64, f64::max);
            null_peaks.push(pk);

            let mut tbl = vec![vec![0usize; 2]; r as usize];
            for j in 0..m {
                tbl[perm[j]][(scalars[j] & 1) as usize] += 1;
            }
            mi_null_vals.push(discrete_mi_table(&tbl));
        }
        let null_mean = null_peaks.iter().sum::<f64>() / null_peaks.len() as f64;
        let null_var = null_peaks
            .iter()
            .map(|&x| (x - null_mean).powi(2))
            .sum::<f64>()
            / (null_peaks.len() - 1) as f64;
        let null_std = null_var.sqrt().max(1e-9);
        let fwht_z = (fwht_peak - null_mean) / null_std;
        all_fwht_z.push(fwht_z);

        let mi_null_mean = mi_null_vals.iter().sum::<f64>() / mi_null_vals.len() as f64;
        let mi_null_var = mi_null_vals
            .iter()
            .map(|&x| (x - mi_null_mean).powi(2))
            .sum::<f64>()
            / (mi_null_vals.len() - 1) as f64;
        all_mi_diff.push(mi_obs - mi_null_mean);
        all_mi_null_var.push(mi_null_var);

        // 3B: Explicit 2-covering quartics (halving quartic + non-square-leading quartic point count)
        let mut q_unique = 0usize;
        for _ in 0..cfg.p3_quartic_points {
            let k = q_rng.gen_range_nonzero(n);
            let pt0 = curve.mul(inst.gen, k);
            let gq = halving_quartic(curve, pt0.x);
            let rts = roots_fp(&gq, p, &mut q_rng);
            if rts.len() == 1 {
                let xh = rts[0];
                if let Some(yh) = tonelli_shanks(curve.eval_rhs(xh), p) {
                    let h1 = Point::new(xh, yh);
                    let h2 = Point::new(xh, fp_neg(yh, p));
                    if curve.add(h1, h1) == pt0 || curve.add(h2, h2) == pt0 {
                        q_unique += 1;
                    }
                }
            }
        }
        total_quartic_checked += cfg.p3_quartic_points;
        total_quartic_unique += q_unique;

        let (c4_qnr, nonsq_cnt) = count_nonsquare_quartic_model(curve, &mut q_rng);
        assert_eq!(nonsq_cnt, n, "Lang torsor triviality: #C_a(F_p) must equal #E(F_p)");
        if c4_qnr && nonsq_cnt == n {
            total_nonsq_quartics_exact += 1;
        }

        // 3C-1: m = 2 relation-yield comparison: B_tor vs B_smooth vs B_rand
        let k_rel = ((0.35 * (n as f64).sqrt()).floor() as usize).max(16);
        let build_base = |mode: u8, rng_b: &mut Rng| -> (Vec<Point>, HashSet<u64>) {
            let mut pts = Vec::with_capacity(k_rel);
            let mut xs = HashSet::with_capacity(k_rel * 2);
            let y_thresh = p / r;
            while pts.len() < k_rel {
                let s = rng_b.gen_range_nonzero(n);
                let cur_pt = curve.mul(inst.gen, s);
                if !cur_pt.inf && !xs.contains(&cur_pt.x) {
                    let ok = match mode {
                        0 => L2Elem::x_minus_theta(cur_pt.x, p).pow_u128(exp_r, curve) == L2Elem::ONE,
                        1 => {
                            let y_norm = cur_pt.y.min(p - cur_pt.y);
                            y_norm < y_thresh.max(1)
                        }
                        _ => true,
                    };
                    if ok {
                        xs.insert(cur_pt.x);
                        pts.push(cur_pt);
                    }
                }
            }
            (pts, xs)
        };

        let (b_tor, x_tor) = build_base(0, &mut rel_rng);
        let (b_smooth, x_smooth) = build_base(1, &mut rel_rng);
        let (b_rand, x_rand) = build_base(2, &mut rel_rng);

        let count_hits = |targets: &[Point], base: &[Point], xs: &HashSet<u64>| -> usize {
            let mut hits = 0usize;
            for &t in targets {
                let mut found = false;
                for &bp in base {
                    let d = curve.add(t, curve.neg(bp));
                    if !d.inf && xs.contains(&d.x) {
                        found = true;
                        break;
                    }
                    let s = curve.add(t, bp);
                    if !s.inf && xs.contains(&s.x) {
                        found = true;
                        break;
                    }
                }
                if found {
                    hits += 1;
                }
            }
            hits
        };

        let mut probes = Vec::with_capacity(cfg.p3_rel_probes);
        for _ in 0..cfg.p3_rel_probes {
            probes.push(curve.mul(inst.gen, rel_rng.gen_range_nonzero(n)));
        }
        let hits_tor = count_hits(&probes, &b_tor, &x_tor);
        let hits_smooth = count_hits(&probes, &b_smooth, &x_smooth);
        let hits_rand = count_hits(&probes, &b_rand, &x_rand);
        total_tor_hits += hits_tor;
        total_smooth_hits += hits_smooth;
        total_rand_hits += hits_rand;
        total_probes += cfg.p3_rel_probes;
        per_curve_tor_diff.push(hits_tor as f64 - hits_rand as f64);
        per_curve_smooth_diff.push(hits_smooth as f64 - hits_rand as f64);

        // 3C-2: Matched cold ECDLP solves (W=16 Pollard rho vs B_tor IC vs B_rand IC)
        let mut rho_ops_sum = 0.0;
        let mut ic_tor_ops_sum = 0.0;
        let mut ic_rand_ops_sum = 0.0;
        let mut rho_peak = 0usize;
        let mut ver_cnt = 0usize;

        for t_idx in 0..cfg.p3_e2e_targets {
            let k_star = tgt_rng.gen_range_nonzero(n);
            let q_pt = curve.mul(inst.gen, k_star);
            let salt = (c_idx as u64) * 100 + (t_idx as u64) + 1;

            let s_rho = solve_pollard_rho_w16(curve, n, inst.gen, q_pt, cfg.p3_rho_seed ^ salt);
            let s_tor = solve_m2_ic(
                curve,
                n,
                inst.gen,
                q_pt,
                Some(r),
                cfg.p3_ic_tor_seed ^ salt,
            );
            let s_rand = solve_m2_ic(curve, n, inst.gen, q_pt, None, cfg.p3_ic_rand_seed ^ salt);

            total_e2e_targets += 1;
            if s_rho.verified {
                total_rho_verified += 1;
            }
            if s_tor.verified {
                total_ic_tor_verified += 1;
            }
            if s_rand.verified {
                total_ic_rand_verified += 1;
            }
            if s_rho.verified && s_tor.verified && s_rand.verified {
                ver_cnt += 1;
            }
            rho_ops_sum += s_rho.ops30 as f64;
            ic_tor_ops_sum += s_tor.ops30 as f64;
            ic_rand_ops_sum += s_rand.ops30 as f64;
            rho_peak = rho_peak.max(s_rho.peak_bytes);
            max_rho_peak_bytes = max_rho_peak_bytes.max(s_rho.peak_bytes);

            let log_n = (n as f64).log2();
            rho_pts_ols.push((log_n, (s_rho.ops30 as f64).log2()));
            ic_tor_pts_ols.push((log_n, (s_tor.ops30 as f64).log2()));
            ic_rand_pts_ols.push((log_n, (s_rand.ops30 as f64).log2()));
        }

        let t_f = cfg.p3_e2e_targets as f64;
        let rho_mean = rho_ops_sum / t_f;
        let ic_tor_mean = ic_tor_ops_sum / t_f;
        let ic_rand_mean = ic_rand_ops_sum / t_f;
        if rho_mean < ic_tor_mean {
            rho_beats_ic_tor_curves += 1;
        }

        rows.push(Panel3CurveRow {
            bits: inst.bits,
            p,
            order: n,
            torus_prime: r,
            entropy_bits: ent,
            max_entropy_bits: (r as f64).log2(),
            hom_pairs: cfg.p3_hom_pairs,
            hom_failures: hom_fail,
            hom_fail_rate: hom_fail as f64 / cfg.p3_hom_pairs as f64,
            expected_fail_rate: 1.0 - 1.0 / (r as f64),
            r3_audited,
            r3_hom_fail_rate: r3_fail_rate,
            pearson_r,
            mi_mod2_bits: mi_obs,
            mi_mod2_null_mean: mi_null_mean,
            fwht_peak,
            fwht_null_mean: null_mean,
            fwht_null_std: null_std,
            fwht_z,
            quartic_halving_checked: cfg.p3_quartic_points,
            quartic_unique_root_exact: q_unique,
            nonsq_quartic_c4_qnr: c4_qnr,
            nonsq_quartic_exact_count: nonsq_cnt,
            rel_base_size: k_rel,
            rel_probes: cfg.p3_rel_probes,
            rel_hits_tor: hits_tor,
            rel_hits_smooth: hits_smooth,
            rel_hits_rand: hits_rand,
            rho_ops30_mean: rho_mean,
            rho_peak_bytes: rho_peak,
            ic_tor_ops30_mean: ic_tor_mean,
            ic_rand_ops30_mean: ic_rand_mean,
            e2e_verified_count: ver_cnt,
            e2e_total_count: cfg.p3_e2e_targets,
        });
    }

    let nc = curves.len() as f64;
    let pooled_pearson_z = all_pearson_z.iter().sum::<f64>() / nc.sqrt();
    let pooled_mi_z = all_mi_diff.iter().sum::<f64>()
        / all_mi_null_var.iter().sum::<f64>().sqrt().max(1e-12);
    let pooled_fwht_z = all_fwht_z.iter().sum::<f64>() / nc.sqrt();

    let paired_z = |diffs: &[f64]| -> f64 {
        let k = diffs.len() as f64;
        let mean = diffs.iter().sum::<f64>() / k;
        let var = diffs.iter().map(|&d| (d - mean).powi(2)).sum::<f64>() / (k - 1.0);
        let se = (var / k).sqrt().max(1e-12);
        mean / se
    };

    let rel_tor_ratio = total_tor_hits as f64 / (total_rand_hits.max(1) as f64);
    let rel_smooth_ratio = total_smooth_hits as f64 / (total_rand_hits.max(1) as f64);
    let rel_tor_z = paired_z(&per_curve_tor_diff);
    let rel_smooth_z = paired_z(&per_curve_smooth_diff);

    let rho_ols = ols_fit(&rho_pts_ols);
    let ic_tor_ols = ols_fit(&ic_tor_pts_ols);
    let ic_rand_ols = ols_fit(&ic_rand_pts_ols);

    // 20-bit ops30 ratio
    let mut rho_20 = 0.0;
    let mut tor_20 = 0.0;
    let mut rand_20 = 0.0;
    let mut n_20 = 0usize;
    for r in &rows {
        if r.bits == 20 {
            rho_20 += r.rho_ops30_mean;
            tor_20 += r.ic_tor_ops30_mean;
            rand_20 += r.ic_rand_ops30_mean;
            n_20 += 1;
        }
    }
    let ratio_20b_ic_tor_over_rho = if n_20 > 0 && rho_20 > 0.0 {
        tor_20 / rho_20
    } else {
        0.0
    };
    let ratio_20b_ic_rand_over_rho = if n_20 > 0 && rho_20 > 0.0 {
        rand_20 / rho_20
    } else {
        0.0
    };

    let summary = Panel3Summary {
        total_curves: curves.len(),
        total_points: curves.len() * cfg.p3_points,
        total_hom_pairs,
        total_hom_failures,
        mean_hom_fail_rate: total_hom_failures as f64 / total_hom_pairs as f64,
        r3_curves_audited: total_r3_curves,
        r3_mean_hom_fail_rate: if total_r3_curves > 0 {
            sum_r3_fail_rate / total_r3_curves as f64
        } else {
            0.0
        },
        mean_entropy_ratio: rows
            .iter()
            .map(|r| r.entropy_bits / r.max_entropy_bits)
            .sum::<f64>()
            / nc,
        pooled_pearson_z,
        pooled_mi_z,
        pooled_fwht_z,
        max_abs_corr_z: pooled_pearson_z
            .abs()
            .max(pooled_mi_z.abs())
            .max(pooled_fwht_z.abs()),
        total_quartic_checked,
        total_quartic_unique,
        nonsq_quartics_exact: total_nonsq_quartics_exact,
        total_rel_probes: total_probes,
        total_rel_hits_tor: total_tor_hits,
        total_rel_hits_smooth: total_smooth_hits,
        total_rel_hits_rand: total_rand_hits,
        rel_tor_over_rand: rel_tor_ratio,
        rel_smooth_over_rand: rel_smooth_ratio,
        rel_tor_z,
        rel_smooth_z,
        total_e2e_targets,
        total_rho_verified,
        total_ic_tor_verified,
        total_ic_rand_verified,
        rho_beats_ic_tor_curves,
        max_rho_peak_bytes,
        rho_ols,
        ic_tor_ols,
        ic_rand_ols,
        ratio_20b_ic_tor_over_rho,
        ratio_20b_ic_rand_over_rho,
    };
    (rows, summary)
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

pub fn ols_fit(pts: &[(f64, f64)]) -> OlsFit {
    let n = pts.len() as f64;
    let mx = pts.iter().map(|p| p.0).sum::<f64>() / n;
    let my = pts.iter().map(|p| p.1).sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for &(x, y) in pts {
        sxx += (x - mx).powi(2);
        sxy += (x - mx) * (y - my);
        syy += (y - my).powi(2);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let sse: f64 = pts
        .iter()
        .map(|&(x, y)| (y - (intercept + slope * x)).powi(2))
        .sum();
    let se_slope = ((sse / (n - 2.0)) / sxx).sqrt();
    let t95 = 2.0; // df >= 60 -> t_{0.975} ~= 2.00
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
        r2,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub total_curves: usize,
    pub total_points: usize,
    pub total_hom_pairs: usize,
    pub total_hom_failures: usize,
    pub mean_hom_fail_rate: f64,
    pub r3_curves_audited: usize,
    pub r3_mean_hom_fail_rate: f64,
    pub mean_entropy_ratio: f64,
    pub pooled_pearson_z: f64,
    pub pooled_mi_z: f64,
    pub pooled_fwht_z: f64,
    pub max_abs_corr_z: f64,
    pub total_quartic_checked: usize,
    pub total_quartic_unique: usize,
    pub nonsq_quartics_exact: usize,
    pub total_rel_probes: usize,
    pub total_rel_hits_tor: usize,
    pub total_rel_hits_smooth: usize,
    pub total_rel_hits_rand: usize,
    pub rel_tor_over_rand: f64,
    pub rel_smooth_over_rand: f64,
    pub rel_tor_z: f64,
    pub rel_smooth_z: f64,
    pub total_e2e_targets: usize,
    pub total_rho_verified: usize,
    pub total_ic_tor_verified: usize,
    pub total_ic_rand_verified: usize,
    pub rho_beats_ic_tor_curves: usize,
    pub max_rho_peak_bytes: usize,
    pub rho_ols: OlsFit,
    pub ic_tor_ols: OlsFit,
    pub ic_rand_ols: OlsFit,
    pub ratio_20b_ic_tor_over_rho: f64,
    pub ratio_20b_ic_rand_over_rho: f64,
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_miller_rabin_and_jacobi_and_sqrt() {
        assert!(is_prime(101));
        assert!(is_prime(65537));
        assert!(is_prime(1_048_583));
        assert!(!is_prime(561));
        assert!(!is_prime(341_550_071_728_321));
        let p = 65537u64;
        for a in 1..200u64 {
            let sq = fp_mul(a, a, p);
            assert_eq!(legendre_fp(sq, p), 1);
            let r = tonelli_shanks(sq, p).expect("square must have root");
            assert_eq!(fp_mul(r, r, p), sq);
        }
    }

    #[test]
    fn test_u256_pow_and_div() {
        let p = 1009u64;
        let p8m1 = U256::pow_u64(p, 8).sub_u64(1);
        let (q, rem) = p8m1.div_rem_u64(3);
        assert_eq!(rem, 0);
        assert_eq!(q.mul_u64(3), p8m1);
    }

    #[test]
    fn test_shanks_mestre_matches_bruteforce() {
        let mut rng = Rng::new(42);
        for _ in 0..10 {
            let p = gen_prime_bits(11, &mut rng);
            let a = rng.gen_range(p);
            let b = rng.gen_range_nonzero(p);
            if let Some(c) = Curve::new(p, a, b) {
                assert_eq!(c.exact_order(), c.brute_force_order());
            }
        }
    }

    #[test]
    fn test_control_1a_homomorphism_and_parity() {
        let p = 16411u64;
        let e1 = 3u64;
        let e2 = 17u64;
        let e3 = fp_neg(fp_add(e1, e2, p), p);
        let a = fp_add(
            fp_add(fp_mul(e1, e2, p), fp_mul(e1, e3, p), p),
            fp_mul(e2, e3, p),
            p,
        );
        let b = fp_neg(fp_mul(fp_mul(e1, e2, p), e3, p), p);
        let c = Curve::new(p, a, b).unwrap();
        let mut rng = Rng::new(1001);
        for _ in 0..100 {
            let p1 = c.random_point(&mut rng);
            let p2 = c.random_point(&mut rng);
            let d1 = eval_delta2_full_torsion(p1, e1, e2, e3, p);
            let d2 = eval_delta2_full_torsion(p2, e1, e2, e3, p);
            let d12 = eval_delta2_full_torsion(c.add(p1, p2), e1, e2, e3, p);
            assert_eq!(d12, (d1.0 * d2.0, d1.1 * d2.1));
        }
        // Check 2-torsion ramification points directly
        let t1 = Point::new(e1, 0);
        let t2 = Point::new(e2, 0);
        let d1 = eval_delta2_full_torsion(t1, e1, e2, e3, p);
        let d2 = eval_delta2_full_torsion(t2, e1, e2, e3, p);
        let d3 = eval_delta2_full_torsion(c.add(t1, t2), e1, e2, e3, p);
        assert_eq!(d3, (d1.0 * d2.0, d1.1 * d2.1));
    }

    #[test]
    fn test_control_1b_homomorphism_and_mod3_and_a3() {
        let p = 16417u64; // 16417 % 3 == 1
        assert!(is_prime(p) && p % 3 == 1);
        let lam = 7u64;
        let yt = 19u64;
        let xt = fp_mul(fp_mul(lam, lam, p), fp_inv(3, p), p);
        let a = fp_sub(
            fp_mul(2, fp_mul(lam, yt, p), p),
            fp_mul(3, fp_mul(xt, xt, p), p),
            p,
        );
        let b = fp_sub(
            fp_sub(fp_mul(yt, yt, p), fp_mul(fp_mul(xt, xt, p), xt, p), p),
            fp_mul(a, xt, p),
            p,
        );
        let c = Curve::new(p, a, b).unwrap();
        let t = Point::new(xt, yt);
        assert!(c.is_on_curve(t) && c.mul(t, 3).inf);

        let mut rng = Rng::new(2002);
        for _ in 0..100 {
            let p1 = c.random_point(&mut rng);
            let p2 = c.random_point(&mut rng);
            let d1 = eval_delta3_rational(p1, xt, yt, lam, p);
            let d2 = eval_delta3_rational(p2, xt, yt, lam, p);
            let d12 = eval_delta3_rational(c.add(p1, p2), xt, yt, lam, p);
            assert_eq!(d12, fp_mul(d1, d2, p));
        }
        // Check T + T = -T
        let dt = eval_delta3_rational(t, xt, yt, lam, p);
        let dnt = eval_delta3_rational(c.neg(t), xt, yt, lam, p);
        assert_eq!(fp_mul(dt, dt, p), dnt);

        let base = loop {
            let pt = c.random_point(&mut rng);
            if eval_delta3_rational(pt, xt, yt, lam, p) != 1 {
                break pt;
            }
        };
        let omega = eval_delta3_rational(base, xt, yt, lam, p);
        let omega2 = fp_mul(omega, omega, p);
        for k in 1..25u64 {
            let dq = eval_delta3_rational(c.mul(base, k), xt, yt, lam, p);
            let pred = if dq == 1 {
                0
            } else if dq == omega {
                1
            } else {
                assert_eq!(dq, omega2);
                2
            };
            assert_eq!(pred, k % 3);
        }
        let (_degs, facs) = build_psi3_etale_factors(&c, &mut rng);
        assert!(facs.iter().any(|f| !f.eval_delta3_is_one(base)));
    }

    #[test]
    fn test_prime_order_annihilation_and_quartics_and_solvers() {
        let mut rng = Rng::new(3003);
        let (curve, n, gen, r_tor) = loop {
            let p = gen_prime_bits(12, &mut rng);
            let Some(r) = find_torus_prime(p, &[7, 13, 19]) else {
                continue;
            };
            let a = rng.gen_range(p);
            let b = rng.gen_range_nonzero(p);
            let Some(c) = Curve::new(p, a, b) else {
                continue;
            };
            if !is_cubic_irreducible(&c) {
                continue;
            }
            let n = c.exact_order();
            if n > 3 && is_prime(n) && gcd_u64(6, n) == 1 {
                let g = c.random_point(&mut rng);
                break (c, n, g, r);
            }
        };
        let p = curve.p;
        let exp2 = ((p as u128).pow(3) - 1) / 2;
        let (_degs, a3_facs) = build_psi3_etale_factors(&curve, &mut rng);
        assert!(a3_facs.iter().any(|f| f.has_nontrivial_cubic_quotient()));

        for _ in 0..32 {
            let k = rng.gen_range_nonzero(n);
            let pt = curve.mul(gen, k);
            let alpha = L2Elem::x_minus_theta(pt.x, p);
            let y2 = fp_mul(pt.y, pt.y, p);
            assert_eq!(alpha.norm_frob(&curve), y2);
            assert_eq!(alpha.norm_det(&curve), y2);
            assert_eq!(alpha.pow_u128(exp2, &curve), L2Elem::ONE);
            assert!(a3_facs.iter().all(|f| f.eval_delta3_is_one(pt)));
            let rts = roots_fp(&halving_quartic(&curve, pt.x), p, &mut rng);
            assert_eq!(rts.len(), 1);
        }
        let (qnr, cnt) = count_nonsquare_quartic_model(&curve, &mut rng);
        assert!(qnr && cnt == n);

        let k_star = rng.gen_range_nonzero(n);
        let q = curve.mul(gen, k_star);
        assert!(solve_pollard_rho_w16(&curve, n, gen, q, 77).verified);
        assert!(solve_m2_ic(&curve, n, gen, q, Some(r_tor), 88).verified);
        assert!(solve_m2_ic(&curve, n, gen, q, None, 99).verified);
    }

    #[test]
    fn test_fwht_parseval() {
        let mut a = vec![1.0, -0.5, 0.25, -1.25, 0.75, 0.0, -0.5, 0.5];
        let e_in: f64 = a.iter().map(|x| x * x).sum();
        fwht_in_place(&mut a);
        let e_out: f64 = a.iter().map(|x| x * x).sum::<f64>() / (a.len() as f64);
        assert!((e_in - e_out).abs() < 1e-10);
    }
}
