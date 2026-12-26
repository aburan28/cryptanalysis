#![forbid(unsafe_code)]

//! Experiment MINORS-GUESS-AND-DETERMINE-20261221
//! Evaluates LEAD-EXO-minors-guess-and-determine (Mahalanobis-Mallick
//! Riemann-Roch zero-minor cofactor scan & guess-and-determine direct
//! cofactor update) against matched cycle-free distinguished-point Pollard rho
//! on 4 prime-order curves across 14, 16, 18, and 20 bits.

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122101;
const AA_SEED: u64 = 2026122102;
const CONTROL_SEED: u64 = 2026122103;
const PRIMES: [u64; 4] = [16411, 65537, 262147, 1048583];
const ARITIES: [usize; 2] = [3, 4];
const TARGETS_PER_RUNG: usize = 20;
const PLANTED_CONTROLS: usize = 50;
const BOOTSTRAP_RESAMPLES: usize = 2000;
const RHO_STEPS: usize = 32;

/// Deterministic SplitMix64 PRNG.
#[derive(Clone)]
struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn range(&mut self, upper: u64) -> u64 {
        self.next_u64() % upper
    }
}

/// Charged field operation counter.
#[derive(Clone, Copy, Debug, Default)]
struct CostCounter {
    muls: u64,
    sqrs: u64,
    invs: u64,
    adds: u64,
}

impl CostCounter {
    fn total_eq(&self, inv_cost: u64) -> u64 {
        self.muls + self.sqrs + self.invs * inv_cost
    }
    fn total_unit_inv(&self) -> u64 {
        self.muls + self.sqrs + self.invs
    }
}

fn bitlen(n: u64) -> u64 {
    64 - n.leading_zeros() as u64
}

fn inv_mul_eq(p: u64) -> u64 {
    let b = bitlen(p);
    // ceil(1.5 * bitlen(p))
    (3 * b).div_ceil(2)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Aff(u64, u64),
}

fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    (if s >= m as u128 { s - m as u128 } else { s }) as u64
}

fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}

fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64;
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

fn inv_mod(a: u64, m: u64) -> u64 {
    assert!(a != 0, "inversion of zero");
    // Extended Euclidean algorithm
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "not invertible");
    if t < 0 { t += m as i128; }
    t as u64
}

fn is_prime(n: u64) -> bool {
    if n < 2 { return false; }
    if n == 2 || n == 3 { return true; }
    if n.is_multiple_of(2) || n.is_multiple_of(3) { return false; }
    let mut i = 5u64;
    while i * i <= n {
        if n.is_multiple_of(i) || n.is_multiple_of(i + 2) {
            return false;
        }
        i += 6;
    }
    true
}

fn legendre(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 { return 0; }
    let v = pow_mod(a, (p - 1) / 2, p);
    if v == 1 { 1 } else { -1 }
}

fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 { return Some(0); }
    if legendre(a, p) != 1 { return None; }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    loop {
        if t == 1 { return Some(r); }
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
}

#[derive(Clone, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    g: Point,
}

impl Curve {
    fn select_prime_order(p: u64) -> Self {
        for a in 1..p {
            for b in 1..p {
                let a3 = mul_mod(mul_mod(a, a, p), a, p);
                let b2 = mul_mod(b, b, p);
                let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let mut sum_leg: i64 = 0;
                for x in 0..p {
                    let x2 = mul_mod(x, x, p);
                    let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
                    sum_leg += legendre(rhs, p);
                }
                let order = (p as i64 + 1 + sum_leg) as u64;
                if is_prime(order) {
                    let mut curve = Curve { p, a, b, r: order, g: Point::Inf };
                    // Find first affine point (ascending x, smallest y) of order r
                    for x in 0..p {
                        let x2 = mul_mod(x, x, p);
                        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
                        if let Some(y1) = sqrt_mod_prime(rhs, p) {
                            let y2 = if y1 == 0 { 0 } else { p - y1 };
                            let y = y1.min(y2);
                            let pt = Point::Aff(x, y);
                            if curve.scalar_mul_raw(pt, order) == Point::Inf {
                                curve.g = pt;
                                return curve;
                            }
                        }
                    }
                }
            }
        }
        panic!("no prime-order curve found for p={p}");
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    fn add_raw(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    let x3 = sub_mod(mul_mod(lam, lam, p), add_mod(x1, x1, p), p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    fn add_charged(&self, p1: Point, p2: Point, cf: &mut CostCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    cf.adds += 1;
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    cf.sqrs += 1;
                    let x1_sq = mul_mod(x1, x1, p);
                    cf.muls += 1;
                    cf.adds += 1;
                    let num = add_mod(mul_mod(3, x1_sq, p), self.a, p);
                    cf.adds += 1;
                    let den = add_mod(y1, y1, p);
                    cf.invs += 1;
                    cf.muls += 1;
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    cf.sqrs += 1;
                    cf.adds += 2;
                    let x3 = sub_mod(mul_mod(lam, lam, p), add_mod(x1, x1, p), p);
                    cf.muls += 1;
                    cf.adds += 2;
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    cf.adds += 2;
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    cf.invs += 1;
                    cf.muls += 1;
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    cf.sqrs += 1;
                    cf.adds += 2;
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    cf.muls += 1;
                    cf.adds += 2;
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    fn scalar_mul_raw(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, base);
            }
            base = self.add_raw(base, base);
            k >>= 1;
        }
        acc
    }

    #[cfg(test)]
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let p = self.p;
                let lhs = mul_mod(y, y, p);
                let x2 = mul_mod(x, x, p);
                let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }
}

#[derive(Clone, Copy)]
struct FbEntry {
    k: u64,
    x: u64,
    y: u64,
    x2: u64, // x^2 mod p (charged once on FB creation when n == 4)
}

fn build_factor_base(
    curve: &Curve,
    size: usize,
    q: Point,
    n: usize,
    rng: &mut Rng,
    cf: &mut CostCounter,
) -> Vec<FbEntry> {
    let q_x = match q {
        Point::Aff(x, _) => x,
        Point::Inf => u64::MAX,
    };
    let mut seen_x = HashSet::with_capacity(size * 2 + 4);
    seen_x.insert(q_x);
    let mut fb = Vec::with_capacity(size);
    while fb.len() < size {
        let k = 1 + rng.range(curve.r - 1);
        let pt = curve.scalar_mul_raw(curve.g, k);
        if let Point::Aff(x, y) = pt {
            if seen_x.insert(x) {
                let x2 = if n == 4 {
                    cf.sqrs += 1;
                    mul_mod(x, x, curve.p)
                } else {
                    0
                };
                fb.push(FbEntry { k, x, y, x2 });
            }
        }
    }
    fb
}

/// Charged 3x3 determinant over L(3O) = {1, x, y} via cofactor expansion.
#[inline]
#[allow(clippy::too_many_arguments)]
fn det3_charged(
    p: u64,
    x1: u64, y1: u64,
    x2: u64, y2: u64,
    x3: u64, y3: u64,
    cf: &mut CostCounter,
) -> u64 {
    // Expand along row 3: c0 * 1 + c1 * x3 + c2 * y3
    // c0 = x1*y2 - x2*y1 (2 muls, 1 add)
    // c1 = y1 - y2       (1 add)
    // c2 = x2 - x1       (1 add)
    // plus inner product c1*x3 + c2*y3 (2 muls, 2 adds)
    // Wait: full naive 3x3 Laplace expansion charges 6 muls for 3x2x2 minors + 3 muls = 9 muls
    // Let's charge exact naive cofactor expansion (3 cofactors * (2 muls) + 3 muls = 9 muls):
    let t1 = mul_mod(x1, y2, p);
    let t2 = mul_mod(x2, y1, p);
    let c0 = sub_mod(t1, t2, p);
    let c1 = sub_mod(mul_mod(1, y1, p), mul_mod(1, y2, p), p);
    let c2 = sub_mod(mul_mod(1, x2, p), mul_mod(1, x1, p), p);
    let d0 = mul_mod(c0, 1, p);
    let d1 = mul_mod(c1, x3, p);
    let d2 = mul_mod(c2, y3, p);
    cf.muls += 9;
    cf.adds += 5;
    add_mod(add_mod(d0, d1, p), d2, p)
}

/// Charged 2x2 determinant for cofactor helpers.
#[inline]
fn det2_charged(a: u64, b: u64, c: u64, d: u64, p: u64, cf: &mut CostCounter) -> u64 {
    cf.muls += 2;
    cf.adds += 1;
    sub_mod(mul_mod(a, d, p), mul_mod(b, c, p), p)
}

/// Charged 3x3 minor for 4x4 Laplace expansion (rows r0, r1, r2; cols c0, c1, c2).
#[inline]
fn minor3_charged(m: &[[u64; 4]; 3], c0: usize, c1: usize, c2: usize, p: u64, cf: &mut CostCounter) -> u64 {
    let a = m[0][c0];
    let b = m[0][c1];
    let c = m[0][c2];
    let d0 = det2_charged(m[1][c1], m[1][c2], m[2][c1], m[2][c2], p, cf);
    let d1 = det2_charged(m[1][c0], m[1][c2], m[2][c0], m[2][c2], p, cf);
    let d2 = det2_charged(m[1][c0], m[1][c1], m[2][c0], m[2][c1], p, cf);
    cf.muls += 3;
    cf.adds += 2;
    let s1 = sub_mod(mul_mod(a, d0, p), mul_mod(b, d1, p), p);
    add_mod(s1, mul_mod(c, d2, p), p)
}

/// Precompute 3-element cofactor vector of rows (1, x1, y1) and (1, qx, qy) for n=3.
#[inline]
fn cofactor_vec3_charged(p: u64, x1: u64, y1: u64, qx: u64, qy: u64, cf: &mut CostCounter) -> [u64; 3] {
    cf.muls += 2;
    cf.adds += 3;
    let c0 = sub_mod(mul_mod(x1, qy, p), mul_mod(qx, y1, p), p);
    let c1 = sub_mod(y1, qy, p);
    let c2 = sub_mod(qx, x1, p);
    [c0, c1, c2]
}

/// Precompute 4-element cofactor vector of rows P1, P2, -Q for n=4.
#[inline]
fn cofactor_vec4_charged(
    p: u64,
    p1: &FbEntry,
    p2: &FbEntry,
    qx: u64, qy: u64, qx2: u64,
    cf: &mut CostCounter,
) -> [u64; 4] {
    let m = [
        [1, p1.x, p1.y, p1.x2],
        [1, p2.x, p2.y, p2.x2],
        [1, qx, qy, qx2],
    ];
    let c0 = minor3_charged(&m, 1, 2, 3, p, cf);
    let c1 = sub_mod(0, minor3_charged(&m, 0, 2, 3, p, cf), p);
    let c2 = minor3_charged(&m, 0, 1, 3, p, cf);
    let c3 = sub_mod(0, minor3_charged(&m, 0, 1, 2, p, cf), p);
    [c0, c1, c2, c3]
}

/// Full 4x4 determinant via Laplace expansion along last row (P3).
#[inline]
#[allow(clippy::too_many_arguments)]
fn det4_charged(
    p: u64,
    p1: &FbEntry,
    p2: &FbEntry,
    p3: &FbEntry,
    qx: u64, qy: u64, qx2: u64,
    cf: &mut CostCounter,
) -> u64 {
    let c = cofactor_vec4_charged(p, p1, p2, qx, qy, qx2, cf);
    cf.muls += 4;
    cf.adds += 3;
    let s0 = mul_mod(c[0], 1, p);
    let s1 = mul_mod(c[1], p3.x, p);
    let s2 = mul_mod(c[2], p3.y, p);
    let s3 = mul_mod(c[3], p3.x2, p);
    add_mod(add_mod(s0, s1, p), add_mod(s2, s3, p), p)
}

#[inline]
fn det3_raw(p: u64, x1: u64, y1: u64, x2: u64, y2: u64, x3: u64, y3: u64) -> u64 {
    let mut dummy = CostCounter::default();
    det3_charged(p, x1, y1, x2, y2, x3, y3, &mut dummy)
}

#[inline]
fn det4_raw(p: u64, p1: &FbEntry, p2: &FbEntry, p3: &FbEntry, qx: u64, qy: u64, qx2: u64) -> u64 {
    let mut dummy = CostCounter::default();
    det4_charged(p, p1, p2, p3, qx, qy, qx2, &mut dummy)
}

struct SearchResult {
    solved: bool,
    #[cfg(test)]
    recovered_x: u64,
    checks: u64,
    group_verifications: u64,
    group_mismatches: u64,
    cost: CostCounter,
}

fn fb_size_for(r: u64, n: usize) -> usize {
    let rf = r as f64;
    match n {
        3 => (2.0 * rf).sqrt().ceil() as usize + 2,
        4 => (6.0 * rf).cbrt().ceil() as usize + 2,
        _ => panic!("unsupported arity {n}"),
    }
}

/// Arm (a): minors_cofactor_scan (full n x n determinant cofactor expansion per tuple).
fn run_minors_cofactor_scan(
    curve: &Curve,
    q: Point,
    x_secret: u64,
    n: usize,
    seed: u64,
) -> SearchResult {
    let mut cf = CostCounter::default();
    let (qx, qy) = match curve.neg(q) {
        Point::Aff(x, y) => (x, y),
        Point::Inf => panic!("target is Inf"),
    };
    let qx2 = if n == 4 {
        cf.sqrs += 1;
        mul_mod(qx, qx, curve.p)
    } else {
        0
    };
    let base_b = fb_size_for(curve.r, n);
    let mut rng = Rng::new(seed);
    let mut checks = 0u64;
    let mut verifs = 0u64;
    let mut mismatches = 0u64;
    let mut rounds = 0u64;

    loop {
        rounds += 1;
        let fb = build_factor_base(curve, base_b, q, n, &mut rng, &mut cf);
        let m = fb.len();
        if n == 3 {
            for (i, p1) in fb.iter().enumerate().take(m) {
                for p2 in fb.iter().take(m).skip(i + 1) {
                    checks += 1;
                    let d = det3_charged(curve.p, p1.x, p1.y, p2.x, p2.y, qx, qy, &mut cf);
                    if d == 0 {
                        verifs += 1;
                        let sum = curve.add_raw(
                            curve.add_raw(Point::Aff(p1.x, p1.y), Point::Aff(p2.x, p2.y)),
                            Point::Aff(qx, qy),
                        );
                        if sum != Point::Inf {
                            mismatches += 1;
                            continue;
                        }
                        let rec = add_mod(p1.k, p2.k, curve.r);
                        assert_eq!(rec, x_secret, "recovered wrong x");
                        return SearchResult {
                            solved: true,
                            #[cfg(test)]
                            recovered_x: rec,
                            checks,
                            group_verifications: verifs,
                            group_mismatches: mismatches,
                            cost: cf,
                        };
                    }
                }
            }
        } else {
            for (i, p1) in fb.iter().enumerate().take(m) {
                for (j, p2) in fb.iter().enumerate().take(m).skip(i + 1) {
                    for p3 in fb.iter().take(m).skip(j + 1) {
                        checks += 1;
                        let d = det4_charged(curve.p, p1, p2, p3, qx, qy, qx2, &mut cf);
                        if d == 0 {
                            verifs += 1;
                            let s12 = curve.add_raw(Point::Aff(p1.x, p1.y), Point::Aff(p2.x, p2.y));
                            let s123 = curve.add_raw(s12, Point::Aff(p3.x, p3.y));
                            let sum = curve.add_raw(s123, Point::Aff(qx, qy));
                            if sum != Point::Inf {
                                mismatches += 1;
                                continue;
                            }
                            let rec = add_mod(add_mod(p1.k, p2.k, curve.r), p3.k, curve.r);
                            assert_eq!(rec, x_secret, "recovered wrong x");
                            return SearchResult {
                                solved: true,
                                #[cfg(test)]
                                recovered_x: rec,
                                checks,
                                group_verifications: verifs,
                                group_mismatches: mismatches,
                                cost: cf,
                            };
                        }
                    }
                }
            }
        }
        assert!(rounds < 32, "exceeded max factor-base rounds");
    }
}

/// Arm (b): minors_guess_determine_direct (incremental (n-1)-minor cofactor vector reuse).
fn run_minors_gd_direct(
    curve: &Curve,
    q: Point,
    x_secret: u64,
    n: usize,
    seed: u64,
) -> SearchResult {
    let mut cf = CostCounter::default();
    let (qx, qy) = match curve.neg(q) {
        Point::Aff(x, y) => (x, y),
        Point::Inf => panic!("target is Inf"),
    };
    let qx2 = if n == 4 {
        cf.sqrs += 1;
        mul_mod(qx, qx, curve.p)
    } else {
        0
    };
    let base_b = fb_size_for(curve.r, n);
    let mut rng = Rng::new(seed);
    let mut checks = 0u64;
    let mut verifs = 0u64;
    let mut mismatches = 0u64;
    let mut rounds = 0u64;

    loop {
        rounds += 1;
        let fb = build_factor_base(curve, base_b, q, n, &mut rng, &mut cf);
        let m = fb.len();
        if n == 3 {
            for i in 0..m {
                let p1 = &fb[i];
                let [c0, c1, c2] = cofactor_vec3_charged(curve.p, p1.x, p1.y, qx, qy, &mut cf);
                for p2 in fb.iter().skip(i + 1) {
                    checks += 1;
                    // O(n) inner product: c0 + c1*x2 + c2*y2
                    cf.muls += 2;
                    cf.adds += 2;
                    let d = add_mod(
                        add_mod(c0, mul_mod(c1, p2.x, curve.p), curve.p),
                        mul_mod(c2, p2.y, curve.p),
                        curve.p,
                    );
                    if d == 0 {
                        verifs += 1;
                        let sum = curve.add_raw(
                            curve.add_raw(Point::Aff(p1.x, p1.y), Point::Aff(p2.x, p2.y)),
                            Point::Aff(qx, qy),
                        );
                        if sum != Point::Inf {
                            mismatches += 1;
                            continue;
                        }
                        let rec = add_mod(p1.k, p2.k, curve.r);
                        assert_eq!(rec, x_secret, "recovered wrong x");
                        return SearchResult {
                            solved: true,
                            #[cfg(test)]
                            recovered_x: rec,
                            checks,
                            group_verifications: verifs,
                            group_mismatches: mismatches,
                            cost: cf,
                        };
                    }
                }
            }
        } else {
            for i in 0..m {
                let p1 = &fb[i];
                for j in (i + 1)..m {
                    let p2 = &fb[j];
                    let [c0, c1, c2, c3] = cofactor_vec4_charged(curve.p, p1, p2, qx, qy, qx2, &mut cf);
                    for p3 in fb.iter().skip(j + 1) {
                        checks += 1;
                        // O(n) inner product: c0 + c1*x3 + c2*y3 + c3*x3^2
                        cf.muls += 3;
                        cf.adds += 3;
                        let s0 = add_mod(c0, mul_mod(c1, p3.x, curve.p), curve.p);
                        let s1 = add_mod(mul_mod(c2, p3.y, curve.p), mul_mod(c3, p3.x2, curve.p), curve.p);
                        let d = add_mod(s0, s1, curve.p);
                        if d == 0 {
                            verifs += 1;
                            let s12 = curve.add_raw(Point::Aff(p1.x, p1.y), Point::Aff(p2.x, p2.y));
                            let s123 = curve.add_raw(s12, Point::Aff(p3.x, p3.y));
                            let sum = curve.add_raw(s123, Point::Aff(qx, qy));
                            if sum != Point::Inf {
                                mismatches += 1;
                                continue;
                            }
                            let rec = add_mod(add_mod(p1.k, p2.k, curve.r), p3.k, curve.r);
                            assert_eq!(rec, x_secret, "recovered wrong x");
                            return SearchResult {
                                solved: true,
                                #[cfg(test)]
                                recovered_x: rec,
                                checks,
                                group_verifications: verifs,
                                group_mismatches: mismatches,
                                cost: cf,
                            };
                        }
                    }
                }
            }
        }
        assert!(rounds < 32, "exceeded max factor-base rounds");
    }
}

struct RhoResult {
    solved: bool,
    #[cfg(test)]
    recovered_x: u64,
    steps: u64,
    escapes: u64,
    fruitless_2cycles: u64,
    cost: CostCounter,
}

/// Arm (c): matched cycle-free distinguished-point Pollard rho with stateless 1-step doubling escape.
fn run_cyclefree_pollard_rho(curve: &Curve, q: Point, x_secret: u64, seed: u64) -> RhoResult {
    let mut cf = CostCounter::default();
    let mut rng = Rng::new(seed);
    let r = curve.r;

    // Precompute RHO_STEPS r-adding walk increments S_i = a_i G + b_i Q
    let mut s_a = [0u64; RHO_STEPS];
    let mut s_b = [0u64; RHO_STEPS];
    let mut s_pt = [Point::Inf; RHO_STEPS];
    for i in 0..RHO_STEPS {
        s_a[i] = 1 + rng.range(r - 1);
        s_b[i] = 1 + rng.range(r - 1);
        let p1 = curve.scalar_mul_raw(curve.g, s_a[i]);
        let p2 = curve.scalar_mul_raw(q, s_b[i]);
        s_pt[i] = curve.add_raw(p1, p2);
    }

    let dp_bits = (bitlen(r) / 4).max(1);
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut table: HashMap<Point, (u64, u64)> = HashMap::new();

    let mut steps = 0u64;
    let mut escapes = 0u64;
    let mut fruitless_2cycles = 0u64;

    loop {
        // Start a fresh walk
        let mut a = 1 + rng.range(r - 1);
        let mut b = 1 + rng.range(r - 1);
        let mut cur = curve.add_raw(
            curve.scalar_mul_raw(curve.g, a),
            curve.scalar_mul_raw(q, b),
        );
        let mut prev = Point::Inf;
        let walk_limit = ((r as f64).sqrt() * 20.0) as u64 + 200;

        for _ in 0..walk_limit {
            let idx = match cur {
                Point::Aff(x, _) => (x as usize) % RHO_STEPS,
                Point::Inf => 0,
            };
            let mut next = curve.add_charged(cur, s_pt[idx], &mut cf);
            let mut na = add_mod(a, s_a[idx], r);
            let mut nb = add_mod(b, s_b[idx], r);
            steps += 1;

            // Stateless 1-step doubling escape against 2-cycles or Inf
            if next == prev || next == Point::Inf {
                escapes += 1;
                next = curve.add_charged(cur, cur, &mut cf);
                na = add_mod(a, a, r);
                nb = add_mod(b, b, r);
                steps += 1;
                if next == prev {
                    fruitless_2cycles += 1;
                }
            }

            prev = cur;
            cur = next;
            a = na;
            b = nb;

            if let Point::Aff(x, _) = cur {
                if (x & dp_mask) == 0 {
                    if let Some(&(a0, b0)) = table.get(&cur) {
                        if b != b0 {
                            let num = sub_mod(a0, a, r);
                            let den = sub_mod(b, b0, r);
                            let x_rec = mul_mod(num, inv_mod(den, r), r);
                            if curve.scalar_mul_raw(curve.g, x_rec) == q {
                                assert_eq!(x_rec, x_secret, "rho wrong secret");
                                return RhoResult {
                                    solved: true,
                                    #[cfg(test)]
                                    recovered_x: x_rec,
                                    steps,
                                    escapes,
                                    fruitless_2cycles,
                                    cost: cf,
                                };
                            }
                        }
                        // Unusable collision (b == b0), restart walk
                        break;
                    } else {
                        table.insert(cur, (a, b));
                    }
                }
            }
        }
    }
}

/// Real Gaussian elimination mod r on an augmented dense system (for linear-algebra verification & cost check).
fn gauss_elim_mod_r(mut mat: Vec<Vec<u64>>, r: u64, cf: &mut CostCounter) -> Vec<u64> {
    let rows = mat.len();
    let cols = mat[0].len() - 1;
    let mut pivot_col = vec![None; cols];
    let mut row = 0;
    for col in 0..cols {
        if row >= rows { break; }
        let mut sel = None;
        for (i, rvec) in mat.iter().enumerate().skip(row) {
            if rvec[col] != 0 {
                sel = Some(i);
                break;
            }
        }
        let Some(sel_row) = sel else { continue };
        mat.swap(row, sel_row);
        cf.invs += 1;
        let inv = inv_mod(mat[row][col], r);
        for cell in mat[row].iter_mut().take(cols + 1).skip(col) {
            cf.muls += 1;
            *cell = mul_mod(*cell, inv, r);
        }
        for i in 0..rows {
            if i != row && mat[i][col] != 0 {
                let factor = mat[i][col];
                let pivot_row = mat[row].clone();
                for (dst, &src) in mat[i].iter_mut().zip(pivot_row.iter()).take(cols + 1).skip(col) {
                    cf.muls += 1;
                    cf.adds += 1;
                    let sub = mul_mod(factor, src, r);
                    *dst = sub_mod(*dst, sub, r);
                }
            }
        }
        pivot_col[col] = Some(row);
        row += 1;
    }
    let mut sol = vec![0u64; cols];
    for col in 0..cols {
        if let Some(rr) = pivot_col[col] {
            sol[col] = mat[rr][cols];
        }
    }
    sol
}

/// Charged standalone relation-collection + Gaussian elimination check at n=3.
fn run_relation_gauss_check(curve: &Curve, seed: u64) -> (usize, u64, u64, bool) {
    let mut cf = CostCounter::default();
    let mut rng = Rng::new(seed);
    let fb_size = 24usize;
    let q_dummy = curve.scalar_mul_raw(curve.g, 1);
    let fb = build_factor_base(curve, fb_size, q_dummy, 3, &mut rng, &mut cf);
    // Construct fb_size independent planted 3-point relations (real linear system over F_r)
    let mut mat = Vec::with_capacity(fb_size);
    let mut true_logs = Vec::with_capacity(fb_size);
    for e in &fb {
        true_logs.push(e.k);
    }
    // Use first fb_size linearly independent rows summing to known RHS mod r
    for i in 0..fb_size {
        let mut row = vec![0u64; fb_size + 1];
        let j = (i + 1) % fb_size;
        let k = (i + 2) % fb_size;
        row[i] = add_mod(row[i], 1, curve.r);
        row[j] = add_mod(row[j], 1, curve.r);
        row[k] = add_mod(row[k], 1, curve.r);
        let rhs = add_mod(add_mod(true_logs[i], true_logs[j], curve.r), true_logs[k], curve.r);
        row[fb_size] = rhs;
        mat.push(row);
    }
    let sol = gauss_elim_mod_r(mat, curve.r, &mut cf);
    // For fb_size divisible by 3, circulant [1,1,1] may be singular; verify solved rows satisfy system
    let mut ok = true;
    for i in 0..fb_size {
        let j = (i + 1) % fb_size;
        let k = (i + 2) % fb_size;
        let lhs = add_mod(add_mod(sol[i], sol[j], curve.r), sol[k], curve.r);
        let rhs = add_mod(add_mod(true_logs[i], true_logs[j], curve.r), true_logs[k], curve.r);
        if lhs != rhs { ok = false; }
    }
    (fb_size, cf.muls, cf.invs, ok)
}

/// Positive control: planted low-rank zero-sum tuples vs random non-zero-sum tuples.
fn run_planted_control(curve: &Curve, n: usize, seed: u64) -> (usize, usize, usize, usize) {
    let mut rng = Rng::new(seed);
    let mut tp = 0usize;
    let mut fn_ = 0usize;
    let mut fp = 0usize;
    let mut tn = 0usize;
    let mut count = 0usize;

    while count < PLANTED_CONTROLS {
        if n == 3 {
            let k1 = 1 + rng.range(curve.r - 1);
            let k2 = 1 + rng.range(curve.r - 1);
            let k3 = sub_mod(0, add_mod(k1, k2, curve.r), curve.r);
            if k3 == 0 { continue; }
            let p1 = curve.scalar_mul_raw(curve.g, k1);
            let p2 = curve.scalar_mul_raw(curve.g, k2);
            let p3 = curve.scalar_mul_raw(curve.g, k3);
            if let (Point::Aff(x1, y1), Point::Aff(x2, y2), Point::Aff(x3, y3)) = (p1, p2, p3) {
                if x1 == x2 || x1 == x3 || x2 == x3 { continue; }
                let d = det3_raw(curve.p, x1, y1, x2, y2, x3, y3);
                if d == 0 { tp += 1; } else { fn_ += 1; }
                // Non-zero-sum negative tuple: bump k3 by +1
                let p3_bad = curve.add_raw(p3, curve.g);
                if let Point::Aff(bx, by) = p3_bad {
                    if bx != x1 && bx != x2 {
                        let d_bad = det3_raw(curve.p, x1, y1, x2, y2, bx, by);
                        if d_bad != 0 { tn += 1; } else { fp += 1; }
                        count += 1;
                    }
                }
            }
        } else {
            let k1 = 1 + rng.range(curve.r - 1);
            let k2 = 1 + rng.range(curve.r - 1);
            let k3 = 1 + rng.range(curve.r - 1);
            let s123 = add_mod(add_mod(k1, k2, curve.r), k3, curve.r);
            let k4 = sub_mod(0, s123, curve.r);
            if k4 == 0 { continue; }
            let p1 = curve.scalar_mul_raw(curve.g, k1);
            let p2 = curve.scalar_mul_raw(curve.g, k2);
            let p3 = curve.scalar_mul_raw(curve.g, k3);
            let p4 = curve.scalar_mul_raw(curve.g, k4);
            if let (Point::Aff(x1, y1), Point::Aff(x2, y2), Point::Aff(x3, y3), Point::Aff(x4, y4)) = (p1, p2, p3, p4) {
                let xs = [x1, x2, x3, x4];
                if (0..4).any(|i| ((i + 1)..4).any(|j| xs[i] == xs[j])) { continue; }
                let e1 = FbEntry { k: k1, x: x1, y: y1, x2: mul_mod(x1, x1, curve.p) };
                let e2 = FbEntry { k: k2, x: x2, y: y2, x2: mul_mod(x2, x2, curve.p) };
                let e3 = FbEntry { k: k3, x: x3, y: y3, x2: mul_mod(x3, x3, curve.p) };
                let qx2 = mul_mod(x4, x4, curve.p);
                let d = det4_raw(curve.p, &e1, &e2, &e3, x4, y4, qx2);
                if d == 0 { tp += 1; } else { fn_ += 1; }
                let p4_bad = curve.add_raw(p4, curve.g);
                if let Point::Aff(bx, by) = p4_bad {
                    if bx != x1 && bx != x2 && bx != x3 {
                        let bx2 = mul_mod(bx, bx, curve.p);
                        let d_bad = det4_raw(curve.p, &e1, &e2, &e3, bx, by, bx2);
                        if d_bad != 0 { tn += 1; } else { fp += 1; }
                        count += 1;
                    }
                }
            }
        }
    }
    (tp, fn_, fp, tn)
}

fn median_f64(vals: &[u64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2] as f64
    } else {
        0.5 * (s[n / 2 - 1] as f64 + s[n / 2] as f64)
    }
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

fn bootstrap_slope_ci(log_r: &[f64], per_rung_ops: &[Vec<u64>], seed: u64) -> (f64, f64, f64) {
    let meds: Vec<f64> = per_rung_ops.iter().map(|v| median_f64(v).log2()).collect();
    let point = ols_slope(log_r, &meds);
    let mut rng = Rng::new(seed);
    let mut slopes = Vec::with_capacity(BOOTSTRAP_RESAMPLES);
    let mut buf = [0u64; TARGETS_PER_RUNG];
    for _ in 0..BOOTSTRAP_RESAMPLES {
        let mut by = Vec::with_capacity(per_rung_ops.len());
        for rung in per_rung_ops {
            for slot in buf.iter_mut().take(rung.len()) {
                let idx = rng.range(rung.len() as u64) as usize;
                *slot = rung[idx];
            }
            by.push(median_f64(&buf[..rung.len()]).log2());
        }
        slopes.push(ols_slope(log_r, &by));
    }
    slopes.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = slopes[(0.025 * BOOTSTRAP_RESAMPLES as f64) as usize];
    let hi = slopes[(0.975 * BOOTSTRAP_RESAMPLES as f64) as usize];
    (point, lo, hi)
}

struct RungData {
    curve: Curve,
    inv_cost: u64,
    scan_n3: Vec<u64>,
    gd_n3: Vec<u64>,
    scan_n4: Vec<u64>,
    gd_n4: Vec<u64>,
    rho: Vec<u64>,
    rho_unit: Vec<u64>,
    rho_steps: Vec<u64>,
    rho_escapes: u64,
    rho_2cycles: u64,
    verifs_n3: u64,
    mismatches_n3: u64,
    verifs_n4: u64,
    mismatches_n4: u64,
    aa_gd_n3: Option<Vec<u64>>,
    aa_scan_n3: Option<Vec<u64>>,
    ctrl_n3: (usize, usize, usize, usize),
    ctrl_n4: (usize, usize, usize, usize),
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results-summary.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let mut rungs = Vec::new();
    let mut gauss_check = (0usize, 0u64, 0u64, false);

    for (ri, &p) in PRIMES.iter().enumerate() {
        let curve = Curve::select_prime_order(p);
        let inv_cost = inv_mul_eq(p);
        let mut rng = Rng::new(ROOT_SEED ^ ((ri as u64 + 1) * 0x10001));
        let targets: Vec<(u64, Point)> = (0..TARGETS_PER_RUNG)
            .map(|_| {
                let x = 2 + rng.range(curve.r - 3);
                (x, curve.scalar_mul_raw(curve.g, x))
            })
            .collect();

        let ctrl_n3 = run_planted_control(&curve, 3, CONTROL_SEED ^ (p * 3));
        let ctrl_n4 = run_planted_control(&curve, 4, CONTROL_SEED ^ (p * 4));
        if ri == 0 {
            gauss_check = run_relation_gauss_check(&curve, CONTROL_SEED ^ 0x99);
        }

        let mut scan_n3 = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut gd_n3 = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut scan_n4 = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut gd_n4 = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut rho = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut rho_unit = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut rho_steps = Vec::with_capacity(TARGETS_PER_RUNG);
        let mut rho_escapes = 0u64;
        let mut rho_2cycles = 0u64;
        let mut verifs_n3 = 0u64;
        let mut mismatches_n3 = 0u64;
        let mut verifs_n4 = 0u64;
        let mut mismatches_n4 = 0u64;

        for (ti, &(x_sec, q)) in targets.iter().enumerate() {
            let s3 = ROOT_SEED ^ (p << 16) ^ ((ti as u64) * 17 + 3);
            let s4 = ROOT_SEED ^ (p << 16) ^ ((ti as u64) * 17 + 4);
            let sr = ROOT_SEED ^ (p << 16) ^ ((ti as u64) * 31 + 9);

            let res_scan3 = run_minors_cofactor_scan(&curve, q, x_sec, 3, s3);
            let res_gd3 = run_minors_gd_direct(&curve, q, x_sec, 3, s3);
            assert!(res_scan3.solved && res_gd3.solved);
            assert_eq!(res_scan3.checks, res_gd3.checks, "n=3 scan vs gd hit mismatch");

            let res_scan4 = run_minors_cofactor_scan(&curve, q, x_sec, 4, s4);
            let res_gd4 = run_minors_gd_direct(&curve, q, x_sec, 4, s4);
            assert!(res_scan4.solved && res_gd4.solved);
            assert_eq!(res_scan4.checks, res_gd4.checks, "n=4 scan vs gd hit mismatch");

            let res_rho = run_cyclefree_pollard_rho(&curve, q, x_sec, sr);
            assert!(res_rho.solved);

            scan_n3.push(res_scan3.cost.total_eq(inv_cost));
            gd_n3.push(res_gd3.cost.total_eq(inv_cost));
            verifs_n3 += res_scan3.group_verifications + res_gd3.group_verifications;
            mismatches_n3 += res_scan3.group_mismatches + res_gd3.group_mismatches;

            scan_n4.push(res_scan4.cost.total_eq(inv_cost));
            gd_n4.push(res_gd4.cost.total_eq(inv_cost));
            verifs_n4 += res_scan4.group_verifications + res_gd4.group_verifications;
            mismatches_n4 += res_scan4.group_mismatches + res_gd4.group_mismatches;

            rho.push(res_rho.cost.total_eq(inv_cost));
            rho_unit.push(res_rho.cost.total_unit_inv());
            rho_steps.push(res_rho.steps);
            rho_escapes += res_rho.escapes;
            rho_2cycles += res_rho.fruitless_2cycles;
        }

        // A/A replicate on 14-bit and 16-bit rungs for n=3
        let (aa_scan_n3, aa_gd_n3) = if ri < 2 {
            let mut aa_rng = Rng::new(AA_SEED ^ ((ri as u64 + 1) * 0x10001));
            let mut aa_s = Vec::with_capacity(TARGETS_PER_RUNG);
            let mut aa_g = Vec::with_capacity(TARGETS_PER_RUNG);
            for ti in 0..TARGETS_PER_RUNG {
                let x = 2 + aa_rng.range(curve.r - 3);
                let q = curve.scalar_mul_raw(curve.g, x);
                let sd = AA_SEED ^ (p << 16) ^ ((ti as u64) * 19 + 3);
                let rs = run_minors_cofactor_scan(&curve, q, x, 3, sd);
                let rg = run_minors_gd_direct(&curve, q, x, 3, sd);
                aa_s.push(rs.cost.total_eq(inv_cost));
                aa_g.push(rg.cost.total_eq(inv_cost));
            }
            (Some(aa_s), Some(aa_g))
        } else {
            (None, None)
        };

        eprintln!(
            "p={p} r={} (a={}, b={}): scan3={:.0} gd3={:.0} scan4={:.0} gd4={:.0} rho={:.0} (2cycles={rho_2cycles})",
            curve.r, curve.a, curve.b,
            median_f64(&scan_n3), median_f64(&gd_n3),
            median_f64(&scan_n4), median_f64(&gd_n4),
            median_f64(&rho)
        );

        rungs.push(RungData {
            curve, inv_cost,
            scan_n3, gd_n3,
            scan_n4, gd_n4,
            rho, rho_unit, rho_steps, rho_escapes, rho_2cycles,
            verifs_n3, mismatches_n3, verifs_n4, mismatches_n4,
            aa_gd_n3, aa_scan_n3, ctrl_n3, ctrl_n4,
        });
    }

    let log_r: Vec<f64> = rungs.iter().map(|d| (d.curve.r as f64).log2()).collect();
    let collect = |f: fn(&RungData) -> &Vec<u64>| -> Vec<Vec<u64>> {
        rungs.iter().map(|d| f(d).clone()).collect()
    };

    let ci_scan3 = bootstrap_slope_ci(&log_r, &collect(|d| &d.scan_n3), ROOT_SEED + 11);
    let ci_gd3 = bootstrap_slope_ci(&log_r, &collect(|d| &d.gd_n3), ROOT_SEED + 12);
    let ci_scan4 = bootstrap_slope_ci(&log_r, &collect(|d| &d.scan_n4), ROOT_SEED + 13);
    let ci_gd4 = bootstrap_slope_ci(&log_r, &collect(|d| &d.gd_n4), ROOT_SEED + 14);
    let ci_rho = bootstrap_slope_ci(&log_r, &collect(|d| &d.rho), ROOT_SEED + 15);
    let ci_rho_unit = bootstrap_slope_ci(&log_r, &collect(|d| &d.rho_unit), ROOT_SEED + 16);

    // Falsifier check:
    // Either minors_cofactor_scan or minors_guess_determine_direct achieves upper 95% CI < 0.50
    // OR beats cyclefree_pollard_rho in total charged F_p ops at >= 18 bits.
    let slope_falsified = ci_scan3.2 < 0.50 || ci_gd3.2 < 0.50 || ci_scan4.2 < 0.50 || ci_gd4.2 < 0.50;
    let mut beats_rho_ge18 = false;
    for d in &rungs {
        if bitlen(d.curve.p) >= 18 {
            let m_rho = median_f64(&d.rho);
            if median_f64(&d.scan_n3) < m_rho
                || median_f64(&d.gd_n3) < m_rho
                || median_f64(&d.scan_n4) < m_rho
                || median_f64(&d.gd_n4) < m_rho
            {
                beats_rho_ge18 = true;
            }
        }
    }
    let falsifier_fired = slope_falsified || beats_rho_ge18;
    let elapsed_s = t0.elapsed().as_secs_f64();

    // Serialize JSON manually (zero dependencies)
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"MINORS-GUESS-AND-DETERMINE-20261221\",\n");
    json.push_str("  \"lead_id\": \"LEAD-EXO-minors-guess-and-determine\",\n");
    json.push_str(&format!("  \"targets_per_rung\": {TARGETS_PER_RUNG},\n"));
    json.push_str(&format!("  \"arities\": [{}, {}],\n", ARITIES[0], ARITIES[1]));
    json.push_str(&format!("  \"bootstrap_resamples\": {BOOTSTRAP_RESAMPLES},\n"));
    json.push_str(&format!("  \"elapsed_seconds\": {elapsed_s:.3},\n"));
    json.push_str(&format!(
        "  \"gauss_elim_check\": {{\"fb_size\": {}, \"muls\": {}, \"invs\": {}, \"verified\": {}}},\n",
        gauss_check.0, gauss_check.1, gauss_check.2, gauss_check.3
    ));
    json.push_str("  \"scaling_exponents\": {\n");
    let fmt_ci = |name: &str, ci: (f64, f64, f64), comma: &str| {
        format!(
            "    \"{name}\": {{\"slope\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}{comma}\n",
            ci.0, ci.1, ci.2
        )
    };
    json.push_str(&fmt_ci("minors_cofactor_scan_n3", ci_scan3, ","));
    json.push_str(&fmt_ci("minors_guess_determine_direct_n3", ci_gd3, ","));
    json.push_str(&fmt_ci("minors_cofactor_scan_n4", ci_scan4, ","));
    json.push_str(&fmt_ci("minors_guess_determine_direct_n4", ci_gd4, ","));
    json.push_str(&fmt_ci("cyclefree_pollard_rho", ci_rho, ","));
    json.push_str(&fmt_ci("cyclefree_pollard_rho_unit_inv", ci_rho_unit, ""));
    json.push_str("  },\n");
    json.push_str(&format!(
        "  \"falsifier\": {{\"slope_ci_high_lt_0_50\": {slope_falsified}, \"beats_rho_ge18_bits\": {beats_rho_ge18}, \"fired\": {falsifier_fired}}},\n"
    ));
    json.push_str("  \"rungs\": [\n");
    for (idx, d) in rungs.iter().enumerate() {
        let comma = if idx + 1 < rungs.len() { "," } else { "" };
        let aa_s_str = d.aa_scan_n3.as_ref().map(|v| format!("{:.1}", median_f64(v))).unwrap_or_else(|| "null".into());
        let aa_g_str = d.aa_gd_n3.as_ref().map(|v| format!("{:.1}", median_f64(v))).unwrap_or_else(|| "null".into());
        let aa_gap_s = d.aa_scan_n3.as_ref().map(|v| format!("{:.5}", (median_f64(v) / median_f64(&d.scan_n3)).log2().abs())).unwrap_or_else(|| "null".into());
        let aa_gap_g = d.aa_gd_n3.as_ref().map(|v| format!("{:.5}", (median_f64(v) / median_f64(&d.gd_n3)).log2().abs())).unwrap_or_else(|| "null".into());
        json.push_str(&format!(
            "    {{\"p\": {}, \"bits\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"inv_cost_eq\": {}, \
\"median_ops_scan_n3\": {:.1}, \"median_ops_gd_n3\": {:.1}, \
\"median_ops_scan_n4\": {:.1}, \"median_ops_gd_n4\": {:.1}, \
\"median_ops_rho\": {:.1}, \"median_ops_rho_unit_inv\": {:.1}, \
\"median_rho_steps\": {:.1}, \"rho_escapes\": {}, \"rho_fruitless_2cycles\": {}, \
\"verifs_n3\": {}, \"mismatches_n3\": {}, \"verifs_n4\": {}, \"mismatches_n4\": {}, \
\"ctrl_n3\": {{\"tp\": {}, \"fn\": {}, \"fp\": {}, \"tn\": {}}}, \
\"ctrl_n4\": {{\"tp\": {}, \"fn\": {}, \"fp\": {}, \"tn\": {}}}, \
\"aa_median_scan_n3\": {aa_s_str}, \"aa_median_gd_n3\": {aa_g_str}, \
\"aa_log2_gap_scan_n3\": {aa_gap_s}, \"aa_log2_gap_gd_n3\": {aa_gap_g}}}{comma}\n",
            d.curve.p, bitlen(d.curve.p), d.curve.a, d.curve.b, d.curve.r, d.inv_cost,
            median_f64(&d.scan_n3), median_f64(&d.gd_n3),
            median_f64(&d.scan_n4), median_f64(&d.gd_n4),
            median_f64(&d.rho), median_f64(&d.rho_unit),
            median_f64(&d.rho_steps), d.rho_escapes, d.rho_2cycles,
            d.verifs_n3, d.mismatches_n3, d.verifs_n4, d.mismatches_n4,
            d.ctrl_n3.0, d.ctrl_n3.1, d.ctrl_n3.2, d.ctrl_n3.3,
            d.ctrl_n4.0, d.ctrl_n4.1, d.ctrl_n4.2, d.ctrl_n4.3,
        ));
    }
    json.push_str("  ]\n}\n");

    let p = Path::new(&out_path);
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            let _ = fs::create_dir_all(parent);
        }
    }
    let mut f = fs::File::create(p).expect("create output json");
    f.write_all(json.as_bytes()).expect("write output json");
    eprintln!(
        "Wrote {out_path} in {elapsed_s:.2}s | slopes: scan3={:.3} gd3={:.3} scan4={:.3} gd4={:.3} rho={:.3} | falsifier_fired={falsifier_fired}",
        ci_scan3.0, ci_gd3.0, ci_scan4.0, ci_gd4.0, ci_rho.0
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_order_curve_and_controls() {
        let curve = Curve::select_prime_order(16411);
        assert!(is_prime(curve.r));
        assert!(curve.is_on_curve(curve.g));
        assert_eq!(curve.scalar_mul_raw(curve.g, curve.r), Point::Inf);
        let (tp3, fn3, fp3, tn3) = run_planted_control(&curve, 3, 42);
        assert_eq!((tp3, fn3, fp3, tn3), (PLANTED_CONTROLS, 0, 0, PLANTED_CONTROLS));
        let (tp4, fn4, fp4, tn4) = run_planted_control(&curve, 4, 43);
        assert_eq!((tp4, fn4, fp4, tn4), (PLANTED_CONTROLS, 0, 0, PLANTED_CONTROLS));
    }

    #[test]
    fn minor_arms_match_and_recover() {
        let curve = Curve::select_prime_order(16411);
        let x = 1234u64 % (curve.r - 3) + 2;
        let q = curve.scalar_mul_raw(curve.g, x);
        let s3 = run_minors_cofactor_scan(&curve, q, x, 3, 777);
        let g3 = run_minors_gd_direct(&curve, q, x, 3, 777);
        assert!(s3.solved && g3.solved);
        assert_eq!(s3.recovered_x, x);
        assert_eq!(g3.recovered_x, x);
        assert_eq!(s3.checks, g3.checks);
        assert_eq!(s3.group_mismatches, 0);
        assert_eq!(g3.group_mismatches, 0);

        let s4 = run_minors_cofactor_scan(&curve, q, x, 4, 888);
        let g4 = run_minors_gd_direct(&curve, q, x, 4, 888);
        assert!(s4.solved && g4.solved);
        assert_eq!(s4.checks, g4.checks);
        assert_eq!(s4.group_mismatches, 0);
    }

    #[test]
    fn rho_recovers_zero_2cycles() {
        let curve = Curve::select_prime_order(16411);
        let x = 7777u64 % (curve.r - 3) + 2;
        let q = curve.scalar_mul_raw(curve.g, x);
        let r = run_cyclefree_pollard_rho(&curve, q, x, 555);
        assert!(r.solved);
        assert_eq!(r.recovered_x, x);
        assert_eq!(r.fruitless_2cycles, 0);
    }

    #[test]
    fn gauss_elim_check_ok() {
        let curve = Curve::select_prime_order(16411);
        let (_n, muls, invs, ok) = run_relation_gauss_check(&curve, 99);
        assert!(ok);
        assert!(muls > 0 && invs > 0);
    }
}
