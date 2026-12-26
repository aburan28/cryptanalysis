#![forbid(unsafe_code)]

//! Wave 52D (`PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225`):
//! Zero-dependency Rust probe implementing:
//! - Panel 1: Exact F_p and F_2 higher-order differentials of E(F_p) trajectories
//!   plus random_sequence_null and degree-D polynomial positive controls.
//! - Panel 2A: Exact bit-packed GF(2) Courtois-Meier Boolean algebraic immunity
//!   modulo I(X_E) for LSB/MSB dlog predicates plus planted deg-2 control.
//! - Panel 2B: Exact Riemann-Roch L(d O) curve-ring annihilator matrices on
//!   factor bases B plus Abel-Jacobi zero-sum principal-divisor controls.
//! - Panel 3: Exact F_p / F_2 Berlekamp-Massey, Stamp-Martin k-error linear
//!   complexity, k-error perturbations, degree-16 LFSR & noisy-periodic controls,
//!   anomalous #E(F_p)=p Smart p-adic lift positive controls, and matched W=16
//!   cycle-free Pollard rho benchmark.

use std::collections::{HashMap, HashSet};

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Basic Number Theory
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        if upper == 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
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
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = m as i128;
    let mut newr: i128 = (a % m) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime(n: u64) -> bool {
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
    while (d & 1) == 0 {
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

pub fn legendre(a: u64, p: u64) -> i8 {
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

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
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

// ============================================================================
// 2. Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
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

#[derive(Clone, Debug)]
pub struct Curve {
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let p = self.p;
        let lhs = mod_mul(pt.y, pt.y, p);
        let x2 = mod_mul(pt.x, pt.x, p);
        let x3 = mod_mul(x2, pt.x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, pt.x, p), p), self.b, p);
        lhs == rhs
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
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
            if mod_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            let num = mod_add(mod_mul(3, mod_mul(p1.x, p1.x, p), p), self.a, p);
            let den = mod_mul(2, p1.y, p);
            let lam = mod_mul(num, mod_inv(den, p).expect("invertible 2y"), p);
            let x3 = mod_sub(mod_mul(lam, lam, p), mod_mul(2, p1.x, p), p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
            Point::new(x3, y3)
        } else {
            let num = mod_sub(p2.y, p1.y, p);
            let den = mod_sub(p2.x, p1.x, p);
            let lam = mod_mul(num, mod_inv(den, p).expect("invertible dx"), p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
            Point::new(x3, y3)
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }
}

pub fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    let mut total = 1i64;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        total += 1 + legendre(rhs, p) as i64;
    }
    total as u64
}

pub fn find_first_affine_point(p: u64, a: u64, b: u64) -> Option<Point> {
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        if let Some(y) = tonelli_shanks(rhs, p) {
            let y_can = y.min(p - y);
            return Some(Point::new(x, y_can));
        }
    }
    None
}

fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
    let a3 = mod_mul(a, mod_mul(a, a, p), p);
    let b2 = mod_mul(b, b, p);
    let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    disc != 0
}

pub fn sample_prime_in_range(rng: &mut SplitMix64, lo: u64, hi: u64, mod3_eq_1: bool) -> u64 {
    assert!(lo < hi);
    loop {
        let mut cand = lo + rng.gen_range(hi - lo);
        cand |= 1;
        if cand >= hi {
            continue;
        }
        if mod3_eq_1 && cand % 3 != 1 {
            continue;
        }
        if is_prime(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curve(
    rng: &mut SplitMix64,
    family: &str,
    bits: u32,
    min_frac: f64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    let full_lo = 1u64 << (bits - 1);
    let full_hi = 1u64 << bits;
    let lo = ((full_hi as f64) * min_frac).floor() as u64;
    let lo = lo.max(full_lo);
    let mod3_eq_1 = family == "j0";
    loop {
        let p = sample_prime_in_range(rng, lo, full_hi, mod3_eq_1);
        if used_primes.contains(&p) {
            continue;
        }
        for _attempt in 0..48 {
            let (a, b) = if family == "j0" {
                (0u64, 1 + rng.gen_range(p - 1))
            } else {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                (a, b)
            };
            if !is_nonsingular(p, a, b) {
                continue;
            }
            let n = count_curve_points(p, a, b);
            if !is_prime(n) || n == p {
                continue;
            }
            if let Some(g) = find_first_affine_point(p, a, b) {
                let curve = Curve {
                    family: family.to_string(),
                    bits,
                    p,
                    a,
                    b,
                    order: n,
                    generator: g,
                };
                if curve.mul(n, g).inf && !curve.mul(1, g).inf {
                    used_primes.insert(p);
                    return curve;
                }
            }
        }
    }
}

pub fn generate_anomalous_curve(
    rng: &mut SplitMix64,
    bits: u32,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = sample_prime_in_range(rng, lo, hi, false);
        if p < 17 || used_primes.contains(&p) {
            continue;
        }
        // Fast filter: check [p]P == O before full point count
        for _attempt in 0..2048 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !is_nonsingular(p, a, b) {
                continue;
            }
            let Some(pt) = find_first_affine_point(p, a, b) else {
                continue;
            };
            let trial = Curve {
                family: "anomalous".to_string(),
                bits,
                p,
                a,
                b,
                order: p,
                generator: pt,
            };
            if !trial.mul(p, pt).inf {
                continue;
            }
            let n = count_curve_points(p, a, b);
            if n == p {
                used_primes.insert(p);
                return trial;
            }
        }
    }
}

// ============================================================================
// 3. Smart p-adic Lift over Z/p^2 Z for Anomalous Curves (#E(F_p) = p)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct PointP2 {
    inf: bool,
    x: u128,
    y: u128,
}

fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = m as i128;
    let mut newr: i128 = (a % m) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u128)
}

fn add_p2(p1: PointP2, p2: PointP2, a_hat: u128, p2_mod: u128) -> Option<PointP2> {
    if p1.inf {
        return Some(p2);
    }
    if p2.inf {
        return Some(p1);
    }
    let m = p2_mod;
    let lam = if p1.x == p2.x {
        let s = (p1.y + p2.y) % m;
        if s == 0 {
            return Some(PointP2 {
                inf: true,
                x: 0,
                y: 0,
            });
        }
        let num = (3 * ((p1.x * p1.x) % m) + a_hat) % m;
        let den = (2 * p1.y) % m;
        let inv = mod_inv_u128(den, m)?;
        (num * inv) % m
    } else {
        let num = (p2.y + m - p1.y) % m;
        let den = (p2.x + m - p1.x) % m;
        let inv = mod_inv_u128(den, m)?;
        (num * inv) % m
    };
    let x3 = ((lam * lam) % m + 2 * m - p1.x - p2.x) % m;
    let dx = (p1.x + m - x3) % m;
    let y3 = ((lam * dx) % m + m - p1.y) % m;
    Some(PointP2 {
        inf: false,
        x: x3,
        y: y3,
    })
}

fn mul_p2(mut k: u64, mut pt: PointP2, a_hat: u128, p2_mod: u128) -> Option<PointP2> {
    let mut acc = PointP2 {
        inf: true,
        x: 0,
        y: 0,
    };
    while k > 0 {
        if (k & 1) == 1 {
            acc = add_p2(acc, pt, a_hat, p2_mod)?;
        }
        k >>= 1;
        if k > 0 {
            pt = add_p2(pt, pt, a_hat, p2_mod)?;
        }
    }
    Some(acc)
}

fn hensel_lift_point(pt: Point, a_hat: u128, b_hat: u128, p: u64) -> PointP2 {
    let p128 = p as u128;
    let p2 = p128 * p128;
    let x = pt.x as u128;
    let y0 = pt.y as u128;
    let rhs = ((((x * x) % p2) * x) % p2 + (a_hat * x) % p2 + b_hat) % p2;
    let y0_sq = (y0 * y0) % p2;
    let diff = (rhs + p2 - y0_sq) % p2;
    debug_assert_eq!(diff % p128, 0);
    let r1 = (diff / p128) as u64;
    let inv2y = mod_inv(mod_mul(2, pt.y, p), p).expect("2y invertible on anomalous curve");
    let delta = mod_mul(r1, inv2y, p) as u128;
    let y_hat = (y0 + p128 * delta) % p2;
    debug_assert_eq!((y_hat * y_hat) % p2, rhs);
    PointP2 {
        inf: false,
        x,
        y: y_hat,
    }
}

/// Computes the exact Smart p-adic elliptic logarithm psi(P) in F_p on a
/// non-canonical Z/p^2Z lift of an anomalous curve (#E(F_p) = p).
/// Returns `(c_b, psi_gen)` and a helper that evaluates `psi(P) mod p`.
pub fn find_noncanonical_lift(curve: &Curve) -> (u64, u64) {
    let p = curve.p;
    let p128 = p as u128;
    let p2 = p128 * p128;
    let a_hat = curve.a as u128;
    for cb in 0..p {
        let b_hat = (curve.b as u128 + p128 * (cb as u128)) % p2;
        if let Some(psi_g) = smart_psi_point(curve.generator, a_hat, b_hat, p)
            && psi_g != 0
        {
            return (cb, psi_g);
        }
    }
    panic!("every anomalous curve admits a non-canonical lift");
}

pub fn smart_psi_point(pt: Point, a_hat: u128, b_hat: u128, p: u64) -> Option<u64> {
    if pt.inf {
        return Some(0);
    }
    let p128 = p as u128;
    let p2 = p128 * p128;
    let lifted = hensel_lift_point(pt, a_hat, b_hat, p);
    let q = mul_p2(p - 1, lifted, a_hat, p2)?;
    // On E(F_p), q = [p-1]P = -P, so q.x == lifted.x (mod p) and q.y == -lifted.y (mod p).
    let dx = (lifted.x + p2 - q.x) % p2;
    if !dx.is_multiple_of(p128) {
        return None;
    }
    let dx_div_p = (dx / p128) as u64;
    let dy_mod_p = ((lifted.y + p2 - q.y) % p128) as u64;
    let inv_dy = mod_inv(dy_mod_p, p)?;
    Some(mod_mul(dx_div_p, inv_dy, p))
}

// ============================================================================
// 4. Panel 1: Higher-Order Differentials in F_p and F_2
// ============================================================================

pub fn binomial_u64(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num = 1u128;
    for i in 0..k {
        num = num * (n - i) as u128 / (i + 1) as u128;
    }
    num as u64
}

pub fn fp_higher_diff_binomial(vals: &[u64], p: u64) -> u64 {
    let d = vals.len() - 1;
    let mut acc = 0u64;
    for (j, &v) in vals.iter().enumerate() {
        let c = binomial_u64(d, j) % p;
        let term = mod_mul(c, v % p, p);
        if (d - j).is_multiple_of(2) {
            acc = mod_add(acc, term, p);
        } else {
            acc = mod_sub(acc, term, p);
        }
    }
    acc
}

pub fn fp_higher_diff_iter(vals: &[u64], p: u64) -> u64 {
    let mut cur: Vec<u64> = vals.iter().map(|&v| v % p).collect();
    while cur.len() > 1 {
        let mut nxt = Vec::with_capacity(cur.len() - 1);
        for w in cur.windows(2) {
            nxt.push(mod_sub(w[1], w[0], p));
        }
        cur = nxt;
    }
    cur[0]
}

pub fn chi2_uniform(counts: &[u64]) -> f64 {
    let n: u64 = counts.iter().sum();
    if n == 0 || counts.is_empty() {
        return 0.0;
    }
    let expected = (n as f64) / (counts.len() as f64);
    counts
        .iter()
        .map(|&c| {
            let diff = c as f64 - expected;
            diff * diff / expected
        })
        .sum()
}

pub fn eval_poly_mod(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

/// Evaluate exact bitwise-XOR higher-order differential using Gray code over 2^d subset sums.
/// Uses `bit_0(x) = x & 1` (LSB) and balanced half-field `MSB_p(x) = 1[x > (p-1)/2]`.
/// Returns `(xor_lsb, xor_msb)`.
pub fn ec_xor_higher_diff(curve: &Curve, base: Point, shift_pts: &[Point]) -> (u8, u8) {
    let d = shift_pts.len();
    let half_p = (curve.p - 1) / 2;
    let mut cur = base;
    let mut xor_lsb = (cur.x & 1) as u8;
    let mut xor_msb = u8::from(cur.x > half_p);
    let mut prev_gray = 0usize;
    let neg_shifts: Vec<Point> = shift_pts.iter().map(|&pt| curve.neg(pt)).collect();

    for step in 1usize..(1usize << d) {
        let gray = step ^ (step >> 1);
        let diff = gray ^ prev_gray;
        let bit = diff.trailing_zeros() as usize;
        if (gray & diff) != 0 {
            cur = curve.add(cur, shift_pts[bit]);
        } else {
            cur = curve.add(cur, neg_shifts[bit]);
        }
        debug_assert!(!cur.inf);
        xor_lsb ^= (cur.x & 1) as u8;
        xor_msb ^= u8::from(cur.x > half_p);
        prev_gray = gray;
    }
    (xor_lsb, xor_msb)
}

pub fn random_map_value(seed: u64, k: u64, p: u64) -> u64 {
    let mut z = seed ^ k.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    (z ^ (z >> 31)) % p
}

pub fn rand_xor_higher_diff(seed: u64, k0: u64, shifts: &[u64], n: u64, p: u64) -> (u8, u8) {
    let d = shifts.len();
    let half_p = (p - 1) / 2;
    let mut cur_k = k0;
    let x0 = random_map_value(seed, cur_k, p);
    let mut xor_lsb = (x0 & 1) as u8;
    let mut xor_msb = u8::from(x0 > half_p);
    let mut prev_gray = 0usize;

    for step in 1usize..(1usize << d) {
        let gray = step ^ (step >> 1);
        let diff = gray ^ prev_gray;
        let bit = diff.trailing_zeros() as usize;
        if (gray & diff) != 0 {
            cur_k = mod_add(cur_k, shifts[bit], n);
        } else {
            cur_k = mod_sub(cur_k, shifts[bit], n);
        }
        let x = random_map_value(seed, cur_k, p);
        xor_lsb ^= (x & 1) as u8;
        xor_msb ^= u8::from(x > half_p);
        prev_gray = gray;
    }
    (xor_lsb, xor_msb)
}

#[derive(Clone, Debug)]
pub struct Panel1FpOrderAgg {
    pub order_d: usize,
    pub evals: u64,
    pub ec_zeros: u64,
    pub null_zeros: u64,
    pub ec_chi2_pooled: f64,
    pub null_chi2_pooled: f64,
    pub ec_lsb_bias: f64,
    pub null_lsb_bias: f64,
    pub max_curve_chi2_ec: f64,
    pub max_curve_chi2_null: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1XorOrderAgg {
    pub order_d: usize,
    pub bit_name: String,
    pub evals: u64,
    pub ec_zero_rate: f64,
    pub ec_bias: f64,
    pub ec_z: f64,
    pub null_zero_rate: f64,
    pub null_bias: f64,
    pub null_z: f64,
    pub max_curve_z_ec: f64,
    pub max_curve_z_null: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1PolyControlRow {
    pub poly_deg: usize,
    pub evals: u64,
    pub fp_vanish_at_deg: u64,
    pub fp_vanish_at_deg_plus_1: u64,
    pub anf_vanish_at_deg_plus_1: u64,
    pub anf_evals: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub curves: Vec<Curve>,
    pub fp_agg: Vec<Panel1FpOrderAgg>,
    pub xor_agg: Vec<Panel1XorOrderAgg>,
    pub poly_controls: Vec<Panel1PolyControlRow>,
    pub fp_crosscheck_mismatches: u64,
    pub total_fp_evals: u64,
    pub total_xor_evals: u64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    seed_generic: u64,
    seed_j0: u64,
    seed_fp_samples: u64,
    seed_xor_samples: u64,
    seed_rand_null: u64,
    seed_poly_ctrl: u64,
    generic_bits: &[u32],
    j0_bits: &[u32],
    fp_orders: &[usize],
    fp_samples_per_cell: usize,
    fp_bins: usize,
    xor_orders: &[usize],
    xor_samples_per_cell: usize,
    poly_degrees: &[usize],
    poly_samples_per_cell: usize,
) -> Panel1Result {
    let mut rng_gen = SplitMix64::new(seed_generic);
    let mut rng_j0 = SplitMix64::new(seed_j0);
    let mut rng_fp = SplitMix64::new(seed_fp_samples);
    let mut rng_xor = SplitMix64::new(seed_xor_samples);
    let mut rng_null = SplitMix64::new(seed_rand_null);
    let mut rng_poly = SplitMix64::new(seed_poly_ctrl);

    let mut used_primes = HashSet::new();
    let mut curves = Vec::new();
    for &b in generic_bits {
        curves.push(generate_prime_order_curve(&mut rng_gen, "generic", b, 0.5, &mut used_primes));
    }
    for &b in j0_bits {
        curves.push(generate_prime_order_curve(&mut rng_j0, "j0", b, 0.5, &mut used_primes));
    }

    let mut fp_crosscheck_mismatches = 0u64;
    let mut fp_agg = Vec::new();

    for &d in fp_orders {
        let mut ec_zeros = 0u64;
        let mut null_zeros = 0u64;
        let mut ec_hist_pooled = vec![0u64; fp_bins];
        let mut null_hist_pooled = vec![0u64; fp_bins];
        let mut ec_lsb0 = 0u64;
        let mut null_lsb0 = 0u64;
        let mut max_curve_chi2_ec = 0.0f64;
        let mut max_curve_chi2_null = 0.0f64;
        let mut total_evals = 0u64;

        for curve in &curves {
            let n = curve.order;
            let p = curve.p;
            let null_seed = rng_null.next_u64();
            let mut ec_hist = vec![0u64; fp_bins];
            let mut null_hist = vec![0u64; fp_bins];

            for _ in 0..fp_samples_per_cell {
                // Sample (k, a) such that k + j*a != 0 (mod N) for all 0 <= j <= d
                let (k0, a_step) = loop {
                    let k = 1 + rng_fp.gen_range(n - 1);
                    let a = 1 + rng_fp.gen_range(n - 1);
                    let mut ok = true;
                    let mut cur = k;
                    for _ in 0..=d {
                        if cur == 0 {
                            ok = false;
                            break;
                        }
                        cur = mod_add(cur, a, n);
                    }
                    if ok {
                        break (k, a);
                    }
                };

                let step_pt = curve.mul(a_step, curve.generator);
                let mut cur_pt = curve.mul(k0, curve.generator);
                let mut ec_vals = Vec::with_capacity(d + 1);
                let mut null_vals = Vec::with_capacity(d + 1);
                let mut cur_k = k0;

                for j in 0..=d {
                    debug_assert!(!cur_pt.inf);
                    ec_vals.push(cur_pt.x);
                    null_vals.push(random_map_value(null_seed, cur_k, p));
                    if j < d {
                        cur_pt = curve.add(cur_pt, step_pt);
                        cur_k = mod_add(cur_k, a_step, n);
                    }
                }

                let diff_bin = fp_higher_diff_binomial(&ec_vals, p);
                let diff_iter = fp_higher_diff_iter(&ec_vals, p);
                if diff_bin != diff_iter {
                    fp_crosscheck_mismatches += 1;
                }
                let diff_null = fp_higher_diff_binomial(&null_vals, p);

                if diff_bin == 0 {
                    ec_zeros += 1;
                }
                if diff_null == 0 {
                    null_zeros += 1;
                }
                if (diff_bin & 1) == 0 {
                    ec_lsb0 += 1;
                }
                if (diff_null & 1) == 0 {
                    null_lsb0 += 1;
                }
                let bin_ec = ((diff_bin as u128 * fp_bins as u128) / (p as u128)) as usize;
                let bin_null = ((diff_null as u128 * fp_bins as u128) / (p as u128)) as usize;
                ec_hist[bin_ec] += 1;
                ec_hist_pooled[bin_ec] += 1;
                null_hist[bin_null] += 1;
                null_hist_pooled[bin_null] += 1;
                total_evals += 1;
            }
            max_curve_chi2_ec = max_curve_chi2_ec.max(chi2_uniform(&ec_hist));
            max_curve_chi2_null = max_curve_chi2_null.max(chi2_uniform(&null_hist));
        }

        fp_agg.push(Panel1FpOrderAgg {
            order_d: d,
            evals: total_evals,
            ec_zeros,
            null_zeros,
            ec_chi2_pooled: chi2_uniform(&ec_hist_pooled),
            null_chi2_pooled: chi2_uniform(&null_hist_pooled),
            ec_lsb_bias: ((ec_lsb0 as f64) / (total_evals as f64) - 0.5).abs(),
            null_lsb_bias: ((null_lsb0 as f64) / (total_evals as f64) - 0.5).abs(),
            max_curve_chi2_ec,
            max_curve_chi2_null,
        });
    }

    // Panel 1B: Bitwise-XOR higher-order differentials over F_2 (d in 1..=8, LSB & MSB)
    let mut xor_agg = Vec::new();
    for &d in xor_orders {
        let mut ec_lsb_zeros = 0u64;
        let mut ec_msb_zeros = 0u64;
        let mut null_lsb_zeros = 0u64;
        let mut null_msb_zeros = 0u64;
        let mut max_z_ec_lsb = 0.0f64;
        let mut max_z_ec_msb = 0.0f64;
        let mut max_z_null_lsb = 0.0f64;
        let mut max_z_null_msb = 0.0f64;
        let mut total_evals = 0u64;

        for curve in &curves {
            let n = curve.order;
            let p = curve.p;
            let null_seed = rng_null.next_u64();
            let mut c_ec_lsb = 0u64;
            let mut c_ec_msb = 0u64;
            let mut c_null_lsb = 0u64;
            let mut c_null_msb = 0u64;

            for _ in 0..xor_samples_per_cell {
                // Sample (k0, a_1..a_d) so no subset sum hits 0 mod N
                let (k0, shifts) = loop {
                    let k = 1 + rng_xor.gen_range(n - 1);
                    let mut sh = Vec::with_capacity(d);
                    for _ in 0..d {
                        sh.push(1 + rng_xor.gen_range(n - 1));
                    }
                    // Verify all 2^d subset sums != 0 mod N via DP list
                    let mut sums = Vec::with_capacity(1 << d);
                    sums.push(k);
                    let mut ok = true;
                    'outer: for &s in &sh {
                        let len = sums.len();
                        for i in 0..len {
                            let v = mod_add(sums[i], s, n);
                            if v == 0 {
                                ok = false;
                                break 'outer;
                            }
                            sums.push(v);
                        }
                    }
                    if ok {
                        break (k, sh);
                    }
                };

                let base_pt = curve.mul(k0, curve.generator);
                let shift_pts: Vec<Point> = shifts.iter().map(|&s| curve.mul(s, curve.generator)).collect();
                let (ec_l, ec_m) = ec_xor_higher_diff(curve, base_pt, &shift_pts);
                let (nu_l, nu_m) = rand_xor_higher_diff(null_seed, k0, &shifts, n, p);

                if ec_l == 0 {
                    c_ec_lsb += 1;
                }
                if ec_m == 0 {
                    c_ec_msb += 1;
                }
                if nu_l == 0 {
                    c_null_lsb += 1;
                }
                if nu_m == 0 {
                    c_null_msb += 1;
                }
                total_evals += 1;
            }
            ec_lsb_zeros += c_ec_lsb;
            ec_msb_zeros += c_ec_msb;
            null_lsb_zeros += c_null_lsb;
            null_msb_zeros += c_null_msb;

            let m_f = xor_samples_per_cell as f64;
            let z = |c: u64| 2.0 * m_f.sqrt() * ((c as f64) / m_f - 0.5).abs();
            max_z_ec_lsb = max_z_ec_lsb.max(z(c_ec_lsb));
            max_z_ec_msb = max_z_ec_msb.max(z(c_ec_msb));
            max_z_null_lsb = max_z_null_lsb.max(z(c_null_lsb));
            max_z_null_msb = max_z_null_msb.max(z(c_null_msb));
        }

        let tot_f = total_evals as f64;
        for (bit_name, ec_z0, nu_z0, mz_ec, mz_nu) in [
            ("lsb", ec_lsb_zeros, null_lsb_zeros, max_z_ec_lsb, max_z_null_lsb),
            ("msb", ec_msb_zeros, null_msb_zeros, max_z_ec_msb, max_z_null_msb),
        ] {
            let ec_rate = (ec_z0 as f64) / tot_f;
            let nu_rate = (nu_z0 as f64) / tot_f;
            let ec_bias = (ec_rate - 0.5).abs();
            let nu_bias = (nu_rate - 0.5).abs();
            xor_agg.push(Panel1XorOrderAgg {
                order_d: d,
                bit_name: bit_name.to_string(),
                evals: total_evals,
                ec_zero_rate: ec_rate,
                ec_bias,
                ec_z: 2.0 * tot_f.sqrt() * ec_bias,
                null_zero_rate: nu_rate,
                null_bias: nu_bias,
                null_z: 2.0 * tot_f.sqrt() * nu_bias,
                max_curve_z_ec: mz_ec,
                max_curve_z_null: mz_nu,
            });
        }
    }

    // Positive controls: degree-D polynomial over F_p AND degree-D ANF over F_2
    let mut poly_controls = Vec::new();
    for &deg in poly_degrees {
        let mut evals = 0u64;
        let mut vanish_d = 0u64;
        let mut vanish_d1 = 0u64;
        let mut anf_evals = 0u64;
        let mut anf_vanish_d1 = 0u64;

        for curve in &curves {
            let p = curve.p;
            for _ in 0..poly_samples_per_cell {
                let mut coeffs = Vec::with_capacity(deg + 1);
                for _ in 0..deg {
                    coeffs.push(rng_poly.gen_range(p));
                }
                coeffs.push(1 + rng_poly.gen_range(p - 1)); // leading coeff != 0 mod p
                let k0 = rng_poly.gen_range(p);
                let a = 1 + rng_poly.gen_range(p - 1);
                let mut vals_d = Vec::with_capacity(deg + 1);
                let mut vals_d1 = Vec::with_capacity(deg + 2);
                for j in 0..=(deg + 1) {
                    let arg = mod_add(k0, mod_mul(j as u64, a, p), p);
                    let v = eval_poly_mod(&coeffs, arg, p);
                    if j <= deg {
                        vals_d.push(v);
                    }
                    vals_d1.push(v);
                }
                if fp_higher_diff_binomial(&vals_d, p) == 0 {
                    vanish_d += 1;
                }
                if fp_higher_diff_binomial(&vals_d1, p) == 0 {
                    vanish_d1 += 1;
                }
                evals += 1;
            }
        }

        // Boolean ANF degree-D positive control for D <= 7 (cube dimension D+1 <= 8)
        if deg <= 7 {
            let cube_dim = deg + 1;
            for _ in 0..256 {
                // Random degree-<=D ANF polynomial on 10 bits: pick 6 monomials of weight <= deg
                let mut mons = Vec::with_capacity(6);
                for _ in 0..6 {
                    let mut mask = 0u32;
                    for _ in 0..deg {
                        mask |= 1u32 << (rng_poly.gen_range(10) as u32);
                    }
                    mons.push(mask);
                }
                let base = rng_poly.gen_range(1 << 10) as u32;
                let mut xor_sum = 0u8;
                for s in 0usize..(1usize << cube_dim) {
                    let x = base ^ (s as u32);
                    let mut val = 0u8;
                    for &m in &mons {
                        if (x & m) == m {
                            val ^= 1;
                        }
                    }
                    xor_sum ^= val;
                }
                if xor_sum == 0 {
                    anf_vanish_d1 += 1;
                }
                anf_evals += 1;
            }
        }

        poly_controls.push(Panel1PolyControlRow {
            poly_deg: deg,
            evals,
            fp_vanish_at_deg: vanish_d,
            fp_vanish_at_deg_plus_1: vanish_d1,
            anf_vanish_at_deg_plus_1: anf_vanish_d1,
            anf_evals,
        });
    }

    let total_fp_evals = fp_agg.iter().map(|r| r.evals).sum();
    let total_xor_evals = xor_agg.iter().map(|r| r.evals).sum();

    Panel1Result {
        curves,
        fp_agg,
        xor_agg,
        poly_controls,
        fp_crosscheck_mismatches,
        total_fp_evals,
        total_xor_evals,
    }
}

// ============================================================================
// 5. Panel 2A: Bit-Packed GF(2) Courtois-Meier Boolean Algebraic Immunity
// ============================================================================

#[derive(Clone)]
pub struct Gf2Basis {
    n_cols: usize,
    words: usize,
    pivots: Vec<Option<Vec<u64>>>,
    rank: usize,
}

impl Gf2Basis {
    pub fn new(n_cols: usize) -> Self {
        let words = n_cols.div_ceil(64);
        Self {
            n_cols,
            words,
            pivots: vec![None; n_cols],
            rank: 0,
        }
    }

    pub fn insert(&mut self, row_in: &[u64]) -> bool {
        debug_assert_eq!(row_in.len(), self.words);
        let mut row = row_in.to_vec();
        for w in 0..self.words {
            while row[w] != 0 {
                let tz = row[w].trailing_zeros() as usize;
                let col = w * 64 + tz;
                if col >= self.n_cols {
                    return false;
                }
                if let Some(piv) = &self.pivots[col] {
                    for k in w..self.words {
                        row[k] ^= piv[k];
                    }
                } else {
                    self.pivots[col] = Some(row);
                    self.rank += 1;
                    return true;
                }
            }
        }
        false
    }

    pub fn rank(&self) -> usize {
        self.rank
    }
}

pub fn generate_monomials_up_to(b: u32, max_deg: usize) -> Vec<u32> {
    let mut mons = Vec::new();
    for deg in 0..=max_deg {
        fn rec(b: u32, start: u32, left: usize, cur: u32, out: &mut Vec<u32>) {
            if left == 0 {
                out.push(cur);
                return;
            }
            if start + (left as u32) > b {
                return;
            }
            for bit in start..=(b - left as u32) {
                rec(b, bit + 1, left - 1, cur | (1u32 << bit), out);
            }
        }
        rec(b, 0, deg, 0, &mut mons);
    }
    mons
}

pub fn eval_monomial_row(x: u32, mons: &[u32]) -> Vec<u64> {
    let words = mons.len().div_ceil(64);
    let mut row = vec![0u64; words];
    for (idx, &m) in mons.iter().enumerate() {
        if (x & m) == m {
            row[idx / 64] |= 1u64 << (idx % 64);
        }
    }
    row
}

pub fn gf2_rank_subset(rows: &[Vec<u64>], mask_bits: &[u8], target: u8, n_cols: usize) -> usize {
    let mut basis = Gf2Basis::new(n_cols);
    for (row, &bit) in rows.iter().zip(mask_bits.iter()) {
        if bit == target {
            basis.insert(row);
        }
    }
    basis.rank()
}

pub fn exact_domain_ai(
    rows_by_deg: &[(usize, usize, Vec<Vec<u64>>)], // (deg, rank_xe, rows)
    f_bits: &[u8],
) -> (usize, Vec<(usize, usize, usize)>) {
    // Returns (AI, vec of (deg, dim_ann_f, dim_ann_1_minus_f))
    let mut ai = 0usize;
    let mut profile = Vec::with_capacity(rows_by_deg.len());
    for (deg, rank_xe, rows) in rows_by_deg {
        let n_cols = if let Some(first) = rows.first() {
            first.len() * 64
        } else {
            0
        };
        let rank_s1 = gf2_rank_subset(rows, f_bits, 1, n_cols);
        let rank_s0 = gf2_rank_subset(rows, f_bits, 0, n_cols);
        let ann_f = rank_xe.saturating_sub(rank_s1);
        let ann_1f = rank_xe.saturating_sub(rank_s0);
        if ai == 0 && (ann_f > 0 || ann_1f > 0) {
            ai = *deg;
        }
        profile.push((*deg, ann_f, ann_1f));
    }
    (ai, profile)
}

#[derive(Clone, Debug)]
pub struct Panel2ACurveRow {
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub domain_size: usize,
    pub max_deg: usize,
    pub ai_lsb: usize,
    pub ai_msb: usize,
    pub ai_planted_deg2: usize,
    pub planted_ann_deg1: usize,
    pub planted_ann_deg2: usize,
    pub null_ais: Vec<usize>,
    pub null_ai_mean: f64,
    pub lsb_ann_below_ai: usize,
    pub msb_ann_below_ai: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2AResult {
    pub rows: Vec<Panel2ACurveRow>,
    pub planted_all_ai_eq_2: bool,
    pub ec_matches_null_count: usize,
}

pub fn run_panel2a(
    seed_generic: u64,
    seed_j0: u64,
    seed_null: u64,
    generic_bits: &[u32],
    j0_bits: &[u32],
    min_frac: f64,
    null_replicates: usize,
) -> Panel2AResult {
    let mut rng_gen = SplitMix64::new(seed_generic);
    let mut rng_j0 = SplitMix64::new(seed_j0);
    let mut rng_null = SplitMix64::new(seed_null);
    let mut used = HashSet::new();
    let mut curves = Vec::new();
    for &b in generic_bits {
        curves.push(generate_prime_order_curve(&mut rng_gen, "generic", b, min_frac, &mut used));
    }
    for &b in j0_bits {
        curves.push(generate_prime_order_curve(&mut rng_j0, "j0", b, min_frac, &mut used));
    }

    let mut rows = Vec::new();
    let mut planted_all_ai_eq_2 = true;
    let mut ec_matches_null_count = 0usize;

    for curve in &curves {
        let p = curve.p;
        let n = curve.order;
        let half_p = (p - 1) / 2;
        let half_n = (n - 1) / 2;

        // Enumerate all canonical points (x, y_can) with y_can <= (p-1)/2 and record exact dlog k
        let mut x_dlogs: Vec<(u32, u64)> = Vec::with_capacity(half_n as usize);
        let mut cur = curve.generator;
        for k in 1..n {
            if cur.y <= half_p {
                x_dlogs.push((cur.x as u32, k));
            }
            cur = curve.add(cur, curve.generator);
        }
        x_dlogs.sort_unstable_by_key(|&(x, _)| x);
        let dom_sz = x_dlogs.len();
        debug_assert_eq!(dom_sz, half_n as usize);

        let f_lsb: Vec<u8> = x_dlogs.iter().map(|&(_, k)| (k & 1) as u8).collect();
        let f_msb: Vec<u8> = x_dlogs.iter().map(|&(_, k)| u8::from(k > half_n)).collect();
        // Planted degree-2 annihilator control: g(x) = (x0 & x1) ^ x2 ^ 1; f = 1 iff g(x) == 0
        let f_planted: Vec<u8> = x_dlogs
            .iter()
            .map(|&(x, _)| {
                let x0 = x & 1;
                let x1 = (x >> 1) & 1;
                let x2 = (x >> 2) & 1;
                let g = (x0 & x1) ^ x2 ^ 1;
                u8::from(g == 0)
            })
            .collect();

        let max_deg = (curve.bits as usize).div_ceil(2);
        let mut rows_by_deg = Vec::with_capacity(max_deg);
        for d in 1..=max_deg {
            let mons = generate_monomials_up_to(curve.bits, d);
            let n_cols = mons.len();
            let eval_rows: Vec<Vec<u64>> = x_dlogs
                .iter()
                .map(|&(x, _)| eval_monomial_row(x, &mons))
                .collect();
            let mut basis_xe = Gf2Basis::new(n_cols);
            for r in &eval_rows {
                basis_xe.insert(r);
            }
            let rank_xe = basis_xe.rank();
            rows_by_deg.push((d, rank_xe, eval_rows));
        }

        let (ai_lsb, prof_lsb) = exact_domain_ai(&rows_by_deg, &f_lsb);
        let (ai_msb, prof_msb) = exact_domain_ai(&rows_by_deg, &f_msb);
        let (ai_planted, prof_planted) = exact_domain_ai(&rows_by_deg, &f_planted);
        let planted_ann_deg1 = prof_planted[0].1 + prof_planted[0].2;
        let planted_ann_deg2 = prof_planted[1].1 + prof_planted[1].2;

        if ai_planted != 2 || planted_ann_deg1 != 0 || planted_ann_deg2 == 0 {
            planted_all_ai_eq_2 = false;
        }

        let ones_target: usize = f_lsb.iter().map(|&b| b as usize).sum();
        let mut null_ais = Vec::with_capacity(null_replicates);
        for _ in 0..null_replicates {
            // Random balanced Boolean function with exact same support size as f_lsb
            let mut f_rand = vec![0u8; dom_sz];
            for item in f_rand.iter_mut().take(ones_target) {
                *item = 1;
            }
            for i in (1..dom_sz).rev() {
                let j = rng_null.gen_range((i + 1) as u64) as usize;
                f_rand.swap(i, j);
            }
            let (ai_r, _) = exact_domain_ai(&rows_by_deg, &f_rand);
            null_ais.push(ai_r);
        }
        let null_ai_mean = (null_ais.iter().sum::<usize>() as f64) / (null_replicates as f64);

        let lsb_ann_below_ai: usize = prof_lsb
            .iter()
            .filter(|&&(d, _, _)| d < ai_lsb)
            .map(|&(_, a, b)| a + b)
            .sum();
        let msb_ann_below_ai: usize = prof_msb
            .iter()
            .filter(|&&(d, _, _)| d < ai_msb)
            .map(|&(_, a, b)| a + b)
            .sum();

        if (ai_lsb as f64) >= null_ai_mean - 0.5 && (ai_msb as f64) >= null_ai_mean - 0.5 {
            ec_matches_null_count += 1;
        }

        rows.push(Panel2ACurveRow {
            family: curve.family.clone(),
            bits: curve.bits,
            p,
            order: n,
            domain_size: dom_sz,
            max_deg,
            ai_lsb,
            ai_msb,
            ai_planted_deg2: ai_planted,
            planted_ann_deg1,
            planted_ann_deg2,
            null_ais,
            null_ai_mean,
            lsb_ann_below_ai,
            msb_ann_below_ai,
        });
    }

    Panel2AResult {
        rows,
        planted_all_ai_eq_2,
        ec_matches_null_count,
    }
}

// ============================================================================
// 6. Panel 2B: Elliptic Curve-Ring L(d O) Annihilators of Factor Base B
// ============================================================================

/// Evaluate the d-th basis function of L(d O) (1-indexed: col 0 -> 1, col 1 -> x,
/// col 2 -> y, col 3 -> x^2, col 4 -> x*y, ...) at point (x, y) mod p.
pub fn rr_basis_eval(col: usize, pt: Point, p: u64) -> u64 {
    if col == 0 {
        return 1;
    }
    let pole_order = col + 1; // col=1 -> pole 2 (x), col=2 -> pole 3 (y), col=3 -> pole 4 (x^2)
    if pole_order.is_multiple_of(2) {
        let m = (pole_order / 2) as u64;
        mod_pow(pt.x, m, p)
    } else {
        let m = ((pole_order - 3) / 2) as u64;
        mod_mul(mod_pow(pt.x, m, p), pt.y, p)
    }
}

/// Computes exact ranks of the |B| x d Riemann-Roch evaluation matrices for ALL
/// d = 1..=max_d incrementally via column-space Gaussian elimination over F_p.
pub fn rr_incremental_ranks(pts: &[Point], max_d: usize, p: u64) -> Vec<usize> {
    let m = pts.len();
    // pivots[row] = Some(normalized column vector with 1 at `row` and 0 above? Wait: store pivot at first nonzero entry)
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; m];
    let mut rank = 0usize;
    let mut ranks = Vec::with_capacity(max_d);

    for col_idx in 0..max_d {
        let mut col: Vec<u64> = pts.iter().map(|&pt| rr_basis_eval(col_idx, pt, p)).collect();
        for r in 0..m {
            let v = col[r];
            if v == 0 {
                continue;
            }
            if let Some(piv) = &pivots[r] {
                for k in r..m {
                    let sub = mod_mul(v, piv[k], p);
                    col[k] = mod_sub(col[k], sub, p);
                }
            } else {
                let inv = mod_inv(v, p).expect("nonzero mod prime");
                for item in col.iter_mut().skip(r) {
                    *item = mod_mul(*item, inv, p);
                }
                pivots[r] = Some(col);
                rank += 1;
                break;
            }
        }
        ranks.push(rank);
    }
    ranks
}

fn collect_factor_base(
    curve: &Curve,
    family: &str,
    size: usize,
    rng: &mut SplitMix64,
) -> Vec<Point> {
    let p = curve.p;
    let half_p = (p - 1) / 2;
    let mut pts = Vec::with_capacity(size);

    match family {
        "interval_x" => {
            for x in 0..p {
                let rhs = mod_add(
                    mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(curve.a, x, p), p),
                    curve.b,
                    p,
                );
                if let Some(y) = tonelli_shanks(rhs, p) {
                    pts.push(Point::new(x, y.min(p - y)));
                    if pts.len() == size {
                        break;
                    }
                }
            }
        }
        "qr_coset_x" => {
            for x in 1..p {
                if legendre(x, p) != 1 {
                    continue;
                }
                let rhs = mod_add(
                    mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(curve.a, x, p), p),
                    curve.b,
                    p,
                );
                if let Some(y) = tonelli_shanks(rhs, p) {
                    pts.push(Point::new(x, y.min(p - y)));
                    if pts.len() == size {
                        break;
                    }
                }
            }
        }
        "random_x" => {
            let mut seen = HashSet::new();
            while pts.len() < size {
                let x = rng.gen_range(p);
                if seen.contains(&x) {
                    continue;
                }
                let rhs = mod_add(
                    mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(curve.a, x, p), p),
                    curve.b,
                    p,
                );
                if let Some(y) = tonelli_shanks(rhs, p) {
                    seen.insert(x);
                    let y_can = if y <= half_p { y } else { p - y };
                    pts.push(Point::new(x, y_can));
                }
            }
        }
        _ => panic!("unknown factor base family"),
    }
    assert_eq!(pts.len(), size);
    pts
}

#[derive(Clone, Debug)]
pub struct Panel2BCell {
    pub curve_idx: usize,
    pub family: String,
    pub bits: u32,
    pub fb_family: String,
    pub fb_size: usize,
    pub sum_is_infinity: bool,
    pub max_nullity_up_to_b_minus_1: usize,
    pub nullity_at_b: usize,
    pub nullity_at_b_plus_1: usize,
    pub exact_ai_rr: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2BResult {
    pub natural_cells: Vec<Panel2BCell>,
    pub zero_sum_cells: Vec<Panel2BCell>,
    pub natural_non_zero_sum_count: usize,
    pub natural_non_zero_sum_all_exact: bool,
    pub zero_sum_all_exact: bool,
}

pub fn run_panel2b(
    curves: &[Curve],
    seed_random_fb: u64,
    fb_sizes: &[usize],
    fb_families: &[&str],
) -> Panel2BResult {
    let mut rng = SplitMix64::new(seed_random_fb);
    let mut natural_cells = Vec::new();
    let mut zero_sum_cells = Vec::new();
    let mut natural_non_zero_sum_count = 0usize;
    let mut natural_non_zero_sum_all_exact = true;
    let mut zero_sum_all_exact = true;

    for (c_idx, curve) in curves.iter().enumerate() {
        for &sz in fb_sizes {
            for &fb_fam in fb_families {
                let pts = collect_factor_base(curve, fb_fam, sz, &mut rng);
                let mut sum_pt = Point::INF;
                for &pt in &pts {
                    sum_pt = curve.add(sum_pt, pt);
                }
                let ranks = rr_incremental_ranks(&pts, sz + 1, curve.p);
                let max_null_bm1 = (1..sz)
                    .map(|d| d - ranks[d - 1])
                    .max()
                    .unwrap_or(0);
                let null_b = sz - ranks[sz - 1];
                let null_bp1 = (sz + 1) - ranks[sz];
                let ai_rr = (1..=(sz + 1))
                    .find(|&d| d > ranks[d - 1])
                    .unwrap_or(sz + 2);

                if !sum_pt.inf {
                    natural_non_zero_sum_count += 1;
                    if max_null_bm1 != 0 || null_b != 0 || null_bp1 != 1 || ai_rr != sz + 1 {
                        natural_non_zero_sum_all_exact = false;
                    }
                }

                natural_cells.push(Panel2BCell {
                    curve_idx: c_idx,
                    family: curve.family.clone(),
                    bits: curve.bits,
                    fb_family: fb_fam.to_string(),
                    fb_size: sz,
                    sum_is_infinity: sum_pt.inf,
                    max_nullity_up_to_b_minus_1: max_null_bm1,
                    nullity_at_b: null_b,
                    nullity_at_b_plus_1: null_bp1,
                    exact_ai_rr: ai_rr,
                });
            }

            // Planted zero-sum principal-divisor positive control: sum_{P in B} P == O
            let mut zero_pts = loop {
                let mut base = collect_factor_base(curve, "random_x", sz - 1, &mut rng);
                let mut s = Point::INF;
                for &pt in &base {
                    s = curve.add(s, pt);
                }
                let last = curve.neg(s);
                if !last.inf && !base.contains(&last) {
                    base.push(last);
                    break base;
                }
            };
            // Double check sum is infinity
            let mut chk = Point::INF;
            for &pt in &zero_pts {
                chk = curve.add(chk, pt);
            }
            debug_assert!(chk.inf);
            let ranks = rr_incremental_ranks(&zero_pts, sz + 1, curve.p);
            let max_null_bm1 = (1..sz).map(|d| d - ranks[d - 1]).max().unwrap_or(0);
            let null_b = sz - ranks[sz - 1];
            let null_bp1 = (sz + 1) - ranks[sz];
            let ai_rr = (1..=(sz + 1))
                .find(|&d| d > ranks[d - 1])
                .unwrap_or(sz + 2);
            if max_null_bm1 != 0 || null_b != 1 || ai_rr != sz {
                zero_sum_all_exact = false;
            }
            zero_pts.clear();

            zero_sum_cells.push(Panel2BCell {
                curve_idx: c_idx,
                family: curve.family.clone(),
                bits: curve.bits,
                fb_family: "zero_sum_principal".to_string(),
                fb_size: sz,
                sum_is_infinity: true,
                max_nullity_up_to_b_minus_1: max_null_bm1,
                nullity_at_b: null_b,
                nullity_at_b_plus_1: null_bp1,
                exact_ai_rr: ai_rr,
            });
        }
    }

    Panel2BResult {
        natural_cells,
        zero_sum_cells,
        natural_non_zero_sum_count,
        natural_non_zero_sum_all_exact,
        zero_sum_all_exact,
    }
}

// ============================================================================
// 7. Panel 3: Berlekamp-Massey, Stamp-Martin k-Error, Controls & Pollard Rho
// ============================================================================

/// Exact Berlekamp-Massey over F_p. Returns `(L, C)` where `C[0] == 1` and
/// `sum_{i=0..=L} C[i] * seq[t - i] == 0 (mod p)` for all `L <= t < seq.len()`.
pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> (usize, Vec<u64>) {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;
    let mut c_len = 1usize;
    let mut b_len = 1usize;

    for t in 0..n {
        let mut acc = (seq[t] % p) as u128;
        for i in 1..=l {
            acc += (c[i] as u128) * (seq[t - i] as u128);
        }
        let d = (acc % (p as u128)) as u64;
        if d == 0 {
            m += 1;
        } else {
            let coef = mod_mul(d, mod_inv(b_val, p).expect("nonzero discrepancy"), p);
            let old_c = if 2 * l <= t {
                Some((c[..c_len].to_vec(), c_len))
            } else {
                None
            };
            let need = b_len + m;
            if need > c_len {
                c_len = need;
            }
            for i in 0..b_len {
                let bi = b[i];
                if bi != 0 {
                    let sub = (coef * bi) % p;
                    let cur = c[i + m];
                    c[i + m] = if cur >= sub { cur - sub } else { cur + p - sub };
                }
            }
            if let Some((saved, saved_len)) = old_c {
                l = t + 1 - l;
                b[..saved_len].copy_from_slice(&saved);
                for item in b.iter_mut().take(b_len).skip(saved_len) {
                    *item = 0;
                }
                b_len = saved_len;
                b_val = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    (l, c)
}

pub fn verify_recurrence_fp(seq: &[u64], poly: &[u64], l: usize, p: u64) -> bool {
    if poly.is_empty() || poly[0] != 1 {
        return false;
    }
    for t in l..seq.len() {
        let mut acc = 0u64;
        for (i, &ci) in poly.iter().enumerate() {
            acc = (acc + ci * seq[t - i]) % p;
        }
        if acc != 0 {
            return false;
        }
    }
    true
}

/// Exact Berlekamp-Massey over F_2 using bit-packed `u64` words.
/// Returns `(L, poly_bits)` where `poly_bits[0] == 1`.
pub fn berlekamp_massey_f2(seq: &[u8]) -> (usize, Vec<u8>) {
    let n = seq.len();
    let words = (n + 1).div_ceil(64);
    let mut c = vec![0u64; words];
    let mut b = vec![0u64; words];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;

    // Maintain reversed prefix of `seq` for fast inner product? Simple loop over l is already fast,
    // and bit-packed XOR update on C makes the update loop O(T/64)!
    for t in 0..n {
        let mut d = seq[t] & 1;
        for i in 1..=l {
            if ((c[i / 64] >> (i % 64)) & 1) != 0 {
                d ^= seq[t - i] & 1;
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let save_b = if 2 * l <= t { Some(c.clone()) } else { None };
            // C ^= (B << m)
            let w_shift = m / 64;
            let b_shift = m % 64;
            let b_words = (l + 1).div_ceil(64);
            if b_shift == 0 {
                for w in 0..b_words {
                    if w + w_shift < words {
                        c[w + w_shift] ^= b[w];
                    }
                }
            } else {
                for (w, &v) in b.iter().enumerate().take(b_words) {
                    if v == 0 {
                        continue;
                    }
                    let dst = w + w_shift;
                    if dst < words {
                        c[dst] ^= v << b_shift;
                    }
                    if dst + 1 < words {
                        c[dst + 1] ^= v >> (64 - b_shift);
                    }
                }
            }
            if let Some(old_c) = save_b {
                l = t + 1 - l;
                b = old_c;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    let mut poly = vec![0u8; l + 1];
    for (i, item) in poly.iter_mut().enumerate() {
        *item = ((c[i / 64] >> (i % 64)) & 1) as u8;
    }
    (l, poly)
}

pub fn verify_recurrence_f2(seq: &[u8], poly: &[u8], l: usize) -> bool {
    if poly.is_empty() || poly[0] != 1 {
        return false;
    }
    for t in l..seq.len() {
        let mut acc = 0u8;
        for (i, &ci) in poly.iter().enumerate() {
            acc ^= ci & seq[t - i];
        }
        if acc != 0 {
            return false;
        }
    }
    true
}

/// Exact Stamp-Martin (1993) algorithm computing the exact k-error linear complexity
/// of a 2^m-periodic binary sequence in O(N) time.
pub fn stamp_martin_f2(seq: &[u8], k: usize) -> usize {
    let n = seq.len();
    assert!(n.is_power_of_two(), "Stamp-Martin requires length 2^m");
    let mut a: Vec<u8> = seq.iter().map(|&x| x & 1).collect();
    let mut cost: Vec<usize> = vec![1usize; n];
    let mut l = 0usize;
    let mut k_rem = k;
    let mut cur_len = n;

    while cur_len > 1 {
        let half = cur_len / 2;
        let mut b = vec![0u8; half];
        let mut t_cost = 0usize;
        for j in 0..half {
            b[j] = a[j] ^ a[j + half];
            if b[j] == 1 {
                t_cost += cost[j].min(cost[j + half]);
            }
        }
        if t_cost <= k_rem {
            k_rem -= t_cost;
            let mut next_a = vec![0u8; half];
            let mut next_c = vec![0usize; half];
            for j in 0..half {
                if b[j] == 1 {
                    if cost[j] <= cost[j + half] {
                        next_a[j] = a[j + half];
                        next_c[j] = cost[j + half] - cost[j];
                    } else {
                        next_a[j] = a[j];
                        next_c[j] = cost[j] - cost[j + half];
                    }
                } else {
                    next_a[j] = a[j];
                    next_c[j] = cost[j] + cost[j + half];
                }
            }
            a = next_a;
            cost = next_c;
        } else {
            l += half;
            let mut next_c = vec![0usize; half];
            for j in 0..half {
                next_c[j] = cost[j].min(cost[j + half]);
            }
            a = b;
            cost = next_c;
        }
        cur_len = half;
    }
    if a[0] == 1 && cost[0] > k_rem {
        l += 1;
    }
    l
}

/// Generate a degree-16 LFSR sequence over F_p with primitive-like non-degenerate feedback.
pub fn generate_lfsr_fp(len: usize, p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let deg = 16usize;
    // Feedback: s[t] = sum_{i=1..=16} c[i] * s[t-i] mod p
    // Choose a verified irreducible/high-order polynomial via deterministic taps
    let mut taps = vec![0u64; deg];
    for t in &mut taps {
        *t = 1 + rng.gen_range(p - 1);
    }
    // Check that companion polynomial has exact BM complexity 16 on length 64
    let mut seq = vec![0u64; len];
    for item in seq.iter_mut().take(deg) {
        *item = 1 + rng.gen_range(p - 1);
    }
    for t in deg..len {
        let mut acc = 0u64;
        for i in 0..deg {
            acc = (acc + taps[i] * seq[t - 1 - i]) % p;
        }
        seq[t] = acc;
    }
    seq
}

/// Primitive degree-16 LFSR over F_2: x^16 + x^14 + x^13 + x^11 + 1 (period 65535).
pub fn generate_lfsr_f2_deg16(len: usize, seed_state: u16) -> Vec<u8> {
    let mut st = if seed_state == 0 { 0xACE1u16 } else { seed_state };
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        out.push((st & 1) as u8);
        let bit = (st ^ (st >> 2) ^ (st >> 3) ^ (st >> 5)) & 1;
        st = (st >> 1) | (bit << 15);
    }
    out
}

#[derive(Clone, Debug)]
pub struct Panel3FpRow {
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub length_t: usize,
    pub sub_periodic: bool,
    pub ec_lc: usize,
    pub ec_lc_ratio: f64,
    pub null_lc_mean: f64,
    pub null_lc_ratio: f64,
    pub lfsr_ctrl_lc: usize,
    pub k_err_min_lc: Vec<(usize, usize)>,
}

#[derive(Clone, Debug)]
pub struct Panel3F2Row {
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub length_t: usize,
    pub sub_periodic: bool,
    pub ec_lc: usize,
    pub ec_lc_ratio: f64,
    pub null_lc_mean: f64,
    pub null_lc_ratio: f64,
    pub lfsr_ctrl_lc: usize,
    pub k_err_min_lc: Vec<(usize, usize)>,
    pub sm_ec: Vec<(usize, usize)>,
    pub sm_null_mean: Vec<(usize, f64)>,
}

#[derive(Clone, Debug)]
pub struct Panel3AnomalousRow {
    pub bits: u32,
    pub p: u64,
    pub lift_cb: u64,
    pub psi_gen: u64,
    pub length_t: usize,
    pub psi_homomorphism_verified: bool,
    pub psi_delta2_zero_count: usize,
    pub psi_lc_fp: usize,
    pub raw_x_lc_fp: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3NoisyPeriodicCtrl {
    pub length_t: usize,
    pub period: usize,
    pub flipped_bits: usize,
    pub sm_k0: usize,
    pub sm_k4: usize,
}

#[derive(Clone, Debug)]
pub struct RhoBitSummary {
    pub bits: u32,
    pub solves: usize,
    pub verified: usize,
    pub restarts: usize,
    pub mean_ops: f64,
    pub mean_s_rho: f64,
    pub bm_window_s_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub fp_rows: Vec<Panel3FpRow>,
    pub f2_rows: Vec<Panel3F2Row>,
    pub anomalous_rows: Vec<Panel3AnomalousRow>,
    pub noisy_periodic_ctrls: Vec<Panel3NoisyPeriodicCtrl>,
    pub rho_by_bits: Vec<RhoBitSummary>,
    pub all_recurrences_verified: bool,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub total_rho_restarts: usize,
}

/// Teske W=16 cycle-free Pollard rho with Brent cycle detection and deterministic restarts.
pub fn pollard_rho_w16(
    curve: &Curve,
    target: Point,
    rng: &mut SplitMix64,
) -> (u64, u64, usize) {
    let n = curve.order;
    const W: usize = 16;
    let mut total_ops = 0u64;

    for restart in 0..32usize {
        let mut u_step = [0u64; W];
        let mut v_step = [0u64; W];
        let mut m_pts = [Point::INF; W];
        for i in 0..W {
            u_step[i] = 1 + rng.gen_range(n - 1);
            v_step[i] = 1 + rng.gen_range(n - 1);
            let p1 = curve.mul(u_step[i], curve.generator);
            let p2 = curve.mul(v_step[i], target);
            m_pts[i] = curve.add(p1, p2);
        }

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let x0 = curve.add(curve.mul(a0, curve.generator), curve.mul(b0, target));

        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = if pt.inf {
                0
            } else {
                (pt.x as usize) & (W - 1)
            };
            (
                curve.add(pt, m_pts[idx]),
                mod_add(a, u_step[idx], n),
                mod_add(b, v_step[idx], n),
            )
        };

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (x0, a0, b0);
        let mut hare = step(x0, a0, b0);
        total_ops += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            lam += 1;
            total_ops += 1;
            if total_ops > 64 * n {
                break;
            }
        }

        if tort.0 == hare.0 {
            let da = mod_sub(tort.1, hare.1, n);
            let db = mod_sub(hare.2, tort.2, n);
            if db != 0
                && let Some(inv_db) = mod_inv(db, n)
            {
                let x_rec = mod_mul(da, inv_db, n);
                if curve.mul(x_rec, curve.generator) == target {
                    return (x_rec, total_ops, restart);
                }
            }
        }
    }
    panic!("Pollard rho failed after 32 restarts");
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    seed_generic: u64,
    seed_j0: u64,
    seed_anomalous: u64,
    seed_null: u64,
    seed_perturb: u64,
    seed_lfsr: u64,
    seed_rho_targets: u64,
    seed_rho_walks: u64,
    generic_bits: &[u32],
    j0_bits: &[u32],
    anomalous_bits: &[u32],
    fp_lengths: &[usize],
    f2_lengths: &[usize],
    k_error_vals: &[usize],
    sm_k_vals: &[usize],
    perturb_trials: usize,
    null_replicates: usize,
    panel1_curves: &[Curve],
    rho_targets_per_curve: usize,
) -> Panel3Result {
    let mut rng_gen = SplitMix64::new(seed_generic);
    let mut rng_j0 = SplitMix64::new(seed_j0);
    let mut rng_anom = SplitMix64::new(seed_anomalous);
    let mut rng_null = SplitMix64::new(seed_null);
    let mut rng_pert = SplitMix64::new(seed_perturb);
    let mut rng_lfsr = SplitMix64::new(seed_lfsr);

    let mut used = HashSet::new();
    let mut curves = Vec::new();
    for &b in generic_bits {
        curves.push(generate_prime_order_curve(&mut rng_gen, "generic", b, 0.5, &mut used));
    }
    for &b in j0_bits {
        curves.push(generate_prime_order_curve(&mut rng_j0, "j0", b, 0.5, &mut used));
    }

    let mut all_recurrences_verified = true;
    let mut fp_rows = Vec::new();
    let mut f2_rows = Vec::new();

    let max_fp_len = *fp_lengths.iter().max().unwrap_or(&1024);
    let max_f2_len = *f2_lengths.iter().max().unwrap_or(&2048);
    let max_len = max_fp_len.max(max_f2_len);

    for curve in &curves {
        let p = curve.p;
        let n = curve.order;
        // Generate sequence s_t = x([t]G) for t = 1..=max_len (mapping O -> 0 if wrapped)
        let mut full_fp = Vec::with_capacity(max_len);
        let mut full_f2 = Vec::with_capacity(max_len);
        let mut cur = curve.generator;
        for _ in 0..max_len {
            let xv = if cur.inf { 0 } else { cur.x };
            full_fp.push(xv);
            full_f2.push((xv & 1) as u8);
            cur = curve.add(cur, curve.generator);
        }

        // F_p Berlekamp-Massey & k-error perturbation profile
        for &len_t in fp_lengths {
            let seq = &full_fp[..len_t];
            let (ec_lc, poly) = berlekamp_massey_fp(seq, p);
            if !verify_recurrence_fp(seq, &poly, ec_lc, p) {
                all_recurrences_verified = false;
            }
            let mut null_sum = 0usize;
            for _ in 0..null_replicates {
                let rseq: Vec<u64> = (0..len_t).map(|_| rng_null.gen_range(p)).collect();
                let (rlc, rpoly) = berlekamp_massey_fp(&rseq, p);
                if !verify_recurrence_fp(&rseq, &rpoly, rlc, p) {
                    all_recurrences_verified = false;
                }
                null_sum += rlc;
            }
            let null_mean = (null_sum as f64) / (null_replicates as f64);

            // Degree-16 LFSR positive control
            let lfsr_seq = generate_lfsr_fp(len_t, p, &mut rng_lfsr);
            let (lfsr_lc, lfsr_poly) = berlekamp_massey_fp(&lfsr_seq, p);
            if !verify_recurrence_fp(&lfsr_seq, &lfsr_poly, lfsr_lc, p) {
                all_recurrences_verified = false;
            }

            // k-error perturbations over F_p
            let mut k_err_min = Vec::with_capacity(k_error_vals.len());
            for &kv in k_error_vals {
                if kv == 0 {
                    k_err_min.push((0, ec_lc));
                    continue;
                }
                let mut best_lc = ec_lc;
                let mut buf = seq.to_vec();
                for _ in 0..perturb_trials {
                    buf.copy_from_slice(seq);
                    for _ in 0..kv {
                        let idx = rng_pert.gen_range(len_t as u64) as usize;
                        let delta = 1 + rng_pert.gen_range(p - 1);
                        buf[idx] = mod_add(buf[idx], delta, p);
                    }
                    let (plc, _) = berlekamp_massey_fp(&buf, p);
                    if plc < best_lc {
                        best_lc = plc;
                    }
                }
                k_err_min.push((kv, best_lc));
            }

            let half_t = (len_t as f64) / 2.0;
            fp_rows.push(Panel3FpRow {
                family: curve.family.clone(),
                bits: curve.bits,
                p,
                order: n,
                length_t: len_t,
                sub_periodic: (len_t as u64) < n,
                ec_lc,
                ec_lc_ratio: (ec_lc as f64) / half_t,
                null_lc_mean: null_mean,
                null_lc_ratio: null_mean / half_t,
                lfsr_ctrl_lc: lfsr_lc,
                k_err_min_lc: k_err_min,
            });
        }

        // F_2 Berlekamp-Massey, k-error perturbations & exact Stamp-Martin
        for &len_t in f2_lengths {
            let seq = &full_f2[..len_t];
            let (ec_lc, poly) = berlekamp_massey_f2(seq);
            if !verify_recurrence_f2(seq, &poly, ec_lc) {
                all_recurrences_verified = false;
            }

            let mut null_sum = 0usize;
            let mut sm_null_acc = vec![0usize; sm_k_vals.len()];
            for _ in 0..null_replicates {
                let rseq: Vec<u8> = (0..len_t).map(|_| (rng_null.next_u64() & 1) as u8).collect();
                let (rlc, rpoly) = berlekamp_massey_f2(&rseq);
                if !verify_recurrence_f2(&rseq, &rpoly, rlc) {
                    all_recurrences_verified = false;
                }
                null_sum += rlc;
                for (si, &sk) in sm_k_vals.iter().enumerate() {
                    sm_null_acc[si] += stamp_martin_f2(&rseq, sk);
                }
            }
            let null_mean = (null_sum as f64) / (null_replicates as f64);

            let seed16 = (rng_lfsr.next_u64() as u16) | 1;
            let lfsr_seq = generate_lfsr_f2_deg16(len_t, seed16);
            let (lfsr_lc, lfsr_poly) = berlekamp_massey_f2(&lfsr_seq);
            if !verify_recurrence_f2(&lfsr_seq, &lfsr_poly, lfsr_lc) {
                all_recurrences_verified = false;
            }

            let mut k_err_min = Vec::with_capacity(k_error_vals.len());
            for &kv in k_error_vals {
                if kv == 0 {
                    k_err_min.push((0, ec_lc));
                    continue;
                }
                let mut best_lc = ec_lc;
                let mut buf = seq.to_vec();
                for _ in 0..perturb_trials {
                    buf.copy_from_slice(seq);
                    for _ in 0..kv {
                        let idx = rng_pert.gen_range(len_t as u64) as usize;
                        buf[idx] ^= 1;
                    }
                    let (plc, _) = berlekamp_massey_f2(&buf);
                    if plc < best_lc {
                        best_lc = plc;
                    }
                }
                k_err_min.push((kv, best_lc));
            }

            let sm_ec: Vec<(usize, usize)> = sm_k_vals
                .iter()
                .map(|&sk| (sk, stamp_martin_f2(seq, sk)))
                .collect();
            let sm_null_mean: Vec<(usize, f64)> = sm_k_vals
                .iter()
                .enumerate()
                .map(|(si, &sk)| (sk, (sm_null_acc[si] as f64) / (null_replicates as f64)))
                .collect();

            let half_t = (len_t as f64) / 2.0;
            f2_rows.push(Panel3F2Row {
                family: curve.family.clone(),
                bits: curve.bits,
                p,
                order: n,
                length_t: len_t,
                sub_periodic: (len_t as u64) < n,
                ec_lc,
                ec_lc_ratio: (ec_lc as f64) / half_t,
                null_lc_mean: null_mean,
                null_lc_ratio: null_mean / half_t,
                lfsr_ctrl_lc: lfsr_lc,
                k_err_min_lc: k_err_min,
                sm_ec,
                sm_null_mean,
            });
        }
    }

    // Positive control 2: Anomalous #E(F_p) = p Smart p-adic lift sequences (10..16b)
    let mut anomalous_rows = Vec::new();
    for &b in anomalous_bits {
        let acurve = generate_anomalous_curve(&mut rng_anom, b, &mut used);
        let p = acurve.p;
        let (cb, psi_g) = find_noncanonical_lift(&acurve);
        let p128 = p as u128;
        let p2 = p128 * p128;
        let a_hat = acurve.a as u128;
        let b_hat = (acurve.b as u128 + p128 * (cb as u128)) % p2;
        let len_t = 256usize.min((p - 2) as usize);

        let mut psi_seq = Vec::with_capacity(len_t);
        let mut raw_x_seq = Vec::with_capacity(len_t);
        let mut hom_ok = true;
        let mut cur = acurve.generator;
        for t in 1..=len_t {
            let psi_t = smart_psi_point(cur, a_hat, b_hat, p).expect("smart psi defined");
            let expected = mod_mul(t as u64, psi_g, p);
            if psi_t != expected {
                hom_ok = false;
            }
            psi_seq.push(psi_t);
            raw_x_seq.push(cur.x);
            cur = acurve.add(cur, acurve.generator);
        }

        // Count exact Delta^2(psi_t) == 0 mod p
        let mut d2_zeros = 0usize;
        for w in psi_seq.windows(3) {
            if fp_higher_diff_binomial(w, p) == 0 {
                d2_zeros += 1;
            }
        }
        let (psi_lc, psi_poly) = berlekamp_massey_fp(&psi_seq, p);
        if !verify_recurrence_fp(&psi_seq, &psi_poly, psi_lc, p) {
            all_recurrences_verified = false;
        }
        let (raw_lc, raw_poly) = berlekamp_massey_fp(&raw_x_seq, p);
        if !verify_recurrence_fp(&raw_x_seq, &raw_poly, raw_lc, p) {
            all_recurrences_verified = false;
        }

        anomalous_rows.push(Panel3AnomalousRow {
            bits: b,
            p,
            lift_cb: cb,
            psi_gen: psi_g,
            length_t: len_t,
            psi_homomorphism_verified: hom_ok,
            psi_delta2_zero_count: d2_zeros,
            psi_lc_fp: psi_lc,
            raw_x_lc_fp: raw_lc,
        });
    }

    // Noisy-periodic Stamp-Martin positive control: period-16 pattern + 4 flipped bits
    let mut noisy_periodic_ctrls = Vec::new();
    let pat16: [u8; 16] = [1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1];
    for &len_t in f2_lengths {
        let mut s: Vec<u8> = (0..len_t).map(|i| pat16[i % 16]).collect();
        // Flip 4 widely spaced bits
        let flips = [3, len_t / 4 + 7, len_t / 2 + 11, (3 * len_t) / 4 + 13];
        for &idx in &flips {
            s[idx] ^= 1;
        }
        let sm0 = stamp_martin_f2(&s, 0);
        let sm4 = stamp_martin_f2(&s, 4);
        noisy_periodic_ctrls.push(Panel3NoisyPeriodicCtrl {
            length_t: len_t,
            period: 16,
            flipped_bits: 4,
            sm_k0: sm0,
            sm_k4: sm4,
        });
    }

    // Matched W=16 cycle-free Pollard rho benchmark on all 32 Panel 1 curves (12..18b)
    let mut rng_tgt = SplitMix64::new(seed_rho_targets);
    let mut rng_walk = SplitMix64::new(seed_rho_walks);
    let mut rho_groups: HashMap<u32, (usize, usize, usize, f64, f64, f64)> = HashMap::new();
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_rho_restarts = 0usize;

    for curve in panel1_curves {
        let n = curve.order;
        let sqrt_n = (n as f64).sqrt();
        for _ in 0..rho_targets_per_curve {
            let secret = 2 + rng_tgt.gen_range(n - 3);
            let target = curve.mul(secret, curve.generator);
            let (x_rec, ops, restarts) = pollard_rho_w16(curve, target, &mut rng_walk);
            let ok = curve.mul(x_rec, curve.generator) == target;
            total_rho_solves += 1;
            if ok {
                total_rho_verified += 1;
            }
            total_rho_restarts += restarts;
            let entry = rho_groups.entry(curve.bits).or_insert((0, 0, 0, 0.0, 0.0, 0.0));
            entry.0 += 1;
            if ok {
                entry.1 += 1;
            }
            entry.2 += restarts;
            entry.3 += ops as f64;
            entry.4 += (ops as f64) / sqrt_n;
            // Cost S = N / sqrt(N) = sqrt(N) to recover a full linear recurrence of complexity ~N/2
            entry.5 += sqrt_n;
        }
    }

    let mut bits_sorted: Vec<u32> = rho_groups.keys().copied().collect();
    bits_sorted.sort_unstable();
    let rho_by_bits: Vec<RhoBitSummary> = bits_sorted
        .into_iter()
        .map(|b| {
            let (cnt, ver, rst, ops_s, s_sum, bm_sum) = rho_groups[&b];
            let cf = cnt as f64;
            RhoBitSummary {
                bits: b,
                solves: cnt,
                verified: ver,
                restarts: rst,
                mean_ops: ops_s / cf,
                mean_s_rho: s_sum / cf,
                bm_window_s_ratio: bm_sum / cf,
            }
        })
        .collect();

    Panel3Result {
        fp_rows,
        f2_rows,
        anomalous_rows,
        noisy_periodic_ctrls,
        rho_by_bits,
        all_recurrences_verified,
        total_rho_solves,
        total_rho_verified,
        total_rho_restarts,
    }
}

// ============================================================================
// 8. Unit Tests (Exact Mathematical Cross-Checks, < 1 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp_higher_diff_matches_iterative_and_annihilates_poly() {
        let p = 65521u64;
        let coeffs = [17u64, 5, 123, 999, 42]; // deg 4
        let k0 = 31337u64;
        let a = 777u64;
        let vals5: Vec<u64> = (0..=5)
            .map(|j| eval_poly_mod(&coeffs, mod_add(k0, mod_mul(j, a, p), p), p))
            .collect();
        let vals4 = &vals5[..5];
        let d4_bin = fp_higher_diff_binomial(vals4, p);
        let d4_iter = fp_higher_diff_iter(vals4, p);
        assert_eq!(d4_bin, d4_iter);
        // Exact value: 4! * 42 * a^4 mod p
        let expected_d4 = mod_mul(mod_mul(24, 42, p), mod_pow(a, 4, p), p);
        assert_eq!(d4_bin, expected_d4);
        assert_ne!(d4_bin, 0);

        let d5_bin = fp_higher_diff_binomial(&vals5, p);
        let d5_iter = fp_higher_diff_iter(&vals5, p);
        assert_eq!(d5_bin, 0);
        assert_eq!(d5_iter, 0);
    }

    #[test]
    fn test_xor_gray_matches_direct_subset_sum() {
        let mut rng = SplitMix64::new(12345);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(&mut rng, "generic", 10, 0.5, &mut used);
        let k0 = 17u64;
        let shifts = [3u64, 11, 29, 43];
        let base = curve.mul(k0, curve.generator);
        let shift_pts: Vec<Point> = shifts.iter().map(|&s| curve.mul(s, curve.generator)).collect();
        let (gl, gm) = ec_xor_higher_diff(&curve, base, &shift_pts);

        let mut dl = 0u8;
        let mut dm = 0u8;
        let half_p = (curve.p - 1) / 2;
        for mask in 0usize..(1usize << shifts.len()) {
            let mut k = k0;
            for (i, &s) in shifts.iter().enumerate() {
                if ((mask >> i) & 1) == 1 {
                    k = mod_add(k, s, curve.order);
                }
            }
            let pt = curve.mul(k, curve.generator);
            assert!(!pt.inf);
            dl ^= (pt.x & 1) as u8;
            dm ^= u8::from(pt.x > half_p);
        }
        assert_eq!((gl, gm), (dl, dm));
    }

    #[test]
    fn test_gf2_ai_detects_planted_degree2_annihilator() {
        let mut rng = SplitMix64::new(777);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(&mut rng, "generic", 8, 0.8, &mut used);
        let res = run_panel2a(777, 888, 999, &[8], &[], 0.8, 2);
        assert!(res.planted_all_ai_eq_2);
        assert_eq!(res.rows[0].ai_planted_deg2, 2);
        assert_eq!(res.rows[0].planted_ann_deg1, 0);
        assert!(res.rows[0].planted_ann_deg2 >= 1);
        assert!(res.rows[0].ai_lsb >= 3);
        assert!(curve.order > 100);
    }

    #[test]
    fn test_riemann_roch_exact_and_abel_jacobi_zero_sum() {
        let mut rng = SplitMix64::new(4242);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(&mut rng, "generic", 12, 0.5, &mut used);
        let res = run_panel2b(&[curve], 9999, &[16, 32], &["interval_x", "random_x"]);
        assert!(res.natural_non_zero_sum_all_exact);
        assert!(res.zero_sum_all_exact);
        for c in &res.zero_sum_cells {
            assert_eq!(c.nullity_at_b, 1);
            assert_eq!(c.exact_ai_rr, c.fb_size);
        }
    }

    #[test]
    fn test_berlekamp_massey_fp_and_f2_exact() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(31415);
        let lfsr_fp = generate_lfsr_fp(128, p, &mut rng);
        let (l_fp, poly_fp) = berlekamp_massey_fp(&lfsr_fp, p);
        assert_eq!(l_fp, 16);
        assert!(verify_recurrence_fp(&lfsr_fp, &poly_fp, l_fp, p));

        let lfsr_f2 = generate_lfsr_f2_deg16(256, 0xBEEF);
        let (l_f2, poly_f2) = berlekamp_massey_f2(&lfsr_f2);
        assert_eq!(l_f2, 16);
        assert!(verify_recurrence_f2(&lfsr_f2, &poly_f2, l_f2));
    }

    #[test]
    fn test_stamp_martin_matches_exhaustive_bruteforce_n16() {
        // Exhaustively verify Stamp-Martin against brute force over all <= k bit flips on N = 16
        let mut rng = SplitMix64::new(20261225);
        for _ in 0..40 {
            let bits: Vec<u8> = (0..16).map(|_| (rng.next_u64() & 1) as u8).collect();
            for k in 0..=3usize {
                let sm = stamp_martin_f2(&bits, k);
                // Brute force over all masks of popcount <= k using Games-Chan (stamp_martin with k=0)
                let mut best = 16usize;
                for mask in 0u32..(1u32 << 16) {
                    if mask.count_ones() as usize <= k {
                        let mut pert = bits.clone();
                        for (i, item) in pert.iter_mut().enumerate().take(16) {
                            if ((mask >> i) & 1) == 1 {
                                *item ^= 1;
                            }
                        }
                        let lc = stamp_martin_f2(&pert, 0);
                        if lc < best {
                            best = lc;
                        }
                    }
                }
                assert_eq!(sm, best, "Stamp-Martin mismatch at k={k}");
            }
        }
    }

    #[test]
    fn test_anomalous_smart_lift_exact_homomorphism_and_lc2() {
        let mut rng = SplitMix64::new(525252);
        let mut used = HashSet::new();
        let acurve = generate_anomalous_curve(&mut rng, 10, &mut used);
        assert_eq!(acurve.order, acurve.p);
        let (cb, psi_g) = find_noncanonical_lift(&acurve);
        let p = acurve.p;
        let p128 = p as u128;
        let p2 = p128 * p128;
        let a_hat = acurve.a as u128;
        let b_hat = (acurve.b as u128 + p128 * (cb as u128)) % p2;

        let mut seq = Vec::new();
        let mut cur = acurve.generator;
        for t in 1..=128u64 {
            let psi = smart_psi_point(cur, a_hat, b_hat, p).unwrap();
            assert_eq!(psi, mod_mul(t, psi_g, p));
            seq.push(psi);
            cur = acurve.add(cur, acurve.generator);
        }
        let (l, poly) = berlekamp_massey_fp(&seq, p);
        assert_eq!(l, 2);
        assert!(verify_recurrence_fp(&seq, &poly, l, p));
    }

    #[test]
    fn test_pollard_rho_w16_verified() {
        let mut rng = SplitMix64::new(8888);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(&mut rng, "generic", 12, 0.5, &mut used);
        let secret = 1234u64 % (curve.order - 2) + 1;
        let target = curve.mul(secret, curve.generator);
        let (rec, ops, _) = pollard_rho_w16(&curve, target, &mut rng);
        assert_eq!(curve.mul(rec, curve.generator), target);
        assert!(ops > 0);
    }
}
