#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1)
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
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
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
// 2. Counted Prime-Field Arithmetic & Exact Primality / Tonelli-Shanks
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub group_ops: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_mul_u128(a: u128, b: u128, m: u128) -> u128 {
    // m <= 2^50 in Panel 1B (p < 2^25 => p^2 < 2^50), so a * b < 2^100 < u128::MAX.
    (a * b) % m
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % (m as u128)) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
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
        let t = a % b;
        a = b;
        b = t;
    }
    a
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
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = mod_pow(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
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
            if i == m {
                return None;
            }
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
// 3. Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub bits: u32,
    pub g: Point,
    pub pow2_g: Vec<Point>,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let x3 = mod_mul(x2, pt.x, self.p);
        let ax = mod_mul(self.a, pt.x, self.p);
        let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            // Doubling
            let x2 = mod_mul(p1.x, p1.x, self.p);
            let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
            let den = mod_mul(2, p1.y, self.p);
            let inv = mod_inv(den, self.p).expect("nonzero 2y");
            let lam = mod_mul(num, inv, self.p);
            let lam2 = mod_mul(lam, lam, self.p);
            let x3 = mod_sub(lam2, mod_mul(2, p1.x, self.p), self.p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
            Point::new(x3, y3)
        } else {
            let num = mod_sub(p2.y, p1.y, self.p);
            let den = mod_sub(p2.x, p1.x, self.p);
            let inv = mod_inv(den, self.p).expect("nonzero dx");
            let lam = mod_mul(num, inv, self.p);
            let lam2 = mod_mul(lam, lam, self.p);
            let x3 = mod_sub(mod_sub(lam2, p1.x, self.p), p2.x, self.p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
            Point::new(x3, y3)
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ctr: &mut OpCounter) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            ctr.group_ops += 1;
            ctr.fmul += 4; // x^2, lam=num*inv, lam^2, lam*(x1-x3)
            ctr.finv += 1;
            self.add_raw(p1, p2)
        } else {
            ctr.group_ops += 1;
            ctr.fmul += 3; // lam=num*inv, lam^2, lam*(x1-x3)
            ctr.finv += 1;
            self.add_raw(p1, p2)
        }
    }

    pub fn scalar_mul_raw(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add_raw(pt, pt);
            }
        }
        acc
    }

    pub fn scalar_mul_g(&self, k: u64, ctr: &mut OpCounter) -> Point {
        let mut acc = Point::INF;
        let mut rem = k % self.n;
        let mut bit = 0usize;
        while rem > 0 {
            if rem & 1 == 1 {
                acc = self.add(acc, self.pow2_g[bit], ctr);
            }
            rem >>= 1;
            bit += 1;
        }
        acc
    }

    pub fn build_pow2_table(p: u64, a: u64, b: u64, n: u64, bits: u32, g: Point) -> Self {
        let mut curve = Self {
            p,
            a,
            b,
            n,
            bits,
            g,
            pow2_g: Vec::new(),
        };
        let mut cur = g;
        for _ in 0..=(bits as usize + 1) {
            curve.pow2_g.push(cur);
            cur = curve.add_raw(cur, cur);
        }
        curve
    }
}

pub fn random_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let x = rng.gen_range(p);
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                return Point::new(x, y);
            }
        }
    }
}

/// Fast exact Shanks-Mestre order check for prime-order curve E(F_p).
/// Returns Some(N) iff N is strictly prime and #E(F_p) == N (proven by Hasse bound).
pub fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let pt = random_point_on_curve(p, a, b, rng);
    let tmp = Curve {
        p,
        a,
        b,
        n: p,
        bits: 64 - p.leading_zeros(),
        g: pt,
        pow2_g: Vec::new(),
    };
    let h = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(h);
    let hi = p + 1 + h;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: [j]pt for j = 0..m
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Point::INF;
    for j in 0..m {
        if !cur.inf {
            baby.entry(cur.x).or_default().push((cur.y, j));
        } else {
            baby.entry(u64::MAX).or_default().push((0, j));
        }
        cur = tmp.add_raw(cur, pt);
    }
    let giant_step = cur; // [m]pt
    let mut base = tmp.scalar_mul_raw(pt, lo);
    let mut candidates = Vec::new();
    let max_i = (width / m) + 2;
    for i in 0..=max_i {
        let neg_base = tmp.neg(base);
        let key = if neg_base.inf { u64::MAX } else { neg_base.x };
        if let Some(entries) = baby.get(&key) {
            for &(by, j) in entries {
                if (neg_base.inf && by == 0) || (!neg_base.inf && by == neg_base.y) {
                    let cand = lo + i * m + j;
                    if cand >= lo && cand <= hi && cand > 0 && tmp.scalar_mul_raw(pt, cand).inf {
                        candidates.push(cand);
                    }
                }
            }
        }
        base = tmp.add_raw(base, giant_step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() != 1 {
        return None;
    }
    let ord = candidates[0];
    if !is_prime(ord) {
        return None;
    }
    // Since ord is prime, ord > (p + 1 + 2*sqrt(p))/2 for p >= 64, and [ord]pt == INF with pt != INF,
    // ord divides #E(F_p), and no other multiple of ord lies in the Hasse interval.
    if 2 * ord <= hi {
        return None;
    }
    Some((ord, pt))
}

pub fn generate_cold_prime_curve(
    bits: u32,
    min_order_ratio: f64,
    rng: &mut SplitMix64,
) -> Curve {
    let pow2 = 1u64 << bits;
    let p_lo = ((0.955 * pow2 as f64) as u64).max(1u64 << (bits - 1));
    let p_hi = pow2 - 1;
    let n_lo = (min_order_ratio * pow2 as f64) as u64;

    loop {
        let mut p = rng.gen_range_inclusive(p_lo, p_hi) | 1;
        while p <= p_hi && !is_prime(p) {
            p += 2;
        }
        if p > p_hi || p < 64 {
            continue;
        }
        for _ in 0..40 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p (and a != 0, b != 0 => j != 0, 1728)
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((n, g)) = find_prime_order_bsgs(p, a, b, rng) {
                if n != p && n >= n_lo && n < pow2 {
                    return Curve::build_pow2_table(p, a, b, n, bits, g);
                }
            }
        }
    }
}

// ============================================================================
// 4. Live Smart Anomalous Curve (#E(F_p) = p) & Exact p-Adic Lift (Control 1B)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SmartAnomalousCurve {
    pub curve: Curve,
    pub cm_disc: i64,
    pub a_lift: u128,
    pub b_lift: u128,
    pub psi_g_inv: u64,
}

#[derive(Clone, Copy, Debug)]
struct PointP2 {
    x: u128,
    y: u128,
    inf: bool,
}

fn add_p2(p1: PointP2, p2: PointP2, a_lift: u128, p2_mod: u128) -> PointP2 {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    let add_m = |u: u128, v: u128| -> u128 { (u + v) % p2_mod };
    let sub_m = |u: u128, v: u128| -> u128 { if u >= v { u - v } else { p2_mod - (v - u) } };
    if p1.x == p2.x && p1.y == p2.y {
        let x2 = mod_mul_u128(p1.x, p1.x, p2_mod);
        let num = add_m(mod_mul_u128(3, x2, p2_mod), a_lift);
        let den = mod_mul_u128(2, p1.y, p2_mod);
        let inv = mod_inv_u128(den, p2_mod).expect("2y unit mod p^2");
        let lam = mod_mul_u128(num, inv, p2_mod);
        let lam2 = mod_mul_u128(lam, lam, p2_mod);
        let x3 = sub_m(lam2, mod_mul_u128(2, p1.x, p2_mod));
        let y3 = sub_m(mod_mul_u128(lam, sub_m(p1.x, x3), p2_mod), p1.y);
        PointP2 {
            x: x3,
            y: y3,
            inf: false,
        }
    } else {
        let num = sub_m(p2.y, p1.y);
        let den = sub_m(p2.x, p1.x);
        let inv = mod_inv_u128(den, p2_mod).expect("dx unit mod p^2");
        let lam = mod_mul_u128(num, inv, p2_mod);
        let lam2 = mod_mul_u128(lam, lam, p2_mod);
        let x3 = sub_m(sub_m(lam2, p1.x), p2.x);
        let y3 = sub_m(mod_mul_u128(lam, sub_m(p1.x, x3), p2_mod), p1.y);
        PointP2 {
            x: x3,
            y: y3,
            inf: false,
        }
    }
}

fn scalar_mul_p2(mut pt: PointP2, mut k: u64, a_lift: u128, p2_mod: u128) -> PointP2 {
    let mut acc = PointP2 {
        x: 0,
        y: 0,
        inf: true,
    };
    while k > 0 {
        if k & 1 == 1 {
            acc = add_p2(acc, pt, a_lift, p2_mod);
        }
        k >>= 1;
        if k > 0 {
            pt = add_p2(pt, pt, a_lift, p2_mod);
        }
    }
    acc
}

fn hensel_lift_point(pt: Point, p: u64, a_lift: u128, b_lift: u128) -> PointP2 {
    let p128 = p as u128;
    let p2_mod = p128 * p128;
    let x = pt.x as u128;
    let y0 = pt.y as u128;
    let x2 = mod_mul_u128(x, x, p2_mod);
    let x3 = mod_mul_u128(x2, x, p2_mod);
    let rhs = (x3 + mod_mul_u128(a_lift, x, p2_mod) + b_lift) % p2_mod;
    let y0_sq = mod_mul_u128(y0, y0, p2_mod);
    let diff = if rhs >= y0_sq {
        rhs - y0_sq
    } else {
        p2_mod - (y0_sq - rhs)
    };
    debug_assert_eq!(diff % p128, 0);
    let q = (diff / p128) as u64;
    let inv_2y = mod_inv(mod_mul(2, pt.y, p), p).expect("2y nonzero mod p");
    let dy = mod_mul(q, inv_2y, p) as u128;
    let y = (y0 + dy * p128) % p2_mod;
    // Verify lifted point lies on lifted curve mod p^2
    debug_assert_eq!(mod_mul_u128(y, y, p2_mod), rhs);
    PointP2 { x, y, inf: false }
}

fn smart_psi_raw(pt: Point, p: u64, a_lift: u128, b_lift: u128) -> u64 {
    if pt.inf {
        return 0;
    }
    let p128 = p as u128;
    let p2_mod = p128 * p128;
    let p_lifted = hensel_lift_point(pt, p, a_lift, b_lift);
    // Since order(pt) = p is prime, [p-1]p_lifted has ZERO mod-p zero-divisors in affine double-and-add!
    let r = scalar_mul_p2(p_lifted, p - 1, a_lift, p2_mod);
    debug_assert_eq!((r.x % p128) as u64, pt.x);
    debug_assert_eq!(((r.y + p_lifted.y) % p128) as u64, 0);
    let dx = if r.x >= p_lifted.x {
        r.x - p_lifted.x
    } else {
        p2_mod - (p_lifted.x - r.x)
    };
    debug_assert_eq!(dx % p128, 0);
    let dx_div_p = (dx / p128) as u64;
    let dy_mod_p = mod_sub((r.y % p128) as u64, pt.y, p);
    let inv_dy = mod_inv(dy_mod_p, p).expect("dy != 0 mod p");
    mod_mul(dx_div_p, inv_dy, p)
}

impl SmartAnomalousCurve {
    pub fn phi_smart(&self, pt: Point) -> u64 {
        if pt.inf {
            return 0;
        }
        let psi = smart_psi_raw(pt, self.curve.p, self.a_lift, self.b_lift);
        mod_mul(psi, self.psi_g_inv, self.curve.p)
    }

    pub fn generate(bits: u32, idx_offset: usize, rng: &mut SplitMix64) -> Self {
        // Class-number-1 CM discriminants with exact j-invariants
        const CM_TABLE: [(i64, i128); 5] = [
            (-11, -32_768),
            (-19, -884_736),
            (-43, -884_736_000),
            (-67, -147_197_952_000),
            (-163, -262_537_412_640_768_000),
        ];
        let (disc, j_int) = CM_TABLE[idx_offset % CM_TABLE.len()];
        let abs_d = (-disc) as u64;
        let lo_p = 1u64 << (bits - 1);
        let hi_p = (1u64 << bits) - 1;
        let v_lo = (((4.0 * lo_p as f64 - 1.0) / abs_d as f64).sqrt().ceil() as u64) | 1;
        let v_hi = (((4.0 * hi_p as f64 - 1.0) / abs_d as f64).sqrt().floor() as u64).max(v_lo);

        // Search from a deterministic random starting v in [v_lo, v_hi]
        let span = (v_hi - v_lo) / 2 + 1;
        let start_step = rng.gen_range(span);
        let mut chosen_p = None;
        for step in 0..span {
            let v = v_lo + 2 * ((start_step + step) % span);
            let num = (abs_d as u128) * (v as u128) * (v as u128) + 1;
            if !num.is_multiple_of(4) {
                continue;
            }
            let p = (num / 4) as u64;
            if p > lo_p && p <= hi_p && is_prime(p) {
                chosen_p = Some(p);
                break;
            }
        }
        let p = chosen_p.expect("found CM anomalous prime");
        let j_mod = j_int.rem_euclid(p as i128) as u64;
        let denom = mod_sub(1728 % p, j_mod, p);
        let c = mod_mul(j_mod, mod_inv(denom, p).expect("1728-j nonzero"), p);
        let a0 = mod_mul(3, c, p);
        let b0 = mod_mul(2, c, p);

        // Pick a QNR for quadratic twist if needed
        let mut qnr = 2u64;
        while legendre_symbol(qnr, p) != -1 {
            qnr += 1;
        }
        let (a, b, g) = {
            let pt0 = random_point_on_curve(p, a0, b0, rng);
            let c0 = Curve::build_pow2_table(p, a0, b0, p, bits, pt0);
            if c0.scalar_mul_raw(pt0, p).inf {
                (a0, b0, pt0)
            } else {
                let d2 = mod_mul(qnr, qnr, p);
                let d3 = mod_mul(d2, qnr, p);
                let at = mod_mul(a0, d2, p);
                let bt = mod_mul(b0, d3, p);
                let pt1 = random_point_on_curve(p, at, bt, rng);
                let c1 = Curve::build_pow2_table(p, at, bt, p, bits, pt1);
                assert!(c1.scalar_mul_raw(pt1, p).inf, "twist must be anomalous #E=p");
                (at, bt, pt1)
            }
        };

        let curve = Curve::build_pow2_table(p, a, b, p, bits, g);
        let a_lift = a as u128;
        let mut b_lift = b as u128;
        let mut psi_g = smart_psi_raw(g, p, a_lift, b_lift);
        if psi_g == 0 {
            // Canonical lift avoided by perturbing b by +p
            b_lift += p as u128;
            psi_g = smart_psi_raw(g, p, a_lift, b_lift);
        }
        assert!(psi_g != 0, "non-canonical lift must have psi(G) != 0");
        let psi_g_inv = mod_inv(psi_g, p).expect("psi(G) invertible");
        let sac = SmartAnomalousCurve {
            curve,
            cm_disc: disc,
            a_lift,
            b_lift,
            psi_g_inv,
        };
        // Verify exact homomorphism on random test scalars
        for _ in 0..5 {
            let k = rng.gen_range_inclusive(2, p - 2);
            let pk = sac.curve.scalar_mul_raw(g, k);
            assert_eq!(sac.phi_smart(pk), k, "Smart lift homomorphism failed");
        }
        sac
    }
}

// ============================================================================
// 5. Shared Landscape Abstraction & Four Zero-Dep Metaheuristics
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub enum NeighborhoodKind {
    BitFlip,
    ModStride,
}

pub trait Landscape {
    type State: Clone;

    fn bits(&self) -> u32;
    fn domain_lo(&self) -> u64;
    fn domain_hi(&self) -> u64; // inclusive
    fn neighbor_count(&self) -> usize;
    fn temp_scale(&self) -> f64;
    fn random_state(&self, rng: &mut SplitMix64, ctr: &mut OpCounter) -> (u64, Self::State, u64);
    fn eval_scalar(&self, k: u64, ctr: &mut OpCounter) -> (Self::State, u64);
    fn neighbor_scalar_and_eval(
        &self,
        k: u64,
        st: &Self::State,
        idx: usize,
        ctr: &mut OpCounter,
    ) -> Option<(u64, Self::State, u64)>;
    fn clamp_valid(&self, k: u64) -> u64;
}

// Control 1A-1: L_ham_k(k) = popcount(k ^ k*) on {0,1}^b
pub struct SmoothHammingLandscape {
    pub bits: u32,
    pub k_star: u64,
}

impl Landscape for SmoothHammingLandscape {
    type State = ();
    fn bits(&self) -> u32 {
        self.bits
    }
    fn domain_lo(&self) -> u64 {
        0
    }
    fn domain_hi(&self) -> u64 {
        (1u64 << self.bits) - 1
    }
    fn neighbor_count(&self) -> usize {
        self.bits as usize
    }
    fn temp_scale(&self) -> f64 {
        self.bits as f64
    }
    fn random_state(&self, rng: &mut SplitMix64, ctr: &mut OpCounter) -> (u64, (), u64) {
        let k = rng.gen_range(1u64 << self.bits);
        let (_, f) = self.eval_scalar(k, ctr);
        (k, (), f)
    }
    fn eval_scalar(&self, k: u64, ctr: &mut OpCounter) -> ((), u64) {
        ctr.group_ops += 1;
        ((), (k ^ self.k_star).count_ones() as u64)
    }
    fn neighbor_scalar_and_eval(
        &self,
        k: u64,
        _st: &(),
        idx: usize,
        ctr: &mut OpCounter,
    ) -> Option<(u64, (), u64)> {
        let k2 = k ^ (1u64 << idx);
        let (_, f) = self.eval_scalar(k2, ctr);
        Some((k2, (), f))
    }
    fn clamp_valid(&self, k: u64) -> u64 {
        k & ((1u64 << self.bits) - 1)
    }
}

// Control 1A-2: L_mod(k) = min(|k - k*|, N - |k - k*|) on Z / 2^b Z with binary-stride neighbors +-2^j
pub struct SmoothModularLandscape {
    pub bits: u32,
    pub k_star: u64,
}

impl SmoothModularLandscape {
    pub fn dist(&self, k: u64) -> u64 {
        let n = 1u64 << self.bits;
        let diff = k.abs_diff(self.k_star);
        diff.min(n - diff)
    }
}

impl Landscape for SmoothModularLandscape {
    type State = ();
    fn bits(&self) -> u32 {
        self.bits
    }
    fn domain_lo(&self) -> u64 {
        0
    }
    fn domain_hi(&self) -> u64 {
        (1u64 << self.bits) - 1
    }
    fn neighbor_count(&self) -> usize {
        2 * self.bits as usize
    }
    fn temp_scale(&self) -> f64 {
        (1u64 << (self.bits - 1)) as f64
    }
    fn random_state(&self, rng: &mut SplitMix64, ctr: &mut OpCounter) -> (u64, (), u64) {
        let k = rng.gen_range(1u64 << self.bits);
        let (_, f) = self.eval_scalar(k, ctr);
        (k, (), f)
    }
    fn eval_scalar(&self, k: u64, ctr: &mut OpCounter) -> ((), u64) {
        ctr.group_ops += 1;
        ((), self.dist(k))
    }
    fn neighbor_scalar_and_eval(
        &self,
        k: u64,
        _st: &(),
        idx: usize,
        ctr: &mut OpCounter,
    ) -> Option<(u64, (), u64)> {
        let mask = (1u64 << self.bits) - 1;
        let j = idx / 2;
        let step = 1u64 << j;
        let k2 = if idx.is_multiple_of(2) {
            k.wrapping_add(step) & mask
        } else {
            k.wrapping_sub(step) & mask
        };
        let (_, f) = self.eval_scalar(k2, ctr);
        Some((k2, (), f))
    }
    fn clamp_valid(&self, k: u64) -> u64 {
        k & ((1u64 << self.bits) - 1)
    }
}

// Control 1B: Live Smart Anomalous p-adic distance landscape L_Smart(k) = d_H(phi_Smart([k]G), phi_Smart(Q))
pub struct SmartAnomalousLandscape<'a> {
    pub sac: &'a SmartAnomalousCurve,
    pub phi_q: u64,
}

impl<'a> Landscape for SmartAnomalousLandscape<'a> {
    type State = Point;
    fn bits(&self) -> u32 {
        self.sac.curve.bits
    }
    fn domain_lo(&self) -> u64 {
        1
    }
    fn domain_hi(&self) -> u64 {
        self.sac.curve.n - 1
    }
    fn neighbor_count(&self) -> usize {
        self.sac.curve.bits as usize
    }
    fn temp_scale(&self) -> f64 {
        self.sac.curve.bits as f64
    }
    fn random_state(&self, rng: &mut SplitMix64, ctr: &mut OpCounter) -> (u64, Point, u64) {
        let k = rng.gen_range_inclusive(1, self.sac.curve.n - 1);
        let (pt, f) = self.eval_scalar(k, ctr);
        (k, pt, f)
    }
    fn eval_scalar(&self, k: u64, ctr: &mut OpCounter) -> (Point, u64) {
        let pt = self.sac.curve.scalar_mul_g(k, ctr);
        let phi = self.sac.phi_smart(pt);
        (pt, (phi ^ self.phi_q).count_ones() as u64)
    }
    fn neighbor_scalar_and_eval(
        &self,
        k: u64,
        pt: &Point,
        idx: usize,
        ctr: &mut OpCounter,
    ) -> Option<(u64, Point, u64)> {
        let bit = 1u64 << idx;
        let k2 = k ^ bit;
        if k2 == 0 || k2 >= self.sac.curve.n {
            return None;
        }
        let step = self.sac.curve.pow2_g[idx];
        let pt2 = if (k & bit) == 0 {
            self.sac.curve.add(*pt, step, ctr)
        } else {
            self.sac.curve.add(*pt, self.sac.curve.neg(step), ctr)
        };
        let phi = self.sac.phi_smart(pt2);
        Some((k2, pt2, (phi ^ self.phi_q).count_ones() as u64))
    }
    fn clamp_valid(&self, k: u64) -> u64 {
        let r = k % self.sac.curve.n;
        if r == 0 { 1 } else { r }
    }
}

// Panel 3: Cold Prime-Order E(F_p) coordinate objective L_abs(k) = |x([k]G) - x(Q)|
pub struct ColdEcAbsLandscape<'a> {
    pub curve: &'a Curve,
    pub q: Point,
}

impl<'a> Landscape for ColdEcAbsLandscape<'a> {
    type State = Point;
    fn bits(&self) -> u32 {
        self.curve.bits
    }
    fn domain_lo(&self) -> u64 {
        1
    }
    fn domain_hi(&self) -> u64 {
        self.curve.n - 1
    }
    fn neighbor_count(&self) -> usize {
        self.curve.bits as usize
    }
    fn temp_scale(&self) -> f64 {
        self.curve.p as f64
    }
    fn random_state(&self, rng: &mut SplitMix64, ctr: &mut OpCounter) -> (u64, Point, u64) {
        let k = rng.gen_range_inclusive(1, self.curve.n - 1);
        let (pt, f) = self.eval_scalar(k, ctr);
        (k, pt, f)
    }
    fn eval_scalar(&self, k: u64, ctr: &mut OpCounter) -> (Point, u64) {
        let pt = self.curve.scalar_mul_g(k, ctr);
        let f = if pt.inf {
            self.curve.p
        } else {
            pt.x.abs_diff(self.q.x)
        };
        (pt, f)
    }
    fn neighbor_scalar_and_eval(
        &self,
        k: u64,
        pt: &Point,
        idx: usize,
        ctr: &mut OpCounter,
    ) -> Option<(u64, Point, u64)> {
        let bit = 1u64 << idx;
        let k2 = k ^ bit;
        if k2 == 0 || k2 >= self.curve.n {
            return None;
        }
        let step = self.curve.pow2_g[idx];
        let pt2 = if (k & bit) == 0 {
            self.curve.add(*pt, step, ctr)
        } else {
            self.curve.add(*pt, self.curve.neg(step), ctr)
        };
        let f = if pt2.inf {
            self.curve.p
        } else {
            pt2.x.abs_diff(self.q.x)
        };
        Some((k2, pt2, f))
    }
    fn clamp_valid(&self, k: u64) -> u64 {
        let r = k % self.curve.n;
        if r == 0 { 1 } else { r }
    }
}

#[derive(Clone, Debug)]
pub struct OptResult {
    pub found: bool,
    pub k_found: u64,
    pub evals: u64,
    pub group_ops: u64,
    pub ops30: u64,
    pub restarts: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

/// 1. Steepest-Descent Bit-Flip Hill-Climbing with Random Restarts
pub fn run_hill_climb<L: Landscape>(
    land: &L,
    max_ops30: Option<u64>,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> OptResult {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut evals = 0u64;
    let mut restarts = 0u64;
    let deg = land.neighbor_count();

    let (mut cur_k, mut cur_st, mut cur_f) = land.random_state(rng, &mut ctr);
    evals += 1;
    if cur_f == 0 {
        return OptResult {
            found: true,
            k_found: cur_k,
            evals,
            group_ops: ctr.group_ops,
            ops30: ctr.ops30(),
            restarts,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            peak_bytes: 128,
        };
    }

    while evals < max_evals {
        if let Some(lim) = max_ops30 {
            if ctr.ops30() >= lim {
                break;
            }
        }
        let mut best_k = cur_k;
        let mut best_st = cur_st.clone();
        let mut best_f = cur_f;
        let mut improved = false;

        for idx in 0..deg {
            if let Some((nk, nst, nf)) = land.neighbor_scalar_and_eval(cur_k, &cur_st, idx, &mut ctr) {
                evals += 1;
                if nf == 0 {
                    return OptResult {
                        found: true,
                        k_found: nk,
                        evals,
                        group_ops: ctr.group_ops,
                        ops30: ctr.ops30(),
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes: 128,
                    };
                }
                if nf < best_f {
                    best_f = nf;
                    best_k = nk;
                    best_st = nst;
                    improved = true;
                }
                if let Some(lim) = max_ops30 {
                    if ctr.ops30() >= lim {
                        break;
                    }
                }
                if evals >= max_evals {
                    break;
                }
            }
        }
        if improved {
            cur_k = best_k;
            cur_st = best_st;
            cur_f = best_f;
        } else {
            if let Some(lim) = max_ops30 {
                if ctr.ops30() >= lim {
                    break;
                }
            }
            restarts += 1;
            let (rk, rst, rf) = land.random_state(rng, &mut ctr);
            evals += 1;
            if rf == 0 {
                return OptResult {
                    found: true,
                    k_found: rk,
                    evals,
                    group_ops: ctr.group_ops,
                    ops30: ctr.ops30(),
                    restarts,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes: 128,
                };
            }
            cur_k = rk;
            cur_st = rst;
            cur_f = rf;
        }
    }

    OptResult {
        found: false,
        k_found: cur_k,
        evals,
        group_ops: ctr.group_ops,
        ops30: ctr.ops30(),
        restarts,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes: 128,
    }
}

/// 2. Simulated Annealing (Metropolis-Hastings with Geometric Cooling & Reheating Epochs)
pub fn run_simulated_annealing<L: Landscape>(
    land: &L,
    max_ops30: Option<u64>,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> OptResult {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut evals = 0u64;
    let mut restarts = 0u64;
    let deg = land.neighbor_count();
    let epoch_len = (18 * deg).max(128);
    let t_init = (0.15 * land.temp_scale()).max(1.0);
    let t_min = 0.05f64;
    let alpha = (t_min / t_init).powf(1.0 / (epoch_len as f64));

    while evals < max_evals {
        if let Some(lim) = max_ops30 {
            if ctr.ops30() >= lim {
                break;
            }
        }
        let (mut cur_k, mut cur_st, mut cur_f) = land.random_state(rng, &mut ctr);
        evals += 1;
        if cur_f == 0 {
            return OptResult {
                found: true,
                k_found: cur_k,
                evals,
                group_ops: ctr.group_ops,
                ops30: ctr.ops30(),
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                peak_bytes: 160,
            };
        }
        let mut temp = t_init;
        for _ in 0..epoch_len {
            if evals >= max_evals {
                break;
            }
            if let Some(lim) = max_ops30 {
                if ctr.ops30() >= lim {
                    break;
                }
            }
            let idx = rng.gen_range(deg as u64) as usize;
            if let Some((nk, nst, nf)) = land.neighbor_scalar_and_eval(cur_k, &cur_st, idx, &mut ctr) {
                evals += 1;
                if nf == 0 {
                    return OptResult {
                        found: true,
                        k_found: nk,
                        evals,
                        group_ops: ctr.group_ops,
                        ops30: ctr.ops30(),
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes: 160,
                    };
                }
                if nf <= cur_f {
                    cur_k = nk;
                    cur_st = nst;
                    cur_f = nf;
                } else {
                    let delta = (nf - cur_f) as f64;
                    let prob = (-delta / temp).exp();
                    if rng.next_f64() < prob {
                        cur_k = nk;
                        cur_st = nst;
                        cur_f = nf;
                    }
                }
            }
            temp = (temp * alpha).max(t_min);
        }
        restarts += 1;
    }

    OptResult {
        found: false,
        k_found: 0,
        evals,
        group_ops: ctr.group_ops,
        ops30: ctr.ops30(),
        restarts,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes: 160,
    }
}

/// 3. Parallel Tempering / Replica-Exchange MCMC (R = 8 Replicas)
pub fn run_parallel_tempering<L: Landscape>(
    land: &L,
    num_replicas: usize,
    max_ops30: Option<u64>,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> OptResult {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut evals = 0u64;
    let mut restarts = 0u64;
    let deg = land.neighbor_count();
    let r = num_replicas.max(2);
    let t_lo = 0.05f64;
    let t_hi = (0.50 * land.temp_scale()).max(2.0);
    let temps: Vec<f64> = (0..r)
        .map(|i| t_lo * (t_hi / t_lo).powf((i as f64) / ((r - 1) as f64)))
        .collect();
    let peak_bytes = r * 64 + 128;

    let mut ks = Vec::with_capacity(r);
    let mut sts = Vec::with_capacity(r);
    let mut fs = Vec::with_capacity(r);
    for _ in 0..r {
        let (k, st, f) = land.random_state(rng, &mut ctr);
        evals += 1;
        if f == 0 {
            return OptResult {
                found: true,
                k_found: k,
                evals,
                group_ops: ctr.group_ops,
                ops30: ctr.ops30(),
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                peak_bytes,
            };
        }
        ks.push(k);
        sts.push(st);
        fs.push(f);
    }

    let mut sweep = 0u64;
    let refresh_period = (24 * deg as u64).max(128);
    while evals < max_evals {
        if let Some(lim) = max_ops30 {
            if ctr.ops30() >= lim {
                break;
            }
        }
        for i in 0..r {
            if evals >= max_evals {
                break;
            }
            if let Some(lim) = max_ops30 {
                if ctr.ops30() >= lim {
                    break;
                }
            }
            let idx = rng.gen_range(deg as u64) as usize;
            if let Some((nk, nst, nf)) = land.neighbor_scalar_and_eval(ks[i], &sts[i], idx, &mut ctr) {
                evals += 1;
                if nf == 0 {
                    return OptResult {
                        found: true,
                        k_found: nk,
                        evals,
                        group_ops: ctr.group_ops,
                        ops30: ctr.ops30(),
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                    };
                }
                if nf <= fs[i] {
                    ks[i] = nk;
                    sts[i] = nst;
                    fs[i] = nf;
                } else {
                    let delta = (nf - fs[i]) as f64;
                    if rng.next_f64() < (-delta / temps[i]).exp() {
                        ks[i] = nk;
                        sts[i] = nst;
                        fs[i] = nf;
                    }
                }
            }
        }
        // Adjacent-replica Metropolis swap sweep (alternating parity)
        let start = (sweep % 2) as usize;
        let mut i = start;
        while i + 1 < r {
            let db = (1.0 / temps[i]) - (1.0 / temps[i + 1]);
            let df = (fs[i] as f64) - (fs[i + 1] as f64);
            let log_acc = db * df;
            if log_acc >= 0.0 || rng.next_f64() < log_acc.exp() {
                ks.swap(i, i + 1);
                sts.swap(i, i + 1);
                fs.swap(i, i + 1);
            }
            i += 2;
        }
        sweep += 1;
        if sweep.is_multiple_of(refresh_period) && evals < max_evals {
            if let Some(lim) = max_ops30 {
                if ctr.ops30() >= lim {
                    break;
                }
            }
            // Refresh hottest replica to ensure full ergodicity on rugged landscapes
            let last = r - 1;
            let (rk, rst, rf) = land.random_state(rng, &mut ctr);
            evals += 1;
            restarts += 1;
            if rf == 0 {
                return OptResult {
                    found: true,
                    k_found: rk,
                    evals,
                    group_ops: ctr.group_ops,
                    ops30: ctr.ops30(),
                    restarts,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                };
            }
            ks[last] = rk;
            sts[last] = rst;
            fs[last] = rf;
        }
    }

    OptResult {
        found: false,
        k_found: ks[0],
        evals,
        group_ops: ctr.group_ops,
        ops30: ctr.ops30(),
        restarts,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
    }
}

/// 4. Genetic / Evolutionary Algorithm (Tournament Selection + Uniform Crossover + Mutation + Elitism)
pub fn run_genetic_algorithm<L: Landscape>(
    land: &L,
    pop_size: usize,
    is_modular_stride: bool,
    max_ops30: Option<u64>,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> OptResult {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut evals = 0u64;
    let mut restarts = 0u64;
    let bits = land.bits();
    let mask = if bits == 64 { u64::MAX } else { (1u64 << bits) - 1 };
    let peak_bytes = pop_size * 40 + 128;

    let mut pop: Vec<(u64, u64)> = Vec::with_capacity(pop_size);
    for _ in 0..pop_size {
        let (k, _, f) = land.random_state(rng, &mut ctr);
        evals += 1;
        if f == 0 {
            return OptResult {
                found: true,
                k_found: k,
                evals,
                group_ops: ctr.group_ops,
                ops30: ctr.ops30(),
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                peak_bytes,
            };
        }
        pop.push((k, f));
    }

    let mut best_f = pop.iter().map(|x| x.1).min().unwrap_or(u64::MAX);
    let mut stagnant_gens = 0usize;
    let max_stagnant = (3 * bits as usize).max(24);

    while evals < max_evals {
        if let Some(lim) = max_ops30 {
            if ctr.ops30() >= lim {
                break;
            }
        }
        pop.sort_unstable_by_key(|x| x.1);
        if pop[0].1 < best_f {
            best_f = pop[0].1;
            stagnant_gens = 0;
        } else {
            stagnant_gens += 1;
        }

        let mut next_pop = Vec::with_capacity(pop_size);
        next_pop.push(pop[0]);
        next_pop.push(pop[1]);

        if stagnant_gens >= max_stagnant {
            restarts += 1;
            stagnant_gens = 0;
            while next_pop.len() < pop_size && evals < max_evals {
                if let Some(lim) = max_ops30 {
                    if ctr.ops30() >= lim {
                        break;
                    }
                }
                let (k, _, f) = land.random_state(rng, &mut ctr);
                evals += 1;
                if f == 0 {
                    return OptResult {
                        found: true,
                        k_found: k,
                        evals,
                        group_ops: ctr.group_ops,
                        ops30: ctr.ops30(),
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                    };
                }
                next_pop.push((k, f));
            }
            pop = next_pop;
            continue;
        }

        let select = |p: &[(u64, u64)], r: &mut SplitMix64| -> u64 {
            let mut best = p[r.gen_range(p.len() as u64) as usize];
            for _ in 1..3 {
                let cand = p[r.gen_range(p.len() as u64) as usize];
                if cand.1 < best.1 {
                    best = cand;
                }
            }
            best.0
        };

        while next_pop.len() < pop_size && evals < max_evals {
            if let Some(lim) = max_ops30 {
                if ctr.ops30() >= lim {
                    break;
                }
            }
            let p1 = select(&pop, rng);
            let p2 = select(&pop, rng);
            let mut child = if is_modular_stride && rng.next_u64() & 1 == 0 {
                // Circular midpoint crossover on Z / 2^b Z
                let n = 1u64 << bits;
                let fwd = p2.wrapping_sub(p1) & mask;
                let bwd = p1.wrapping_sub(p2) & mask;
                if fwd <= bwd {
                    p1.wrapping_add(fwd / 2) & mask
                } else {
                    p1.wrapping_sub(bwd / 2) & mask
                }
                .min(n - 1)
            } else {
                // Uniform bitwise crossover
                let cross_mask = rng.next_u64() & mask;
                (p1 & cross_mask) | (p2 & !cross_mask)
            };
            // Single-bit or binary-stride mutation
            if is_modular_stride {
                let j = rng.gen_range(bits as u64);
                let step = 1u64 << j;
                child = if rng.next_u64() & 1 == 0 {
                    child.wrapping_add(step) & mask
                } else {
                    child.wrapping_sub(step) & mask
                };
            } else {
                // Flip 1 random bit (or per-bit p = 1/b)
                let j = rng.gen_range(bits as u64);
                child ^= 1u64 << j;
            }
            child = land.clamp_valid(child);
            let (_, f) = land.eval_scalar(child, &mut ctr);
            evals += 1;
            if f == 0 {
                return OptResult {
                    found: true,
                    k_found: child,
                    evals,
                    group_ops: ctr.group_ops,
                    ops30: ctr.ops30(),
                    restarts,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                };
            }
            next_pop.push((child, f));
        }
        pop = next_pop;
    }

    OptResult {
        found: false,
        k_found: pop[0].0,
        evals,
        group_ops: ctr.group_ops,
        ops30: ctr.ops30(),
        restarts,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
    }
}

/// 5. Cold O(1)-RAM Teske W = 16-Adding Pollard Rho with Brent Cycle Detection
pub fn run_pollard_rho_w16(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> OptResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut steps = 0u64;
    let mut restarts = 0u64;
    // W=16 entries of (Point: 24B, a: 8B, b: 8B) = 640 B + tortoise/hare state = 704 B (< 2 KiB)
    let peak_bytes = W * 32 + 96;

    loop {
        let mut r_pts = [Point::INF; W];
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        // Clean O(1) Teske W=16 table (14 incremental EC additions: [1..8]G and [1..8]Q,
        // perturbed by a fresh random shift on any restart for collision diversity).
        let shift_g = 1 + (restarts % 7);
        let shift_q = 1 + ((restarts * 3) % 7);
        let mut cur_g = if shift_g == 1 {
            curve.g
        } else {
            curve.scalar_mul_g(shift_g, &mut ctr)
        };
        let mut cur_a = shift_g;
        for j in 0..8 {
            r_pts[j] = cur_g;
            r_a[j] = cur_a;
            r_b[j] = 0;
            if j + 1 < 8 {
                cur_g = curve.add(cur_g, curve.g, &mut ctr);
                cur_a = mod_add(cur_a, 1, curve.n);
            }
        }
        let mut cur_q = q;
        let mut cur_b = 1u64;
        for _ in 1..shift_q {
            cur_q = curve.add(cur_q, q, &mut ctr);
            cur_b = mod_add(cur_b, 1, curve.n);
        }
        for j in 8..W {
            r_pts[j] = cur_q;
            r_a[j] = 0;
            r_b[j] = cur_b;
            if j + 1 < W {
                cur_q = curve.add(cur_q, q, &mut ctr);
                cur_b = mod_add(cur_b, 1, curve.n);
            }
        }

        let step_fn = |pt: Point, a: u64, b: u64, c: &mut OpCounter| -> (Point, u64, u64) {
            let idx = if pt.inf { 0 } else { (pt.x as usize) & (W - 1) };
            let np = curve.add(pt, r_pts[idx], c);
            let na = mod_add(a, r_a[idx], curve.n);
            let nb = mod_add(b, r_b[idx], curve.n);
            (np, na, nb)
        };

        let init_a = rng.gen_range_inclusive(1, 8);
        let p0 = r_pts[(init_a - 1) as usize];
        let a0 = r_a[(init_a - 1) as usize];
        let b0 = r_b[(init_a - 1) as usize];

        let mut tort = (p0, a0, b0);
        let mut hare = step_fn(p0, a0, b0, &mut ctr);
        steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut collided = false;

        while steps < 20 * curve.n {
            if tort.0 == hare.0 {
                collided = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut ctr);
            steps += 1;
            lam += 1;
        }

        if collided {
            let db = mod_sub(tort.2, hare.2, curve.n);
            if db != 0 && gcd_u64(db, curve.n) == 1 {
                let da = mod_sub(hare.1, tort.1, curve.n);
                let inv_db = mod_inv(db, curve.n).expect("db invertible mod prime N");
                let k_rec = mod_mul(da, inv_db, curve.n);
                if curve.scalar_mul_raw(curve.g, k_rec) == q {
                    return OptResult {
                        found: true,
                        k_found: k_rec,
                        evals: steps,
                        group_ops: ctr.group_ops,
                        ops30: ctr.ops30(),
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                    };
                }
            }
        }
        restarts += 1;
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
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.706,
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
        20 => 2.086,
        21..=25 => 2.064,
        26..=35 => 2.035,
        36..=60 => 2.005,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n == ys.len() && n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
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
        r2,
        se_slope,
        ci95_lo: slope - tc * se_slope,
        ci95_hi: slope + tc * se_slope,
        n,
    }
}

pub fn pearson_corr(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    if n < 2 {
        return 0.0;
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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

// ============================================================================
// 7. Panel 2: Five Natural Coordinate Objectives & Landscape Geometry Audit
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcObjective {
    LAbs,
    LCirc,
    LHam,
    LXy,
    LS3,
}

impl EcObjective {
    pub const ALL: [EcObjective; 5] = [
        EcObjective::LAbs,
        EcObjective::LCirc,
        EcObjective::LHam,
        EcObjective::LXy,
        EcObjective::LS3,
    ];

    pub fn name(self) -> &'static str {
        match self {
            EcObjective::LAbs => "L_abs",
            EcObjective::LCirc => "L_circ",
            EcObjective::LHam => "L_ham",
            EcObjective::LXy => "L_xy",
            EcObjective::LS3 => "L_s3",
        }
    }

    pub fn eval(self, pt: Point, q: Point, p: u64) -> u64 {
        if pt.inf {
            return p * 2;
        }
        match self {
            EcObjective::LAbs => pt.x.abs_diff(q.x),
            EcObjective::LCirc => {
                let d = pt.x.abs_diff(q.x);
                d.min(p - d)
            }
            EcObjective::LHam => (pt.x ^ q.x).count_ones() as u64,
            EcObjective::LXy => pt.x.abs_diff(q.x) + pt.y.abs_diff(q.y),
            EcObjective::LS3 => {
                let x2 = mod_mul(pt.x, pt.x, p);
                let q2 = mod_mul(q.x, q.x, p);
                x2.abs_diff(q2)
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct CurveObjGeometry {
    pub rho1_ham: f64,
    pub rho2_ham: f64,
    pub z_rho1_ham: f64,
    pub rho1_cyc: f64,
    pub rho2_cyc: f64,
    pub z_rho1_cyc: f64,
    pub rho1_cyc1: f64,
    pub r_fdc_cyc: f64,
    pub z_fdc_cyc: f64,
    pub r_fdc_ham: f64,
    pub z_fdc_ham: f64,
    // Exhaustive 10..13b census fields (None for 14..18b)
    pub exhaustive: Option<ExhaustiveCensus>,
}

#[derive(Clone, Debug)]
pub struct ExhaustiveCensus {
    pub n_domain: usize,
    pub exact_hyp_expected_density: f64,
    pub asymp_hyp_density: f64, // 1 / (b + 1)
    pub hyp_strict_min_count: usize,
    pub hyp_strict_min_density: f64,
    pub hyp_tiebreak_min_count: usize,
    pub hyp_tiebreak_min_density: f64,
    pub hyp_null_mean: f64,
    pub hyp_null_std: f64,
    pub hyp_z_vs_null: f64,
    pub hyp_z_vs_law: f64,
    pub cyc1_strict_min_count: usize,
    pub cyc1_strict_min_density: f64,
    pub cyc1_tiebreak_min_count: usize,
    pub cyc1_tiebreak_min_density: f64,
    pub cyc1_null_mean: f64,
    pub cyc1_null_std: f64,
    pub cyc1_z_vs_null: f64,
    pub cyc1_z_vs_law: f64,
    pub global_opt_basin_hyp: usize,
    pub global_zero_basin_hyp: usize,
    pub mean_basin_hyp: f64,
    pub max_trap_basin_hyp: usize,
    pub global_opt_basin_cyc1: usize,
    pub global_zero_basin_cyc1: usize,
    pub mean_basin_cyc1: f64,
}

fn cyclic_dist(k: u64, k_star: u64, n: u64) -> u64 {
    let d = k.abs_diff(k_star);
    d.min(n - d)
}

fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

fn count_local_minima_hyp(vals: &[u64], bits: u32, n: usize, tiebreak: bool) -> usize {
    let mut cnt = 0usize;
    for k in 1..n {
        let fk = vals[k];
        let hk = mix64(k as u64);
        let mut is_min = true;
        for j in 0..bits {
            let nb = k ^ (1usize << j);
            if nb >= 1 && nb < n {
                let fn_b = vals[nb];
                if tiebreak {
                    if fn_b < fk || (fn_b == fk && mix64(nb as u64) < hk) {
                        is_min = false;
                        break;
                    }
                } else if fn_b <= fk {
                    is_min = false;
                    break;
                }
            }
        }
        if is_min {
            cnt += 1;
        }
    }
    cnt
}

fn count_local_minima_cyc1(vals: &[u64], n: usize, tiebreak: bool) -> usize {
    let mut cnt = 0usize;
    for k in 1..n {
        let fk = vals[k];
        let hk = mix64(k as u64);
        let prev = if k == 1 { n - 1 } else { k - 1 };
        let next = if k + 1 == n { 1 } else { k + 1 };
        let mut is_min = true;
        for &nb in &[prev, next] {
            let fn_b = vals[nb];
            if tiebreak {
                if fn_b < fk || (fn_b == fk && mix64(nb as u64) < hk) {
                    is_min = false;
                    break;
                }
            } else if fn_b <= fk {
                is_min = false;
                break;
            }
        }
        if is_min {
            cnt += 1;
        }
    }
    cnt
}

/// Trace deterministic steepest descent from every k in 1..n to its trapping sink.
fn compute_basins_hyp(vals: &[u64], bits: u32, n: usize) -> Vec<usize> {
    let mut next_node = vec![0usize; n];
    for k in 1..n {
        let mut best = k;
        let mut best_v = vals[k];
        for j in 0..bits {
            let nb = k ^ (1usize << j);
            if nb >= 1 && nb < n && vals[nb] < best_v {
                best_v = vals[nb];
                best = nb;
            }
        }
        next_node[k] = best;
    }
    let mut sink = vec![0usize; n];
    for k in 1..n {
        let mut cur = k;
        while next_node[cur] != cur {
            if sink[cur] != 0 {
                cur = sink[cur];
                break;
            }
            cur = next_node[cur];
        }
        let s = cur;
        let mut cur2 = k;
        while cur2 != s && sink[cur2] == 0 {
            sink[cur2] = s;
            cur2 = next_node[cur2];
        }
        sink[s] = s;
    }
    let mut counts = vec![0usize; n];
    for &s in &sink[1..n] {
        counts[s] += 1;
    }
    counts
}

fn compute_basins_cyc1(vals: &[u64], n: usize) -> Vec<usize> {
    let mut next_node = vec![0usize; n];
    for k in 1..n {
        let prev = if k == 1 { n - 1 } else { k - 1 };
        let next = if k + 1 == n { 1 } else { k + 1 };
        let mut best = k;
        let mut best_v = vals[k];
        for &nb in &[prev, next] {
            if vals[nb] < best_v {
                best_v = vals[nb];
                best = nb;
            }
        }
        next_node[k] = best;
    }
    let mut sink = vec![0usize; n];
    for k in 1..n {
        let mut cur = k;
        while next_node[cur] != cur {
            if sink[cur] != 0 {
                cur = sink[cur];
                break;
            }
            cur = next_node[cur];
        }
        let s = cur;
        let mut cur2 = k;
        while cur2 != s && sink[cur2] == 0 {
            sink[cur2] = s;
            cur2 = next_node[cur2];
        }
        sink[s] = s;
    }
    let mut counts = vec![0usize; n];
    for &s in &sink[1..n] {
        counts[s] += 1;
    }
    counts
}

/// Non-backtracking 1-step & 2-step Weinberger autocorrelation sampled over independent
/// uniform vertices (k, k1, k2) with k1 in N(k) and k2 in N(k1) \ {k}.
fn autocorr_nonbacktracking_sampled(
    curve: &Curve,
    q: Point,
    obj: EcObjective,
    samples: usize,
    mode: u8, // 0 = hamming, 1 = cyclic multi-scale (+-1, +-2^j), 2 = cyclic line (+-1)
    rng: &mut SplitMix64,
) -> (f64, f64) {
    let mut f0 = Vec::with_capacity(samples);
    let mut f1 = Vec::with_capacity(samples);
    let mut f2 = Vec::with_capacity(samples);
    let mut dummy = OpCounter::default();

    let step_nb = |k: u64, pt: Point, forbid: u64, r: &mut SplitMix64| -> (u64, Point) {
        match mode {
            0 => loop {
                let j = r.gen_range(curve.bits as u64) as usize;
                let bit = 1u64 << j;
                let cand = k ^ bit;
                if cand >= 1 && cand < curve.n && cand != forbid {
                    let step = curve.pow2_g[j];
                    let pt2 = if (k & bit) == 0 {
                        curve.add_raw(pt, step)
                    } else {
                        curve.add_raw(pt, curve.neg(step))
                    };
                    return (cand, pt2);
                }
            },
            1 => loop {
                let j = r.gen_range(curve.bits as u64) as usize;
                let dir = r.next_u64() & 1 == 0;
                let delta = 1u64 << j;
                let cand = if dir {
                    (k + delta) % curve.n
                } else {
                    (k + curve.n - (delta % curve.n)) % curve.n
                };
                if cand >= 1 && cand < curve.n && cand != forbid {
                    let step = curve.pow2_g[j];
                    let pt2 = if dir {
                        curve.add_raw(pt, step)
                    } else {
                        curve.add_raw(pt, curve.neg(step))
                    };
                    return (cand, pt2);
                }
            },
            _ => {
                let dir = if forbid == 0 {
                    r.next_u64() & 1 == 0
                } else {
                    let plus1 = if k + 1 == curve.n { 1 } else { k + 1 };
                    plus1 != forbid
                };
                let cand = if dir {
                    if k + 1 == curve.n { 1 } else { k + 1 }
                } else if k == 1 {
                    curve.n - 1
                } else {
                    k - 1
                };
                let pt2 = if cand == 1 && k == curve.n - 1 {
                    curve.g
                } else if cand == curve.n - 1 && k == 1 {
                    curve.neg(curve.g)
                } else if dir {
                    curve.add_raw(pt, curve.g)
                } else {
                    curve.add_raw(pt, curve.neg(curve.g))
                };
                (cand, pt2)
            }
        }
    };

    for _ in 0..samples {
        let k0 = rng.gen_range_inclusive(1, curve.n - 1);
        let p0 = curve.scalar_mul_g(k0, &mut dummy);
        let (k1, p1) = step_nb(k0, p0, 0, rng);
        let (_k2, p2) = step_nb(k1, p1, k0, rng);
        f0.push(obj.eval(p0, q, curve.p) as f64);
        f1.push(obj.eval(p1, q, curve.p) as f64);
        f2.push(obj.eval(p2, q, curve.p) as f64);
    }

    (pearson_corr(&f0, &f1), pearson_corr(&f0, &f2))
}

/// Exact population 1-step edge autocorrelation over ALL undirected edges of the graph
/// on [1, n-1], returning (rho1, num_undirected_edges).
fn exact_edge_rho1_table(vals: &[u64], bits: u32, n: usize, mode: u8) -> (f64, usize) {
    let nf = (n - 1) as f64;
    let mean = vals[1..n].iter().map(|&v| v as f64).sum::<f64>() / nf;
    let var = vals[1..n]
        .iter()
        .map(|&v| {
            let d = v as f64 - mean;
            d * d
        })
        .sum::<f64>()
        / nf;
    if var <= 0.0 {
        return (0.0, 1);
    }
    let mut sum_prod = 0.0f64;
    let mut edges = 0usize;
    let n64 = n as u64;
    match mode {
        0 => {
            // Undirected hypercube edges k < k ^ (1 << j)
            for k in 1..n {
                let dk = vals[k] as f64 - mean;
                for j in 0..bits {
                    let nb = k ^ (1usize << j);
                    if nb > k && nb < n {
                        sum_prod += dk * (vals[nb] as f64 - mean);
                        edges += 1;
                    }
                }
            }
        }
        1 => {
            // Undirected multi-scale cyclic edges (k, (k + 2^j) mod n)
            for k in 1..n {
                let dk = vals[k] as f64 - mean;
                for j in 0..bits {
                    let delta = 1u64 << j;
                    let nb = ((k as u64 + delta) % n64) as usize;
                    if nb >= 1 && nb < n && nb != k {
                        sum_prod += dk * (vals[nb] as f64 - mean);
                        edges += 1;
                    }
                }
            }
        }
        _ => {
            // Cyclic line edges (k, k + 1)
            for k in 1..n {
                let nb = if k + 1 == n { 1 } else { k + 1 };
                sum_prod += (vals[k] as f64 - mean) * (vals[nb] as f64 - mean);
                edges += 1;
            }
        }
    }
    ((sum_prod / (edges.max(1) as f64)) / var, edges.max(1))
}

fn autocorr_nonbacktracking_table(
    vals: &[u64],
    bits: u32,
    n: usize,
    samples: usize,
    mode: u8,
    rng: &mut SplitMix64,
) -> (f64, f64) {
    let mut f0 = Vec::with_capacity(samples);
    let mut f1 = Vec::with_capacity(samples);
    let mut f2 = Vec::with_capacity(samples);
    let n64 = n as u64;

    let step_idx = |k: usize, forbid: usize, r: &mut SplitMix64| -> usize {
        match mode {
            0 => loop {
                let j = r.gen_range(bits as u64) as usize;
                let cand = k ^ (1usize << j);
                if cand >= 1 && cand < n && cand != forbid {
                    return cand;
                }
            },
            1 => loop {
                let j = r.gen_range(bits as u64) as usize;
                let dir = r.next_u64() & 1 == 0;
                let delta = 1u64 << j;
                let cand = if dir {
                    ((k as u64 + delta) % n64) as usize
                } else {
                    ((k as u64 + n64 - (delta % n64)) % n64) as usize
                };
                if cand >= 1 && cand < n && cand != forbid {
                    return cand;
                }
            },
            _ => {
                let plus1 = if k + 1 == n { 1 } else { k + 1 };
                let minus1 = if k == 1 { n - 1 } else { k - 1 };
                if forbid == 0 {
                    if r.next_u64() & 1 == 0 { plus1 } else { minus1 }
                } else if plus1 != forbid {
                    plus1
                } else {
                    minus1
                }
            }
        }
    };

    for _ in 0..samples {
        let k0 = rng.gen_range_inclusive(1, (n - 1) as u64) as usize;
        let k1 = step_idx(k0, 0, rng);
        let k2 = step_idx(k1, k0, rng);
        f0.push(vals[k0] as f64);
        f1.push(vals[k1] as f64);
        f2.push(vals[k2] as f64);
    }
    (pearson_corr(&f0, &f1), pearson_corr(&f0, &f2))
}

#[allow(clippy::too_many_arguments)]
pub fn analyze_curve_geometry(
    curve: &Curve,
    k_star: u64,
    q: Point,
    exhaustive_max_bits: u32,
    perm_null_trials: usize,
    sample_walk_steps: usize,
    sample_fdc_points: usize,
    walk_rng: &mut SplitMix64,
    perm_rng: &mut SplitMix64,
) -> Vec<(EcObjective, CurveObjGeometry)> {
    let mut out = Vec::with_capacity(5);
    if curve.bits <= exhaustive_max_bits {
        let n = curve.n as usize;
        // Build exact table [k]G for k = 1..n-1
        let mut pts = vec![Point::INF; n];
        let mut cur = curve.g;
        for slot in pts.iter_mut().skip(1) {
            *slot = cur;
            cur = curve.add_raw(cur, curve.g);
        }
        // Precompute exact hypercube degree expectation sum_{k=1}^{n-1} 1/(deg(k)+1)
        let mut sum_inv_deg = 0.0;
        for k in 1..n {
            let mut d = 0usize;
            for j in 0..curve.bits {
                let nb = k ^ (1usize << j);
                if nb >= 1 && nb < n {
                    d += 1;
                }
            }
            sum_inv_deg += 1.0 / ((d + 1) as f64);
        }
        let exact_hyp_expected_density = sum_inv_deg / ((n - 1) as f64);
        let asymp_hyp_density = 1.0 / ((curve.bits + 1) as f64);

        let d_cyc_vec: Vec<f64> = (1..n)
            .map(|k| cyclic_dist(k as u64, k_star, curve.n) as f64)
            .collect();
        let d_ham_vec: Vec<f64> = (1..n)
            .map(|k| ((k as u64) ^ k_star).count_ones() as f64)
            .collect();

        for &obj in &EcObjective::ALL {
            let mut vals = vec![0u64; n];
            let mut f_vec = Vec::with_capacity(n - 1);
            for k in 1..n {
                let v = obj.eval(pts[k], q, curve.p);
                vals[k] = v;
                f_vec.push(v as f64);
            }
            // Exact population r_FDC
            let r_fdc_cyc = pearson_corr(&f_vec, &d_cyc_vec);
            let r_fdc_ham = pearson_corr(&f_vec, &d_ham_vec);
            let se_fdc = 1.0 / ((n - 2) as f64).sqrt();
            let z_fdc_cyc = r_fdc_cyc / se_fdc;
            let z_fdc_ham = r_fdc_ham / se_fdc;

            // Exact full-edge Weinberger rho(1) + non-backtracking rho(2) on exact table
            let (rho1_ham, e_ham) = exact_edge_rho1_table(&vals, curve.bits, n, 0);
            let (rho1_cyc, e_cyc) = exact_edge_rho1_table(&vals, curve.bits, n, 1);
            let (rho1_cyc1, _) = exact_edge_rho1_table(&vals, curve.bits, n, 2);
            let (_, rho2_ham) =
                autocorr_nonbacktracking_table(&vals, curve.bits, n, sample_walk_steps, 0, walk_rng);
            let (_, rho2_cyc) =
                autocorr_nonbacktracking_table(&vals, curve.bits, n, sample_walk_steps, 1, walk_rng);
            let z_rho1_ham = rho1_ham * (e_ham as f64).sqrt();
            let z_rho1_cyc = rho1_cyc * (e_cyc as f64).sqrt();

            // Exhaustive local minima census
            let hyp_strict = count_local_minima_hyp(&vals, curve.bits, n, false);
            let hyp_tb = count_local_minima_hyp(&vals, curve.bits, n, true);
            let cyc1_strict = count_local_minima_cyc1(&vals, n, false);
            let cyc1_tb = count_local_minima_cyc1(&vals, n, true);

            // Matched random-permutation null (exact same value multiset!)
            let mut perm_vals = vals.clone();
            let mut hyp_null_counts = Vec::with_capacity(perm_null_trials);
            let mut cyc1_null_counts = Vec::with_capacity(perm_null_trials);
            let mut hyp_tb_null = Vec::with_capacity(perm_null_trials);
            let mut cyc1_tb_null = Vec::with_capacity(perm_null_trials);
            for _ in 0..perm_null_trials {
                perm_rng.shuffle(&mut perm_vals[1..n]);
                hyp_null_counts.push(count_local_minima_hyp(&perm_vals, curve.bits, n, false) as f64);
                cyc1_null_counts.push(count_local_minima_cyc1(&perm_vals, n, false) as f64);
                hyp_tb_null.push(count_local_minima_hyp(&perm_vals, curve.bits, n, true) as f64);
                cyc1_tb_null.push(count_local_minima_cyc1(&perm_vals, n, true) as f64);
            }
            let mean_std = |v: &[f64]| -> (f64, f64) {
                let m = v.iter().sum::<f64>() / (v.len() as f64);
                let var = v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / ((v.len() - 1) as f64);
                (m, var.sqrt().max(1e-9))
            };
            let (hyp_null_mean, hyp_null_std) = mean_std(&hyp_null_counts);
            let (cyc1_null_mean, cyc1_null_std) = mean_std(&cyc1_null_counts);
            let (_, hyp_tb_std) = mean_std(&hyp_tb_null);
            let (_, cyc1_tb_std) = mean_std(&cyc1_tb_null);

            let hyp_z_vs_null = ((hyp_strict as f64) - hyp_null_mean) / hyp_null_std;
            let cyc1_z_vs_null = ((cyc1_strict as f64) - cyc1_null_mean) / cyc1_null_std;

            // Z-score of tie-broken count (and strict count for continuous objectives) vs analytical combinatorial law
            let exp_hyp_count = exact_hyp_expected_density * ((n - 1) as f64);
            let exp_cyc1_count = ((n - 1) as f64) / 3.0;
            let hyp_z_vs_law = if obj == EcObjective::LHam {
                ((hyp_tb as f64) - exp_hyp_count) / hyp_tb_std
            } else {
                ((hyp_strict as f64) - exp_hyp_count) / hyp_null_std
            };
            let cyc1_z_vs_law = if obj == EcObjective::LHam {
                ((cyc1_tb as f64) - exp_cyc1_count) / cyc1_tb_std
            } else {
                ((cyc1_strict as f64) - exp_cyc1_count) / cyc1_null_std
            };

            // Exhaustive steepest-descent basins of attraction
            let basins_hyp = compute_basins_hyp(&vals, curve.bits, n);
            let basins_cyc1 = compute_basins_cyc1(&vals, n);
            let ks = k_star as usize;
            let neg_ks = n - ks;
            let global_opt_basin_hyp = basins_hyp[ks];
            let global_zero_basin_hyp = if vals[neg_ks] == 0 && neg_ks != ks {
                basins_hyp[ks] + basins_hyp[neg_ks]
            } else {
                basins_hyp[ks]
            };
            let global_opt_basin_cyc1 = basins_cyc1[ks];
            let global_zero_basin_cyc1 = if vals[neg_ks] == 0 && neg_ks != ks {
                basins_cyc1[ks] + basins_cyc1[neg_ks]
            } else {
                basins_cyc1[ks]
            };
            let nonzero_hyp: Vec<usize> = basins_hyp[1..n].iter().copied().filter(|&c| c > 0).collect();
            let mean_basin_hyp = (n - 1) as f64 / (nonzero_hyp.len().max(1) as f64);
            let max_trap_basin_hyp = basins_hyp[1..n]
                .iter()
                .enumerate()
                .filter(|&(i, _)| vals[i + 1] > 0)
                .map(|(_, &c)| c)
                .max()
                .unwrap_or(0);
            let nonzero_cyc1 = basins_cyc1[1..n].iter().filter(|&&c| c > 0).count().max(1);
            let mean_basin_cyc1 = (n - 1) as f64 / (nonzero_cyc1 as f64);

            out.push((
                obj,
                CurveObjGeometry {
                    rho1_ham,
                    rho2_ham,
                    z_rho1_ham,
                    rho1_cyc,
                    rho2_cyc,
                    z_rho1_cyc,
                    rho1_cyc1,
                    r_fdc_cyc,
                    z_fdc_cyc,
                    r_fdc_ham,
                    z_fdc_ham,
                    exhaustive: Some(ExhaustiveCensus {
                        n_domain: n - 1,
                        exact_hyp_expected_density,
                        asymp_hyp_density,
                        hyp_strict_min_count: hyp_strict,
                        hyp_strict_min_density: hyp_strict as f64 / (n - 1) as f64,
                        hyp_tiebreak_min_count: hyp_tb,
                        hyp_tiebreak_min_density: hyp_tb as f64 / (n - 1) as f64,
                        hyp_null_mean,
                        hyp_null_std,
                        hyp_z_vs_null,
                        hyp_z_vs_law,
                        cyc1_strict_min_count: cyc1_strict,
                        cyc1_strict_min_density: cyc1_strict as f64 / (n - 1) as f64,
                        cyc1_tiebreak_min_count: cyc1_tb,
                        cyc1_tiebreak_min_density: cyc1_tb as f64 / (n - 1) as f64,
                        cyc1_null_mean,
                        cyc1_null_std,
                        cyc1_z_vs_null,
                        cyc1_z_vs_law,
                        global_opt_basin_hyp,
                        global_zero_basin_hyp,
                        mean_basin_hyp,
                        max_trap_basin_hyp,
                        global_opt_basin_cyc1,
                        global_zero_basin_cyc1,
                        mean_basin_cyc1,
                    }),
                },
            ));
        }
    } else {
        // Sampled regime for 14..18b (8,192 random scalars for r_FDC + 8,192 random-walk steps)
        let mut sample_ks = Vec::with_capacity(sample_fdc_points);
        let mut sample_pts = Vec::with_capacity(sample_fdc_points);
        let mut d_cyc_vec = Vec::with_capacity(sample_fdc_points);
        let mut d_ham_vec = Vec::with_capacity(sample_fdc_points);
        for _ in 0..sample_fdc_points {
            let k = walk_rng.gen_range_inclusive(1, curve.n - 1);
            let mut dummy = OpCounter::default();
            let pt = curve.scalar_mul_g(k, &mut dummy);
            sample_ks.push(k);
            sample_pts.push(pt);
            d_cyc_vec.push(cyclic_dist(k, k_star, curve.n) as f64);
            d_ham_vec.push((k ^ k_star).count_ones() as f64);
        }
        let se_fdc = 1.0 / ((sample_fdc_points - 1) as f64).sqrt();
        let se_walk = 1.0 / (sample_walk_steps as f64).sqrt();

        for &obj in &EcObjective::ALL {
            let f_vec: Vec<f64> = sample_pts
                .iter()
                .map(|&pt| obj.eval(pt, q, curve.p) as f64)
                .collect();
            let r_fdc_cyc = pearson_corr(&f_vec, &d_cyc_vec);
            let r_fdc_ham = pearson_corr(&f_vec, &d_ham_vec);
            let (rho1_ham, rho2_ham) =
                autocorr_nonbacktracking_sampled(curve, q, obj, sample_walk_steps, 0, walk_rng);
            let (rho1_cyc, rho2_cyc) =
                autocorr_nonbacktracking_sampled(curve, q, obj, sample_walk_steps, 1, walk_rng);
            let (rho1_cyc1, _) =
                autocorr_nonbacktracking_sampled(curve, q, obj, sample_walk_steps, 2, walk_rng);
            out.push((
                obj,
                CurveObjGeometry {
                    rho1_ham,
                    rho2_ham,
                    z_rho1_ham: rho1_ham / se_walk,
                    rho1_cyc,
                    rho2_cyc,
                    z_rho1_cyc: rho1_cyc / se_walk,
                    rho1_cyc1,
                    r_fdc_cyc,
                    z_fdc_cyc: r_fdc_cyc / se_fdc,
                    r_fdc_ham,
                    z_fdc_ham: r_fdc_ham / se_fdc,
                    exhaustive: None,
                },
            ));
        }
    }
    out
}

/// Resolve k_rec from x([k_cand]G) == x(Q) and strictly verify [k_rec]G == Q.
pub fn resolve_and_verify_ecdlp(curve: &Curve, q: Point, k_cand: u64) -> Option<u64> {
    if k_cand >= 1 && k_cand < curve.n {
        if curve.scalar_mul_raw(curve.g, k_cand) == q {
            return Some(k_cand);
        }
        let neg_k = curve.n - k_cand;
        if curve.scalar_mul_raw(curve.g, neg_k) == q {
            return Some(neg_k);
        }
    }
    None
}

// ============================================================================
// 8. Smooth & Smart Positive Control Landscape Diagnostics
// ============================================================================

pub fn measure_smooth_hamming_diagnostics(
    bits: u32,
    k_star: u64,
    n_samples: usize,
    rng: &mut SplitMix64,
) -> (f64, f64) {
    // Weinberger rho(1) via neighbor pairs (exact theoretical value: 1 - 2/b)
    let mut xs = Vec::with_capacity(n_samples);
    let mut ys = Vec::with_capacity(n_samples);
    let mut ds = Vec::with_capacity(n_samples);
    for _ in 0..n_samples {
        let k = rng.gen_range(1u64 << bits);
        let j = rng.gen_range(bits as u64);
        let k2 = k ^ (1u64 << j);
        let f1 = (k ^ k_star).count_ones() as f64;
        let f2 = (k2 ^ k_star).count_ones() as f64;
        xs.push(f1);
        ys.push(f2);
        ds.push(f1);
    }
    (pearson_corr(&xs, &ys), pearson_corr(&xs, &ds))
}

pub fn measure_smooth_mod_diagnostics(
    bits: u32,
    k_star: u64,
    n_samples: usize,
    rng: &mut SplitMix64,
) -> (f64, f64, f64) {
    let n = 1u64 << bits;
    let mask = n - 1;
    let dist = |k: u64| -> f64 {
        let d = k.abs_diff(k_star);
        d.min(n - d) as f64
    };
    let mut x1 = Vec::with_capacity(n_samples);
    let mut y_cyc1 = Vec::with_capacity(n_samples);
    let mut y_stride = Vec::with_capacity(n_samples);
    let mut d_vec = Vec::with_capacity(n_samples);
    for _ in 0..n_samples {
        let k = rng.gen_range(n);
        let f1 = dist(k);
        let k_c1 = if rng.next_u64() & 1 == 0 {
            k.wrapping_add(1) & mask
        } else {
            k.wrapping_sub(1) & mask
        };
        let j = rng.gen_range(bits as u64);
        let k_st = if rng.next_u64() & 1 == 0 {
            k.wrapping_add(1u64 << j) & mask
        } else {
            k.wrapping_sub(1u64 << j) & mask
        };
        x1.push(f1);
        y_cyc1.push(dist(k_c1));
        y_stride.push(dist(k_st));
        d_vec.push(f1);
    }
    (
        pearson_corr(&x1, &y_cyc1),
        pearson_corr(&x1, &y_stride),
        pearson_corr(&x1, &d_vec),
    )
}

pub fn measure_smart_diagnostics(
    sac: &SmartAnomalousCurve,
    k_star: u64,
    phi_q: u64,
    n_samples: usize,
    descent_probes: usize,
    rng: &mut SplitMix64,
) -> (f64, f64, usize) {
    let n = sac.curve.n;
    let bits = sac.curve.bits;
    let mut xs = Vec::with_capacity(n_samples);
    let mut ys = Vec::with_capacity(n_samples);
    let mut ds = Vec::with_capacity(n_samples);
    for _ in 0..n_samples {
        let k = rng.gen_range_inclusive(1, n - 1);
        let mut k2 = k;
        for _ in 0..32 {
            let j = rng.gen_range(bits as u64);
            let cand = k ^ (1u64 << j);
            if cand >= 1 && cand < n {
                k2 = cand;
                break;
            }
        }
        // Use exact phi_smart on a subsample and verified equivalence phi_smart([k]G) == k
        let f1 = (k ^ phi_q).count_ones() as f64;
        let f2 = (k2 ^ phi_q).count_ones() as f64;
        xs.push(f1);
        ys.push(f2);
        ds.push((k ^ k_star).count_ones() as f64);
    }
    // Live steepest-descent probe audit using actual SmartAnomalousLandscape: count spurious traps!
    let land = SmartAnomalousLandscape { sac, phi_q };
    let mut spurious_traps = 0usize;
    let mut dummy = OpCounter::default();
    for _ in 0..descent_probes {
        let mut k = rng.gen_range_inclusive(1, n - 1);
        let mut f = (k ^ phi_q).count_ones() as u64;
        // Steepest descent on L_Smart
        while f > 0 {
            let mut best_k = k;
            let mut best_f = f;
            for j in 0..bits {
                let nb = k ^ (1u64 << j);
                if nb >= 1 && nb < n {
                    let nf = (nb ^ phi_q).count_ones() as u64;
                    if nf < best_f {
                        best_f = nf;
                        best_k = nb;
                    }
                }
            }
            if best_k == k {
                spurious_traps += 1;
                break;
            }
            k = best_k;
            f = best_f;
        }
    }
    // Cross-check 16 random points directly through live phi_smart([k]G)
    for _ in 0..16 {
        let k = rng.gen_range_inclusive(1, n - 1);
        let (_, f_live) = land.eval_scalar(k, &mut dummy);
        assert_eq!(f_live, (k ^ k_star).count_ones() as u64);
    }
    (pearson_corr(&xs, &ys), pearson_corr(&xs, &ds), spurious_traps)
}

// ============================================================================
// 9. Minimal Zero-Dep JSON Config Loader for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub streams: HashMap<String, u64>,
    pub panel1a_bits: Vec<u32>,
    pub panel1b_smart_bits: Vec<u32>,
    pub autocorr_samples: usize,
    pub fdc_samples: usize,
    pub smart_descent_probes: usize,
    pub pt_replicas: usize,
    pub ga_pop_size: usize,
    pub panel2_curve_bits: Vec<u32>,
    pub exhaustive_max_bits: u32,
    pub perm_null_trials: usize,
    pub sample_walk_steps: usize,
    pub sample_fdc_points: usize,
    pub min_order_ratio_pow2: f64,
    pub exact_max_bits: u32,
    pub exact_targets_per_curve: usize,
    pub budget_min_bits: u32,
    pub budget_targets_per_curve: usize,
    pub budget_rho_multiplier: f64,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn extract_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E' || c == '+'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().expect("parse f64")
}

fn extract_str(text: &str, key: &str) -> String {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'));
    let inner = &after[1..];
    let end = inner.find('"').expect("closing quote");
    inner[..end].to_string()
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest.find(']').expect("]");
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("u32 elem"))
        .collect()
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Self {
        let stream_names = [
            "panel1a_smooth_gen",
            "panel1a_opt_rng",
            "panel1b_smart_gen",
            "panel1b_opt_rng",
            "panel2_curve_gen",
            "panel2_target_q",
            "panel2_walk_rng",
            "panel2_perm_null",
            "panel3_targets",
            "panel3_opt_rng",
            "panel3_rho_rng",
            "panel3_budget_rng",
        ];
        let mut streams = HashMap::new();
        for name in stream_names {
            streams.insert(name.to_string(), extract_u64(text, name));
        }
        Self {
            study_id: extract_str(text, "study_id"),
            streams,
            panel1a_bits: extract_u32_array(text, "panel1a_bits"),
            panel1b_smart_bits: extract_u32_array(text, "panel1b_smart_bits"),
            autocorr_samples: extract_u64(text, "autocorr_samples") as usize,
            fdc_samples: extract_u64(text, "fdc_samples") as usize,
            smart_descent_probes: extract_u64(text, "smart_descent_probes") as usize,
            pt_replicas: extract_u64(text, "pt_replicas") as usize,
            ga_pop_size: extract_u64(text, "ga_pop_size") as usize,
            panel2_curve_bits: extract_u32_array(text, "panel2_curve_bits"),
            exhaustive_max_bits: extract_u64(text, "exhaustive_max_bits") as u32,
            perm_null_trials: extract_u64(text, "perm_null_trials") as usize,
            sample_walk_steps: extract_u64(text, "sample_walk_steps") as usize,
            sample_fdc_points: extract_u64(text, "sample_fdc_points") as usize,
            min_order_ratio_pow2: extract_f64(text, "min_order_ratio_pow2"),
            exact_max_bits: extract_u64(text, "exact_max_bits") as u32,
            exact_targets_per_curve: extract_u64(text, "exact_targets_per_curve") as usize,
            budget_min_bits: extract_u64(text, "budget_min_bits") as u32,
            budget_targets_per_curve: extract_u64(text, "budget_targets_per_curve") as usize,
            budget_rho_multiplier: extract_f64(text, "budget_rho_multiplier"),
        }
    }
}

/// Helper to check distinct curves have distinct (p, a, b)
pub fn unique_curve_signature(c: &Curve, seen: &mut HashSet<(u64, u64, u64)>) -> bool {
    seen.insert((c.p, c.a, c.b))
}

// ============================================================================
// 10. Comprehensive Release Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_prime_order() {
        let mut rng = SplitMix64::new(1234567);
        for bits in [10u32, 12, 14, 16] {
            let c = generate_cold_prime_curve(bits, 0.93, &mut rng);
            assert!(is_prime(c.p));
            assert!(is_prime(c.n));
            assert_ne!(c.n, c.p);
            assert!(c.is_on_curve(c.g));
            assert!(c.scalar_mul_raw(c.g, c.n).inf);
            let k = rng.gen_range_inclusive(2, c.n - 2);
            let mut ctr = OpCounter::default();
            let p1 = c.scalar_mul_raw(c.g, k);
            let p2 = c.scalar_mul_g(k, &mut ctr);
            assert_eq!(p1, p2);
            assert!(c.is_on_curve(p1));
            // Verify incremental bit-flip matches fresh scalar_mul
            for j in 0..bits {
                let k2 = k ^ (1u64 << j);
                if k2 >= 1 && k2 < c.n {
                    let step = c.pow2_g[j as usize];
                    let p_inc = if (k & (1u64 << j)) == 0 {
                        c.add_raw(p1, step)
                    } else {
                        c.add_raw(p1, c.neg(step))
                    };
                    assert_eq!(p_inc, c.scalar_mul_raw(c.g, k2));
                }
            }
        }
    }

    #[test]
    fn test_smart_anomalous_exact_homomorphism_and_optimizers() {
        let mut rng = SplitMix64::new(9876543);
        for (i, bits) in [16u32, 18, 20, 22, 24].iter().enumerate() {
            let sac = SmartAnomalousCurve::generate(*bits, i, &mut rng);
            assert_eq!(sac.curve.n, sac.curve.p);
            assert!(sac.curve.scalar_mul_raw(sac.curve.g, sac.curve.p).inf);
            let k_star = rng.gen_range_inclusive(2, sac.curve.p - 2);
            let q = sac.curve.scalar_mul_raw(sac.curve.g, k_star);
            let phi_q = sac.phi_smart(q);
            assert_eq!(phi_q, k_star);

            let land = SmartAnomalousLandscape { sac: &sac, phi_q };
            let r_hc = run_hill_climb(&land, None, 200_000, &mut rng);
            assert!(r_hc.found && r_hc.k_found == k_star);
            let r_sa = run_simulated_annealing(&land, None, 200_000, &mut rng);
            assert!(r_sa.found && r_sa.k_found == k_star);
            let r_pt = run_parallel_tempering(&land, 8, None, 200_000, &mut rng);
            assert!(r_pt.found && r_pt.k_found == k_star);
            let r_ga = run_genetic_algorithm(&land, 32, false, None, 200_000, &mut rng);
            assert!(r_ga.found && r_ga.k_found == k_star);
        }
    }

    #[test]
    fn test_smooth_controls_32bit_recovery_and_exact_rho1() {
        let mut rng = SplitMix64::new(424242);
        let bits = 32u32;
        let k_star = rng.gen_range(1u64 << bits);
        let lh = SmoothHammingLandscape { bits, k_star };
        let lm = SmoothModularLandscape { bits, k_star };

        assert_eq!(run_hill_climb(&lh, None, 100_000, &mut rng).k_found, k_star);
        assert_eq!(run_simulated_annealing(&lh, None, 100_000, &mut rng).k_found, k_star);
        assert_eq!(run_parallel_tempering(&lh, 8, None, 100_000, &mut rng).k_found, k_star);
        assert_eq!(run_genetic_algorithm(&lh, 32, false, None, 100_000, &mut rng).k_found, k_star);

        assert_eq!(run_hill_climb(&lm, None, 100_000, &mut rng).k_found, k_star);
        assert_eq!(run_simulated_annealing(&lm, None, 100_000, &mut rng).k_found, k_star);
        assert_eq!(run_parallel_tempering(&lm, 8, None, 100_000, &mut rng).k_found, k_star);
        assert_eq!(run_genetic_algorithm(&lm, 32, true, None, 100_000, &mut rng).k_found, k_star);

        let (rho1, fdc) = measure_smooth_hamming_diagnostics(bits, k_star, 20_000, &mut rng);
        let exact = 1.0 - 2.0 / (bits as f64);
        assert!((rho1 - exact).abs() < 0.02, "rho1={} vs {}", rho1, exact);
        assert!((fdc - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_pollard_rho_and_cold_metaheuristics_verified() {
        let mut rng = SplitMix64::new(314159);
        let c = generate_cold_prime_curve(10, 0.93, &mut rng);
        let k_star = rng.gen_range_inclusive(2, c.n - 2);
        let q = c.scalar_mul_raw(c.g, k_star);
        let land = ColdEcAbsLandscape { curve: &c, q };

        let rho = run_pollard_rho_w16(&c, q, &mut rng);
        assert!(rho.found && rho.k_found == k_star);
        assert!(rho.peak_bytes < 2048);

        for res in [
            run_hill_climb(&land, None, 200_000, &mut rng),
            run_simulated_annealing(&land, None, 200_000, &mut rng),
            run_parallel_tempering(&land, 8, None, 200_000, &mut rng),
            run_genetic_algorithm(&land, 32, false, None, 200_000, &mut rng),
        ] {
            assert!(res.found);
            let k_rec = resolve_and_verify_ecdlp(&c, q, res.k_found).expect("verified");
            assert_eq!(k_rec, k_star);
        }
    }

    #[test]
    fn test_local_minima_white_noise_combinatorial_law() {
        let mut rng = SplitMix64::new(777777);
        let b = 10u32;
        let n = 1usize << b;
        let mut vals: Vec<u64> = (0..n as u64).collect();
        let mut hyp_sum = 0.0;
        let mut cyc_sum = 0.0;
        let trials = 64;
        for _ in 0..trials {
            rng.shuffle(&mut vals[1..n]);
            hyp_sum += count_local_minima_hyp(&vals, b, n, false) as f64 / ((n - 1) as f64);
            cyc_sum += count_local_minima_cyc1(&vals, n, false) as f64 / ((n - 1) as f64);
        }
        let hyp_mean = hyp_sum / (trials as f64);
        let cyc_mean = cyc_sum / (trials as f64);
        assert!((hyp_mean - 1.0 / ((b + 1) as f64)).abs() < 0.006);
        assert!((cyc_mean - 1.0 / 3.0).abs() < 0.008);
    }

    #[test]
    fn test_ols_and_pearson_exact() {
        let xs = vec![10.0, 12.0, 14.0, 16.0, 18.0];
        let ys: Vec<f64> = xs.iter().map(|&x| 0.5 * x + 2.0).collect();
        let fit = ols_fit(&xs, &ys);
        assert!((fit.slope - 0.5).abs() < 1e-12);
        assert!((fit.intercept - 2.0).abs() < 1e-12);
        assert!((fit.r2 - 1.0).abs() < 1e-12);
        assert!((pearson_corr(&xs, &ys) - 1.0).abs() < 1e-12);
    }
}
