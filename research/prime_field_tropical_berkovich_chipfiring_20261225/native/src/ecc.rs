//! Deterministic PRNG (splitmix64-v1), prime-field arithmetic, exact prime-order
//! short Weierstrass elliptic curves E(F_p), BSGS discrete-log audit, and
//! characteristic-0 E(Q) rational curve arithmetic.

use std::collections::HashMap;

use crate::bigint::{BigInt, BigRat};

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
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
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
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, p);
        }
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = p as i128;
    let mut new_r = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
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

pub fn legendre(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let ls = mod_pow(r, (p - 1) / 2, p);
    if ls == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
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
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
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
    Some(r)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: PointFp,
    pub bits: u32,
}

impl CurveFp {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: PointFp, p2: PointFp) -> PointFp {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut pt: PointFp, mut k: u64) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt);
            }
        }
        acc
    }

    /// Discriminant mod p: -16 * (4 a^3 + 27 b^2) mod p.
    pub fn discriminant_mod_p(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let inner = mod_add(
            mod_mul(4, a3, self.p),
            mod_mul(27, b2, self.p),
            self.p,
        );
        let neg16 = mod_sub(0, 16 % self.p, self.p);
        mod_mul(neg16, inner, self.p)
    }

    /// Exact integer-lifted discriminant -16 * (4 a^3 + 27 b^2) in BigInt.
    pub fn discriminant_int(&self) -> BigInt {
        let a = BigInt::from_u64(self.a);
        let b = BigInt::from_u64(self.b);
        let a3 = a.mul(&a).mul(&a);
        let b2 = b.mul(&b);
        let inner = a3.mul_u32(4).add(&b2.mul_u32(27));
        inner.mul(&BigInt::from_i64(-16))
    }

    /// j-invariant mod p: 1728 * (4 a^3) / (4 a^3 + 27 b^2) mod p.
    pub fn j_invariant_mod_p(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        let den = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        mod_mul(num, mod_inv(den, self.p).unwrap(), self.p)
    }

    /// Exact p-adic valuation of the integer-lifted discriminant (0 for good reduction).
    pub fn v_p_discriminant(&self) -> u32 {
        let d = self.discriminant_int();
        if d.is_zero() {
            return 999;
        }
        let p_big = BigInt::from_u64(self.p);
        let mut cur = d.abs();
        let mut v = 0u32;
        loop {
            let (q, r) = cur.div_rem(&p_big);
            if r.is_zero() {
                v += 1;
                cur = q;
            } else {
                break;
            }
        }
        v
    }

    /// Exact p-adic valuation of j(E) = 1728 * 4a^3 / (4a^3 + 27b^2) (>= 0 for good reduction).
    pub fn v_p_j_invariant(&self) -> i32 {
        let a = BigInt::from_u64(self.a);
        let b = BigInt::from_u64(self.b);
        let num = a.mul(&a).mul(&a).mul_u32(6912);
        let den = a.mul(&a).mul(&a).mul_u32(4).add(&b.mul(&b).mul_u32(27));
        let vp_den = Self::vp_big(&den, self.p);
        if num.is_zero() {
            return 999;
        }
        let vp_num = Self::vp_big(&num, self.p);
        vp_num - vp_den
    }

    fn vp_big(x: &BigInt, p: u64) -> i32 {
        let p_big = BigInt::from_u64(p);
        let mut cur = x.abs();
        let mut v = 0i32;
        while !cur.is_zero() {
            let (q, r) = cur.div_rem(&p_big);
            if r.is_zero() {
                v += 1;
                cur = q;
            } else {
                break;
            }
        }
        v
    }

    /// Fast BSGS discrete log for auditing points on prime-order E(F_p) (`order <= 2^21`).
    pub fn bsgs_table(&self) -> (u64, HashMap<PointFp, u64>) {
        let m = ((self.order as f64).sqrt().ceil() as u64) + 1;
        let mut tbl = HashMap::with_capacity(m as usize + 1);
        let mut cur = PointFp::Inf;
        for j in 0..m {
            tbl.entry(cur).or_insert(j);
            cur = self.add(cur, self.gen);
        }
        (m, tbl)
    }

    pub fn dlog_with_table(&self, q: PointFp, m: u64, tbl: &HashMap<PointFp, u64>) -> u64 {
        let step = self.neg(self.mul(self.gen, m));
        let mut gamma = q;
        for i in 0..=m {
            if let Some(&j) = tbl.get(&gamma) {
                let k = (i * m + j) % self.order;
                debug_assert_eq!(self.mul(self.gen, k), q);
                return k;
            }
            gamma = self.add(gamma, step);
        }
        panic!("BSGS failed to find discrete log");
    }
}

/// Fast exact order computation on E(F_p) using Shanks-Mestre BSGS inside Hasse interval.
pub fn curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    let tmp = CurveFp {
        p,
        a,
        b,
        order: 0,
        gen: PointFp::Inf,
        bits: 64 - p.leading_zeros(),
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo;

    // Pick a random point on E(F_p)
    let mut pt = PointFp::Inf;
    for _ in 0..128 {
        let x = rng.gen_range(p);
        if let Some(y) = tonelli_shanks(tmp.rhs(x), p) {
            if y != 0 {
                pt = PointFp::Aff(x, y);
                break;
            }
        }
    }
    if pt == PointFp::Inf {
        return None;
    }

    // Baby-step giant-step in [lo, hi] for multiples of pt:
    // store [-j]P -> j, then [lo + i*m]P == [-j]P <=> [lo + i*m + j]P == Inf.
    let m = ((span as f64).sqrt().ceil() as u64) + 1;
    let mut baby: HashMap<PointFp, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = PointFp::Inf;
    for j in 0..m {
        baby.entry(tmp.neg(cur)).or_insert(j);
        cur = tmp.add(cur, pt);
    }
    let giant_step = tmp.mul(pt, m);
    let mut gamma = tmp.mul(pt, lo);
    let mut candidates = Vec::new();
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let cand = lo + i * m + j;
            if cand <= hi {
                candidates.push(cand);
            }
        }
        gamma = tmp.add(gamma, giant_step);
    }
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    // Confirm on 3 independent random points that [n]Q == Inf
    for _ in 0..3 {
        let x = rng.gen_range(p);
        if let Some(y) = tonelli_shanks(tmp.rhs(x), p) {
            let q = PointFp::Aff(x, y);
            if tmp.mul(q, n) != PointFp::Inf {
                return None;
            }
        }
    }
    Some(n)
}

/// Generate a deterministic generic (`j not in {0, 1728}`) strictly prime-order curve E(F_p)
/// of exact prime bit-length `bits`, with prime order `N != p`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    let lo_p = (1u64 << (bits - 1)) + 1;
    let span_p = 1u64 << (bits - 1);
    loop {
        let mut p = lo_p + (rng.gen_range(span_p) & !1u64);
        if p < 11 {
            continue;
        }
        if !is_prime_u64(p) {
            p += 2;
            while p < (1u64 << bits) && !is_prime_u64(p) {
                p += 2;
            }
            if p >= (1u64 << bits) {
                continue;
            }
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc_inner = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc_inner == 0 {
                continue;
            }
            let Some(ord) = curve_order_bsgs(p, a, b, rng) else {
                continue;
            };
            if ord == p || !is_prime_u64(ord) {
                continue;
            }
            let mut curve = CurveFp {
                p,
                a,
                b,
                order: ord,
                gen: PointFp::Inf,
                bits,
            };
            let j = curve.j_invariant_mod_p();
            if j == 0 || j == 1728 % p {
                continue;
            }
            // Pick canonical generator
            for x in 1..p {
                if let Some(y) = tonelli_shanks(curve.rhs(x), p) {
                    if y != 0 {
                        let y_can = y.min(p - y);
                        let g = PointFp::Aff(x, y_can);
                        if curve.mul(g, ord) == PointFp::Inf {
                            curve.gen = g;
                            return curve;
                        }
                    }
                }
            }
        }
    }
}

/// Exact characteristic-0 elliptic curve E(Q): y^2 = x^3 + A x + B.
#[derive(Clone, Debug)]
pub struct CurveQ {
    pub name: &'static str,
    pub a: i64,
    pub b: i64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum PointQ {
    Inf,
    Aff(BigRat, BigRat),
}

impl CurveQ {
    pub fn is_on_curve(&self, pt: &PointQ) -> bool {
        match pt {
            PointQ::Inf => true,
            PointQ::Aff(x, y) => {
                let lhs = y.mul(y);
                let rhs = x
                    .pow_u32(3)
                    .add(&BigRat::from_i64(self.a).mul(x))
                    .add(&BigRat::from_i64(self.b));
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: &PointQ) -> PointQ {
        match pt {
            PointQ::Inf => PointQ::Inf,
            PointQ::Aff(x, y) => PointQ::Aff(x.clone(), y.neg()),
        }
    }

    pub fn add(&self, p1: &PointQ, p2: &PointQ) -> PointQ {
        match (p1, p2) {
            (PointQ::Inf, q) | (q, PointQ::Inf) => q.clone(),
            (PointQ::Aff(x1, y1), PointQ::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2).is_zero() {
                        return PointQ::Inf;
                    }
                    let num = BigRat::from_i64(3)
                        .mul(&x1.mul(x1))
                        .add(&BigRat::from_i64(self.a));
                    let den = BigRat::from_i64(2).mul(y1);
                    let lam = num.div(&den);
                    let x3 = lam.mul(&lam).sub(x1).sub(x2);
                    let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                    PointQ::Aff(x3, y3)
                } else {
                    let lam = y2.sub(y1).div(&x2.sub(x1));
                    let x3 = lam.mul(&lam).sub(x1).sub(x2);
                    let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                    PointQ::Aff(x3, y3)
                }
            }
        }
    }
}
