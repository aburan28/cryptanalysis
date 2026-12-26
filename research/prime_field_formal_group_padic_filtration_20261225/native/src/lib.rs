#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Copy, Debug)]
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

    pub fn gen_range_u128(&mut self, bound: u128) -> u128 {
        assert!(bound > 0);
        if bound <= u64::MAX as u128 {
            return self.gen_range(bound as u64) as u128;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let hi = self.next_u64() as u128;
            let lo = self.next_u64() as u128;
            let r = (hi << 64) | lo;
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

/// Counted arithmetic operations (base F_p equivalents: 1 Z/p^2 Z mul = 4 base muls,
/// 1 Z/p^3 Z mul = 9 base muls, 1 Z/p^4 Z mul = 16 base muls; inv weight = 30).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub ec_ops: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

// ============================================================================
// Exact u64 / u128 Modular Arithmetic (supports p <= 2^26, p^4 <= 2^104 < 2^112)
// ============================================================================

#[inline]
pub fn add_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn sub_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_u64(res, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod_u64(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if a >= m - b {
        a - (m - b)
    } else {
        a + b
    }
}

#[inline]
pub fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn neg_mod_u128(a: u128, m: u128) -> u128 {
    let a = a % m;
    if a == 0 {
        0
    } else {
        m - a
    }
}

/// Exact 128x128 -> 256-bit product `(hi, lo)`.
#[inline]
pub fn mul_wide_u128(a: u128, b: u128) -> (u128, u128) {
    let a0 = a & 0xffff_ffff_ffff_ffff;
    let a1 = a >> 64;
    let b0 = b & 0xffff_ffff_ffff_ffff;
    let b1 = b >> 64;

    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;

    let mid1 = (p00 >> 64) + (p01 & 0xffff_ffff_ffff_ffff) + (p10 & 0xffff_ffff_ffff_ffff);
    let lo = (p00 & 0xffff_ffff_ffff_ffff) | (mid1 << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid1 >> 64);
    (hi, lo)
}

/// Exact `(a * b) % m` for any `m < 2^112`.
#[inline]
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if m < (1u128 << 64) {
        return (a * b) % m;
    }
    debug_assert!(m < (1u128 << 112));
    let (hi, lo) = mul_wide_u128(a, b);
    let mut r = hi % m;
    // Bring in 128 bits of `lo` in 8 chunks of 16 bits; since r < 2^112, (r << 16) | chunk < 2^128.
    let mut shift = 112i32;
    while shift >= 0 {
        let chunk = (lo >> (shift as u32)) & 0xffff;
        r = ((r << 16) | chunk) % m;
        shift -= 16;
    }
    r
}

/// Exact modular inverse of `a` modulo `m` (`m < 2^125`) via unsigned alternating extended Euclid.
pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut r0 = m;
    let mut r1 = a;
    let mut t0 = 0u128;
    let mut t1 = 1u128;
    let mut sign = false; // true means t1 is negative
    while r1 != 0 {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 + q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        sign = !sign;
    }
    if r0 != 1 {
        return None;
    }
    // After loop, `t0` corresponds to `r0 = 1`; `t0` is positive iff `sign` is true (odd iterations).
    let res = if sign {
        t0 % m
    } else {
        let rem = t0 % m;
        if rem == 0 {
            0
        } else {
            m - rem
        }
    };
    debug_assert_eq!(mul_mod_u128(a, res, m), 1);
    Some(res)
}

/// Deterministic Miller-Rabin primality test valid for all `u64`.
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
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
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

/// Legendre symbol `(a / p)` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let e = pow_mod_u64(a, (p - 1) >> 1, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(n, q, p);
    let mut r = pow_mod_u64(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod_u64(t, t, p);
        while tt != 1 {
            tt = mul_mod_u64(tt, tt, p);
            i += 1;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    Some(r)
}

// ============================================================================
// Elliptic Curve over F_p (Affine Short Weierstrass y^2 = x^3 + a x + b)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PointFp {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl PointFp {
    pub fn infinity() -> Self {
        Self {
            x: 0,
            y: 0,
            inf: true,
        }
    }
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod_u64(pt.y, pt.y, self.p);
        let x2 = mul_mod_u64(pt.x, pt.x, self.p);
        let x3 = mul_mod_u64(x2, pt.x, self.p);
        let ax = mul_mod_u64(self.a, pt.x, self.p);
        let rhs = add_mod_u64(add_mod_u64(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            PointFp::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, ctr: Option<&mut OpCounter>) -> PointFp {
        if let Some(c) = ctr {
            c.ec_ops += 1;
            return self.add_counted(p1, p2, c);
        }
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    fn add_counted(&self, p1: PointFp, p2: PointFp, ctr: &mut OpCounter) -> PointFp {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if add_mod_u64(p1.y, p2.y, p) == 0 {
                return PointFp::infinity();
            }
            // Doubling: lambda = (3*x1^2 + a) / (2*y1)
            let x2 = mul_mod_u64(p1.x, p1.x, p);
            let num = add_mod_u64(add_mod_u64(add_mod_u64(x2, x2, p), x2, p), self.a, p);
            let den = add_mod_u64(p1.y, p1.y, p);
            let inv = inv_mod_u64(den, p).expect("odd-order curve has no 2-torsion");
            let lam = mul_mod_u64(num, inv, p);
            let lam2 = mul_mod_u64(lam, lam, p);
            let x3 = sub_mod_u64(sub_mod_u64(lam2, p1.x, p), p2.x, p);
            let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(p1.x, x3, p), p), p1.y, p);
            ctr.fmul += 4;
            ctr.finv += 1;
            return PointFp::new(x3, y3);
        }
        let num = sub_mod_u64(p2.y, p1.y, p);
        let den = sub_mod_u64(p2.x, p1.x, p);
        let inv = inv_mod_u64(den, p).expect("distinct x coordinates");
        let lam = mul_mod_u64(num, inv, p);
        let lam2 = mul_mod_u64(lam, lam, p);
        let x3 = sub_mod_u64(sub_mod_u64(lam2, p1.x, p), p2.x, p);
        let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(p1.x, x3, p), p), p1.y, p);
        ctr.fmul += 3;
        ctr.finv += 1;
        PointFp::new(x3, y3)
    }

    pub fn mul(&self, mut k: u64, mut base: PointFp, mut ctr: Option<&mut OpCounter>) -> PointFp {
        let mut acc = PointFp::infinity();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ctr.as_deref_mut());
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctr.as_deref_mut());
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = add_mod_u64(
                add_mod_u64(
                    mul_mod_u64(mul_mod_u64(x, x, self.p), x, self.p),
                    mul_mod_u64(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                if y != 0 {
                    let y_final = if (rng.next_u64() & 1) == 0 {
                        y
                    } else {
                        self.p - y
                    };
                    return PointFp::new(x, y_final);
                }
            }
        }
    }
}

// ============================================================================
// Exact Projective Elliptic Curve over Z / p^m Z (Renes-Costello-Batina Alg. 1)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct CurvePadic {
    pub p: u64,
    pub m: u32,      // precision exponent: 2, 3, or 4
    pub modulus: u128, // p^m
    pub a: u128,
    pub b: u128,
    pub b3: u128,    // 3 * b mod p^m
    pub mul_weight: u64, // m^2 base-F_p mul equivalent per Z/p^m Z ring mul
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPointPadic {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

impl ProjPointPadic {
    pub fn infinity() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }
}

impl CurvePadic {
    pub fn new(p: u64, m: u32, a: u128, b: u128) -> Self {
        assert!((2..=4).contains(&m));
        let mut modulus = 1u128;
        for _ in 0..m {
            modulus *= p as u128;
        }
        let a = a % modulus;
        let b = b % modulus;
        let b3 = add_mod_u128(add_mod_u128(b, b, modulus), b, modulus);
        Self {
            p,
            m,
            modulus,
            a,
            b,
            b3,
            mul_weight: (m as u64) * (m as u64),
        }
    }

    #[inline]
    fn radd(&self, x: u128, y: u128) -> u128 {
        add_mod_u128(x, y, self.modulus)
    }

    #[inline]
    fn rsub(&self, x: u128, y: u128) -> u128 {
        sub_mod_u128(x, y, self.modulus)
    }

    #[inline]
    fn rmul(&self, x: u128, y: u128, ctr: Option<&mut OpCounter>) -> u128 {
        if let Some(c) = ctr {
            c.fmul += self.mul_weight;
        }
        mul_mod_u128(x, y, self.modulus)
    }

    /// Check projective curve equation Y^2 Z == X^3 + a X Z^2 + b Z^3 (mod p^m)
    /// and primitivity (not all coords divisible by p).
    pub fn is_valid_point(&self, pt: ProjPointPadic) -> bool {
        let p = self.p as u128;
        if pt.x.is_multiple_of(p) && pt.y.is_multiple_of(p) && pt.z.is_multiple_of(p) {
            return false;
        }
        let m = self.modulus;
        let y2 = mul_mod_u128(pt.y, pt.y, m);
        let lhs = mul_mod_u128(y2, pt.z, m);
        let x2 = mul_mod_u128(pt.x, pt.x, m);
        let x3 = mul_mod_u128(x2, pt.x, m);
        let z2 = mul_mod_u128(pt.z, pt.z, m);
        let z3 = mul_mod_u128(z2, pt.z, m);
        let axz2 = mul_mod_u128(mul_mod_u128(self.a, pt.x, m), z2, m);
        let bz3 = mul_mod_u128(self.b, z3, m);
        let rhs = add_mod_u128(add_mod_u128(x3, axz2, m), bz3, m);
        lhs == rhs
    }

    /// Exact projective equivalence over Z/p^m Z.
    pub fn proj_eq(&self, p1: ProjPointPadic, p2: ProjPointPadic) -> bool {
        let m = self.modulus;
        mul_mod_u128(p1.x, p2.y, m) == mul_mod_u128(p2.x, p1.y, m)
            && mul_mod_u128(p1.x, p2.z, m) == mul_mod_u128(p2.x, p1.z, m)
            && mul_mod_u128(p1.y, p2.z, m) == mul_mod_u128(p2.y, p1.z, m)
    }

    pub fn neg(&self, pt: ProjPointPadic) -> ProjPointPadic {
        ProjPointPadic {
            x: pt.x,
            y: neg_mod_u128(pt.y, self.modulus),
            z: pt.z,
        }
    }

    /// Complete projective addition law (Renes-Costello-Batina 2016, Algorithm 1).
    /// Exception-free for ALL pairs of points on odd-order short Weierstrass curves over Z/p^m Z.
    pub fn add(
        &self,
        p1: ProjPointPadic,
        p2: ProjPointPadic,
        mut ctr: Option<&mut OpCounter>,
    ) -> ProjPointPadic {
        if let Some(c) = ctr.as_deref_mut() {
            c.ec_ops += 1;
        }
        let t0 = self.rmul(p1.x, p2.x, ctr.as_deref_mut());
        let t1 = self.rmul(p1.y, p2.y, ctr.as_deref_mut());
        let t2 = self.rmul(p1.z, p2.z, ctr.as_deref_mut());

        let mut t3 = self.radd(p1.x, p1.y);
        let mut t4 = self.radd(p2.x, p2.y);
        t3 = self.rmul(t3, t4, ctr.as_deref_mut());
        t4 = self.radd(t0, t1);
        t3 = self.rsub(t3, t4);

        t4 = self.radd(p1.x, p1.z);
        let mut t5 = self.radd(p2.x, p2.z);
        t4 = self.rmul(t4, t5, ctr.as_deref_mut());
        t5 = self.radd(t0, t2);
        t4 = self.rsub(t4, t5);

        t5 = self.radd(p1.y, p1.z);
        let mut x3 = self.radd(p2.y, p2.z);
        t5 = self.rmul(t5, x3, ctr.as_deref_mut());
        x3 = self.radd(t1, t2);
        t5 = self.rsub(t5, x3);

        let mut z3 = self.rmul(self.a, t4, ctr.as_deref_mut());
        x3 = self.rmul(self.b3, t2, ctr.as_deref_mut());
        z3 = self.radd(x3, z3);
        x3 = self.rsub(t1, z3);
        z3 = self.radd(t1, z3);
        let mut y3 = self.rmul(x3, z3, ctr.as_deref_mut());

        let t1_2 = self.radd(t0, t0);
        let t1_3 = self.radd(t1_2, t0);
        let t2_a = self.rmul(self.a, t2, ctr.as_deref_mut());
        let mut t4_b3 = self.rmul(self.b3, t4, ctr.as_deref_mut());
        let t1_new = self.radd(t1_3, t2_a);
        let t2_sub = self.rsub(t0, t2_a);
        let t2_a2 = self.rmul(self.a, t2_sub, ctr.as_deref_mut());
        t4_b3 = self.radd(t4_b3, t2_a2);
        let t0_prod = self.rmul(t1_new, t4_b3, ctr.as_deref_mut());
        y3 = self.radd(y3, t0_prod);

        let t0_a = self.rmul(t5, t4_b3, ctr.as_deref_mut());
        x3 = self.rmul(t3, x3, ctr.as_deref_mut());
        x3 = self.rsub(x3, t0_a);

        let t0_b = self.rmul(t3, t1_new, ctr.as_deref_mut());
        z3 = self.rmul(t5, z3, ctr);
        z3 = self.radd(z3, t0_b);

        ProjPointPadic {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn mul(
        &self,
        mut k: u64,
        mut base: ProjPointPadic,
        mut ctr: Option<&mut OpCounter>,
    ) -> ProjPointPadic {
        let mut acc = ProjPointPadic::infinity();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ctr.as_deref_mut());
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctr.as_deref_mut());
            }
        }
        acc
    }

    /// Normalize a non-kernel projective point (Z unit mod p) to affine `(x, y, 1)` over Z/p^m Z.
    pub fn normalize_affine(
        &self,
        pt: ProjPointPadic,
        mut ctr: Option<&mut OpCounter>,
    ) -> Option<ProjPointPadic> {
        let z_inv = inv_mod_u128(pt.z, self.modulus)?;
        if let Some(c) = ctr.as_deref_mut() {
            c.finv += self.m as u64;
        }
        let x = self.rmul(pt.x, z_inv, ctr.as_deref_mut());
        let y = self.rmul(pt.y, z_inv, ctr);
        Some(ProjPointPadic { x, y, z: 1 })
    }

    /// Exact quadratic Hensel lift of `pt = (x0, y0) in E(F_p)` with arbitrary chosen
    /// `x_lift == x0 (mod p)` to `(x_lift, y_lift, 1) in E(Z/p^m Z)`.
    pub fn hensel_lift_point(&self, pt: PointFp, x_lift: u128) -> ProjPointPadic {
        assert!(!pt.inf);
        let p = self.p as u128;
        assert_eq!(x_lift % p, pt.x as u128);
        let m = self.modulus;
        let x = x_lift % m;
        let x2 = mul_mod_u128(x, x, m);
        let x3 = mul_mod_u128(x2, x, m);
        let rhs = add_mod_u128(add_mod_u128(x3, mul_mod_u128(self.a, x, m), m), self.b, m);

        // Quadratic Newton-Hensel lifting: p -> p^2 -> p^4
        let mut y = pt.y as u128;
        let mut cur_mod = p;
        while cur_mod < m {
            let next_mod = (cur_mod * cur_mod).min(m);
            let y2 = mul_mod_u128(y, y, next_mod);
            let diff = sub_mod_u128(y2, rhs % next_mod, next_mod);
            let two_y = add_mod_u128(y, y, next_mod);
            let inv_2y = inv_mod_u128(two_y, next_mod).expect("y0 != 0 mod p on odd-order curve");
            let step = mul_mod_u128(diff, inv_2y, next_mod);
            y = sub_mod_u128(y, step, next_mod);
            cur_mod = next_mod;
        }
        let lifted = ProjPointPadic { x, y, z: 1 };
        debug_assert!(self.is_valid_point(lifted));
        lifted
    }

    /// Check if `pt` lies in the formal-group kernel `E_1(Z/p^m Z)` (`p | X`, `p | Z`, `p ∤ Y`).
    pub fn in_kernel_e1(&self, pt: ProjPointPadic) -> bool {
        let p = self.p as u128;
        pt.x.is_multiple_of(p) && pt.z.is_multiple_of(p) && !pt.y.is_multiple_of(p)
    }

    /// Construct a genuine kernel point `P in E_1(Z/p^m Z)` directly from any `z in p Z/p^m Z`
    /// by solving `w = z^3 + a z w^2 + b w^3 (mod p^m)` via fixed-point iteration.
    pub fn kernel_point_from_z(&self, z: u128) -> ProjPointPadic {
        let p = self.p as u128;
        let m = self.modulus;
        let z = z % m;
        assert!(z.is_multiple_of(p));
        let z3 = mul_mod_u128(mul_mod_u128(z, z, m), z, m);
        let mut w = z3;
        for _ in 0..4 {
            let w2 = mul_mod_u128(w, w, m);
            let w3 = mul_mod_u128(w2, w, m);
            let azw2 = mul_mod_u128(mul_mod_u128(self.a, z, m), w2, m);
            let bw3 = mul_mod_u128(self.b, w3, m);
            w = add_mod_u128(add_mod_u128(z3, azw2, m), bw3, m);
        }
        // X = -z, Y = 1, Z = -w satisfies Y^2 Z = X^3 + a X Z^2 + b Z^3!
        let pt = ProjPointPadic {
            x: neg_mod_u128(z, m),
            y: 1,
            z: neg_mod_u128(w, m),
        };
        debug_assert!(self.is_valid_point(pt));
        debug_assert!(self.in_kernel_e1(pt));
        pt
    }

    /// Uniformizer `z = -X / Y mod p^m` for `pt in E_1(Z/p^m Z)` on short Weierstrass `E`.
    pub fn uniformizer_short(&self, pt: ProjPointPadic, mut ctr: Option<&mut OpCounter>) -> u128 {
        assert!(self.in_kernel_e1(pt));
        let y_inv = inv_mod_u128(pt.y, self.modulus).expect("Y is a unit in E_1");
        if let Some(c) = ctr.as_deref_mut() {
            c.finv += self.m as u64;
        }
        let ratio = self.rmul(pt.x, y_inv, ctr);
        neg_mod_u128(ratio, self.modulus)
    }

    /// Exact formal logarithm `log_{E_hat}(z) = z + (2a/5) z^5 + ... mod p^m` on short Weierstrass `E`.
    pub fn formal_log_short(&self, pt: ProjPointPadic, mut ctr: Option<&mut OpCounter>) -> u128 {
        let z = self.uniformizer_short(pt, ctr.as_deref_mut());
        // For m <= 4 and p >= 5, z in p Z/p^m Z implies z^5 == 0 (mod p^5 | p^m).
        // Compute up to z^5 explicitly to document exact series truncation!
        let m = self.modulus;
        let z2 = self.rmul(z, z, ctr.as_deref_mut());
        let z4 = self.rmul(z2, z2, ctr.as_deref_mut());
        let z5 = self.rmul(z4, z, ctr);
        if z5 != 0 {
            if let Some(inv5) = inv_mod_u128(5, m) {
                let c5 = mul_mod_u128(add_mod_u128(self.a, self.a, m), inv5, m);
                return add_mod_u128(z, mul_mod_u128(c5, z5, m), m);
            }
        }
        z
    }

    /// Isomorphic general-Weierstrass curve `E': y'^2 + a1 x' y' + a3 y' = x'^3 + a2 x'^2 + a4 x' + a6`
    /// obtained by `X' = X, Y' = Y - X - Z, Z' = Z` (`a1 = 2, a2 = -1, a3 = 2`).
    /// Its uniformizer `z' = -X' / Y'` is NON-additive mod `p^2..p^4` while its exact
    /// invariant-differential formal logarithm `log_{E'_hat}(z') = z' + (a1/2) z'^2 + ((a1^2+a2)/3) z'^3`
    /// is 100% additive mod `p^4` and agrees identically with `log_{E_hat}(z)`!
    pub fn uniformizer_general_iso(&self, pt: ProjPointPadic) -> u128 {
        assert!(self.in_kernel_e1(pt));
        let m = self.modulus;
        let x_p = pt.x;
        let y_p = sub_mod_u128(sub_mod_u128(pt.y, pt.x, m), pt.z, m);
        let y_inv = inv_mod_u128(y_p, m).expect("Y' is a unit in E'_1");
        neg_mod_u128(mul_mod_u128(x_p, y_inv, m), m)
    }

    /// Exact general formal group law `F_{E'}(z1, z2) = z1 + z2 - a1 z1 z2 - a2 (z1^2 z2 + z1 z2^2) mod p^4`
    /// for `a1 = 2, a2 = -1`.
    pub fn formal_group_law_general_iso(&self, z1: u128, z2: u128) -> u128 {
        let m = self.modulus;
        let a1 = 2u128;
        let a2 = m - 1; // -1 mod p^m
        let s = add_mod_u128(z1, z2, m);
        let prod = mul_mod_u128(z1, z2, m);
        let term2 = mul_mod_u128(a1, prod, m);
        let term3 = mul_mod_u128(a2, mul_mod_u128(s, prod, m), m);
        sub_mod_u128(sub_mod_u128(s, term2, m), term3, m)
    }

    /// Exact invariant-differential formal logarithm for general Weierstrass `(a1=2, a2=-1, a3=2)`:
    /// `omega'(z') = (1 + c2 z' + c3 z'^2 + ...) dz'` with `c1 = 1, c2 = a1 = 2, c3 = a1^2 + a2 = 3`,
    /// yielding `log_{E'_hat}(z') = c1 z' + (c2 / 2) z'^2 + (c3 / 3) z'^3 mod p^4`.
    pub fn formal_log_general_iso(&self, z: u128) -> u128 {
        let m = self.modulus;
        let a1 = 2u128;
        let a2 = m - 1;
        let c2 = a1;
        let c3 = add_mod_u128(mul_mod_u128(a1, a1, m), a2, m);
        let inv2 = inv_mod_u128(2, m).expect("p >= 5");
        let inv3 = inv_mod_u128(3, m).expect("p >= 5");
        let z2 = mul_mod_u128(z, z, m);
        let z3 = mul_mod_u128(z2, z, m);
        let t2 = mul_mod_u128(mul_mod_u128(c2, inv2, m), z2, m);
        let t3 = mul_mod_u128(mul_mod_u128(c3, inv3, m), z3, m);
        add_mod_u128(add_mod_u128(z, t2, m), t3, m)
    }
}

// ============================================================================
// Curve Corpus Generators (Anomalous CM & Ordinary Prime-Order)
// ============================================================================

/// CM discriminants with class number 1 and |D| == 3 (mod 8) so p = (1 + |D|v^2)/4 is odd.
pub const ANOMALOUS_CM_TABLE: &[(i64, i128)] = &[
    (-11, -32_768),
    (-19, -884_736),
    (-43, -884_736_000),
    (-67, -147_197_952_000),
    (-163, -262_537_412_640_768_000),
];

fn mod_i128_u64(val: i128, p: u64) -> u64 {
    let pm = p as i128;
    let r = val % pm;
    if r < 0 {
        (r + pm) as u64
    } else {
        r as u64
    }
}

/// Generate `bits_list.len()` distinct genuine anomalous prime-field curves `#E(F_p) == p`.
pub fn generate_anomalous_corpus(bits_list: &[u32], seed: u64) -> Vec<(CurveFp, PointFp, i64)> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p: Vec<u64> = Vec::new();
    let mut out = Vec::with_capacity(bits_list.len());

    for (idx, &bits) in bits_list.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let mut found = None;

        // Try CM discriminants in a rotated order for diversity
        for d_off in 0..ANOMALOUS_CM_TABLE.len() {
            let (disc, j_int) = ANOMALOUS_CM_TABLE[(idx + d_off) % ANOMALOUS_CM_TABLE.len()];
            let abs_d = (-disc) as u128;
            let v_min_sq = (4 * (lo as u128)).saturating_sub(1).div_ceil(abs_d);
            let v_max_sq = (4 * (hi as u128)).saturating_sub(1) / abs_d;
            let mut v_lo = (v_min_sq as f64).sqrt().floor() as u64;
            while (v_lo as u128) * (v_lo as u128) * abs_d + 1 < 4 * (lo as u128) {
                v_lo += 1;
            }
            let mut v_hi = (v_max_sq as f64).sqrt().ceil() as u64;
            while v_hi > 0 && (v_hi as u128) * (v_hi as u128) * abs_d + 1 > 4 * (hi as u128) {
                v_hi -= 1;
            }
            if v_lo.is_multiple_of(2) {
                v_lo += 1;
            }
            if v_lo > v_hi {
                continue;
            }
            let n_odd = ((v_hi - v_lo) / 2) + 1;
            let start = rng.gen_range(n_odd);
            for step in 0..n_odd {
                let v = v_lo + 2 * ((start + step) % n_odd);
                let p128 = (1u128 + abs_d * (v as u128) * (v as u128)) / 4;
                let p = p128 as u64;
                if p < lo || p > hi || used_p.contains(&p) || !is_prime_u64(p) {
                    continue;
                }
                let j_mod = mod_i128_u64(j_int, p);
                let denom = sub_mod_u64(1728 % p, j_mod, p);
                if j_mod == 0 || denom == 0 {
                    continue;
                }
                let c = mul_mod_u64(j_mod, inv_mod_u64(denom, p).unwrap(), p);
                let a = mul_mod_u64(3, c, p);
                let b = mul_mod_u64(2, c, p);

                // Find quadratic non-residue d for twist
                let mut d_qnr = 2u64;
                while legendre(d_qnr, p) != -1 {
                    d_qnr += 1;
                }
                let d2 = mul_mod_u64(d_qnr, d_qnr, p);
                let d3 = mul_mod_u64(d2, d_qnr, p);

                let c1 = CurveFp { p, a, b, order: p };
                let c2 = CurveFp {
                    p,
                    a: mul_mod_u64(d2, a, p),
                    b: mul_mod_u64(d3, b, p),
                    order: p,
                };

                // Test which twist has [p]G == O (by Hasse, this proves #E(F_p) == p!)
                for cand in [c1, c2] {
                    let g = cand.random_point(&mut rng);
                    if cand.mul(p, g, None).inf {
                        // Cross-check on a second random point
                        let g2 = cand.random_point(&mut rng);
                        assert!(cand.mul(p, g2, None).inf);
                        used_p.push(p);
                        found = Some((cand, g, disc));
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }
            if found.is_some() {
                break;
            }
        }
        out.push(found.expect("failed to construct anomalous CM curve"));
    }
    out
}

/// Exact BSGS order check in the Hasse interval `[p+1-2sqrt(p), p+1+2sqrt(p)]`
/// for a candidate prime-order curve (`p >= 2^11`). Returns `Some(N)` if `N` is prime
/// and `N != p` (and by Lagrange + Hasse, `#E(F_p) == N` is mathematically proved!).
pub fn find_prime_ordinary_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, PointFp)> {
    // Check discriminant 4a^3 + 27b^2 != 0 (mod p) and j not in {0, 1728}
    if a == 0 || b == 0 {
        return None;
    }
    let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
    let b2 = mul_mod_u64(b, b, p);
    let disc = add_mod_u64(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let curve = CurveFp { p, a, b, order: 0 };
    let g = curve.random_point(rng);

    // Hasse-BSGS for M in [p + 1 - bound, p + 1 + bound] with [M]G == O
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let m_step = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

    // Baby steps: j*G for j in 0..=m_step (store x -> j)
    let mut baby: HashMap<u64, Vec<(u64, bool)>> = HashMap::with_capacity((m_step as usize) + 2);
    let mut cur = PointFp::infinity();
    for j in 0..=m_step {
        if cur.inf {
            baby.entry(u64::MAX).or_default().push((j, false));
        } else {
            let is_hi = cur.y > p / 2;
            baby.entry(cur.x).or_default().push((j, is_hi));
        }
        cur = curve.add(cur, g, None);
    }

    let step_pt = curve.mul(2 * m_step, g, None);
    let mut base_k = p + 1 - bound;
    let mut giant = curve.mul(base_k, g, None);
    let mut found_order = None;
    let limit = p + 1 + bound + m_step;

    while base_k <= limit {
        let key = if giant.inf { u64::MAX } else { giant.x };
        if let Some(entries) = baby.get(&key) {
            let g_hi = !giant.inf && giant.y > p / 2;
            for &(j, b_hi) in entries {
                let cands = if giant.inf {
                    vec![base_k]
                } else if g_hi == b_hi {
                    vec![base_k.saturating_sub(j)]
                } else {
                    vec![base_k + j]
                };
                for cand in cands {
                    if cand >= p + 1 - bound && cand <= p + 1 + bound && curve.mul(cand, g, None).inf {
                        found_order = Some(cand);
                        break;
                    }
                }
                if found_order.is_some() {
                    break;
                }
            }
        }
        if found_order.is_some() {
            break;
        }
        giant = curve.add(giant, step_pt, None);
        base_k += 2 * m_step;
    }

    let n = found_order?;
    if n == p || !is_prime_u64(n) || gcd_u64(n, p) != 1 {
        return None;
    }
    // Since N is prime and > 4*sqrt(p) (for p >= 2048), Lagrange + Hasse proves #E(F_p) == N!
    // Double check on a second random point for sanity.
    let g2 = curve.random_point(rng);
    if !curve.mul(n, g2, None).inf {
        return None;
    }
    Some((n, g))
}

/// Exact Legendre-symbol point count for unit-test cross-checking.
pub fn count_points_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut total = (p as i64) + 1;
    for x in 0..p {
        let rhs = add_mod_u64(
            add_mod_u64(mul_mod_u64(mul_mod_u64(x, x, p), x, p), mul_mod_u64(a, x, p), p),
            b,
            p,
        );
        total += legendre(rhs, p) as i64;
    }
    total as u64
}

/// Generate `bits_list.len()` ordinary prime-order `E(F_p)` curves (`#E = N != p`, `gcd(N, p) = 1`).
pub fn generate_ordinary_corpus(bits_list: &[u32], seed: u64) -> Vec<(CurveFp, PointFp)> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p: Vec<u64> = Vec::new();
    let mut out = Vec::with_capacity(bits_list.len());

    for &bits in bits_list {
        let lo = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        loop {
            let p = (lo + rng.gen_range(span)) | 1;
            if p < 2048 || used_p.contains(&p) || !is_prime_u64(p) {
                continue;
            }
            for _ in 0..40 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                if let Some((n, g)) = find_prime_ordinary_order(p, a, b, &mut rng) {
                    used_p.push(p);
                    out.push((CurveFp { p, a, b, order: n }, g));
                    break;
                }
            }
            if out.len() == used_p.len() && out.last().map(|c| c.0.p) == Some(p) {
                break;
            }
        }
    }
    out
}

// ============================================================================
// Formal-Group p-Adic Solvers & Probes
// ============================================================================

/// Find a non-canonical curve lift `(a_lift, b_lift)` over `Z/p^m Z` so that
/// `log_{E_hat}([N] tilde{G}) / p` is invertible mod `p` (i.e., `[N] tilde{G} not in E_2`).
pub fn build_noncanonical_lift(
    curve: CurveFp,
    g: PointFp,
    m: u32,
) -> (CurvePadic, ProjPointPadic, u128, u32) {
    let p = curve.p as u128;
    for shift in 0u32..16 {
        let b_lift = (curve.b as u128) + (shift as u128) * p;
        let cp = CurvePadic::new(curve.p, m, curve.a as u128, b_lift);
        let g_lift = cp.hensel_lift_point(g, g.x as u128);
        let ng = cp.mul(curve.order, g_lift, None);
        assert!(cp.in_kernel_e1(ng));
        let log_ng = cp.formal_log_short(ng, None);
        assert_eq!(log_ng % p, 0);
        let g_val = log_ng / p;
        if !(g_val.is_multiple_of(p)) {
            return (cp, g_lift, g_val, shift);
        }
    }
    panic!("could not find non-canonical curve lift");
}

/// Compute `r = (log_{E_hat}([N] tilde{Q}) / p) * (log_{E_hat}([N] tilde{G}) / p)^{-1} mod p^{m-1}`.
pub fn padic_formal_log_quotient(
    cp: &CurvePadic,
    order: u64,
    g_lift: ProjPointPadic,
    q_lift: ProjPointPadic,
    mut ctr: Option<&mut OpCounter>,
) -> u128 {
    let p = cp.p as u128;
    let q_mod = cp.modulus / p; // p^{m-1}
    let ng = cp.mul(order, g_lift, ctr.as_deref_mut());
    let nq = cp.mul(order, q_lift, ctr.as_deref_mut());
    let log_ng = cp.formal_log_short(ng, ctr.as_deref_mut());
    let log_nq = cp.formal_log_short(nq, ctr.as_deref_mut());
    assert_eq!(log_ng % p, 0);
    assert_eq!(log_nq % p, 0);
    let g_val = (log_ng / p) % q_mod;
    let q_val = (log_nq / p) % q_mod;
    let g_inv = inv_mod_u128(g_val, q_mod).expect("non-canonical lift guarantees gcd(g, p) == 1");
    if let Some(c) = ctr {
        c.finv += (cp.m - 1) as u64;
        c.fmul += ((cp.m - 1) * (cp.m - 1)) as u64;
    }
    mul_mod_u128(q_val, g_inv, q_mod)
}

/// Fast version when `g_inv_mod` (`(log([N]tilde{G})/p)^{-1} mod p^{m-1}`) is precomputed.
pub fn padic_formal_log_quotient_precomp(
    cp: &CurvePadic,
    order: u64,
    g_inv_qmod: u128,
    q_lift: ProjPointPadic,
    mut ctr: Option<&mut OpCounter>,
) -> u128 {
    let p = cp.p as u128;
    let q_mod = cp.modulus / p;
    let nq = cp.mul(order, q_lift, ctr.as_deref_mut());
    let log_nq = cp.formal_log_short(nq, ctr.as_deref_mut());
    assert_eq!(log_nq % p, 0);
    let q_val = (log_nq / p) % q_mod;
    if let Some(c) = ctr {
        c.fmul += ((cp.m - 1) * (cp.m - 1)) as u64;
    }
    mul_mod_u128(q_val, g_inv_qmod, q_mod)
}

/// Convert a recovered residue `r mod p` to exact `k in [1, N-1]` by testing `r` and `r + p`.
pub fn lift_residue_to_scalar(curve: CurveFp, g: PointFp, q: PointFp, r_mod_p: u64) -> Option<u64> {
    let cands = [r_mod_p, r_mod_p + curve.p];
    cands
        .into_iter()
        .find(|&k| k > 0 && k < curve.order && curve.mul(k, g, None) == q)
}

// ============================================================================
// W = 16 <-1>-Pollard Rho: Cold F_p vs Lifted E(Z/p^2 Z)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
    pub ops: OpCounter,
    pub wall_ms: f64,
}

#[derive(Clone, Copy)]
struct RhoStateFp {
    pt: PointFp,
    a: u64,
    b: u64,
}

#[inline]
fn rho_hash16(x: u64) -> usize {
    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize
}

/// Cold `W = 16` `<-1>`-Pollard rho over `E(F_p)` using Brent cycle detection
/// with Bos-Kleinjung-Lenstra doubling escape for fruitless 2-cycles.
pub fn pollard_rho_w16_neg_fp(curve: CurveFp, g: PointFp, q: PointFp, seed: u64) -> RhoResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let n = curve.order;
    let p_half = curve.p / 2;
    let mut ops = OpCounter::default();

    let canon = |st: RhoStateFp| -> RhoStateFp {
        if !st.pt.inf && st.pt.y > p_half {
            RhoStateFp {
                pt: curve.neg(st.pt),
                a: if st.a == 0 { 0 } else { n - st.a },
                b: if st.b == 0 { 0 } else { n - st.b },
            }
        } else {
            st
        }
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        // Build W = 16 table (slot 0 = doubling, slots 1..16 = R_h = [u_h]G + [v_h]Q)
        let mut table_pt = [PointFp::infinity(); 16];
        let mut table_u = [0u64; 16];
        let mut table_v = [0u64; 16];
        for h in 1..16 {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.mul(u, g, None), curve.mul(v, q, None), None);
            table_pt[h] = pt;
            table_u[h] = u;
            table_v[h] = v;
        }

        let step = |st: RhoStateFp, ops: &mut OpCounter| -> RhoStateFp {
            let h = if st.pt.inf { 1 } else { rho_hash16(st.pt.x) };
            if h == 0 {
                let nxt = curve.add(st.pt, st.pt, Some(ops));
                return canon(RhoStateFp {
                    pt: nxt,
                    a: add_mod_u64(st.a, st.a, n),
                    b: add_mod_u64(st.b, st.b, n),
                });
            }
            let nxt = curve.add(st.pt, table_pt[h], Some(ops));
            if !nxt.inf && nxt.y > p_half && rho_hash16(nxt.x) == h {
                // Memoryless 2-cycle escape via doubling step
                let dbl = curve.add(st.pt, st.pt, Some(ops));
                return canon(RhoStateFp {
                    pt: dbl,
                    a: add_mod_u64(st.a, st.a, n),
                    b: add_mod_u64(st.b, st.b, n),
                });
            }
            canon(RhoStateFp {
                pt: nxt,
                a: add_mod_u64(st.a, table_u[h], n),
                b: add_mod_u64(st.b, table_v[h], n),
            })
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(a0, g, None), curve.mul(b0, q, None), None);
        let mut tort = canon(RhoStateFp {
            pt: p0,
            a: a0,
            b: b0,
        });
        let mut hare = step(tort, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        while tort.pt != hare.pt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare, &mut ops);
            lam += 1;
            total_steps += 1;
        }

        // Solve (a1 - a2) == (b2 - b1) * k (mod N)
        let db = sub_mod_u64(hare.b, tort.b, n);
        let da = sub_mod_u64(tort.a, hare.a, n);
        if db != 0 {
            if let Some(inv_db) = inv_mod_u64(db, n) {
                let k_rec = mul_mod_u64(da, inv_db, n);
                if curve.mul(k_rec, g, None) == q {
                    return RhoResult {
                        k_rec,
                        verified: true,
                        steps: total_steps,
                        restarts,
                        ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                    };
                }
            }
        }
        restarts += 1;
    }
}

#[derive(Clone, Copy)]
struct RhoStatePadic {
    pt: ProjPointPadic,
    x_fp: u64,
    y_fp: u64,
    inf_fp: bool,
    a: u64,
    b: u64,
}

/// Lifted `W = 16` `<-1>`-Pollard rho stepping inside `E(Z/p^2 Z)` via exact RCB projective arithmetic.
pub fn pollard_rho_w16_neg_padic(curve: CurveFp, g: PointFp, q: PointFp, seed: u64) -> RhoResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let n = curve.order;
    let p = curve.p;
    let p_half = p / 2;
    let cp = CurvePadic::new(p, 2, curve.a as u128, curve.b as u128);
    let g_lift = cp.hensel_lift_point(g, g.x as u128);
    let q_lift = cp.hensel_lift_point(q, q.x as u128);
    let mut ops = OpCounter::default();

    let make_state = |pt: ProjPointPadic, a: u64, b: u64, ops: &mut OpCounter| -> RhoStatePadic {
        if cp.in_kernel_e1(pt) {
            return RhoStatePadic {
                pt,
                x_fp: 0,
                y_fp: 0,
                inf_fp: true,
                a,
                b,
            };
        }
        let norm = cp
            .normalize_affine(pt, Some(ops))
            .expect("non-kernel point has unit Z");
        let x_fp = (norm.x % (p as u128)) as u64;
        let y_fp = (norm.y % (p as u128)) as u64;
        if y_fp > p_half {
            RhoStatePadic {
                pt: cp.neg(norm),
                x_fp,
                y_fp: p - y_fp,
                inf_fp: false,
                a: if a == 0 { 0 } else { n - a },
                b: if b == 0 { 0 } else { n - b },
            }
        } else {
            RhoStatePadic {
                pt: norm,
                x_fp,
                y_fp,
                inf_fp: false,
                a,
                b,
            }
        }
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut table_pt = [ProjPointPadic::infinity(); 16];
        let mut table_u = [0u64; 16];
        let mut table_v = [0u64; 16];
        for h in 1..16 {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let sum = cp.add(cp.mul(u, g_lift, None), cp.mul(v, q_lift, None), None);
            let norm = cp.normalize_affine(sum, None).unwrap_or(sum);
            table_pt[h] = norm;
            table_u[h] = u;
            table_v[h] = v;
        }

        let step = |st: RhoStatePadic, ops: &mut OpCounter| -> RhoStatePadic {
            let h = if st.inf_fp { 1 } else { rho_hash16(st.x_fp) };
            if h == 0 {
                let nxt = cp.add(st.pt, st.pt, Some(ops));
                return make_state(nxt, add_mod_u64(st.a, st.a, n), add_mod_u64(st.b, st.b, n), ops);
            }
            let nxt = cp.add(st.pt, table_pt[h], Some(ops));
            if cp.in_kernel_e1(nxt) {
                return RhoStatePadic {
                    pt: nxt,
                    x_fp: 0,
                    y_fp: 0,
                    inf_fp: true,
                    a: add_mod_u64(st.a, table_u[h], n),
                    b: add_mod_u64(st.b, table_v[h], n),
                };
            }
            let norm = cp
                .normalize_affine(nxt, Some(ops))
                .expect("non-kernel point has unit Z");
            let x_fp = (norm.x % (p as u128)) as u64;
            let y_fp = (norm.y % (p as u128)) as u64;
            if y_fp > p_half && rho_hash16(x_fp) == h {
                let dbl = cp.add(st.pt, st.pt, Some(ops));
                return make_state(dbl, add_mod_u64(st.a, st.a, n), add_mod_u64(st.b, st.b, n), ops);
            }
            let na = add_mod_u64(st.a, table_u[h], n);
            let nb = add_mod_u64(st.b, table_v[h], n);
            if y_fp > p_half {
                RhoStatePadic {
                    pt: cp.neg(norm),
                    x_fp,
                    y_fp: p - y_fp,
                    inf_fp: false,
                    a: if na == 0 { 0 } else { n - na },
                    b: if nb == 0 { 0 } else { n - nb },
                }
            } else {
                RhoStatePadic {
                    pt: norm,
                    x_fp,
                    y_fp,
                    inf_fp: false,
                    a: na,
                    b: nb,
                }
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = cp.add(cp.mul(a0, g_lift, None), cp.mul(b0, q_lift, None), None);
        let mut dummy = OpCounter::default();
        let mut tort = make_state(p0, a0, b0, &mut dummy);
        let mut hare = step(tort, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        while !(tort.inf_fp == hare.inf_fp
            && (tort.inf_fp || (tort.x_fp == hare.x_fp && tort.y_fp == hare.y_fp)))
        {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare, &mut ops);
            lam += 1;
            total_steps += 1;
        }

        let db = sub_mod_u64(hare.b, tort.b, n);
        let da = sub_mod_u64(tort.a, hare.a, n);
        if db != 0 {
            if let Some(inv_db) = inv_mod_u64(db, n) {
                let k_rec = mul_mod_u64(da, inv_db, n);
                if curve.mul(k_rec, g, None) == q {
                    return RhoResult {
                        k_rec,
                        verified: true,
                        steps: total_steps,
                        restarts,
                        ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                    };
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// Statistics: OLS Scaling, ROC AUC, Miller-Madow Bias-Corrected MI
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

/// Ordinary least squares on `(xs, ys)` with 95% confidence interval (`t_{0.975, df}`).
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    // Exact t_{0.975, df} table for df in [18..30], fallback 1.96
    let t_crit = match df {
        22 => 2.0739,
        26 => 2.0555,
        20 => 2.0860,
        _ if df < 25 => 2.08,
        _ => 2.04,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
        n,
    }
}

/// Exact Mann-Whitney / ROC AUC with tie handling.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                n_pos += 1;
                rank_sum_pos += avg_rank;
            } else {
                n_neg += 1;
            }
        }
        i = j;
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected mutual information (in bits) between two binary indicators.
pub fn mi_bc_binary(xs: &[u8], ys: &[u8]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mut counts = [[0u64; 2]; 2];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        counts[(x & 1) as usize][(y & 1) as usize] += 1;
    }
    let px = [
        (counts[0][0] + counts[0][1]) as f64 / n,
        (counts[1][0] + counts[1][1]) as f64 / n,
    ];
    let py = [
        (counts[0][0] + counts[1][0]) as f64 / n,
        (counts[0][1] + counts[1][1]) as f64 / n,
    ];
    let mut mi = 0.0f64;
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c > 0 {
                let pxy = (c as f64) / n;
                mi += pxy * (pxy / (px[i] * py[j])).log2();
            }
        }
    }
    // Miller-Madow correction for 2x2 table: (2-1)*(2-1) / (2 * n * ln 2)
    let bias = 1.0 / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_u128_mul_and_inv_mod_p4() {
        let p: u64 = 67_108_859; // 26-bit prime
        let p4: u128 = (p as u128).pow(4);
        assert!(p4 < (1u128 << 112));
        let mut rng = SplitMix64::new(12345);
        for _ in 0..500 {
            let a = rng.gen_range_u128(p4);
            let b = rng.gen_range_u128(p4);
            // Distributivity & commutativity
            assert_eq!(mul_mod_u128(a, b, p4), mul_mod_u128(b, a, p4));
            let c = rng.gen_range_u128(p4);
            let lhs = mul_mod_u128(a, add_mod_u128(b, c, p4), p4);
            let rhs = add_mod_u128(mul_mod_u128(a, b, p4), mul_mod_u128(a, c, p4), p4);
            assert_eq!(lhs, rhs);
            if !a.is_multiple_of(p as u128) {
                let inv = inv_mod_u128(a, p4).unwrap();
                assert_eq!(mul_mod_u128(a, inv, p4), 1);
            } else {
                assert!(inv_mod_u128(a, p4).is_none());
            }
        }
    }

    #[test]
    fn test_rcb_complete_addition_and_formal_log_p4() {
        let curves = generate_anomalous_corpus(&[12, 16, 20], 999);
        let mut rng = SplitMix64::new(777);
        for (curve, g, _disc) in curves {
            let cp = CurvePadic::new(curve.p, 4, curve.a as u128, curve.b as u128);
            let g_lift = cp.hensel_lift_point(g, g.x as u128);
            assert!(cp.is_valid_point(g_lift));
            // Check complete addition on doubling, inverse, identity, and kernel pairs
            let g2 = cp.add(g_lift, g_lift, None);
            assert!(cp.is_valid_point(g2));
            let neg_g = cp.neg(g_lift);
            let zero = cp.add(g_lift, neg_g, None);
            assert!(cp.proj_eq(zero, ProjPointPadic::infinity()));
            let p_val = curve.p as u128;
            let p3 = p_val * p_val * p_val;
            for _ in 0..50 {
                let z1 = (1 + rng.gen_range_u128(p3 - 1)) * p_val;
                let z2 = (1 + rng.gen_range_u128(p3 - 1)) * p_val;
                let k1 = cp.kernel_point_from_z(z1);
                let k2 = cp.kernel_point_from_z(z2);
                let ksum = cp.add(k1, k2, None);
                assert!(cp.in_kernel_e1(ksum));
                // General-Weierstrass isomorphic formal log additivity & formal group law
                let z1_g = cp.uniformizer_general_iso(k1);
                let z2_g = cp.uniformizer_general_iso(k2);
                let zs_g = cp.uniformizer_general_iso(ksum);
                assert_eq!(zs_g, cp.formal_group_law_general_iso(z1_g, z2_g));
                let l1 = cp.formal_log_general_iso(z1_g);
                let l2 = cp.formal_log_general_iso(z2_g);
                let ls = cp.formal_log_general_iso(zs_g);
                assert_eq!(ls, add_mod_u128(l1, l2, cp.modulus));
                // Matches short Weierstrass formal log!
                assert_eq!(ls, cp.formal_log_short(ksum, None));
            }
        }
    }

    #[test]
    fn test_point_counting_parity_with_legendre() {
        let ord = generate_ordinary_corpus(&[12, 12, 13], 555);
        for (c, _g) in ord {
            assert_eq!(c.order, count_points_legendre(c.p, c.a, c.b));
            assert_ne!(c.order, c.p);
            assert!(is_prime_u64(c.order));
        }
    }

    #[test]
    fn test_anomalous_smart_and_ordinary_zero_offset() {
        let anom = generate_anomalous_corpus(&[14, 18], 101);
        let mut rng = SplitMix64::new(202);
        for (c, g, _) in anom {
            let k = 2 + rng.gen_range(c.order - 3);
            let q = c.mul(k, g, None);
            let (cp, g_lift, _, _) = build_noncanonical_lift(c, g, 2);
            for lift_c in 0..5u128 {
                let q_lift = cp.hensel_lift_point(q, (q.x as u128) + lift_c * (c.p as u128));
                let r = padic_formal_log_quotient(&cp, c.order, g_lift, q_lift, None) as u64;
                assert_eq!(r, k);
            }
        }
        let ord = generate_ordinary_corpus(&[12, 14], 303);
        for (c, g) in ord {
            let k = 2 + rng.gen_range(c.order - 3);
            let q = c.mul(k, g, None);
            let (cp, g_lift, _, _) = build_noncanonical_lift(c, g, 4);
            let q_zero = cp.mul(k, g_lift, None);
            let r = padic_formal_log_quotient(&cp, c.order, g_lift, q_zero, None);
            let k_rec = lift_residue_to_scalar(c, g, q, (r % (c.p as u128)) as u64).unwrap();
            assert_eq!(k_rec, k);
        }
    }

    #[test]
    fn test_cold_vs_lifted_rho_parity() {
        let ord = generate_ordinary_corpus(&[12], 404);
        let (c, g) = ord[0];
        let k = 1234u64 % (c.order - 2) + 1;
        let q = c.mul(k, g, None);
        let r_fp = pollard_rho_w16_neg_fp(c, g, q, 8888);
        let r_p2 = pollard_rho_w16_neg_padic(c, g, q, 8888);
        assert!(r_fp.verified && r_p2.verified);
        assert_eq!(r_fp.k_rec, k);
        assert_eq!(r_p2.k_rec, k);
        assert_eq!(r_fp.steps, r_p2.steps);
        assert!(r_p2.ops.ops30() > 4 * r_fp.ops.ops30());
    }
}
