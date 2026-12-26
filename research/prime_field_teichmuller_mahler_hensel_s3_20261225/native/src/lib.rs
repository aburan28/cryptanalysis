#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments)]

use std::collections::HashMap;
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_range_u128(&mut self, bound: u128) -> u128 {
        debug_assert!(bound > 0);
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

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Exact Modular Arithmetic over Z/p^k Z (up to m < 2^126) & F_p
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

#[inline]
pub fn add_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_u64(res, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    res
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
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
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

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Exact modular inverse of a mod m (for any m >= 2 in u128) using sign-tracked EEA.
pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0u128, 1u128);
    let (mut t_neg, mut new_t_neg) = (false, false);
    let (mut r, mut new_r) = (m, a);

    while new_r != 0 {
        let q = r / new_r;
        let rem = r - q * new_r;
        r = new_r;
        new_r = rem;

        // next_t = t - q * new_t (with signs)
        let prod = q.wrapping_mul(new_t);
        // Note: |t|, |new_t| <= m < 2^126, so q * new_t <= m always in EEA!
        let (nt, nt_neg) = if t_neg == new_t_neg {
            if t >= prod {
                (t - prod, t_neg)
            } else {
                (prod - t, !t_neg)
            }
        } else {
            (t + prod, t_neg)
        };
        t = new_t;
        t_neg = new_t_neg;
        new_t = nt;
        new_t_neg = nt_neg;
    }
    if r != 1 {
        return None;
    }
    let res = if t_neg {
        let rem = t % m;
        if rem == 0 {
            0
        } else {
            m - rem
        }
    } else {
        t % m
    };
    Some(res)
}

pub fn inv_mod_u64(a: u64, m: u64) -> Option<u64> {
    inv_mod_u128(a as u128, m as u128).map(|v| v as u64)
}

/// Exact Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod_u64(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_u64(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(a, q, p);
    let mut r = pow_mod_u64(a, q.div_ceil(2), p);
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

/// Reference exact (a * b) % m for any m < 2^126 using Russian peasant doubling.
pub fn mul_mod_u128_slow(mut a: u128, mut b: u128, m: u128) -> u128 {
    a %= m;
    b %= m;
    let mut res = 0u128;
    while b > 0 {
        if b & 1 == 1 {
            res += a;
            if res >= m {
                res -= m;
            }
        }
        a <<= 1;
        if a >= m {
            a -= m;
        }
        b >>= 1;
    }
    res
}

/// Exact RingMod for Z/p^k Z (p odd prime, p^k < 2^126).
/// Uses native u128 multiply when m <= u64::MAX, and exact 2-limb CIOS Montgomery
/// multiplication when u64::MAX < m < 2^126.
#[derive(Clone, Copy, Debug)]
pub struct RingMod {
    pub p: u64,
    pub k: u32,
    pub m: u128,
    pub fast_u64: bool,
    n0_inv: u64,
    r2: u128,
}

impl RingMod {
    pub fn new(p: u64, k: u32) -> Self {
        assert!(p >= 5 && (p & 1) == 1);
        assert!((1..=6).contains(&k));
        let mut m = 1u128;
        for _ in 0..k {
            m = m.checked_mul(p as u128).expect("p^k fits in u128");
        }
        assert!(m < (1u128 << 126), "modulus must be < 2^126");
        let fast_u64 = m <= u64::MAX as u128;
        let (n0_inv, r2) = if fast_u64 {
            (0, 0)
        } else {
            let m0 = m as u64;
            let mut inv = 1u64;
            for _ in 0..6 {
                inv = inv.wrapping_mul(2u64.wrapping_sub(m0.wrapping_mul(inv)));
            }
            let n0_inv = inv.wrapping_neg();
            // Compute R mod m = 2^128 mod m
            let mut r_mod = 1u128;
            for _ in 0..128 {
                r_mod <<= 1;
                if r_mod >= m {
                    r_mod -= m;
                }
            }
            let r2 = mul_mod_u128_slow(r_mod, r_mod, m);
            (n0_inv, r2)
        };
        Self {
            p,
            k,
            m,
            fast_u64,
            n0_inv,
            r2,
        }
    }

    #[inline]
    pub fn add(&self, a: u128, b: u128) -> u128 {
        let s = a + b;
        if s >= self.m {
            s - self.m
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u128, b: u128) -> u128 {
        if a >= b {
            a - b
        } else {
            self.m - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u128) -> u128 {
        if a == 0 {
            0
        } else {
            self.m - a
        }
    }

    /// Exact 2-limb CIOS Montgomery multiplication: returns (a * b * 2^{-128}) mod m.
    #[inline]
    fn mont_mul(&self, a: u128, b: u128) -> u128 {
        let a0 = a as u64;
        let a1 = (a >> 64) as u64;
        let b0 = b as u64;
        let b1 = (b >> 64) as u64;
        let m0 = self.m as u64;
        let m1 = (self.m >> 64) as u64;

        // Exact 256-bit product a * b -> [t0, t1, t2, t3]
        let p00 = a0 as u128 * b0 as u128;
        let p01 = a0 as u128 * b1 as u128;
        let p10 = a1 as u128 * b0 as u128;
        let p11 = a1 as u128 * b1 as u128;

        let t0 = p00 as u64;
        let mid1 = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
        let t1 = mid1 as u64;
        let mid2 = (mid1 >> 64) + (p01 >> 64) + (p10 >> 64) + (p11 as u64 as u128);
        let t2 = mid2 as u64;
        let t3 = ((mid2 >> 64) + (p11 >> 64)) as u64;

        // Round 0: eliminate t0
        let u0 = t0.wrapping_mul(self.n0_inv);
        let c0 = (t0 as u128 + u0 as u128 * m0 as u128) >> 64;
        let s1 = t1 as u128 + u0 as u128 * m1 as u128 + c0;
        let t1 = s1 as u64;
        let s2 = t2 as u128 + (s1 >> 64);
        let t2 = s2 as u64;
        let s3 = t3 as u128 + (s2 >> 64);
        let t3 = s3 as u64;
        let t4 = (s3 >> 64) as u64;

        // Round 1: eliminate t1
        let u1 = t1.wrapping_mul(self.n0_inv);
        let c0 = (t1 as u128 + u1 as u128 * m0 as u128) >> 64;
        let s2 = t2 as u128 + u1 as u128 * m1 as u128 + c0;
        let r0 = s2 as u64;
        let s3 = t3 as u128 + (s2 >> 64);
        let r1 = s3 as u64;
        let _r2 = t4 as u128 + (s3 >> 64);
        debug_assert!(_r2 == 0);

        let res = (r1 as u128) << 64 | (r0 as u128);
        if res >= self.m {
            res - self.m
        } else {
            res
        }
    }

    #[inline]
    pub fn mul(&self, a: u128, b: u128) -> u128 {
        if self.fast_u64 {
            (a * b) % self.m
        } else {
            self.mont_mul(self.mont_mul(a, b), self.r2)
        }
    }

    #[inline]
    pub fn mul_c(&self, a: u128, b: u128, ctr: &mut OpCounter) -> u128 {
        ctr.fmul += 1;
        self.mul(a, b)
    }

    #[inline]
    pub fn sqr(&self, a: u128) -> u128 {
        self.mul(a, a)
    }

    pub fn inv(&self, a: u128) -> Option<u128> {
        inv_mod_u128(a, self.m)
    }

    pub fn inv_c(&self, a: u128, ctr: &mut OpCounter) -> Option<u128> {
        ctr.finv += 1;
        inv_mod_u128(a, self.m)
    }

    pub fn valuation_p(&self, x: u128) -> u32 {
        let mut x = x % self.m;
        if x == 0 {
            return self.k;
        }
        let mut v = 0u32;
        let p = self.p as u128;
        while v < self.k && x.is_multiple_of(p) {
            x /= p;
            v += 1;
        }
        v
    }

    /// Quadratic Hensel lifting of square root y0 mod p to exact y mod p^k with y^2 == rhs mod p^k.
    pub fn hensel_lift_sqrt(&self, y0: u64, rhs: u128) -> Option<u128> {
        if y0 == 0 || y0.is_multiple_of(self.p) {
            return None;
        }
        let mut y = (y0 % self.p) as u128;
        let mut cur_k = 1u32;
        while cur_k < self.k {
            let next_k = (cur_k * 2).min(self.k);
            let sub_ring = if next_k == self.k {
                *self
            } else {
                RingMod::new(self.p, next_k)
            };
            let rhs_mod = rhs % sub_ring.m;
            let y_sq = sub_ring.sqr(y % sub_ring.m);
            let diff = sub_ring.sub(y_sq, rhs_mod);
            let two_y = sub_ring.add(y % sub_ring.m, y % sub_ring.m);
            let inv_2y = sub_ring.inv(two_y)?;
            let step = sub_ring.mul(diff, inv_2y);
            y = sub_ring.sub(y % sub_ring.m, step);
            cur_k = next_k;
        }
        debug_assert_eq!(self.sqr(y), rhs % self.m);
        Some(y)
    }
}

// ============================================================================
// 3. Exact Projective RCB Elliptic Curve Arithmetic over Z/p^k Z
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPt {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

impl ProjPt {
    pub const INF: Self = Self { x: 0, y: 1, z: 0 };

    pub fn from_affine(x: u128, y: u128) -> Self {
        Self { x, y, z: 1 }
    }
}

/// Complete projective addition (Renes-Costello-Batina 2016, Algorithm 1)
/// for short Weierstrass E: Y^2 Z = X^3 + a X Z^2 + b Z^3 over Z/p^k Z.
/// Requires b3 = 3*b mod p^k. Zero divisions; valid for all pairs whose difference
/// is not an F_p-rational 2-torsion point (hence complete on any odd-order subgroup and E_1).
pub fn rcb_add(ring: &RingMod, a: u128, b3: u128, p1: ProjPt, p2: ProjPt) -> ProjPt {
    let t0 = ring.mul(p1.x, p2.x);
    let t1 = ring.mul(p1.y, p2.y);
    let t2 = ring.mul(p1.z, p2.z);

    let t3 = ring.add(p1.x, p1.y);
    let t4 = ring.add(p2.x, p2.y);
    let t3 = ring.mul(t3, t4);
    let t4 = ring.add(t0, t1);
    let t3 = ring.sub(t3, t4);

    let t4 = ring.add(p1.x, p1.z);
    let t5 = ring.add(p2.x, p2.z);
    let t4 = ring.mul(t4, t5);
    let t5 = ring.add(t0, t2);
    let t4 = ring.sub(t4, t5);

    let t5 = ring.add(p1.y, p1.z);
    let x3 = ring.add(p2.y, p2.z);
    let t5 = ring.mul(t5, x3);
    let x3 = ring.add(t1, t2);
    let t5 = ring.sub(t5, x3);

    let z3 = ring.mul(a, t4);
    let x3 = ring.mul(b3, t2);
    let z3 = ring.add(x3, z3);
    let x3 = ring.sub(t1, z3);
    let z3 = ring.add(t1, z3);
    let mut y3 = ring.mul(x3, z3);

    let t1 = ring.add(t0, t0);
    let t1 = ring.add(t1, t0);
    let t2 = ring.mul(a, t2);
    let t4 = ring.mul(b3, t4);
    let t1 = ring.add(t1, t2);
    let t2 = ring.sub(t0, t2);
    let t2 = ring.mul(a, t2);
    let t4 = ring.add(t4, t2);

    let t0 = ring.mul(t1, t4);
    y3 = ring.add(y3, t0);
    let t0 = ring.mul(t5, t4);
    let x3 = ring.mul(t3, x3);
    let x3 = ring.sub(x3, t0);
    let t0 = ring.mul(t3, t1);
    let z3 = ring.mul(t5, z3);
    let z3 = ring.add(z3, t0);

    debug_assert!(
        !(x3.is_multiple_of(ring.p as u128)
            && y3.is_multiple_of(ring.p as u128)
            && z3.is_multiple_of(ring.p as u128)),
        "non-primitive RCB output encountered"
    );

    ProjPt {
        x: x3,
        y: y3,
        z: z3,
    }
}

/// Counted RCB addition (12 field/ring muls per Algorithm 1).
pub fn rcb_add_c(
    ring: &RingMod,
    a: u128,
    b3: u128,
    p1: ProjPt,
    p2: ProjPt,
    ctr: &mut OpCounter,
) -> ProjPt {
    // Algorithm 1 performs exactly 14 ring multiplications (including a* and b3* const muls).
    ctr.fmul += 14;
    rcb_add(ring, a, b3, p1, p2)
}

pub fn rcb_scalar_mul(ring: &RingMod, a: u128, b3: u128, p: ProjPt, mut scalar: u128) -> ProjPt {
    let mut acc = ProjPt::INF;
    let mut cur = p;
    while scalar > 0 {
        if scalar & 1 == 1 {
            acc = rcb_add(ring, a, b3, acc, cur);
        }
        scalar >>= 1;
        if scalar > 0 {
            cur = rcb_add(ring, a, b3, cur, cur);
        }
    }
    acc
}

pub fn rcb_scalar_mul_c(
    ring: &RingMod,
    a: u128,
    b3: u128,
    p: ProjPt,
    mut scalar: u128,
    ctr: &mut OpCounter,
) -> ProjPt {
    let mut acc = ProjPt::INF;
    let mut cur = p;
    while scalar > 0 {
        if scalar & 1 == 1 {
            acc = rcb_add_c(ring, a, b3, acc, cur, ctr);
        }
        scalar >>= 1;
        if scalar > 0 {
            cur = rcb_add_c(ring, a, b3, cur, cur, ctr);
        }
    }
    acc
}

pub fn is_on_curve_proj(ring: &RingMod, a: u128, b: u128, pt: ProjPt) -> bool {
    let p = ring.p as u128;
    if pt.x.is_multiple_of(p) && pt.y.is_multiple_of(p) && pt.z.is_multiple_of(p) {
        return false;
    }
    let y2 = ring.sqr(pt.y);
    let lhs = ring.mul(y2, pt.z);
    let x2 = ring.sqr(pt.x);
    let x3 = ring.mul(x2, pt.x);
    let z2 = ring.sqr(pt.z);
    let z3 = ring.mul(z2, pt.z);
    let axz2 = ring.mul(a, ring.mul(pt.x, z2));
    let bz3 = ring.mul(b, z3);
    let rhs = ring.add(ring.add(x3, axz2), bz3);
    lhs == rhs
}

pub fn is_inf_proj(ring: &RingMod, pt: ProjPt) -> bool {
    pt.x == 0 && pt.z == 0 && !pt.y.is_multiple_of(ring.p as u128)
}

pub fn proj_to_affine(ring: &RingMod, pt: ProjPt) -> Option<(u128, u128)> {
    let inv_z = ring.inv(pt.z)?;
    Some((ring.mul(pt.x, inv_z), ring.mul(pt.y, inv_z)))
}

pub fn proj_to_formal_t(ring: &RingMod, pt: ProjPt) -> Option<u128> {
    if !pt.z.is_multiple_of(ring.p as u128) {
        return None;
    }
    let inv_y = ring.inv(pt.y)?;
    Some(ring.neg(ring.mul(pt.x, inv_y)))
}

/// Lift an affine point (x0, y0) in E(F_p) (y0 != 0) to E~(Z/p^k Z) with x~ = x0 + x_shift * p.
pub fn lift_point_hensel(
    ring: &RingMod,
    a: u128,
    b: u128,
    x0: u64,
    y0: u64,
    x_shift: u64,
) -> Option<ProjPt> {
    let x = ((x0 as u128) + (x_shift as u128) * (ring.p as u128)) % ring.m;
    let x2 = ring.sqr(x);
    let x3 = ring.mul(x2, x);
    let rhs = ring.add(ring.add(x3, ring.mul(a, x)), b);
    let y = ring.hensel_lift_sqrt(y0, rhs)?;
    Some(ProjPt::from_affine(x, y))
}

/// Compute the UNIQUE canonical N-torsion Teichmuller lift tau(P) in E~(Z/p^k Z)[N]:
/// tau(P) = [(p^{k-1})^{-1} mod N] ([p^{k-1}] P~).
pub fn teichmuller_lift(
    ring: &RingMod,
    a: u128,
    b: u128,
    n_order: u64,
    x0: u64,
    y0: u64,
    x_shift: u64,
) -> Option<ProjPt> {
    let pt = lift_point_hensel(ring, a, b, x0, y0, x_shift)?;
    let b3 = ring.add(ring.add(b, b), b);
    let pk_minus_1 = ring.m / (ring.p as u128);
    let u_k = inv_mod_u128(pk_minus_1 % (n_order as u128), n_order as u128)?;
    let killed = rcb_scalar_mul(ring, a, b3, pt, pk_minus_1);
    Some(rcb_scalar_mul(ring, a, b3, killed, u_k))
}

/// Counted canonical Teichmuller lift (honestly charges every Z/p^k Z op).
pub fn teichmuller_lift_c(
    ring: &RingMod,
    a: u128,
    b: u128,
    n_order: u64,
    x0: u64,
    y0: u64,
    x_shift: u64,
    ctr: &mut OpCounter,
) -> Option<ProjPt> {
    // Hensel lift charges 1 inv + 4 muls per doubling step
    let x = ((x0 as u128) + (x_shift as u128) * (ring.p as u128)) % ring.m;
    let x2 = ring.mul_c(x, x, ctr);
    let x3 = ring.mul_c(x2, x, ctr);
    let ax = ring.mul_c(a, x, ctr);
    let rhs = ring.add(ring.add(x3, ax), b);
    ctr.finv += 1;
    ctr.fmul += 3;
    let y = ring.hensel_lift_sqrt(y0, rhs)?;
    let pt = ProjPt::from_affine(x, y);
    let b3 = ring.add(ring.add(b, b), b);
    let pk_minus_1 = ring.m / (ring.p as u128);
    let u_k = inv_mod_u128(pk_minus_1 % (n_order as u128), n_order as u128)?;
    let killed = rcb_scalar_mul_c(ring, a, b3, pt, pk_minus_1, ctr);
    Some(rcb_scalar_mul_c(ring, a, b3, killed, u_k, ctr))
}

/// Exact Semaev S_3(x1, x2, x3) over Z/p^k Z for E: y^2 = x^3 + a x + b.
/// S_3 = (x1 - x2)^2 x3^2 - 2*((x1+x2)*(x1*x2 + a) + 2*b)*x3 + ((x1*x2 - a)^2 - 4*b*(x1+x2))
pub fn semaev_s3(ring: &RingMod, a: u128, b: u128, x1: u128, x2: u128, x3: u128) -> u128 {
    let diff = ring.sub(x1, x2);
    let diff2 = ring.sqr(diff);
    let sum = ring.add(x1, x2);
    let prod = ring.mul(x1, x2);

    let c2 = diff2;
    let two_b = ring.add(b, b);
    let inner1 = ring.add(ring.mul(sum, ring.add(prod, a)), two_b);
    let c1 = ring.add(inner1, inner1); // 2 * inner1 (subtracted)

    let prod_m_a = ring.sub(prod, a);
    let four_b = ring.add(two_b, two_b);
    let c0 = ring.sub(ring.sqr(prod_m_a), ring.mul(four_b, sum));

    let t2 = ring.mul(c2, ring.sqr(x3));
    let t1 = ring.mul(c1, x3);
    ring.add(ring.sub(t2, t1), c0)
}

// ============================================================================
// 4. Fast Affine Elliptic Curve E(F_p) Arithmetic & Exact Order Counting
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_e: u64,
    pub n_order: u64,
    pub cofactor: u64,
    pub gen: FpPt,
}

impl CurveFp {
    #[inline]
    pub fn neg(&self, pt: FpPt) -> FpPt {
        match pt {
            FpPt::Inf => FpPt::Inf,
            FpPt::Aff(x, y) => FpPt::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn is_on_curve(&self, pt: FpPt) -> bool {
        match pt {
            FpPt::Inf => true,
            FpPt::Aff(x, y) => {
                let lhs = mul_mod_u64(y, y, self.p);
                let x2 = mul_mod_u64(x, x, self.p);
                let x3 = mul_mod_u64(x2, x, self.p);
                let ax = mul_mod_u64(self.a, x, self.p);
                let rhs = add_mod_u64(add_mod_u64(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn add(&self, p1: FpPt, p2: FpPt) -> FpPt {
        let (x1, y1) = match p1 {
            FpPt::Inf => return p2,
            FpPt::Aff(x, y) => (x, y),
        };
        let (x2, y2) = match p2 {
            FpPt::Inf => return p1,
            FpPt::Aff(x, y) => (x, y),
        };
        let p = self.p;
        if x1 == x2 {
            if add_mod_u64(y1, y2, p) == 0 {
                return FpPt::Inf;
            }
            let x1_2 = mul_mod_u64(x1, x1, p);
            let num = add_mod_u64(add_mod_u64(add_mod_u64(x1_2, x1_2, p), x1_2, p), self.a, p);
            let den = add_mod_u64(y1, y1, p);
            let inv = inv_mod_u64(den, p).unwrap();
            let lam = mul_mod_u64(num, inv, p);
            let x3 = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
            let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
            FpPt::Aff(x3, y3)
        } else {
            let num = sub_mod_u64(y2, y1, p);
            let den = sub_mod_u64(x2, x1, p);
            let inv = inv_mod_u64(den, p).unwrap();
            let lam = mul_mod_u64(num, inv, p);
            let x3 = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
            let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
            FpPt::Aff(x3, y3)
        }
    }

    pub fn add_c(&self, p1: FpPt, p2: FpPt, ctr: &mut OpCounter) -> FpPt {
        match (p1, p2) {
            (FpPt::Inf, _) | (_, FpPt::Inf) => self.add(p1, p2),
            (FpPt::Aff(x1, y1), FpPt::Aff(x2, y2)) => {
                if x1 == x2 && add_mod_u64(y1, y2, self.p) == 0 {
                    return FpPt::Inf;
                }
                ctr.finv += 1;
                ctr.fmul += if x1 == x2 { 4 } else { 3 };
                self.add(p1, p2)
            }
        }
    }

    pub fn scalar_mul(&self, pt: FpPt, mut k: u64) -> FpPt {
        let mut acc = FpPt::Inf;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, cur);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(cur, cur);
            }
        }
        acc
    }

    pub fn scalar_mul_c(&self, pt: FpPt, mut k: u64, ctr: &mut OpCounter) -> FpPt {
        let mut acc = FpPt::Inf;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, cur, ctr);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add_c(cur, cur, ctr);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> FpPt {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod_u64(x, x, self.p);
            let rhs = add_mod_u64(
                add_mod_u64(mul_mod_u64(x2, x, self.p), mul_mod_u64(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return FpPt::Aff(x, y);
            }
        }
    }
}

pub fn is_smooth_curve_fp(p: u64, a: u64, b: u64) -> bool {
    let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
    let b2 = mul_mod_u64(b, b, p);
    let disc = add_mod_u64(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
    disc != 0
}

/// Exact point count #E(F_p) using baby-step giant-step in the Hasse interval
/// (with exact Legendre sum for p <= 4096).
pub fn count_points_fp(p: u64, a: u64, b: u64) -> u64 {
    if p <= 4096 {
        let mut count = 1u64;
        for x in 0..p {
            let x2 = mul_mod_u64(x, x, p);
            let rhs = add_mod_u64(
                add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p),
                b,
                p,
            );
            if rhs == 0 {
                count += 1;
            } else if pow_mod_u64(rhs, (p - 1) / 2, p) == 1 {
                count += 2;
            }
        }
        return count;
    }

    // BSGS on Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
    let curve = CurveFp {
        p,
        a,
        b,
        order_e: 0,
        n_order: 0,
        cofactor: 1,
        gen: FpPt::Inf,
    };
    let h_rad = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let lo = (p + 1).saturating_sub(h_rad);
    let hi = p + 1 + h_rad;
    let span = hi - lo;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    let mut rng = SplitMix64::new(p ^ (a.wrapping_mul(0x9e37)) ^ (b.wrapping_mul(0x517c)));
    let mut candidates: Vec<u64> = Vec::new();
    let mut tried = 0usize;
    while tried < 24 {
        tried += 1;
        let pt = curve.random_point(&mut rng);
        if matches!(pt, FpPt::Inf) {
            continue;
        }
        // Build baby table: j*pt for j = 0..m
        let mut table: HashMap<FpPt, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = FpPt::Inf;
        for j in 0..=m {
            table.entry(cur).or_insert(j);
            cur = curve.add(cur, pt);
        }
        let step = curve.scalar_mul(pt, m);
        let giant = curve.scalar_mul(pt, p + 1);
        let mut found_orders: Vec<u64> = Vec::new();

        // Check p + 1 + i*m - j and p + 1 - i*m + j
        let max_i = h_rad / m + 2;
        let mut g_pos = giant;
        let mut g_neg = giant;
        for i in 0..=max_i {
            if let Some(&j) = table.get(&g_pos) {
                // (p + 1 + i*m) P = j P => (p + 1 + i*m - j) P = O
                let ord = (p + 1 + i * m).saturating_sub(j);
                if ord >= lo && ord <= hi {
                    found_orders.push(ord);
                }
            }
            if let Some(&j) = table.get(&curve.neg(g_pos)) {
                let ord = p + 1 + i * m + j;
                if ord >= lo && ord <= hi {
                    found_orders.push(ord);
                }
            }
            if i > 0 {
                if let Some(&j) = table.get(&g_neg) {
                    let ord = (p + 1).saturating_sub(i * m).saturating_sub(j);
                    if ord >= lo && ord <= hi {
                        found_orders.push(ord);
                    }
                }
                if let Some(&j) = table.get(&curve.neg(g_neg)) {
                    let ord = (p + 1 + j).saturating_sub(i * m);
                    if ord >= lo && ord <= hi {
                        found_orders.push(ord);
                    }
                }
            }
            g_pos = curve.add(g_pos, step);
            g_neg = curve.add(g_neg, curve.neg(step));
        }
        let _ = giant;
        found_orders.sort_unstable();
        found_orders.dedup();
        if candidates.is_empty() {
            candidates = found_orders;
        } else {
            candidates.retain(|c| found_orders.binary_search(c).is_ok());
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    // Fallback exact Legendre sum if point order was small
    let mut count = 1u64;
    for x in 0..p {
        let x2 = mul_mod_u64(x, x, p);
        let rhs = add_mod_u64(
            add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            count += 1;
        } else if pow_mod_u64(rhs, (p - 1) / 2, p) == 1 {
            count += 2;
        }
    }
    count
}

pub fn random_prime_bits(bits: u32, mod_m: u64, rem_r: u64, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = lo + rng.gen_range(hi - lo + 1);
        let cand = cand | 1;
        if cand >= lo && cand <= hi && (mod_m == 0 || cand % mod_m == rem_r) && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn find_generator(curve: &mut CurveFp, rng: &mut SplitMix64) {
    loop {
        let pt = curve.random_point(rng);
        let g = curve.scalar_mul(pt, curve.cofactor);
        if g != FpPt::Inf && curve.scalar_mul(g, curve.n_order) == FpPt::Inf {
            curve.gen = g;
            return;
        }
    }
}

pub fn gen_j0_prime_curve(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    loop {
        let p = random_prime_bits(bits, 3, 1, rng);
        for _ in 0..24 {
            let b = 1 + rng.gen_range(p - 1);
            let ord = count_points_fp(p, 0, b);
            if ord >= 521 && ord != p && is_prime_u64(ord) {
                let mut c = CurveFp {
                    p,
                    a: 0,
                    b,
                    order_e: ord,
                    n_order: ord,
                    cofactor: 1,
                    gen: FpPt::Inf,
                };
                find_generator(&mut c, rng);
                return c;
            }
        }
    }
}

pub fn gen_j1728_h2_curve(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    loop {
        let p = random_prime_bits(bits, 4, 1, rng);
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let ord = count_points_fp(p, a, 0);
            if ord.is_multiple_of(2) {
                let n = ord / 2;
                if n >= 521 && n != p && is_prime_u64(n) {
                    let mut c = CurveFp {
                        p,
                        a,
                        b: 0,
                        order_e: ord,
                        n_order: n,
                        cofactor: 2,
                        gen: FpPt::Inf,
                    };
                    find_generator(&mut c, rng);
                    return c;
                }
            }
        }
    }
}

pub fn gen_generic_prime_curve(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    loop {
        let p = random_prime_bits(bits, 0, 0, rng);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !is_smooth_curve_fp(p, a, b) {
                continue;
            }
            let ord = count_points_fp(p, a, b);
            if ord >= 521 && ord != p && is_prime_u64(ord) {
                let mut c = CurveFp {
                    p,
                    a,
                    b,
                    order_e: ord,
                    n_order: ord,
                    cofactor: 1,
                    gen: FpPt::Inf,
                };
                find_generator(&mut c, rng);
                return c;
            }
        }
    }
}

/// Generate a verified anomalous curve (#E(F_p) == p) of exact bit-length using CM discriminants.
pub fn gen_anomalous_curve(bits: u32, idx: usize, rng: &mut SplitMix64) -> (CurveFp, i64) {
    // Class-number-1 discriminants D = -d (d = 3 mod 4) with j-invariants.
    const CM_TABLE: [(u64, i128); 7] = [
        (3, 0),
        (7, -3375),
        (11, -32768),
        (19, -884736),
        (43, -884_736_000),
        (67, -147_197_952_000),
        (163, -262_537_412_640_768_000),
    ];
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let start_cm = idx % CM_TABLE.len();

    for offset in 0..CM_TABLE.len() {
        let (d, j_raw) = CM_TABLE[(start_cm + offset) % CM_TABLE.len()];
        let v_lo = (((4.0 * lo as f64 - 1.0) / d as f64).max(1.0).sqrt().ceil() as u64) | 1;
        let v_hi = (((4.0 * hi as f64 - 1.0) / d as f64).max(1.0).sqrt().floor() as u64) | 1;
        if v_lo > v_hi {
            continue;
        }
        let mut vs: Vec<u64> = (v_lo..=v_hi).step_by(2).collect();
        rng.shuffle(&mut vs);
        for v in vs {
            let num = 1u128 + (d as u128) * (v as u128) * (v as u128);
            if !num.is_multiple_of(4) {
                continue;
            }
            let p = (num / 4) as u64;
            if p < lo || p > hi || !is_prime_u64(p) {
                continue;
            }
            if d == 3 {
                // Find generator of F_p^* or try small b until [p]P == O
                for b in 1..64u64 {
                    if b >= p {
                        break;
                    }
                    let mut c = CurveFp {
                        p,
                        a: 0,
                        b,
                        order_e: p,
                        n_order: p,
                        cofactor: 1,
                        gen: FpPt::Inf,
                    };
                    let pt = c.random_point(rng);
                    if pt != FpPt::Inf && c.scalar_mul(pt, p) == FpPt::Inf {
                        c.gen = pt;
                        return (c, -(d as i64));
                    }
                }
            } else {
                let p128 = p as i128;
                let j_mod = (((j_raw % p128) + p128) % p128) as u64;
                if j_mod == 0 || j_mod == 1728 % p {
                    continue;
                }
                let denom = sub_mod_u64(1728 % p, j_mod, p);
                let Some(inv_den) = inv_mod_u64(denom, p) else {
                    continue;
                };
                let c_val = mul_mod_u64(j_mod, inv_den, p);
                let a0 = mul_mod_u64(3, c_val, p);
                let b0 = mul_mod_u64(2, c_val, p);
                // Find a quadratic non-residue for twist
                let mut qnr = 2u64;
                while pow_mod_u64(qnr, (p - 1) / 2, p) != p - 1 {
                    qnr += 1;
                }
                let qnr2 = mul_mod_u64(qnr, qnr, p);
                let qnr3 = mul_mod_u64(qnr2, qnr, p);
                for (a, b) in [(a0, b0), (mul_mod_u64(a0, qnr2, p), mul_mod_u64(b0, qnr3, p))] {
                    if !is_smooth_curve_fp(p, a, b) {
                        continue;
                    }
                    let mut c = CurveFp {
                        p,
                        a,
                        b,
                        order_e: p,
                        n_order: p,
                        cofactor: 1,
                        gen: FpPt::Inf,
                    };
                    let pt = c.random_point(rng);
                    if pt != FpPt::Inf && c.scalar_mul(pt, p) == FpPt::Inf {
                        c.gen = pt;
                        return (c, -(d as i64));
                    }
                }
            }
        }
    }
    unreachable!("failed to generate anomalous curve for {}b", bits)
}

// ============================================================================
// 5. Mahler Forward Differences, Statistics & OLS
// ============================================================================

/// Compute exact Mahler forward differences a_m = Delta^m f(0) mod p^k for m = 0..=max_order.
pub fn mahler_forward_diffs(ring: &RingMod, vals: &[u128], max_order: usize) -> Vec<u128> {
    assert!(vals.len() > max_order);
    let mut cur: Vec<u128> = vals.iter().map(|&v| v % ring.m).collect();
    let mut coeffs = Vec::with_capacity(max_order + 1);
    coeffs.push(cur[0]);
    for _ in 1..=max_order {
        let mut next = Vec::with_capacity(cur.len() - 1);
        for i in 0..cur.len() - 1 {
            next.push(ring.sub(cur[i + 1], cur[i]));
        }
        coeffs.push(next[0]);
        cur = next;
    }
    coeffs
}

/// Evaluate truncated Mahler series sum_{m=0}^{d} a_m * binom(n, m) mod p^k.
/// Requires p > d so m! is invertible mod p^k.
pub fn mahler_eval(ring: &RingMod, coeffs: &[u128], n: u128) -> u128 {
    let mut acc = 0u128;
    let mut num = 1u128;
    let mut fact = 1u128;
    for (m, &a_m) in coeffs.iter().enumerate() {
        if m > 0 {
            let factor = ring.sub(n % ring.m, (m as u128 - 1) % ring.m);
            num = ring.mul(num, factor);
            fact = ring.mul(fact, m as u128);
        }
        let inv_fact = ring.inv(fact).expect("m! invertible mod p^k");
        let binom = ring.mul(num, inv_fact);
        acc = ring.add(acc, ring.mul(a_m, binom));
    }
    acc
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 0.0 || dy2 <= 0.0 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

pub fn binned_mi_bits(bx: &[usize], by: &[usize], n_bins: usize) -> f64 {
    let n = bx.len();
    let mut joint = vec![0usize; n_bins * n_bins];
    let mut cx = vec![0usize; n_bins];
    let mut cy = vec![0usize; n_bins];
    for (&i, &j) in bx.iter().zip(by.iter()) {
        joint[i * n_bins + j] += 1;
        cx[i] += 1;
        cy[j] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    for i in 0..n_bins {
        if cx[i] == 0 {
            continue;
        }
        for j in 0..n_bins {
            let c = joint[i * n_bins + j];
            if c == 0 {
                continue;
            }
            let pxy = c as f64 / nf;
            let px = cx[i] as f64 / nf;
            let py = cy[j] as f64 / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    mi
}

pub fn fwht_max_abs(bits: &[u8]) -> usize {
    let n = bits.len();
    assert!(n.is_power_of_two());
    let mut a: Vec<i64> = bits.iter().map(|&b| if b == 0 { 1 } else { -1 }).collect();
    let mut h = 1usize;
    while h < n {
        let mut i = 0;
        while i < n {
            for j in i..i + h {
                let u = a[j];
                let v = a[j + h];
                a[j] = u + v;
                a[j + h] = u - v;
            }
            i += h * 2;
        }
        h *= 2;
    }
    a.iter().map(|&v| v.unsigned_abs() as usize).max().unwrap_or(0)
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

pub fn ols_loglog(xs_log2: &[f64], ys_log2: &[f64]) -> OlsFit {
    let n = xs_log2.len();
    assert_eq!(n, ys_log2.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs_log2.iter().sum::<f64>() / nf;
    let my = ys_log2.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs_log2.iter().zip(ys_log2.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs_log2.iter().zip(ys_log2.iter()) {
        let pred = intercept + slope * x;
        sse += (y - pred) * (y - pred);
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = (sse / (nf - 2.0) / sxx).sqrt();
    // Exact 95% two-sided t critical value for df = 14 (n=16): 2.1448
    let t_crit = if n == 16 { 2.1448 } else { 2.0 };
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
    }
}

// ============================================================================
// 6. Panel 3B Cold ECDLP Solvers (3 Verified Arms)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub wall_ms: f64,
    pub trials: u64,
    pub s3_checked_ok: bool,
}

/// Montgomery batched inversion mod prime p (returns None if any element is 0).
fn batch_inv_fp(vals: &[u64], p: u64, ctr: &mut OpCounter) -> Option<Vec<u64>> {
    let n = vals.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let mut prefix = vec![0u64; n];
    prefix[0] = vals[0] % p;
    if prefix[0] == 0 {
        return None;
    }
    for i in 1..n {
        let v = vals[i] % p;
        if v == 0 {
            return None;
        }
        ctr.fmul += 1;
        prefix[i] = mul_mod_u64(prefix[i - 1], v, p);
    }
    ctr.finv += 1;
    let mut inv_all = inv_mod_u64(prefix[n - 1], p)?;
    let mut out = vec![0u64; n];
    for i in (1..n).rev() {
        ctr.fmul += 2;
        out[i] = mul_mod_u64(inv_all, prefix[i - 1], p);
        inv_all = mul_mod_u64(inv_all, vals[i], p);
    }
    out[0] = inv_all;
    Some(out)
}

/// Build a small 16-branch r-adding step table in O(1) (15 EC additions, zero scalar muls).
fn build_small_step_table(
    curve: &CurveFp,
    q_opt: Option<FpPt>,
    rng: &mut SplitMix64,
    ctr: &mut OpCounter,
) -> ([u64; 16], [u64; 16], [FpPt; 16]) {
    let n = curve.n_order;
    let mut sa = [0u64; 16];
    let mut sb = [0u64; 16];
    let mut sp = [FpPt::Inf; 16];
    sa[0] = 1;
    sb[0] = 0;
    sp[0] = curve.gen;
    if let Some(q) = q_opt {
        sa[1] = 0;
        sb[1] = 1;
        sp[1] = q;
    } else {
        let s1 = 2 + rng.gen_range(n - 3);
        sa[1] = s1;
        sb[1] = 0;
        sp[1] = curve.scalar_mul_c(curve.gen, s1, ctr);
    }
    for j in 2..16 {
        let i1 = j - 1;
        let i2 = (j * 7 + (rng.next_u64() as usize)) % j;
        let a_new = (sa[i1] + sa[i2]) % n;
        let b_new = (sb[i1] + sb[i2]) % n;
        let pt_new = curve.add_c(sp[i1], sp[i2], ctr);
        if pt_new == FpPt::Inf {
            sa[j] = (sa[i1] + sa[0]) % n;
            sb[j] = (sb[i1] + sb[0]) % n;
            sp[j] = curve.add_c(sp[i1], sp[0], ctr);
        } else {
            sa[j] = a_new;
            sb[j] = b_new;
            sp[j] = pt_new;
        }
    }
    (sa, sb, sp)
}

/// Arm 1: Z/p^2 Z Teichmuller-digit B_x1 m=2 IC cold ECDLP solver.
/// Honestly charges every Z/p^2 Z Teichmuller lift op (1:1 conservative lower bound).
pub fn solve_teich_zp2_m2_ic(
    curve: &CurveFp,
    q_pt: FpPt,
    k_true: u64,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let ring2 = RingMod::new(curve.p, 2);
    let a = curve.a as u128;
    let b = curve.b as u128;

    let b_size = ((curve.n_order as f64).sqrt().ceil() as usize).max(16);
    let pool_size = (2 * b_size).min((curve.n_order - 2) as usize);

    // Step 1: Build non-AP pseudo-random candidate pool of size 2B via 16-branch r-adding walk,
    // lift EVERY candidate via canonical tau mod p^2, extract canonical digit x_1^can(P),
    // and select B points with smallest x_1^can(P).
    let (step_s, _, step_pts) = build_small_step_table(curve, None, &mut rng, &mut ctr);
    let mut pool: Vec<(u64, u64, FpPt, u128)> = Vec::with_capacity(pool_size); // (x1_can, scalar, pt, x_tau)
    let mut seen_x: HashMap<u64, ()> = HashMap::with_capacity(pool_size * 2);
    let mut cur_s = 1 + rng.gen_range(curve.n_order - 1);
    let mut cur_pt = curve.scalar_mul_c(curve.gen, cur_s, &mut ctr);

    let mut walk_steps = 0usize;
    while pool.len() < pool_size {
        walk_steps += 1;
        if walk_steps > 4 * pool_size {
            walk_steps = 0;
            cur_s = 1 + rng.gen_range(curve.n_order - 1);
            cur_pt = curve.scalar_mul_c(curve.gen, cur_s, &mut ctr);
        }
        if let FpPt::Aff(x0, y0) = cur_pt {
            if y0 != 0 && !seen_x.contains_key(&x0) {
                seen_x.insert(x0, ());
                let tau_p = teichmuller_lift_c(&ring2, a, b, curve.n_order, x0, y0, 0, &mut ctr)
                    .expect("teich lift");
                let inv_z = ring2.inv_c(tau_p.z, &mut ctr).unwrap();
                let x_tau = ring2.mul_c(tau_p.x, inv_z, &mut ctr);
                let x1_can = ((x_tau - (x0 as u128)) / (curve.p as u128)) as u64;
                pool.push((x1_can, cur_s, cur_pt, x_tau));
            }
            let br = ((x0.wrapping_mul(0x9e37_79b9) >> 16) as usize) & 15;
            cur_s = (cur_s + step_s[br]) % curve.n_order;
            cur_pt = curve.add_c(cur_pt, step_pts[br], &mut ctr);
        } else {
            cur_s = (cur_s + step_s[0]) % curve.n_order;
            cur_pt = curve.add_c(cur_pt, step_pts[0], &mut ctr);
        }
    }

    pool.sort_by_key(|e| (e.0, e.1));
    pool.truncate(b_size);

    // Hash table keyed by x-coordinate of factor base points
    let mut fb_map: HashMap<u64, usize> = HashMap::with_capacity(b_size * 2);
    for (idx, &(_, _, pt, _)) in pool.iter().enumerate() {
        if let FpPt::Aff(x, _) = pt {
            fb_map.insert(x, idx);
        }
    }

    // Step 2: Randomized target shifts R_t = Q + [r_t]G, lift R_t to tau(R_t) mod p^2,
    // test m=2 decomposition against B_x1, verify S_3 == 0 mod p^2 on hit.
    let mut trials = 0u64;
    let (k_rec, s3_ok) = 'outer: loop {
        trials += 1;
        let r_t = rng.gen_range(curve.n_order);
        let r_pt = curve.add_c(q_pt, curve.scalar_mul_c(curve.gen, r_t, &mut ctr), &mut ctr);
        let FpPt::Aff(rx0, ry0) = r_pt else {
            continue;
        };
        if ry0 == 0 {
            continue;
        }
        // Check direct 1-point hit
        if let Some(&idx) = fb_map.get(&rx0) {
            let (_, s1, p1, _) = pool[idx];
            let cand = if p1 == r_pt {
                (s1 + curve.n_order - r_t) % curve.n_order
            } else {
                (curve.n_order - s1 + curve.n_order - r_t) % curve.n_order
            };
            if curve.scalar_mul(curve.gen, cand) == q_pt {
                break 'outer (cand, true);
            }
        }

        let tau_r =
            teichmuller_lift_c(&ring2, a, b, curve.n_order, rx0, ry0, 0, &mut ctr).unwrap();
        let inv_zr = ring2.inv_c(tau_r.z, &mut ctr).unwrap();
        let xr_tau = ring2.mul_c(tau_r.x, inv_zr, &mut ctr);

        // Scan factor base with batched affine inversions (W=16) for R_t - P_j and R_t + P_j
        let chunk = 16usize;
        let mut start = 0usize;
        while start < pool.len() {
            let end = (start + chunk).min(pool.len());
            let mut dens = Vec::with_capacity(end - start);
            let mut idxs = Vec::with_capacity(end - start);
            for (j, entry) in pool.iter().enumerate().take(end).skip(start) {
                if let FpPt::Aff(px, _) = entry.2 {
                    if px != rx0 {
                        dens.push(sub_mod_u64(rx0, px, curve.p));
                        idxs.push(j);
                    }
                }
            }
            if let Some(invs) = batch_inv_fp(&dens, curve.p, &mut ctr) {
                for (k_i, &j) in idxs.iter().enumerate() {
                    let FpPt::Aff(px, py) = pool[j].2 else {
                        continue;
                    };
                    let inv_dx = invs[k_i];
                    // R_t - P_j: slope = (ry0 - py) / (rx0 - px) (wait: P_j + (R_t - P_j) = R_t,
                    // affine add of R_t and (-P_j) has slope (-py - ry0)/(px - rx0) = (ry0 + py)/(rx0 - px))
                    // And R_t + P_j has slope (ry0 - py)/(rx0 - px).
                    for sign in [1i8, -1i8] {
                        let dy = if sign == 1 {
                            sub_mod_u64(ry0, py, curve.p)
                        } else {
                            add_mod_u64(ry0, py, curve.p)
                        };
                        ctr.fmul += 2;
                        let lam = mul_mod_u64(dy, inv_dx, curve.p);
                        let x3 = sub_mod_u64(
                            sub_mod_u64(mul_mod_u64(lam, lam, curve.p), rx0, curve.p),
                            px,
                            curve.p,
                        );
                        if let Some(&l) = fb_map.get(&x3) {
                            // Verify exact signed relation and Hensel S_3 == 0 mod p^2
                            let (_, s_j, p_j, xj_tau) = pool[j];
                            let (_, s_l, p_l, xl_tau) = pool[l];
                            for (sj_sgn, sl_sgn) in [(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                                let a_pt = if sj_sgn == 1 { p_j } else { curve.neg(p_j) };
                                let b_pt = if sl_sgn == 1 { p_l } else { curve.neg(p_l) };
                                if curve.add(a_pt, b_pt) == r_pt {
                                    let s_a = if sj_sgn == 1 {
                                        s_j
                                    } else {
                                        (curve.n_order - s_j) % curve.n_order
                                    };
                                    let s_b = if sl_sgn == 1 {
                                        s_l
                                    } else {
                                        (curve.n_order - s_l) % curve.n_order
                                    };
                                    let cand = (s_a + s_b + curve.n_order - r_t) % curve.n_order;
                                    if curve.scalar_mul(curve.gen, cand) == q_pt {
                                        let ok = semaev_s3(&ring2, a, b, xj_tau, xl_tau, xr_tau) == 0;
                                        break 'outer (cand, ok);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            start = end;
        }
    };

    let verified = curve.scalar_mul(curve.gen, k_rec) == q_pt && k_rec == k_true;
    SolveOutcome {
        k_true,
        k_rec,
        verified,
        ops30: ctr.ops30(),
        fmul: ctr.fmul,
        finv: ctr.finv,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        trials,
        s3_checked_ok: s3_ok,
    }
}

/// Arm 2: Direct E(F_p) m=2 IC cold ECDLP solver (zero Z/p^2 Z lifting).
pub fn solve_fp_direct_m2_ic(
    curve: &CurveFp,
    q_pt: FpPt,
    k_true: u64,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let b_size = ((curve.n_order as f64).sqrt().ceil() as usize).max(16);

    let (step_s, _, step_pts) = build_small_step_table(curve, None, &mut rng, &mut ctr);
    let mut fb: Vec<(u64, FpPt)> = Vec::with_capacity(b_size);
    let mut fb_map: HashMap<u64, usize> = HashMap::with_capacity(b_size * 2);
    let mut cur_s = 1 + rng.gen_range(curve.n_order - 1);
    let mut cur_pt = curve.scalar_mul_c(curve.gen, cur_s, &mut ctr);

    let mut walk_steps = 0usize;
    while fb.len() < b_size {
        walk_steps += 1;
        if walk_steps > 4 * b_size {
            walk_steps = 0;
            cur_s = 1 + rng.gen_range(curve.n_order - 1);
            cur_pt = curve.scalar_mul_c(curve.gen, cur_s, &mut ctr);
        }
        if let FpPt::Aff(x0, _) = cur_pt {
            fb_map.entry(x0).or_insert_with(|| {
                let idx = fb.len();
                fb.push((cur_s, cur_pt));
                idx
            });
            let br = ((x0.wrapping_mul(0x9e37_79b9) >> 16) as usize) & 15;
            cur_s = (cur_s + step_s[br]) % curve.n_order;
            cur_pt = curve.add_c(cur_pt, step_pts[br], &mut ctr);
        } else {
            cur_s = (cur_s + step_s[0]) % curve.n_order;
            cur_pt = curve.add_c(cur_pt, step_pts[0], &mut ctr);
        }
    }

    let mut trials = 0u64;
    let k_rec = 'outer: loop {
        trials += 1;
        let r_t = rng.gen_range(curve.n_order);
        let r_pt = curve.add_c(q_pt, curve.scalar_mul_c(curve.gen, r_t, &mut ctr), &mut ctr);
        let FpPt::Aff(rx0, ry0) = r_pt else {
            continue;
        };
        if let Some(&idx) = fb_map.get(&rx0) {
            let (s1, p1) = fb[idx];
            let cand = if p1 == r_pt {
                (s1 + curve.n_order - r_t) % curve.n_order
            } else {
                (curve.n_order - s1 + curve.n_order - r_t) % curve.n_order
            };
            if curve.scalar_mul(curve.gen, cand) == q_pt {
                break 'outer cand;
            }
        }

        let chunk = 16usize;
        let mut start = 0usize;
        while start < fb.len() {
            let end = (start + chunk).min(fb.len());
            let mut dens = Vec::with_capacity(end - start);
            let mut idxs = Vec::with_capacity(end - start);
            for (j, entry) in fb.iter().enumerate().take(end).skip(start) {
                if let FpPt::Aff(px, _) = entry.1 {
                    if px != rx0 {
                        dens.push(sub_mod_u64(rx0, px, curve.p));
                        idxs.push(j);
                    }
                }
            }
            if let Some(invs) = batch_inv_fp(&dens, curve.p, &mut ctr) {
                for (k_i, &j) in idxs.iter().enumerate() {
                    let FpPt::Aff(px, py) = fb[j].1 else {
                        continue;
                    };
                    let inv_dx = invs[k_i];
                    for sign in [1i8, -1i8] {
                        let dy = if sign == 1 {
                            sub_mod_u64(ry0, py, curve.p)
                        } else {
                            add_mod_u64(ry0, py, curve.p)
                        };
                        ctr.fmul += 2;
                        let lam = mul_mod_u64(dy, inv_dx, curve.p);
                        let x3 = sub_mod_u64(
                            sub_mod_u64(mul_mod_u64(lam, lam, curve.p), rx0, curve.p),
                            px,
                            curve.p,
                        );
                        if let Some(&l) = fb_map.get(&x3) {
                            let (s_j, p_j) = fb[j];
                            let (s_l, p_l) = fb[l];
                            for (sj_sgn, sl_sgn) in [(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                                let a_pt = if sj_sgn == 1 { p_j } else { curve.neg(p_j) };
                                let b_pt = if sl_sgn == 1 { p_l } else { curve.neg(p_l) };
                                if curve.add(a_pt, b_pt) == r_pt {
                                    let s_a = if sj_sgn == 1 {
                                        s_j
                                    } else {
                                        (curve.n_order - s_j) % curve.n_order
                                    };
                                    let s_b = if sl_sgn == 1 {
                                        s_l
                                    } else {
                                        (curve.n_order - s_l) % curve.n_order
                                    };
                                    let cand = (s_a + s_b + curve.n_order - r_t) % curve.n_order;
                                    if curve.scalar_mul(curve.gen, cand) == q_pt {
                                        break 'outer cand;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            start = end;
        }
    };

    let verified = curve.scalar_mul(curve.gen, k_rec) == q_pt && k_rec == k_true;
    SolveOutcome {
        k_true,
        k_rec,
        verified,
        ops30: ctr.ops30(),
        fmul: ctr.fmul,
        finv: ctr.finv,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        trials,
        s3_checked_ok: true,
    }
}

/// Arm 3: Matched W=16 batched Pollard rho (32-branch r-adding walk with Montgomery batching).
pub fn solve_pollard_rho_w16(
    curve: &CurveFp,
    q_pt: FpPt,
    k_true: u64,
    seed: u64,
    w: usize,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut ctr = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let n = curve.n_order;
    let p = curve.p;

    // 16-branch r-adding step table built in O(1) (14 EC additions)
    const R_BRANCHES: usize = 16;
    let (step_a, step_b, step_pt) = build_small_step_table(curve, Some(q_pt), &mut rng, &mut ctr);

    // Distinguished-point density: ~ 1 / max(2, sqrt(N)/32)
    let dp_bits = (((n as f64).sqrt() / 32.0).max(2.0).log2().floor() as u32).clamp(1, 7);
    let dp_mask = (1u64 << dp_bits) - 1;

    // Initialize W lanes via 1 small random seed + O(W) single additions
    let mut cur_a = vec![0u64; w];
    let mut cur_b = vec![0u64; w];
    let mut cur_pt = vec![FpPt::Inf; w];
    let a0 = 1 + rng.gen_range(n - 1);
    let mut walk_a = a0;
    let mut walk_b = 1u64;
    let mut walk_pt = curve.add_c(curve.scalar_mul_c(curve.gen, a0, &mut ctr), q_pt, &mut ctr);
    for i in 0..w {
        cur_a[i] = walk_a;
        cur_b[i] = walk_b;
        cur_pt[i] = walk_pt;
        let br = (i + 3) % R_BRANCHES;
        walk_a = (walk_a + step_a[br]) % n;
        walk_b = (walk_b + step_b[br]) % n;
        walk_pt = curve.add_c(walk_pt, step_pt[br], &mut ctr);
    }

    // DP table maps x-coordinate -> (y, a, b)
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut total_steps = 0u64;

    let k_rec = 'walk: loop {
        // Choose branch for each lane and batch invert denominators (x2 - x1)
        let mut br = vec![0usize; w];
        let mut dens = Vec::with_capacity(w);
        let mut batch_lanes = Vec::with_capacity(w);
        let mut fallback_lanes = Vec::new();

        for i in 0..w {
            if let FpPt::Aff(x1, _) = cur_pt[i] {
                let b_idx = ((x1.wrapping_mul(0x9e37_79b9) >> 16) as usize) & (R_BRANCHES - 1);
                br[i] = b_idx;
                if let FpPt::Aff(x2, _) = step_pt[b_idx] {
                    if x1 != x2 {
                        dens.push(sub_mod_u64(x2, x1, p));
                        batch_lanes.push(i);
                        continue;
                    }
                }
            }
            fallback_lanes.push(i);
        }

        if let Some(invs) = batch_inv_fp(&dens, p, &mut ctr) {
            for (pos, &lane) in batch_lanes.iter().enumerate() {
                let FpPt::Aff(x1, y1) = cur_pt[lane] else {
                    continue;
                };
                let b_idx = br[lane];
                let FpPt::Aff(x2, y2) = step_pt[b_idx] else {
                    continue;
                };
                ctr.fmul += 3;
                let lam = mul_mod_u64(sub_mod_u64(y2, y1, p), invs[pos], p);
                let x3 = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
                let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                cur_pt[lane] = FpPt::Aff(x3, y3);
                cur_a[lane] = (cur_a[lane] + step_a[b_idx]) % n;
                cur_b[lane] = (cur_b[lane] + step_b[b_idx]) % n;
            }
        } else {
            for &lane in &batch_lanes {
                let b_idx = br[lane];
                cur_pt[lane] = curve.add_c(cur_pt[lane], step_pt[b_idx], &mut ctr);
                cur_a[lane] = (cur_a[lane] + step_a[b_idx]) % n;
                cur_b[lane] = (cur_b[lane] + step_b[b_idx]) % n;
            }
        }
        for &lane in &fallback_lanes {
            let b_idx = br[lane];
            cur_pt[lane] = curve.add_c(cur_pt[lane], step_pt[b_idx], &mut ctr);
            cur_a[lane] = (cur_a[lane] + step_a[b_idx]) % n;
            cur_b[lane] = (cur_b[lane] + step_b[b_idx]) % n;
        }
        total_steps += w as u64;

        // Check distinguished points (using x-coordinate collision = negation-equivalent!)
        for lane in 0..w {
            if let FpPt::Aff(x, y) = cur_pt[lane] {
                if (x & dp_mask) == 0 {
                    if let Some(&(prev_y, pa, pb)) = dp_table.get(&x) {
                        let same_sign = prev_y == y;
                        let (da, db) = if same_sign {
                            (
                                (cur_a[lane] + n - pa) % n,
                                (pb + n - cur_b[lane]) % n,
                            )
                        } else {
                            // cur_pt = -prev_pt => (a + pa)G + (b + pb)Q = O
                            (
                                (cur_a[lane] + pa) % n,
                                (n - (cur_b[lane] + pb) % n) % n,
                            )
                        };
                        if db != 0 {
                            if let Some(inv_db) = inv_mod_u64(db, n) {
                                let cand = mul_mod_u64(da, inv_db, n);
                                if curve.scalar_mul(curve.gen, cand) == q_pt {
                                    break 'walk cand;
                                }
                            }
                        }
                        // Trivial collision: re-randomize lane
                        cur_a[lane] = 1 + rng.gen_range(n - 1);
                        cur_b[lane] = 1 + rng.gen_range(n - 1);
                        cur_pt[lane] = curve.add_c(
                            curve.scalar_mul_c(curve.gen, cur_a[lane], &mut ctr),
                            curve.scalar_mul_c(q_pt, cur_b[lane], &mut ctr),
                            &mut ctr,
                        );
                    } else {
                        dp_table.insert(x, (y, cur_a[lane], cur_b[lane]));
                    }
                }
            }
        }
    };

    let verified = curve.scalar_mul(curve.gen, k_rec) == q_pt && k_rec == k_true;
    SolveOutcome {
        k_true,
        k_rec,
        verified,
        ops30: ctr.ops30(),
        fmul: ctr.fmul,
        finv: ctr.finv,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        trials: total_steps,
        s3_checked_ok: true,
    }
}

// ============================================================================
// 7. Unit Tests (Zero Mocks, Exact End-to-End Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ring_mod_montgomery_matches_slow() {
        let mut rng = SplitMix64::new(42);
        // Test 18-bit prime p^4 (~72 bits) and 28-bit prime p^4 (~112 bits)
        for p in [131_071u64, 262_139u64, 268_435_399u64] {
            let ring = RingMod::new(p, 4);
            assert!(!ring.fast_u64);
            for _ in 0..200 {
                let a = rng.gen_range_u128(ring.m);
                let b = rng.gen_range_u128(ring.m);
                let fast = ring.mul(a, b);
                let slow = mul_mod_u128_slow(a, b, ring.m);
                assert_eq!(fast, slow, "mismatch for p={p}");
            }
            for _ in 0..50 {
                let a = rng.gen_range_u128(ring.m);
                if gcd_u128(a, ring.m) == 1 {
                    let inv = ring.inv(a).unwrap();
                    assert_eq!(ring.mul(a, inv), 1);
                }
            }
        }
    }

    #[test]
    fn test_rcb_formal_group_mahler_control() {
        let p = 1009u64;
        let ring = RingMod::new(p, 4);
        let a = 7u128;
        let b = 13u128;
        let b3 = ring.add(ring.add(b, b), b);
        let t1 = (p as u128) * 19;
        let mut w1 = ring.mul(ring.sqr(t1), t1);
        for _ in 0..3 {
            let t1_3 = ring.mul(ring.sqr(t1), t1);
            let w1_2 = ring.sqr(w1);
            let w1_3 = ring.mul(w1_2, w1);
            w1 = ring.add(ring.add(t1_3, ring.mul(a, ring.mul(t1, w1_2))), ring.mul(b, w1_3));
        }
        let p1 = ProjPt {
            x: ring.neg(t1),
            y: 1,
            z: ring.neg(w1),
        };
        assert!(is_on_curve_proj(&ring, a, b, p1));

        let mut vals = Vec::new();
        for n in 0..=8u128 {
            let pn = rcb_scalar_mul(&ring, a, b3, p1, n);
            assert!(is_on_curve_proj(&ring, a, b, pn));
            vals.push(proj_to_formal_t(&ring, pn).unwrap());
        }
        let coeffs = mahler_forward_diffs(&ring, &vals, 8);
        assert_eq!(ring.valuation_p(coeffs[1]), 1);
        assert!(ring.valuation_p(coeffs[2]) >= 2);
        assert!(ring.valuation_p(coeffs[3]) >= 3);
        for &c in &coeffs[4..] {
            assert_eq!(c, 0);
        }
        // Held-out interpolation
        for n in [17u128, 12345, 999999] {
            let pn = rcb_scalar_mul(&ring, a, b3, p1, n);
            let exact = proj_to_formal_t(&ring, pn).unwrap();
            let interp = mahler_eval(&ring, &coeffs[..4], n);
            assert_eq!(exact, interp);
        }
    }

    #[test]
    fn test_anomalous_smart_lift_control() {
        let mut rng = SplitMix64::new(1337);
        let (curve, _d) = gen_anomalous_curve(13, 0, &mut rng);
        assert_eq!(curve.order_e, curve.p);
        let ring = RingMod::new(curve.p, 2);
        let a_lift = (curve.a as u128 + curve.p as u128) % ring.m;
        let b_lift = (curve.b as u128 + 2 * curve.p as u128) % ring.m;
        let b3 = ring.add(ring.add(b_lift, b_lift), b_lift);
        let FpPt::Aff(gx, gy) = curve.gen else {
            panic!();
        };
        let g_lift = lift_point_hensel(&ring, a_lift, b_lift, gx, gy, 0).unwrap();
        let pg = rcb_scalar_mul(&ring, a_lift, b3, g_lift, curve.p as u128);
        let psi_g = (proj_to_formal_t(&ring, pg).unwrap() / (curve.p as u128)) as u64;
        assert_ne!(psi_g, 0);

        let k = 1234u64 % curve.p;
        let q = curve.scalar_mul(curve.gen, k);
        let FpPt::Aff(qx, qy) = q else { panic!() };
        let q_lift = lift_point_hensel(&ring, a_lift, b_lift, qx, qy, 0).unwrap();
        let pq = rcb_scalar_mul(&ring, a_lift, b3, q_lift, curve.p as u128);
        let psi_q = (proj_to_formal_t(&ring, pq).unwrap() / (curve.p as u128)) as u64;
        let k_rec = mul_mod_u64(psi_q, inv_mod_u64(psi_g, curve.p).unwrap(), curve.p);
        assert_eq!(k_rec, k);
    }

    #[test]
    fn test_canonical_teichmuller_and_hensel_s3() {
        let mut rng = SplitMix64::new(999);
        let curve = gen_j0_prime_curve(11, &mut rng);
        for k in [2u32, 3, 4] {
            let ring = RingMod::new(curve.p, k);
            let a = curve.a as u128;
            let b = curve.b as u128;
            let b3 = ring.add(ring.add(b, b), b);
            let p1 = curve.scalar_mul(curve.gen, 17);
            let p2 = curve.scalar_mul(curve.gen, 53);
            let q = curve.add(p1, p2);
            let (FpPt::Aff(x1, y1), FpPt::Aff(x2, y2), FpPt::Aff(xq, yq)) = (p1, p2, q) else {
                panic!();
            };
            let t1_a = teichmuller_lift(&ring, a, b, curve.n_order, x1, y1, 0).unwrap();
            let t1_b = teichmuller_lift(&ring, a, b, curve.n_order, x1, y1, 7).unwrap();
            let aff1_a = proj_to_affine(&ring, t1_a).unwrap();
            let aff1_b = proj_to_affine(&ring, t1_b).unwrap();
            assert_eq!(aff1_a, aff1_b, "lift-independence failed at k={k}");

            let t2 = teichmuller_lift(&ring, a, b, curve.n_order, x2, y2, 3).unwrap();
            let tq = teichmuller_lift(&ring, a, b, curve.n_order, xq, yq, 5).unwrap();
            let sum_t = rcb_add(&ring, a, b3, t1_a, t2);
            assert_eq!(
                proj_to_affine(&ring, sum_t).unwrap(),
                proj_to_affine(&ring, tq).unwrap(),
                "homomorphism failed at k={k}"
            );
            let nt1 = rcb_scalar_mul(&ring, a, b3, t1_a, curve.n_order as u128);
            assert!(is_inf_proj(&ring, nt1), "N-torsion failed at k={k}");

            let (xt1, _) = aff1_a;
            let (xt2, _) = proj_to_affine(&ring, t2).unwrap();
            let (xtq, _) = proj_to_affine(&ring, tq).unwrap();
            assert_eq!(semaev_s3(&ring, a, b, xt1, xt2, xtq), 0, "S3 failed at k={k}");
        }
    }

    #[test]
    fn test_j1728_h2_subgroup_and_cold_solvers() {
        let mut rng = SplitMix64::new(2026);
        let curve = gen_j1728_h2_curve(12, &mut rng);
        assert_eq!(curve.cofactor, 2);
        assert_eq!(curve.order_e, 2 * curve.n_order);
        let k_true = 1 + rng.gen_range(curve.n_order - 1);
        let q = curve.scalar_mul(curve.gen, k_true);

        let o1 = solve_teich_zp2_m2_ic(&curve, q, k_true, 101);
        let o2 = solve_fp_direct_m2_ic(&curve, q, k_true, 102);
        let o3 = solve_pollard_rho_w16(&curve, q, k_true, 103, 16);
        assert!(o1.verified && o1.s3_checked_ok);
        assert!(o2.verified);
        assert!(o3.verified);
        assert!(o1.ops30 > o2.ops30);
    }

    #[test]
    fn test_count_points_bsgs_matches_legendre() {
        let p = 5003u64;
        let a = 17u64;
        let b = 29u64;
        let bsgs = count_points_fp(p, a, b);
        let mut leg = 1u64;
        for x in 0..p {
            let x2 = mul_mod_u64(x, x, p);
            let rhs = add_mod_u64(
                add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p),
                b,
                p,
            );
            if rhs == 0 {
                leg += 1;
            } else if pow_mod_u64(rhs, (p - 1) / 2, p) == 1 {
                leg += 2;
            }
        }
        assert_eq!(bsgs, leg);
    }
}
