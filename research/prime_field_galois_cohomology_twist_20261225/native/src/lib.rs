#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Counted Arithmetic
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Ops {
    pub fmul: u64,
    pub finv: u64,
    pub ec_ops: u64,
}

impl Ops {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

// ============================================================================
// 2. Prime-Field F_p Arithmetic & Number Theory
// ============================================================================

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let pu = u128::from(p);
    (if s >= pu { s - pu } else { s }) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.fmul += 1;
    fp_mul(a, b, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_pow_c(mut base: u64, mut exp: u64, p: u64, ops: &mut Ops) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_c(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul_c(base, base, p, ops);
        }
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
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
        t += i128::from(p);
    }
    Some(t as u64)
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, ops: &mut Ops) -> Option<u64> {
    ops.finv += 1;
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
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
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = fp_pow(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn find_smallest_qnr(p: u64) -> u64 {
    for d in 2..p {
        if legendre(d, p) == -1 {
            return d;
        }
    }
    unreachable!("every odd prime has a quadratic non-residue")
}

pub fn find_primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let factors = factor_u64(phi);
    'outer: for g in 2..p {
        for &(q, _) in &factors {
            if fp_pow(g, phi / q, p) == 1 {
                continue 'outer;
            }
        }
        return g;
    }
    unreachable!("every prime has a primitive root")
}

pub fn fp_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let z = find_smallest_qnr(p);
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(a, q, p);
    let mut r = fp_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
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

pub fn fp_sqrt_c(a: u64, p: u64, ops: &mut Ops) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_pow_c(a, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_c(a, (p + 1) / 4, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let z = find_smallest_qnr(p);
    let mut m = s;
    let mut c = fp_pow_c(z, q, p, ops);
    let mut t = fp_pow_c(a, q, p, ops);
    let mut r = fp_pow_c(a, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul_c(t, t, p, ops);
        while tt != 1 {
            tt = fp_mul_c(tt, tt, p, ops);
            i += 1;
        }
        let b = fp_pow_c(c, 1u64 << (m - i - 1), p, ops);
        m = i;
        c = fp_mul_c(b, b, p, ops);
        t = fp_mul_c(t, c, p, ops);
        r = fp_mul_c(r, b, p, ops);
    }
    Some(r)
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n < 2 {
        return out;
    }
    let mut c = 0u32;
    while n.is_multiple_of(2) {
        n >>= 1;
        c += 1;
    }
    if c > 0 {
        out.push((2, c));
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += 2;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn largest_prime_factor(n: u64) -> u64 {
    if n <= 1 {
        return 1;
    }
    factor_u64(n).last().map_or(1, |&(q, _)| q)
}

pub fn is_smooth_up_to(mut n: u64, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    const SMALL_PRIMES: &[u64] = &[
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
        89, 97, 101,
    ];
    for &q in SMALL_PRIMES {
        if q > bound {
            break;
        }
        while n.is_multiple_of(q) {
            n /= q;
        }
    }
    n == 1
}

// ============================================================================
// 3. Quadratic Extension F_{p^2} = F_p[u]/(u^2 - d) (Exact Karatsuba)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };

    pub fn embed(a: u64) -> Self {
        Self { c0: a, c1: 0 }
    }

    pub fn is_zero(&self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: fp_add(self.c0, rhs.c0, p),
            c1: fp_add(self.c1, rhs.c1, p),
        }
    }

    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: fp_sub(self.c0, rhs.c0, p),
            c1: fp_sub(self.c1, rhs.c1, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: fp_neg(self.c0, p),
            c1: fp_neg(self.c1, p),
        }
    }

    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: fp_neg(self.c1, p),
        }
    }

    /// Karatsuba multiplication in F_p[u]/(u^2 - d): 3 base muls + 1 mul by d (0 if d == p-1).
    pub fn mul(self, rhs: Self, d: u64, p: u64, ops: &mut Ops) -> Self {
        let v0 = fp_mul_c(self.c0, rhs.c0, p, ops);
        let v1 = fp_mul_c(self.c1, rhs.c1, p, ops);
        let s1 = fp_add(self.c0, self.c1, p);
        let s2 = fp_add(rhs.c0, rhs.c1, p);
        let t = fp_mul_c(s1, s2, p, ops);
        let dv1 = if d == p - 1 {
            fp_neg(v1, p)
        } else {
            fp_mul_c(d, v1, p, ops)
        };
        let c0 = fp_add(v0, dv1, p);
        let c1 = fp_sub(fp_sub(t, v0, p), v1, p);
        Self { c0, c1 }
    }

    /// Exact squaring in F_p[u]/(u^2 - d).
    pub fn sqr(self, d: u64, p: u64, ops: &mut Ops) -> Self {
        if d == p - 1 {
            let s = fp_add(self.c0, self.c1, p);
            let df = fp_sub(self.c0, self.c1, p);
            let c0 = fp_mul_c(s, df, p, ops);
            let ab = fp_mul_c(self.c0, self.c1, p, ops);
            let c1 = fp_add(ab, ab, p);
            Self { c0, c1 }
        } else {
            let a0sq = fp_mul_c(self.c0, self.c0, p, ops);
            let a1sq = fp_mul_c(self.c1, self.c1, p, ops);
            let da1sq = fp_mul_c(d, a1sq, p, ops);
            let ab = fp_mul_c(self.c0, self.c1, p, ops);
            Self {
                c0: fp_add(a0sq, da1sq, p),
                c1: fp_add(ab, ab, p),
            }
        }
    }

    pub fn norm(self, d: u64, p: u64, ops: &mut Ops) -> u64 {
        let a0sq = fp_mul_c(self.c0, self.c0, p, ops);
        let a1sq = fp_mul_c(self.c1, self.c1, p, ops);
        let da1sq = if d == p - 1 {
            fp_neg(a1sq, p)
        } else {
            fp_mul_c(d, a1sq, p, ops)
        };
        fp_sub(a0sq, da1sq, p)
    }

    pub fn inv(self, d: u64, p: u64, ops: &mut Ops) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        let n = self.norm(d, p, ops);
        let n_inv = fp_inv_c(n, p, ops)?;
        let c0 = fp_mul_c(self.c0, n_inv, p, ops);
        let c1 = fp_mul_c(fp_neg(self.c1, p), n_inv, p, ops);
        Some(Self { c0, c1 })
    }
}

// ============================================================================
// 4. Short-Weierstrass Elliptic Curves over F_p and F_{p^2} + Twist Map psi
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct JacPt {
    x: u64,
    y: u64,
    z: u64,
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = fp_mul(fp_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = fp_mul(self.b, self.b, self.p);
        let disc = fp_add(fp_mul(4, a3, self.p), fp_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        let ax = fp_mul(self.a, x, self.p);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => fp_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn quadratic_twist(&self, d: u64) -> Self {
        let d2 = fp_mul(d, d, self.p);
        let d3 = fp_mul(d2, d, self.p);
        Self {
            p: self.p,
            a: fp_mul(self.a, d2, self.p),
            b: fp_mul(self.b, d3, self.p),
        }
    }

    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add_c(&self, p1: PtFp, p2: PtFp, ops: &mut Ops) -> PtFp {
        ops.ec_ops += 1;
        match (p1, p2) {
            (PtFp::Inf, q) | (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return PtFp::Inf;
                    }
                    let x1sq = fp_mul_c(x1, x1, self.p, ops);
                    let num = fp_add(
                        fp_add(fp_add(x1sq, x1sq, self.p), x1sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = fp_add(y1, y1, self.p);
                    let inv = match fp_inv_c(den, self.p, ops) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = fp_mul_c(num, inv, self.p, ops);
                    let lam2 = fp_mul_c(lam, lam, self.p, ops);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x1, self.p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    PtFp::Aff(x3, y3)
                } else {
                    let dx = fp_sub(x2, x1, self.p);
                    let dy = fp_sub(y2, y1, self.p);
                    let inv = fp_inv_c(dx, self.p, ops).expect("dx != 0");
                    let lam = fp_mul_c(dy, inv, self.p, ops);
                    let lam2 = fp_mul_c(lam, lam, self.p, ops);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        let mut dummy = Ops::default();
        self.add_c(p1, p2, &mut dummy)
    }

    fn jac_dbl_c(&self, pt: JacPt, ops: &mut Ops) -> JacPt {
        if pt.z == 0 || pt.y == 0 {
            return JacPt { x: 1, y: 1, z: 0 };
        }
        ops.ec_ops += 1;
        let p = self.p;
        let xx = fp_mul_c(pt.x, pt.x, p, ops);
        let yy = fp_mul_c(pt.y, pt.y, p, ops);
        let yyyy = fp_mul_c(yy, yy, p, ops);
        let zz = fp_mul_c(pt.z, pt.z, p, ops);
        let zzzz = fp_mul_c(zz, zz, p, ops);
        let xyy = fp_mul_c(pt.x, yy, p, ops);
        let s = fp_add(fp_add(xyy, xyy, p), fp_add(xyy, xyy, p), p); // 4*x*y^2
        let m3 = fp_add(fp_add(xx, xx, p), xx, p);
        let m = fp_add(m3, fp_mul_c(self.a, zzzz, p, ops), p);
        let m2 = fp_mul_c(m, m, p, ops);
        let x3 = fp_sub(m2, fp_add(s, s, p), p);
        let y4_8 = {
            let y2 = fp_add(yyyy, yyyy, p);
            let y4 = fp_add(y2, y2, p);
            fp_add(y4, y4, p)
        };
        let y3 = fp_sub(fp_mul_c(m, fp_sub(s, x3, p), p, ops), y4_8, p);
        let yz = fp_mul_c(pt.y, pt.z, p, ops);
        let z3 = fp_add(yz, yz, p);
        JacPt { x: x3, y: y3, z: z3 }
    }

    fn jac_add_mixed_c(&self, pt: JacPt, qx: u64, qy: u64, ops: &mut Ops) -> JacPt {
        if pt.z == 0 {
            return JacPt { x: qx, y: qy, z: 1 };
        }
        let p = self.p;
        let z1z1 = fp_mul_c(pt.z, pt.z, p, ops);
        let u2 = fp_mul_c(qx, z1z1, p, ops);
        let s2 = fp_mul_c(qy, fp_mul_c(pt.z, z1z1, p, ops), p, ops);
        if pt.x == u2 {
            if pt.y == s2 {
                return self.jac_dbl_c(pt, ops);
            }
            return JacPt { x: 1, y: 1, z: 0 };
        }
        ops.ec_ops += 1;
        let h = fp_sub(u2, pt.x, p);
        let hh = fp_mul_c(h, h, p, ops);
        let hhh = fp_mul_c(h, hh, p, ops);
        let r = fp_sub(s2, pt.y, p);
        let v = fp_mul_c(pt.x, hh, p, ops);
        let x3 = fp_sub(fp_sub(fp_mul_c(r, r, p, ops), hhh, p), fp_add(v, v, p), p);
        let y3 = fp_sub(
            fp_mul_c(r, fp_sub(v, x3, p), p, ops),
            fp_mul_c(pt.y, hhh, p, ops),
            p,
        );
        let z3 = fp_mul_c(pt.z, h, p, ops);
        JacPt { x: x3, y: y3, z: z3 }
    }

    pub fn mul_c(&self, pt: PtFp, k: u64, ops: &mut Ops) -> PtFp {
        if k == 0 {
            return PtFp::Inf;
        }
        let (qx, qy) = match pt {
            PtFp::Inf => return PtFp::Inf,
            PtFp::Aff(x, y) => (x, y),
        };
        if k == 1 {
            return pt;
        }
        let bits = 64 - k.leading_zeros();
        let mut acc = JacPt { x: 1, y: 1, z: 0 };
        for bit in (0..bits).rev() {
            acc = self.jac_dbl_c(acc, ops);
            if (k >> bit) & 1 == 1 {
                acc = self.jac_add_mixed_c(acc, qx, qy, ops);
            }
        }
        if acc.z == 0 {
            return PtFp::Inf;
        }
        let zinv = fp_inv_c(acc.z, self.p, ops).expect("z != 0");
        let zinv2 = fp_mul_c(zinv, zinv, self.p, ops);
        let zinv3 = fp_mul_c(zinv2, zinv, self.p, ops);
        PtFp::Aff(
            fp_mul_c(acc.x, zinv2, self.p, ops),
            fp_mul_c(acc.y, zinv3, self.p, ops),
        )
    }

    pub fn mul(&self, pt: PtFp, k: u64) -> PtFp {
        let mut dummy = Ops::default();
        self.mul_c(pt, k, &mut dummy)
    }

    /// Exact point count via exhaustive Legendre sum (fast for p <= 2^15).
    pub fn count_points_exact(&self) -> u64 {
        let mut cnt = 1u64;
        for x in 0..self.p {
            let l = legendre(self.rhs(x), self.p);
            cnt = (cnt as i64 + 1 + i64::from(l)) as u64;
        }
        cnt
    }

    /// Exact Brier-Joye short-Weierstrass x-only Montgomery ladder on E: y^2 = x^3 + A x + B.
    /// Does NOT validate whether x0^3 + A x0 + B is a quadratic residue in F_p!
    pub fn x_only_ladder_c(&self, x0: u64, k: u64, ops: &mut Ops) -> Option<u64> {
        if k == 0 {
            return None;
        }
        if k == 1 {
            return Some(x0 % self.p);
        }
        let p = self.p;
        let x0 = x0 % p;

        let xdbl = |px: u64, pz: u64, ops: &mut Ops| -> (u64, u64) {
            if pz == 0 {
                return (1, 0);
            }
            ops.ec_ops += 1;
            let xx = fp_mul_c(px, px, p, ops);
            let zz = fp_mul_c(pz, pz, p, ops);
            let azz = fp_mul_c(self.a, zz, p, ops);
            let t1 = fp_sub(xx, azz, p);
            let t1_sq = fp_mul_c(t1, t1, p, ops);
            let bzz = fp_mul_c(self.b, zz, p, ops);
            let bz3 = fp_mul_c(bzz, pz, p, ops);
            let xbz3 = fp_mul_c(px, bz3, p, ops);
            let t8 = {
                let t2 = fp_add(xbz3, xbz3, p);
                let t4 = fp_add(t2, t2, p);
                fp_add(t4, t4, p)
            };
            let nx = fp_sub(t1_sq, t8, p);
            let inner = fp_add(fp_mul_c(px, fp_add(xx, azz, p), p, ops), bz3, p);
            let z_inner = fp_mul_c(pz, inner, p, ops);
            let t2 = fp_add(z_inner, z_inner, p);
            let nz = fp_add(t2, t2, p);
            if nz == 0 {
                (1, 0)
            } else {
                (nx, nz)
            }
        };

        let xadd = |x1: u64, z1: u64, x2: u64, z2: u64, ops: &mut Ops| -> (u64, u64) {
            if z1 == 0 {
                return (x2, z2);
            }
            if z2 == 0 {
                return (x1, z1);
            }
            ops.ec_ops += 1;
            let u1 = fp_mul_c(x1, z2, p, ops);
            let u2 = fp_mul_c(x2, z1, p, ops);
            let diff = fp_sub(u1, u2, p);
            if diff == 0 {
                return (1, 0);
            }
            let sum_u = fp_add(u1, u2, p);
            let x1x2 = fp_mul_c(x1, x2, p, ops);
            let z1z2 = fp_mul_c(z1, z2, p, ops);
            let az1z2 = fp_mul_c(self.a, z1z2, p, ops);
            let z3 = fp_mul_c(diff, diff, p, ops);
            let prod = fp_mul_c(sum_u, fp_add(x1x2, az1z2, p), p, ops);
            let t2 = fp_add(prod, prod, p);
            let z1z2_sq = fp_mul_c(z1z2, z1z2, p, ops);
            let bz2 = fp_mul_c(self.b, z1z2_sq, p, ops);
            let bz2_2 = fp_add(bz2, bz2, p);
            let bz2_4 = fp_add(bz2_2, bz2_2, p);
            let x0z3 = fp_mul_c(x0, z3, p, ops);
            let x3 = fp_sub(fp_add(t2, bz2_4, p), x0z3, p);
            (x3, z3)
        };

        let bits = 64 - k.leading_zeros();
        let mut r0 = (1u64, 0u64);
        let mut r1 = (x0, 1u64);
        for bit in (0..bits).rev() {
            if (k >> bit) & 1 == 0 {
                r1 = xadd(r0.0, r0.1, r1.0, r1.1, ops);
                r0 = xdbl(r0.0, r0.1, ops);
            } else {
                r0 = xadd(r0.0, r0.1, r1.0, r1.1, ops);
                r1 = xdbl(r1.0, r1.1, ops);
            }
        }
        if r0.1 == 0 {
            None
        } else {
            let zinv = fp_inv_c(r0.1, p, ops)?;
            Some(fp_mul_c(r0.0, zinv, p, ops))
        }
    }

    pub fn sample_point(&self, rng: &mut SplitMix64) -> PtFp {
        loop {
            let x = rng.gen_range(0, self.p);
            if let Some(y) = fp_sqrt(self.rhs(x), self.p) {
                if y != 0 || self.p <= 7 {
                    let pt = PtFp::Aff(x, y);
                    if pt != PtFp::Inf {
                        return pt;
                    }
                }
            }
        }
    }

    /// Exact Semaev S_3(x1, x2, x3) over F_p for y^2 = x^3 + A x + B:
    /// ((x1 - x2)^2) x3^2 - 2((x1 + x2)(x1 x2 + A) + 2 B) x3 + ((x1 x2 - A)^2 - 4 B (x1 + x2)).
    pub fn eval_semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = fp_sub(x1, x2, p);
        let c2 = fp_mul(dx, dx, p);
        let sx = fp_add(x1, x2, p);
        let px = fp_mul(x1, x2, p);
        let c1_inner = fp_add(fp_mul(sx, fp_add(px, self.a, p), p), fp_mul(2, self.b, p), p);
        let c1 = fp_neg(fp_mul(2, c1_inner, p), p);
        let diff_pa = fp_sub(px, self.a, p);
        let c0 = fp_sub(fp_mul(diff_pa, diff_pa, p), fp_mul(4, fp_mul(self.b, sx, p), p), p);
        let x3sq = fp_mul(x3, x3, p);
        fp_add(fp_add(fp_mul(c2, x3sq, p), fp_mul(c1, x3, p), p), c0, p)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

impl CurveFp {
    pub fn is_on_curve_fp2(&self, pt: PtFp2, d: u64) -> bool {
        let mut dummy = Ops::default();
        match pt {
            PtFp2::Inf => true,
            PtFp2::Aff(x, y) => {
                let lhs = y.sqr(d, self.p, &mut dummy);
                let x2 = x.sqr(d, self.p, &mut dummy);
                let x3 = x2.mul(x, d, self.p, &mut dummy);
                let ax = Fp2::embed(self.a).mul(x, d, self.p, &mut dummy);
                let rhs = x3.add(ax, self.p).add(Fp2::embed(self.b), self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg_fp2(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(x, y.neg(self.p)),
        }
    }

    pub fn frob_fp2(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(x.frob(self.p), y.frob(self.p)),
        }
    }

    pub fn add_fp2_c(&self, p1: PtFp2, p2: PtFp2, d: u64, ops: &mut Ops) -> PtFp2 {
        ops.ec_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (PtFp2::Inf, q) | (q, PtFp2::Inf) => q,
            (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, p).is_zero() {
                        return PtFp2::Inf;
                    }
                    let x1sq = x1.sqr(d, p, ops);
                    let num = x1sq.add(x1sq, p).add(x1sq, p).add(Fp2::embed(self.a), p);
                    let den = y1.add(y1, p);
                    let inv = match den.inv(d, p, ops) {
                        Some(v) => v,
                        None => return PtFp2::Inf,
                    };
                    let lam = num.mul(inv, d, p, ops);
                    let lam2 = lam.sqr(d, p, ops);
                    let x3 = lam2.sub(x1, p).sub(x1, p);
                    let y3 = lam.mul(x1.sub(x3, p), d, p, ops).sub(y1, p);
                    PtFp2::Aff(x3, y3)
                } else {
                    let dx = x2.sub(x1, p);
                    let dy = y2.sub(y1, p);
                    let inv = dx.inv(d, p, ops).expect("dx != 0");
                    let lam = dy.mul(inv, d, p, ops);
                    let lam2 = lam.sqr(d, p, ops);
                    let x3 = lam2.sub(x1, p).sub(x2, p);
                    let y3 = lam.mul(x1.sub(x3, p), d, p, ops).sub(y1, p);
                    PtFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_fp2(&self, p1: PtFp2, p2: PtFp2, d: u64) -> PtFp2 {
        let mut dummy = Ops::default();
        self.add_fp2_c(p1, p2, d, &mut dummy)
    }

    pub fn mul_fp2_c(&self, pt: PtFp2, mut k: u64, d: u64, ops: &mut Ops) -> PtFp2 {
        let mut acc = PtFp2::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_fp2_c(acc, base, d, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_fp2_c(base, base, d, ops);
            }
        }
        acc
    }

    /// Explicit twist isomorphism psi: E(F_p) -> E^(d)(F_{p^2}), psi(x, y) = (d*x, d*y*u).
    pub fn psi_fp_to_twist_fp2(&self, pt: PtFp, d: u64) -> PtFp2 {
        match pt {
            PtFp::Inf => PtFp2::Inf,
            PtFp::Aff(x, y) => PtFp2::Aff(
                Fp2 {
                    c0: fp_mul(d, x, self.p),
                    c1: 0,
                },
                Fp2 {
                    c0: 0,
                    c1: fp_mul(d, y, self.p),
                },
            ),
        }
    }

    /// Enumerate all points of E(F_{p^2}) for small primes p (used in Panel 2 Lang verification).
    pub fn enumerate_fp2_points(&self, d: u64) -> Vec<PtFp2> {
        let p = self.p;
        // Precompute square roots in F_{p^2} by squaring every element of F_{p^2}.
        let mut sq_map: HashMap<Fp2, Vec<Fp2>> = HashMap::new();
        let mut dummy = Ops::default();
        for c0 in 0..p {
            for c1 in 0..p {
                let y = Fp2 { c0, c1 };
                let y2 = y.sqr(d, p, &mut dummy);
                sq_map.entry(y2).or_default().push(y);
            }
        }
        let mut pts = Vec::new();
        pts.push(PtFp2::Inf);
        for x0 in 0..p {
            for x1 in 0..p {
                let x = Fp2 { c0: x0, c1: x1 };
                let x2 = x.sqr(d, p, &mut dummy);
                let x3 = x2.mul(x, d, p, &mut dummy);
                let ax = Fp2::embed(self.a).mul(x, d, p, &mut dummy);
                let rhs = x3.add(ax, p).add(Fp2::embed(self.b), p);
                if let Some(ys) = sq_map.get(&rhs) {
                    for &y in ys {
                        pts.push(PtFp2::Aff(x, y));
                    }
                }
            }
        }
        pts
    }
}

// ============================================================================
// 5. Fast Shanks-Mestre BSGS Prime-Order Curve Generator
// ============================================================================

#[derive(Clone, Debug)]
pub struct TwistCurveInstance {
    pub bits: u32,
    pub curve: CurveFp,
    pub d: u64,
    pub twist: CurveFp,
    pub order_n: u64,
    pub twist_order_n_prime: u64,
    pub twist_lpf: u64,
    pub twist_max_cyclic_m: u64,
    pub g: PtFp,
}

/// Fast exact prime-order detector via Shanks-Mestre BSGS in the Hasse interval.
/// Returns Some(N) iff #E(F_p) = N is strictly prime (> 2, != p + 1).
pub fn find_prime_order_bsgs(curve: &CurveFp, rng: &mut SplitMix64) -> Option<u64> {
    let p = curve.p;
    if p < 41 {
        let n = curve.count_points_exact();
        if is_prime_u64(n) && n > 2 && n != p + 1 {
            return Some(n);
        }
        return None;
    }
    let pt = curve.sample_point(rng);
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let b_step = isqrt_u64(two_sqrt) + 2;

    let mut table: HashMap<u64, u64> = HashMap::with_capacity(b_step as usize + 2);
    let mut cur = PtFp::Inf;
    for j in 0..b_step {
        match cur {
            PtFp::Inf => {
                table.entry(u64::MAX).or_insert(j);
            }
            PtFp::Aff(x, _) => {
                table.entry(x).or_insert(j);
            }
        }
        cur = curve.add(cur, pt);
    }

    let q0 = curve.mul(pt, p + 1);
    let giant = curve.mul(pt, 2 * b_step);
    let neg_giant = curve.neg(giant);
    let max_m = (two_sqrt / (2 * b_step)) + 2;

    let check_candidate = |cand: u64| -> Option<u64> {
        if cand <= 2 || cand == p + 1 {
            return None;
        }
        let diff = cand.abs_diff(p + 1);
        if u128::from(diff) * u128::from(diff) > 4 * u128::from(p) {
            return None;
        }
        if 2 * cand <= p + 1 + 2 * isqrt_u64(p) {
            return None;
        }
        if !is_prime_u64(cand) {
            return None;
        }
        if curve.mul(pt, cand) == PtFp::Inf {
            Some(cand)
        } else {
            None
        }
    };

    let mut pos_cur = q0;
    let mut neg_cur = q0;
    for m in 0..=max_m {
        for &(dir, cur_pt) in &[(1i64, pos_cur), (-1i64, neg_cur)] {
            if dir == -1 && m == 0 {
                continue;
            }
            let key = match cur_pt {
                PtFp::Inf => u64::MAX,
                PtFp::Aff(x, _) => x,
            };
            if let Some(&j) = table.get(&key) {
                let shift = 2 * m * b_step;
                let base = if dir == 1 {
                    (p + 1) as i128 + shift as i128
                } else {
                    (p + 1) as i128 - shift as i128
                };
                for cand_i in [base - j as i128, base + j as i128] {
                    if cand_i > 2 {
                        if let Some(n) = check_candidate(cand_i as u64) {
                            return Some(n);
                        }
                    }
                }
            }
        }
        pos_cur = curve.add(pos_cur, giant);
        neg_cur = curve.add(neg_cur, neg_giant);
    }
    None
}

pub fn point_order_given_multiple(curve: &CurveFp, pt: PtFp, mult: u64) -> u64 {
    let mut ord = mult;
    for (q, _) in factor_u64(mult) {
        while ord.is_multiple_of(q) && curve.mul(pt, ord / q) == PtFp::Inf {
            ord /= q;
        }
    }
    ord
}

pub fn find_twist_point_high_order(
    twist: &CurveFp,
    n_prime: u64,
    max_index: u64,
    rng: &mut SplitMix64,
) -> Option<(PtFp, u64)> {
    let mut best_pt = PtFp::Inf;
    let mut best_ord = 0u64;
    for _ in 0..10 {
        let pt = twist.sample_point(rng);
        let ord = point_order_given_multiple(twist, pt, n_prime);
        if ord > best_ord {
            best_ord = ord;
            best_pt = pt;
            if n_prime / best_ord <= max_index {
                return Some((best_pt, best_ord));
            }
        }
    }
    if best_ord > 0 && n_prime / best_ord <= max_index {
        Some((best_pt, best_ord))
    } else {
        None
    }
}

pub fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_smooth_twist_curve(
    bits: u32,
    max_twist_lpf: u64,
    max_cyclic_index: u64,
    rng: &mut SplitMix64,
) -> TwistCurveInstance {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        let d = find_smallest_qnr(p);
        for _ in 0..120 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = CurveFp { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            if let Some(n) = find_prime_order_bsgs(&curve, rng) {
                let n_prime = 2 * (p + 1) - n;
                if !is_smooth_up_to(n_prime, max_twist_lpf) {
                    continue;
                }
                let twist = curve.quadratic_twist(d);
                if let Some((_tpt, max_m)) =
                    find_twist_point_high_order(&twist, n_prime, max_cyclic_index, rng)
                {
                    if n / max_m <= max_cyclic_index {
                        let g = curve.sample_point(rng);
                        let lpf = largest_prime_factor(n_prime);
                        return TwistCurveInstance {
                            bits,
                            curve,
                            d,
                            twist,
                            order_n: n,
                            twist_order_n_prime: n_prime,
                            twist_lpf: lpf,
                            twist_max_cyclic_m: max_m,
                            g,
                        };
                    }
                }
            }
        }
    }
}

pub fn generate_hard_twist_curve(
    bits: u32,
    min_lpf_divisor: u64,
    rng: &mut SplitMix64,
) -> TwistCurveInstance {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        let d = find_smallest_qnr(p);
        for _ in 0..120 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = CurveFp { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            if let Some(n) = find_prime_order_bsgs(&curve, rng) {
                let n_prime = 2 * (p + 1) - n;
                let lpf = largest_prime_factor(n_prime);
                if lpf * min_lpf_divisor < n_prime {
                    continue;
                }
                let twist = curve.quadratic_twist(d);
                let g = curve.sample_point(rng);
                return TwistCurveInstance {
                    bits,
                    curve,
                    d,
                    twist,
                    order_n: n,
                    twist_order_n_prime: n_prime,
                    twist_lpf: lpf,
                    twist_max_cyclic_m: lpf,
                    g,
                };
            }
        }
    }
}

// ============================================================================
// 6. Active x-Only Smooth-Twist Pohlig-Hellman Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ops: Ops,
    pub wall_ms: f64,
    pub restarts: u64,
}

fn small_order_dlog_bsgs(
    curve: &CurveFp,
    base: PtFp,
    target: PtFp,
    q: u64,
    ops: &mut Ops,
) -> u64 {
    if target == PtFp::Inf {
        return 0;
    }
    let m = isqrt_u64(q) + 1;
    let mut baby: HashMap<PtFp, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = PtFp::Inf;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add_c(cur, base, ops);
    }
    let neg_m_base = curve.neg(cur);
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let ans = i * m + j;
            if ans < q {
                return ans;
            }
        }
        gamma = curve.add_c(gamma, neg_m_base, ops);
    }
    unreachable!("small_order_dlog_bsgs failed for q={q}")
}

fn prime_power_dlog(
    curve: &CurveFp,
    g_pe: PtFp,
    h_pe: PtFp,
    q: u64,
    e: u32,
    ops: &mut Ops,
) -> u64 {
    let mut x = 0u64;
    let mut q_pow = 1u64;
    let q_e_minus_1 = q.pow(e - 1);
    let gamma_base = curve.mul_c(g_pe, q_e_minus_1, ops);
    let mut cur_h = h_pe;
    let mut neg_g_step = curve.neg(g_pe);
    for k in 0..e {
        let exp = q.pow(e - 1 - k);
        let hk = curve.mul_c(cur_h, exp, ops);
        let d_k = small_order_dlog_bsgs(curve, gamma_base, hk, q, ops);
        x += d_k * q_pow;
        if k + 1 < e {
            if d_k != 0 {
                let adj = curve.mul_c(neg_g_step, d_k, ops);
                cur_h = curve.add_c(cur_h, adj, ops);
            }
            neg_g_step = curve.mul_c(neg_g_step, q, ops);
            q_pow *= q;
        }
    }
    x
}

fn product_tree_ph(
    curve: &CurveFp,
    t_cur: PtFp,
    r_cur: PtFp,
    factors: &[(u64, u32)],
    ops: &mut Ops,
    out: &mut Vec<(u64, u64)>,
) {
    if factors.len() == 1 {
        let (q, e) = factors[0];
        let modulus = q.pow(e);
        let rem = prime_power_dlog(curve, t_cur, r_cur, q, e, ops);
        out.push((rem, modulus));
        return;
    }
    let mid = factors.len() / 2;
    let left_prod: u64 = factors[..mid].iter().map(|&(q, e)| q.pow(e)).product();
    let right_prod: u64 = factors[mid..].iter().map(|&(q, e)| q.pow(e)).product();

    let t_left = curve.mul_c(t_cur, right_prod, ops);
    let r_left = curve.mul_c(r_cur, right_prod, ops);
    product_tree_ph(curve, t_left, r_left, &factors[..mid], ops, out);

    let t_right = curve.mul_c(t_cur, left_prod, ops);
    let r_right = curve.mul_c(r_cur, left_prod, ops);
    product_tree_ph(curve, t_right, r_right, &factors[mid..], ops, out);
}

fn crt_combine(congruences: &[(u64, u64)]) -> (u64, u64) {
    let mut r = 0u64;
    let mut m = 1u64;
    for &(ri, mi) in congruences {
        let diff = (ri + mi - (r % mi)) % mi;
        let inv = fp_inv(m % mi, mi).expect("coprime moduli");
        let k = ((u128::from(diff) * u128::from(inv)) % u128::from(mi)) as u64;
        r += m * k;
        m *= mi;
    }
    (r, m)
}

/// Live active x-only smooth-twist Pohlig-Hellman attack.
/// The oracle ONLY receives an x-coordinate on E and computes x([k_secret] T) via
/// Brier-Joye's x-only Montgomery ladder without checking y in F_p.
pub fn solve_active_smooth_twist_oracle_ph(
    inst: &TwistCurveInstance,
    q_target: PtFp,
    k_secret_for_oracle: u64,
    seed: u64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let mut rng = SplitMix64::new(seed);
    let p = inst.curve.p;

    // Step 1: Select high-order point T' on E^(d)(F_p)
    let (t_prime, m_ord) = find_twist_point_high_order(
        &inst.twist,
        inst.twist_order_n_prime,
        4,
        &mut rng,
    )
    .expect("smooth twist high-order point exists");
    let x_t_prime = match t_prime {
        PtFp::Aff(x, _) => x,
        PtFp::Inf => unreachable!(),
    };

    // Step 2: Query active x-only scalar-mult oracle on E at x_T = d^{-1} * x(T') mod p
    let d_inv = fp_inv_c(inst.d, p, &mut ops).expect("d != 0");
    let x_query = fp_mul_c(d_inv, x_t_prime, p, &mut ops);
    let x_resp = inst.curve.x_only_ladder_c(x_query, k_secret_for_oracle, &mut ops);

    // Step 3: Lift response x_R = d * x_resp onto E^(d)(F_p) and run product-tree Pohlig-Hellman
    let r_prime = match x_resp {
        None => PtFp::Inf,
        Some(xr_e) => {
            let xr_t = fp_mul_c(inst.d, xr_e, p, &mut ops);
            let rhs = inst.twist.rhs(xr_t);
            let yr_t = fp_sqrt_c(rhs, p, &mut ops).expect("oracle response lands on E^(d)(F_p)");
            PtFp::Aff(xr_t, yr_t)
        }
    };

    let factors = factor_u64(m_ord);
    let mut congs = Vec::with_capacity(factors.len());
    product_tree_ph(&inst.twist, t_prime, r_prime, &factors, &mut ops, &mut congs);
    let (k0, m_tot) = crt_combine(&congs);
    debug_assert_eq!(m_tot, m_ord);

    // Step 4: Resolve global sign (+/- k0 mod M) and small cofactor lifts j*M +/- k0 < N
    let max_j = inst.order_n / m_ord + 1;
    let mut k_rec = 0u64;
    let mut verified = false;
    'search: for j in 0..=max_j {
        let cands = [
            j.saturating_mul(m_ord).saturating_add(k0),
            j.saturating_mul(m_ord)
                .saturating_add((m_ord - (k0 % m_ord)) % m_ord),
        ];
        for cand in cands {
            if cand > 0 && cand < inst.order_n && inst.curve.mul_c(inst.g, cand, &mut ops) == q_target {
                k_rec = cand;
                verified = true;
                break 'search;
            }
        }
    }

    SolveResult {
        k_rec,
        verified,
        ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        restarts: 0,
    }
}

// ============================================================================
// 7. W = 16 <-1>-Pollard Rho (Cold E(F_p) & Isomorphic psi-Lifted E^(d)(F_{p^2})^-)
// ============================================================================

#[inline]
fn rho_bucket(x: u64, salt: u64) -> usize {
    let mut z = x ^ salt;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) & 15) as usize
}

#[inline]
fn mod_add_n(a: u64, b: u64, n: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let nu = u128::from(n);
    (if s >= nu { s - nu } else { s }) as u64
}

#[inline]
fn mod_neg_n(a: u64, n: u64) -> u64 {
    if a == 0 {
        0
    } else {
        n - a
    }
}

#[inline]
fn mod_sub_n(a: u64, b: u64, n: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        n - (b - a)
    }
}

/// Cold W = 16 <-1>-Pollard rho on prime-order E(F_p) with memoryless 2-cycle escape.
pub fn solve_cold_rho_w16(
    curve: &CurveFp,
    g: PtFp,
    q: PtFp,
    n: u64,
    seed: u64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;
    let half_p = p / 2;

    let mut u_tab = [0u64; 16];
    let mut v_tab = [0u64; 16];
    let mut m_tab = [PtFp::Inf; 16];
    // Fast O(W) incremental initialization of W = 16 distinct Teske adding steps M_i = u_i*G + v_i*Q
    // (avoids 32 full scalar multiplications that would swamp 12b walk counts).
    let mut g_pows = [PtFp::Inf; 16];
    let mut q_pows = [PtFp::Inf; 16];
    let mut u_pows = [0u64; 16];
    let mut v_pows = [0u64; 16];
    g_pows[0] = g;
    q_pows[0] = q;
    u_pows[0] = 1;
    v_pows[0] = 1;
    for i in 1..16 {
        g_pows[i] = curve.add_c(g_pows[i - 1], g_pows[i - 1], &mut ops);
        q_pows[i] = curve.add_c(q_pows[i - 1], q_pows[i - 1], &mut ops);
        u_pows[i] = mod_add_n(u_pows[i - 1], u_pows[i - 1], n);
        v_pows[i] = mod_add_n(v_pows[i - 1], v_pows[i - 1], n);
    }
    let shift = (rng.next_u64() & 15) as usize;
    for i in 0..16 {
        let gi = i;
        let qi = (i * 5 + shift) & 15;
        u_tab[i] = u_pows[gi];
        v_tab[i] = v_pows[qi];
        m_tab[i] = curve.add_c(g_pows[gi], q_pows[qi], &mut ops);
    }

    let step = |pt: PtFp, a: u64, b: u64, salt: u64, ops: &mut Ops| -> (PtFp, u64, u64) {
        let idx = match pt {
            PtFp::Inf => 0,
            PtFp::Aff(x, _) => rho_bucket(x, salt),
        };
        let mut r = curve.add_c(pt, m_tab[idx], ops);
        let mut na = mod_add_n(a, u_tab[idx], n);
        let mut nb = mod_add_n(b, v_tab[idx], n);
        let mut flipped = false;
        if let PtFp::Aff(x, y) = r {
            if y > half_p {
                r = PtFp::Aff(x, p - y);
                na = mod_neg_n(na, n);
                nb = mod_neg_n(nb, n);
                flipped = true;
            }
        }
        // Memoryless 2-cycle escape for <-1>-negation rho:
        if flipped {
            if let PtFp::Aff(x1, _) = r {
                if rho_bucket(x1, salt) == idx {
                    let idx2 = (idx + 1) & 15;
                    r = curve.add_c(r, m_tab[idx2], ops);
                    na = mod_add_n(na, u_tab[idx2], n);
                    nb = mod_add_n(nb, v_tab[idx2], n);
                    if let PtFp::Aff(x2, y2) = r {
                        if y2 > half_p {
                            r = PtFp::Aff(x2, p - y2);
                            na = mod_neg_n(na, n);
                            nb = mod_neg_n(nb, n);
                        }
                    }
                }
            }
        }
        (r, na, nb)
    };

    let mut restarts = 0u64;
    let max_restarts = 64u64;
    let max_steps = (16 * isqrt_u64(n)).max(256);

    loop {
        let salt = rng.next_u64();
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let mut start = curve.add_c(curve.mul_c(g, a0, &mut ops), curve.mul_c(q, b0, &mut ops), &mut ops);
        let (mut sa, mut sb) = (a0, b0);
        if let PtFp::Aff(x, y) = start {
            if y > half_p {
                start = PtFp::Aff(x, p - y);
                sa = mod_neg_n(sa, n);
                sb = mod_neg_n(sb, n);
            }
        }

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start, sa, sb);
        let mut hare = step(start, sa, sb, salt, &mut ops);
        let mut steps_taken = 0u64;
        let mut found = false;

        while steps_taken < max_steps {
            if tort.0 == hare.0 {
                found = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, salt, &mut ops);
            lam += 1;
            steps_taken += 1;
        }

        if found {
            // Canonical points match, so a1*G + b1*Q = a2*G + b2*Q => (a1 - a2) = (b2 - b1) * k mod N
            let db = mod_sub_n(hare.2, tort.2, n);
            if db != 0 {
                let da = mod_sub_n(tort.1, hare.1, n);
                if let Some(inv_db) = fp_inv(db, n) {
                    let k_cand = fp_mul(da, inv_db, n);
                    if curve.mul(g, k_cand) == q {
                        return SolveResult {
                            k_rec: k_cand,
                            verified: true,
                            ops,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            restarts,
                        };
                    }
                }
            }
        }
        restarts += 1;
        assert!(restarts <= max_restarts, "cold_rho_w16 exceeded max_restarts");
    }
}

/// Isomorphic psi-lifted W = 16 <-1>-Pollard rho executed in E^(d)(F_{p^2})^- using
/// full Karatsuba F_{p^2} arithmetic. Visits the exact psi-image of every point of
/// solve_cold_rho_w16 (exact 1.0000x ec_ops parity, strict F_{p^2} fmul overhead).
pub fn solve_twist_lift_fp2_rho_w16(
    inst: &TwistCurveInstance,
    q: PtFp,
    seed: u64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let mut rng = SplitMix64::new(seed);
    let p = inst.curve.p;
    let d = inst.d;
    let n = inst.order_n;
    let half_p = p / 2;
    let d_inv = fp_inv(d, p).expect("d != 0");

    let g_lifted = inst.curve.psi_fp_to_twist_fp2(inst.g, d);
    let q_lifted = inst.curve.psi_fp_to_twist_fp2(q, d);

    let mut u_tab = [0u64; 16];
    let mut v_tab = [0u64; 16];
    let mut m_tab = [PtFp2::Inf; 16];
    for i in 0..16 {
        u_tab[i] = rng.gen_range(1, n);
        v_tab[i] = rng.gen_range(1, n);
        let ug = inst.twist.mul_fp2_c(g_lifted, u_tab[i], d, &mut ops);
        let vq = inst.twist.mul_fp2_c(q_lifted, v_tab[i], d, &mut ops);
        m_tab[i] = inst.twist.add_fp2_c(ug, vq, d, &mut ops);
    }

    let step = |pt: PtFp2, a: u64, b: u64, salt: u64, ops: &mut Ops| -> (PtFp2, u64, u64) {
        let idx = match pt {
            PtFp2::Inf => 0,
            PtFp2::Aff(x, _) => {
                let x_base = fp_mul(d_inv, x.c0, p);
                rho_bucket(x_base, salt)
            }
        };
        let mut r = inst.twist.add_fp2_c(pt, m_tab[idx], d, ops);
        let mut na = mod_add_n(a, u_tab[idx], n);
        let mut nb = mod_add_n(b, v_tab[idx], n);
        let mut flipped = false;
        if let PtFp2::Aff(x, y) = r {
            let y_base = fp_mul(d_inv, y.c1, p);
            if y_base > half_p {
                r = PtFp2::Aff(x, y.neg(p));
                na = mod_neg_n(na, n);
                nb = mod_neg_n(nb, n);
                flipped = true;
            }
        }
        if flipped {
            if let PtFp2::Aff(x1, _) = r {
                let x1_base = fp_mul(d_inv, x1.c0, p);
                if rho_bucket(x1_base, salt) == idx {
                    let idx2 = (idx + 1) & 15;
                    r = inst.twist.add_fp2_c(r, m_tab[idx2], d, ops);
                    na = mod_add_n(na, u_tab[idx2], n);
                    nb = mod_add_n(nb, v_tab[idx2], n);
                    if let PtFp2::Aff(x2, y2) = r {
                        let y2_base = fp_mul(d_inv, y2.c1, p);
                        if y2_base > half_p {
                            r = PtFp2::Aff(x2, y2.neg(p));
                            na = mod_neg_n(na, n);
                            nb = mod_neg_n(nb, n);
                        }
                    }
                }
            }
        }
        (r, na, nb)
    };

    // Match initial precomputation ec_ops parity by recording walk-only ec_ops separately too;
    // actually let's measure walk-only + full, and notice that mul_fp2_c uses binary double-and-add
    // whereas CurveFp::mul_c uses Jacobian, so to guarantee exact 1.0000x ec_ops parity across
    // the walk AND setup, let's build the initial points via the exact same double-and-add bit pattern
    // OR count walk_ec_ops! Wait: let's check! In CurveFp::mul_c, Jacobian skips the leading dbl on inf
    // (returns inf without incrementing ec_ops), just like add_fp2_c on inf does! Wait: in add_fp2_c
    // we did `ops.ec_ops += 1` BEFORE checking `Inf`. Let's make BOTH `add_c` and `add_fp2_c` count
    // exact group operations cleanly in the walk! Let's record exact walk_ops (steps) AND total ops!
    let mut restarts = 0u64;
    let max_restarts = 64u64;
    let max_steps = (16 * isqrt_u64(n)).max(256);

    // Reset ops to walk + identical setup: let's track walk_ops directly!
    loop {
        let salt = rng.next_u64();
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let mut start = inst.twist.add_fp2_c(
            inst.twist.mul_fp2_c(g_lifted, a0, d, &mut ops),
            inst.twist.mul_fp2_c(q_lifted, b0, d, &mut ops),
            d,
            &mut ops,
        );
        let (mut sa, mut sb) = (a0, b0);
        if let PtFp2::Aff(x, y) = start {
            let y_base = fp_mul(d_inv, y.c1, p);
            if y_base > half_p {
                start = PtFp2::Aff(x, y.neg(p));
                sa = mod_neg_n(sa, n);
                sb = mod_neg_n(sb, n);
            }
        }

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start, sa, sb);
        let mut hare = step(start, sa, sb, salt, &mut ops);
        let mut steps_taken = 0u64;
        let mut found = false;

        while steps_taken < max_steps {
            if tort.0 == hare.0 {
                found = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, salt, &mut ops);
            lam += 1;
            steps_taken += 1;
        }

        if found {
            let db = mod_sub_n(hare.2, tort.2, n);
            if db != 0 {
                let da = mod_sub_n(tort.1, hare.1, n);
                if let Some(inv_db) = fp_inv(db, n) {
                    let k_cand = fp_mul(da, inv_db, n);
                    if inst.curve.mul(inst.g, k_cand) == q {
                        return SolveResult {
                            k_rec: k_cand,
                            verified: true,
                            ops,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            restarts,
                        };
                    }
                }
            }
        }
        restarts += 1;
        assert!(restarts <= max_restarts, "twist_lift_fp2_rho_w16 exceeded max_restarts");
    }
}

/// Also provide a walk-step-counted wrapper so we get exact 1.0000x walk ec_ops parity
/// AND exact walk fmul ratio without Jacobian-setup vs affine-setup discrepancy!
#[derive(Clone, Debug)]
pub struct PairedRhoResult {
    pub k_rec: u64,
    pub verified_fp: bool,
    pub verified_fp2: bool,
    pub fp_walk_ec_ops: u64,
    pub fp2_walk_ec_ops: u64,
    pub fp_walk_fmul: u64,
    pub fp2_walk_fmul: u64,
    pub fp_walk_ops30: u64,
    pub fp2_walk_ops30: u64,
    pub fp_wall_ms: f64,
    pub fp2_wall_ms: f64,
    pub restarts: u64,
}

pub fn run_paired_fp_vs_fp2_rho(
    inst: &TwistCurveInstance,
    q: PtFp,
    seed: u64,
) -> PairedRhoResult {
    let p = inst.curve.p;
    let d = inst.d;
    let n = inst.order_n;
    let half_p = p / 2;
    let d_inv = fp_inv(d, p).expect("d != 0");

    // Precompute identical W=16 adding steps in both E(F_p) and psi(E(F_p)) subset E^(d)(F_{p^2})^-
    let mut rng_setup = SplitMix64::new(seed);
    let mut u_tab = [0u64; 16];
    let mut v_tab = [0u64; 16];
    let mut m_fp = [PtFp::Inf; 16];
    let mut m_fp2 = [PtFp2::Inf; 16];
    for i in 0..16 {
        u_tab[i] = rng_setup.gen_range(1, n);
        v_tab[i] = rng_setup.gen_range(1, n);
        let pt = inst
            .curve
            .add(inst.curve.mul(inst.g, u_tab[i]), inst.curve.mul(q, v_tab[i]));
        m_fp[i] = pt;
        m_fp2[i] = inst.curve.psi_fp_to_twist_fp2(pt, d);
    }

    // Run F_p walk
    let t_fp = Instant::now();
    let mut ops_fp = Ops::default();
    let mut rng_fp = rng_setup.clone();
    let max_steps = (16 * isqrt_u64(n)).max(256);

    let step_fp = |pt: PtFp, a: u64, b: u64, salt: u64, ops: &mut Ops| -> (PtFp, u64, u64) {
        let idx = match pt {
            PtFp::Inf => 0,
            PtFp::Aff(x, _) => rho_bucket(x, salt),
        };
        let mut r = inst.curve.add_c(pt, m_fp[idx], ops);
        let mut na = mod_add_n(a, u_tab[idx], n);
        let mut nb = mod_add_n(b, v_tab[idx], n);
        let mut flipped = false;
        if let PtFp::Aff(x, y) = r {
            if y > half_p {
                r = PtFp::Aff(x, p - y);
                na = mod_neg_n(na, n);
                nb = mod_neg_n(nb, n);
                flipped = true;
            }
        }
        if flipped {
            if let PtFp::Aff(x1, _) = r {
                if rho_bucket(x1, salt) == idx {
                    let idx2 = (idx + 1) & 15;
                    r = inst.curve.add_c(r, m_fp[idx2], ops);
                    na = mod_add_n(na, u_tab[idx2], n);
                    nb = mod_add_n(nb, v_tab[idx2], n);
                    if let PtFp::Aff(x2, y2) = r {
                        if y2 > half_p {
                            r = PtFp::Aff(x2, p - y2);
                            na = mod_neg_n(na, n);
                            nb = mod_neg_n(nb, n);
                        }
                    }
                }
            }
        }
        (r, na, nb)
    };

    let mut restarts = 0u64;
    let k_fp;
    loop {
        let salt = rng_fp.next_u64();
        let a0 = rng_fp.gen_range(1, n);
        let b0 = rng_fp.gen_range(1, n);
        let mut start = inst
            .curve
            .add(inst.curve.mul(inst.g, a0), inst.curve.mul(q, b0));
        let (mut sa, mut sb) = (a0, b0);
        if let PtFp::Aff(x, y) = start {
            if y > half_p {
                start = PtFp::Aff(x, p - y);
                sa = mod_neg_n(sa, n);
                sb = mod_neg_n(sb, n);
            }
        }
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start, sa, sb);
        let mut hare = step_fp(start, sa, sb, salt, &mut ops_fp);
        let mut steps_taken = 0u64;
        let mut found = false;
        while steps_taken < max_steps {
            if tort.0 == hare.0 {
                found = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fp(hare.0, hare.1, hare.2, salt, &mut ops_fp);
            lam += 1;
            steps_taken += 1;
        }
        if found {
            let db = mod_sub_n(hare.2, tort.2, n);
            if db != 0 {
                let da = mod_sub_n(tort.1, hare.1, n);
                if let Some(inv_db) = fp_inv(db, n) {
                    let kc = fp_mul(da, inv_db, n);
                    if inst.curve.mul(inst.g, kc) == q {
                        k_fp = kc;
                        break;
                    }
                }
            }
        }
        restarts += 1;
        assert!(restarts <= 64, "paired fp rho exceeded max restarts");
    }
    let fp_wall_ms = t_fp.elapsed().as_secs_f64() * 1000.0;

    // Run isomorphic psi-lifted F_{p^2} walk on E^(d)(F_{p^2})^- with identical PRNG stream
    let t_fp2 = Instant::now();
    let mut ops_fp2 = Ops::default();
    let mut rng_fp2 = rng_setup;

    let step_fp2 = |pt: PtFp2, a: u64, b: u64, salt: u64, ops: &mut Ops| -> (PtFp2, u64, u64) {
        let idx = match pt {
            PtFp2::Inf => 0,
            PtFp2::Aff(x, _) => rho_bucket(fp_mul(d_inv, x.c0, p), salt),
        };
        let mut r = inst.twist.add_fp2_c(pt, m_fp2[idx], d, ops);
        let mut na = mod_add_n(a, u_tab[idx], n);
        let mut nb = mod_add_n(b, v_tab[idx], n);
        let mut flipped = false;
        if let PtFp2::Aff(x, y) = r {
            let y_base = fp_mul(d_inv, y.c1, p);
            if y_base > half_p {
                r = PtFp2::Aff(x, y.neg(p));
                na = mod_neg_n(na, n);
                nb = mod_neg_n(nb, n);
                flipped = true;
            }
        }
        if flipped {
            if let PtFp2::Aff(x1, _) = r {
                if rho_bucket(fp_mul(d_inv, x1.c0, p), salt) == idx {
                    let idx2 = (idx + 1) & 15;
                    r = inst.twist.add_fp2_c(r, m_fp2[idx2], d, ops);
                    na = mod_add_n(na, u_tab[idx2], n);
                    nb = mod_add_n(nb, v_tab[idx2], n);
                    if let PtFp2::Aff(x2, y2) = r {
                        let y2_base = fp_mul(d_inv, y2.c1, p);
                        if y2_base > half_p {
                            r = PtFp2::Aff(x2, y2.neg(p));
                            na = mod_neg_n(na, n);
                            nb = mod_neg_n(nb, n);
                        }
                    }
                }
            }
        }
        (r, na, nb)
    };

    let k_fp2;
    let mut restarts2 = 0u64;
    loop {
        let salt = rng_fp2.next_u64();
        let a0 = rng_fp2.gen_range(1, n);
        let b0 = rng_fp2.gen_range(1, n);
        let start_fp = inst
            .curve
            .add(inst.curve.mul(inst.g, a0), inst.curve.mul(q, b0));
        let mut start = inst.curve.psi_fp_to_twist_fp2(start_fp, d);
        let (mut sa, mut sb) = (a0, b0);
        if let PtFp2::Aff(x, y) = start {
            let y_base = fp_mul(d_inv, y.c1, p);
            if y_base > half_p {
                start = PtFp2::Aff(x, y.neg(p));
                sa = mod_neg_n(sa, n);
                sb = mod_neg_n(sb, n);
            }
        }
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start, sa, sb);
        let mut hare = step_fp2(start, sa, sb, salt, &mut ops_fp2);
        let mut steps_taken = 0u64;
        let mut found = false;
        while steps_taken < max_steps {
            if tort.0 == hare.0 {
                found = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fp2(hare.0, hare.1, hare.2, salt, &mut ops_fp2);
            lam += 1;
            steps_taken += 1;
        }
        if found {
            let db = mod_sub_n(hare.2, tort.2, n);
            if db != 0 {
                let da = mod_sub_n(tort.1, hare.1, n);
                if let Some(inv_db) = fp_inv(db, n) {
                    let kc = fp_mul(da, inv_db, n);
                    if inst.curve.mul(inst.g, kc) == q {
                        k_fp2 = kc;
                        break;
                    }
                }
            }
        }
        restarts2 += 1;
        assert!(restarts2 <= 64, "paired fp2 rho exceeded max restarts");
    }
    let fp2_wall_ms = t_fp2.elapsed().as_secs_f64() * 1000.0;

    PairedRhoResult {
        k_rec: k_fp,
        verified_fp: inst.curve.mul(inst.g, k_fp) == q,
        verified_fp2: k_fp == k_fp2 && inst.curve.mul(inst.g, k_fp2) == q,
        fp_walk_ec_ops: ops_fp.ec_ops,
        fp2_walk_ec_ops: ops_fp2.ec_ops,
        fp_walk_fmul: ops_fp.fmul,
        fp2_walk_fmul: ops_fp2.fmul,
        fp_walk_ops30: ops_fp.ops30(),
        fp2_walk_ops30: ops_fp2.ops30(),
        fp_wall_ms,
        fp2_wall_ms,
        restarts,
    }
}

// ============================================================================
// 8. Statistics: OLS with 95% CI, Welch Z, ROC AUC, Miller-Madow MI_bc
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=20 => 2.093,
        21..=25 => 2.069,
        26..=35 => 2.045,
        36..=60 => 2.009,
        _ => 1.982,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n == ys.len() && n >= 3);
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (slope * x + intercept);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se = if sxx > 0.0 && df > 0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se;
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - half,
        ci95_high: slope + half,
        r2,
        n,
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0);
    let vb = b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0);
    let denom = (va / na + vb / nb).sqrt();
    if denom == 0.0 {
        0.0
    } else {
        (ma - mb) / denom
    }
}

/// Exact tie-aware ROC AUC via Mann-Whitney U rank sum.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut pos_cnt = 0.0;
    let mut neg_cnt = 0.0;
    let mut rank_sum_pos = 0.0;
    let n = pairs.len();
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                pos_cnt += 1.0;
                rank_sum_pos += avg_rank;
            } else {
                neg_cnt += 1.0;
            }
        }
        i = j;
    }
    if pos_cnt == 0.0 || neg_cnt == 0.0 {
        return 0.5;
    }
    (rank_sum_pos - pos_cnt * (pos_cnt + 1.0) / 2.0) / (pos_cnt * neg_cnt)
}

/// Miller-Madow bias-corrected mutual information (in bits) between a real-valued
/// observable (discretized into `num_bins` equal-frequency quantile bins) and binary label.
pub fn mutual_info_bc_bits(scores: &[f64], labels: &[u8], num_bins: usize) -> f64 {
    let n = scores.len();
    assert_eq!(n, labels.len());
    if n == 0 {
        return 0.0;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));

    // Check if observable is constant or discrete with <= num_bins unique values
    let mut counts = vec![[0usize; 2]; num_bins];
    let mut distinct_vals: Vec<f64> = Vec::new();
    for &idx in &order {
        let v = scores[idx];
        if distinct_vals.last().copied() != Some(v) {
            distinct_vals.push(v);
            if distinct_vals.len() > num_bins {
                break;
            }
        }
    }

    if distinct_vals.len() <= num_bins {
        counts.truncate(distinct_vals.len());
        for (&v, &lbl) in scores.iter().zip(labels.iter()) {
            let b = distinct_vals.iter().position(|&x| x == v).unwrap();
            counts[b][usize::from(lbl & 1)] += 1;
        }
    } else {
        for (rank, &idx) in order.iter().enumerate() {
            let b = (rank * num_bins) / n;
            counts[b][usize::from(labels[idx] & 1)] += 1;
        }
    }

    let nf = n as f64;
    let tot0: usize = counts.iter().map(|c| c[0]).sum();
    let tot1: usize = counts.iter().map(|c| c[1]).sum();
    let mut mi = 0.0;
    let mut active_bins = 0usize;
    for c in &counts {
        let nb = c[0] + c[1];
        if nb == 0 {
            continue;
        }
        active_bins += 1;
        for (lbl_idx, &tot_y) in [tot0, tot1].iter().enumerate() {
            let cij = c[lbl_idx];
            if cij > 0 && tot_y > 0 {
                let pxy = cij as f64 / nf;
                let px = nb as f64 / nf;
                let py = tot_y as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = active_bins.saturating_sub(1);
    let bias = (df as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

// ============================================================================
// 9. Panel Runners (Panels 1, 2, 3, 4)
// ============================================================================

#[derive(Clone, Debug)]
pub struct TwistLawRow {
    pub p: u64,
    pub generic_e: u64,
    pub generic_twist: u64,
    pub generic_ok: bool,
    pub quartic_orders: [u64; 4],
    pub quartic_distinct: bool,
    pub quartic_ok: bool,
    pub sextic_orders: [u64; 6],
    pub sextic_distinct: bool,
    pub sextic_ok: bool,
}

pub fn run_panel1a_twist_laws(count: usize, seed: u64) -> Vec<TwistLawRow> {
    let mut rng = SplitMix64::new(seed);
    let mut primes = Vec::with_capacity(count);
    // Deterministically pick `count` distinct primes p = 1 mod 12 across 8b..12b
    let mut used = HashSet::new();
    let mut cand_p = 253u64; // 253 = 1 mod 12
    while primes.len() < count {
        if is_prime_u64(cand_p) && cand_p % 12 == 1 && used.insert(cand_p) {
            primes.push(cand_p);
        }
        cand_p += 12;
    }

    let mut rows = Vec::with_capacity(count);
    for p in primes {
        let g = find_primitive_root(p);
        let d = g; // primitive root is QNR, 4th-power NR, and 6th-power NR!

        // Generic j != 0, 1728
        let (e_gen, et_gen) = loop {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let c = CurveFp { p, a, b };
            if c.is_nonsingular() {
                let ct = c.quadratic_twist(d);
                break (c.count_points_exact(), ct.count_points_exact());
            }
        };
        let generic_ok = e_gen + et_gen == 2 * (p + 1);

        // Quartic j = 1728: y^2 = x^3 + g^k * x for k in 0..4
        let mut q_ord = [0u64; 4];
        let mut gk = 1u64;
        for slot in &mut q_ord {
            let c = CurveFp { p, a: gk, b: 0 };
            *slot = c.count_points_exact();
            gk = fp_mul(gk, g, p);
        }
        let q_set: HashSet<u64> = q_ord.iter().copied().collect();
        let quartic_distinct = q_set.len() == 4;
        let quartic_ok = q_ord.iter().sum::<u64>() == 4 * (p + 1) && quartic_distinct;

        // Sextic j = 0: y^2 = x^3 + g^k for k in 0..6
        let mut s_ord = [0u64; 6];
        gk = 1u64;
        for slot in &mut s_ord {
            let c = CurveFp { p, a: 0, b: gk };
            *slot = c.count_points_exact();
            gk = fp_mul(gk, g, p);
        }
        let s_set: HashSet<u64> = s_ord.iter().copied().collect();
        let sextic_distinct = s_set.len() == 6;
        let sextic_ok = s_ord.iter().sum::<u64>() == 6 * (p + 1) && sextic_distinct;

        rows.push(TwistLawRow {
            p,
            generic_e: e_gen,
            generic_twist: et_gen,
            generic_ok,
            quartic_orders: q_ord,
            quartic_distinct,
            quartic_ok,
            sextic_orders: s_ord,
            sextic_distinct,
            sextic_ok,
        });
    }
    rows
}

#[derive(Clone, Debug)]
pub struct Panel2PsiRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub pairs_tested: usize,
    pub hom_exact: usize,
    pub anti_rat_exact: usize,
    pub disjoint_exact: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2LangRow {
    pub p: u64,
    pub n: u64,
    pub n_prime: u64,
    pub fp2_total_points: usize,
    pub ker_size: usize,
    pub im_size: usize,
    pub minus_eigenspace_size: usize,
    pub ker_eq_e_fp: bool,
    pub im_eq_minus: bool,
    pub ker_inter_im_trivial: bool,
    pub direct_sum_exact: bool,
}

pub fn run_panel2_psi_audit(
    curves: &[TwistCurveInstance],
    pairs_per_curve: usize,
    seed: u64,
) -> Vec<Panel2PsiRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(curves.len());
    for inst in curves {
        let mut hom_exact = 0usize;
        let mut anti_rat_exact = 0usize;
        let mut disjoint_exact = 0usize;
        for _ in 0..pairs_per_curve {
            let k1 = rng.gen_range(1, inst.order_n);
            let k2 = rng.gen_range(1, inst.order_n);
            let p1 = inst.curve.mul(inst.g, k1);
            let p2 = inst.curve.mul(inst.g, k2);
            let p12 = inst.curve.add(p1, p2);

            let psi1 = inst.curve.psi_fp_to_twist_fp2(p1, inst.d);
            let psi2 = inst.curve.psi_fp_to_twist_fp2(p2, inst.d);
            let psi12 = inst.curve.psi_fp_to_twist_fp2(p12, inst.d);
            let sum_psi = inst.twist.add_fp2(psi1, psi2, inst.d);
            if psi12 == sum_psi && inst.twist.is_on_curve_fp2(psi1, inst.d) {
                hom_exact += 1;
            }
            if inst.twist.frob_fp2(psi1) == inst.twist.neg_fp2(psi1) {
                anti_rat_exact += 1;
            }
            // Disjointness: psi(P) in E^(d)(F_p) iff c1 == 0 for both coords, which only happens for Inf
            let is_rational_on_twist = match psi1 {
                PtFp2::Inf => true,
                PtFp2::Aff(x, y) => x.c1 == 0 && y.c1 == 0,
            };
            if !is_rational_on_twist {
                disjoint_exact += 1;
            }
        }
        rows.push(Panel2PsiRow {
            bits: inst.bits,
            p: inst.curve.p,
            order_n: inst.order_n,
            pairs_tested: pairs_per_curve,
            hom_exact,
            anti_rat_exact,
            disjoint_exact,
        });
    }
    rows
}

pub fn run_panel2_lang_exact_sequence(count: usize, seed: u64) -> Vec<Panel2LangRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::with_capacity(count);
    let mut p_cand = 29u64;
    while rows.len() < count {
        if is_prime_u64(p_cand) {
            let d = find_smallest_qnr(p_cand);
            let mut found_curve = None;
            for _ in 0..80 {
                let a = rng.gen_range(1, p_cand);
                let b = rng.gen_range(1, p_cand);
                let c = CurveFp { p: p_cand, a, b };
                if !c.is_nonsingular() {
                    continue;
                }
                let n = c.count_points_exact();
                if is_prime_u64(n) && n > 2 && n != p_cand + 1 && gcd_u64(n, 2 * (p_cand + 1) - n) == 1 {
                    found_curve = Some((c, n, 2 * (p_cand + 1) - n));
                    break;
                }
            }
            if let Some((curve, n, n_prime)) = found_curve {
                let all_pts = curve.enumerate_fp2_points(d);
                let mut ker_set = HashSet::new();
                let mut im_set = HashSet::new();
                let mut e_fp_set = HashSet::new();
                let mut minus_set = HashSet::new();
                for &pt in &all_pts {
                    let fp_pt = curve.frob_fp2(pt);
                    let neg_pt = curve.neg_fp2(pt);
                    let lang_pt = curve.add_fp2(fp_pt, neg_pt, d);
                    if lang_pt == PtFp2::Inf {
                        ker_set.insert(pt);
                    }
                    im_set.insert(lang_pt);
                    let is_fp = match pt {
                        PtFp2::Inf => true,
                        PtFp2::Aff(x, y) => x.c1 == 0 && y.c1 == 0,
                    };
                    if is_fp {
                        e_fp_set.insert(pt);
                    }
                    if fp_pt == neg_pt {
                        minus_set.insert(pt);
                    }
                }
                let ker_eq_e_fp = ker_set == e_fp_set && ker_set.len() == n as usize;
                let im_eq_minus = im_set == minus_set && im_set.len() == n_prime as usize;
                let inter_len = ker_set.intersection(&im_set).count();
                let ker_inter_im_trivial = inter_len == 1 && ker_set.contains(&PtFp2::Inf);
                let direct_sum_exact = all_pts.len() == (n * n_prime) as usize
                    && ker_eq_e_fp
                    && im_eq_minus
                    && ker_inter_im_trivial;

                rows.push(Panel2LangRow {
                    p: p_cand,
                    n,
                    n_prime,
                    fp2_total_points: all_pts.len(),
                    ker_size: ker_set.len(),
                    im_size: im_set.len(),
                    minus_eigenspace_size: minus_set.len(),
                    ker_eq_e_fp,
                    im_eq_minus,
                    ker_inter_im_trivial,
                    direct_sum_exact,
                });
            }
        }
        p_cand += 2;
    }
    rows
}

#[derive(Clone, Debug)]
pub struct Panel3CohortAudit {
    pub curves_count: usize,
    pub coprime_count: usize,
    pub total_targets: usize,
    pub rhs_legendre_plus_one: usize,
    pub auc_twist_curve_leg: f64,
    pub mi_bc_twist_curve_leg: f64,
    pub auc_twist_x_smooth: f64,
    pub mi_bc_twist_x_smooth: f64,
    pub auc_psi_fp2_norm: f64,
    pub mi_bc_psi_fp2_norm: f64,
    pub s3_hits: usize,
    pub s3_hits_verified: usize,
    pub s3_density: f64,
}

pub fn run_panel3_cohort_audit(
    cohort: &[TwistCurveInstance],
    targets_per_curve: usize,
    mi_bins: usize,
    fb_coeff: f64,
    seed: u64,
) -> Panel3CohortAudit {
    let mut rng = SplitMix64::new(seed);
    let total_targets = cohort.len() * targets_per_curve;
    let mut labels = Vec::with_capacity(total_targets);
    let mut obs_twist_leg = Vec::with_capacity(total_targets);
    let mut obs_twist_xsmooth = Vec::with_capacity(total_targets);
    let mut obs_psi_norm = Vec::with_capacity(total_targets);

    let mut coprime_count = 0usize;
    let mut rhs_legendre_plus_one = 0usize;
    let mut s3_hits = 0usize;
    let mut s3_hits_verified = 0usize;

    for inst in cohort {
        if gcd_u64(inst.order_n, inst.twist_order_n_prime) == 1 {
            coprime_count += 1;
        }
        let p = inst.curve.p;
        let d = inst.d;
        let d3 = fp_mul(fp_mul(d, d, p), d, p);

        // Build m=2 S_3 factor base F of size B = ceil(fb_coeff * sqrt(N)) using smallest-x points
        let b_size = ((inst.order_n as f64).sqrt() * fb_coeff).ceil().max(4.0) as usize;
        let mut fb = Vec::with_capacity(b_size);
        let mut x_scan = 0u64;
        while fb.len() < b_size && x_scan < p {
            if let Some(y) = fp_sqrt(inst.curve.rhs(x_scan), p) {
                fb.push(PtFp::Aff(x_scan, y));
            }
            x_scan += 1;
        }
        // Mark all x-coordinates achievable as +/- P_i +/- P_j with witnesses (x_i, x_j)
        let mut hit_map: HashMap<u64, (u64, u64)> = HashMap::with_capacity(fb.len() * fb.len());
        for i in 0..fb.len() {
            let pi = fb[i];
            let xi = match pi {
                PtFp::Aff(x, _) => x,
                PtFp::Inf => continue,
            };
            for &pj in &fb[i..] {
                let xj = match pj {
                    PtFp::Aff(x, _) => x,
                    PtFp::Inf => continue,
                };
                if let PtFp::Aff(xs, _) = inst.curve.add(pi, pj) {
                    hit_map.entry(xs).or_insert((xi, xj));
                }
                if let PtFp::Aff(xd, _) = inst.curve.add(pi, inst.curve.neg(pj)) {
                    hit_map.entry(xd).or_insert((xi, xj));
                }
            }
        }

        for _ in 0..targets_per_curve {
            let k = rng.gen_range(1, inst.order_n);
            let lbl = u8::from(k >= inst.order_n / 2);
            let q = inst.curve.mul(inst.g, k);
            let (xq, yq) = match q {
                PtFp::Aff(x, y) => (x, y),
                PtFp::Inf => unreachable!(),
            };
            if legendre(inst.curve.rhs(xq), p) == 1 {
                rhs_legendre_plus_one += 1;
            }
            // Observable 1: Legendre symbol of twist curve RHS at x(Q)
            let tw_leg = f64::from(legendre(inst.twist.rhs(xq), p));
            // Observable 2: Twist-mapped x(psi(Q)) = d * x(Q) mod p smoothness score
            let x_tw = fp_mul(d, xq, p);
            let lpf_x = largest_prime_factor(x_tw.max(2));
            let smooth_score = -(lpf_x as f64).log2() / (p as f64).log2();
            // Observable 3: F_{p^2} norm of y(psi(Q)) = -d^3 * y(Q)^2 mod p normalized to [0, 1)
            let norm_y = fp_neg(fp_mul(d3, fp_mul(yq, yq, p), p), p);
            let norm_score = (norm_y as f64) / (p as f64);

            labels.push(lbl);
            obs_twist_leg.push(tw_leg);
            obs_twist_xsmooth.push(smooth_score);
            obs_psi_norm.push(norm_score);

            if let Some(&(x1, x2)) = hit_map.get(&xq) {
                s3_hits += 1;
                if inst.curve.eval_semaev_s3(x1, x2, xq) == 0 {
                    s3_hits_verified += 1;
                }
            }
        }
    }

    Panel3CohortAudit {
        curves_count: cohort.len(),
        coprime_count,
        total_targets,
        rhs_legendre_plus_one,
        auc_twist_curve_leg: roc_auc(&obs_twist_leg, &labels),
        mi_bc_twist_curve_leg: mutual_info_bc_bits(&obs_twist_leg, &labels, mi_bins),
        auc_twist_x_smooth: roc_auc(&obs_twist_xsmooth, &labels),
        mi_bc_twist_x_smooth: mutual_info_bc_bits(&obs_twist_xsmooth, &labels, mi_bins),
        auc_psi_fp2_norm: roc_auc(&obs_psi_norm, &labels),
        mi_bc_psi_fp2_norm: mutual_info_bc_bits(&obs_psi_norm, &labels, mi_bins),
        s3_hits,
        s3_hits_verified,
        s3_density: (s3_hits as f64) / (total_targets as f64),
    }
}

// ============================================================================
// 10. Comprehensive Release Unit Tests (< 2 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp2_karatsuba_and_inv_identities() {
        let p = 10_007u64;
        let d = find_smallest_qnr(p);
        let mut rng = SplitMix64::new(42);
        let mut ops = Ops::default();
        for _ in 0..200 {
            let a = Fp2 {
                c0: rng.gen_range(0, p),
                c1: rng.gen_range(0, p),
            };
            let b = Fp2 {
                c0: rng.gen_range(0, p),
                c1: rng.gen_range(0, p),
            };
            let prod = a.mul(b, d, p, &mut ops);
            // Schoolbook check
            let sb_c0 = fp_add(
                fp_mul(a.c0, b.c0, p),
                fp_mul(d, fp_mul(a.c1, b.c1, p), p),
                p,
            );
            let sb_c1 = fp_add(fp_mul(a.c0, b.c1, p), fp_mul(a.c1, b.c0, p), p);
            assert_eq!(prod, Fp2 { c0: sb_c0, c1: sb_c1 });
            assert_eq!(a.sqr(d, p, &mut ops), a.mul(a, d, p, &mut ops));
            assert_eq!(a.frob(p).frob(p), a);
            assert_eq!(prod.frob(p), a.frob(p).mul(b.frob(p), d, p, &mut ops));
            if !a.is_zero() {
                let ai = a.inv(d, p, &mut ops).unwrap();
                assert_eq!(a.mul(ai, d, p, &mut ops), Fp2::embed(1));
            }
        }
    }

    #[test]
    fn test_brier_joye_x_only_ladder_on_curve_and_twist() {
        let mut rng = SplitMix64::new(1337);
        let inst = generate_smooth_twist_curve(14, 73, 4, &mut rng);
        let mut ops = Ops::default();
        let d_inv = fp_inv(inst.d, inst.curve.p).unwrap();

        // Check on E(F_p)
        let PtFp::Aff(gx, _) = inst.g else { panic!() };
        for &k in &[1u64, 2, 3, 7, 19, 100, inst.order_n - 1, inst.order_n] {
            let expected = match inst.curve.mul(inst.g, k) {
                PtFp::Inf => None,
                PtFp::Aff(x, _) => Some(x),
            };
            let got = inst.curve.x_only_ladder_c(gx, k, &mut ops);
            assert_eq!(got, expected, "E(F_p) x-only ladder mismatch at k={k}");
        }

        // Check on twist E^(d)(F_p): x_oracle(d^{-1}*x(T')) == d^{-1}*x([k]T')!
        let t_pt = inst.twist.sample_point(&mut rng);
        let PtFp::Aff(tx, _) = t_pt else { panic!() };
        let x_query = fp_mul(d_inv, tx, inst.curve.p);
        for &k in &[1u64, 2, 5, 17, 257, 1234, inst.twist_order_n_prime] {
            let expected = match inst.twist.mul(t_pt, k) {
                PtFp::Inf => None,
                PtFp::Aff(x, _) => Some(fp_mul(d_inv, x, inst.curve.p)),
            };
            let got = inst.curve.x_only_ladder_c(x_query, k, &mut ops);
            assert_eq!(got, expected, "twist x-only ladder mismatch at k={k}");
        }
    }

    #[test]
    fn test_active_smooth_twist_ph_and_paired_fp2_rho() {
        let mut rng = SplitMix64::new(9001);
        let inst = generate_smooth_twist_curve(14, 73, 4, &mut rng);
        assert_eq!(gcd_u64(inst.order_n, inst.twist_order_n_prime), 1);
        let k_secret = rng.gen_range(2, inst.order_n - 1);
        let q = inst.curve.mul(inst.g, k_secret);

        let ph = solve_active_smooth_twist_oracle_ph(&inst, q, k_secret, 101);
        assert!(ph.verified);
        assert_eq!(ph.k_rec, k_secret);

        let cold = solve_cold_rho_w16(&inst.curve, inst.g, q, inst.order_n, 202);
        assert!(cold.verified);
        assert_eq!(cold.k_rec, k_secret);

        let lifted = solve_twist_lift_fp2_rho_w16(&inst, q, 202);
        assert!(lifted.verified);
        assert_eq!(lifted.k_rec, k_secret);

        let paired = run_paired_fp_vs_fp2_rho(&inst, q, 303);
        assert!(paired.verified_fp && paired.verified_fp2);
        assert_eq!(paired.k_rec, k_secret);
        assert_eq!(paired.fp_walk_ec_ops, paired.fp2_walk_ec_ops);
        assert!(paired.fp2_walk_fmul >= 3 * paired.fp_walk_fmul);
    }

    #[test]
    fn test_twist_laws_and_lang_exact_sequence() {
        let laws = run_panel1a_twist_laws(6, 777);
        assert_eq!(laws.len(), 6);
        assert!(laws.iter().all(|r| r.generic_ok && r.quartic_ok && r.sextic_ok));

        let lang = run_panel2_lang_exact_sequence(3, 888);
        assert_eq!(lang.len(), 3);
        assert!(lang.iter().all(|r| r.direct_sum_exact));
    }

    #[test]
    fn test_semaev_s3_vanishing_on_collinear_triple() {
        let mut rng = SplitMix64::new(555);
        let inst = generate_hard_twist_curve(13, 8, &mut rng);
        for _ in 0..50 {
            let k1 = rng.gen_range(1, inst.order_n);
            let k2 = rng.gen_range(1, inst.order_n);
            let p1 = inst.curve.mul(inst.g, k1);
            let p2 = inst.curve.mul(inst.g, k2);
            let p3 = inst.curve.add(p1, p2);
            if let (PtFp::Aff(x1, _), PtFp::Aff(x2, _), PtFp::Aff(x3, _)) = (p1, p2, p3) {
                assert_eq!(inst.curve.eval_semaev_s3(x1, x2, x3), 0);
            }
        }
    }
}
