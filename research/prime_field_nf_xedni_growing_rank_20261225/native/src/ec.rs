//! Zero-dependency elliptic-curve arithmetic over `F_p`, `F_{p^2}`, and exact `Q` (`BigRat`),
//! deterministic SplitMix64 PRNG, prime/curve generation, and batched `W = 16` cycle-free Pollard rho.

use std::collections::HashMap;

use crate::bigint::{mod_inv_u64, BigInt, BigRat};

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        for _ in 0..64 {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
        self.next_u64() % bound
    }
}

pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all u64
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &bases {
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

pub fn legendre_u64(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    for cand in 2..p {
        if legendre_u64(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    for _ in 0..128 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while i < m && t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    None
}

/// Unique cube root of `a` mod `p` when `p == 2 (mod 3)`: `a^{(2p - 1)/3} mod p`.
pub fn mod_cbrt_p2mod3(a: u64, p: u64) -> u64 {
    debug_assert_eq!(p % 3, 2);
    let exp = (2 * u128::from(p) - 1) / 3;
    mod_pow(a % p, exp as u64, p)
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }
}

/// Short Weierstrass curve `y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: (u64, u64),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

impl CurveFp {
    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => {
                if y == 0 {
                    PointFp::Aff(x, 0)
                } else {
                    PointFp::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, cnt: &mut OpCounter) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                cnt.group_ops += 1;
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    // Double
                    let x1_2 = mod_mul(x1, x1, self.p);
                    let num = mod_add(mod_mul(3, x1_2, self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv_u64(den, self.p).expect("non-zero 2y");
                    let lam = mod_mul(num, inv, self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(lam2, mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cnt.fp_sqr += 2;
                    cnt.fp_mul += 3;
                    cnt.fp_inv += 1;
                    PointFp::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv_u64(den, self.p).expect("distinct x");
                    let lam = mod_mul(num, inv, self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cnt.fp_sqr += 1;
                    cnt.fp_mul += 2;
                    cnt.fp_inv += 1;
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: PointFp, cnt: &mut OpCounter) -> PointFp {
        let mut acc = PointFp::Inf;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if k & 1 == 1 {
                acc = self.add(acc, base, cnt);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, cnt);
            }
        }
        acc
    }

    pub fn mul_signed(&self, k: i64, base: PointFp, cnt: &mut OpCounter) -> PointFp {
        if k == 0 {
            PointFp::Inf
        } else if k > 0 {
            self.mul(k as u64, base, cnt)
        } else {
            self.neg(self.mul(k.unsigned_abs(), base, cnt))
        }
    }
}

/// Exact order `#E(F_p)` by Legendre sum (fast for `p <= 2^18`).
pub fn count_curve_order_fp(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        sum += i64::from(legendre_u64(rhs, p));
    }
    (i64::try_from(p).unwrap() + 1 + sum) as u64
}

pub fn find_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    prime_filter: impl Fn(u64) -> bool,
    exclude_primes: &[u64],
) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    for _ in 0..200_000 {
        let cand = lo + rng.next_range(span);
        let p = cand | 1;
        if p < 17 || !is_prime_u64(p) || !prime_filter(p) || exclude_primes.contains(&p) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            // Exclude j = 0 (a=0), j = 1728 (b=0), and singular curves 4a^3 + 27b^2 = 0
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let ord = count_curve_order_fp(p, a, b);
            if ord == p || ord < 17 || !is_prime_u64(ord) {
                continue;
            }
            // Find generator
            let mut dummy = OpCounter::default();
            for x in 1..p {
                let rhs = mod_add(
                    mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = mod_sqrt(rhs, p) {
                    if y == 0 {
                        continue;
                    }
                    let c = CurveFp {
                        p,
                        a,
                        b,
                        order: ord,
                        gen: (x, y),
                    };
                    if c.mul(ord, PointFp::Aff(x, y), &mut dummy) == PointFp::Inf {
                        return c;
                    }
                }
            }
        }
    }
    panic!("failed to find prime-order curve for bits={bits}");
}

/// Long Weierstrass curve `y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct LongWeierstrassFp {
    pub p: u64,
    pub a1: u64,
    pub a2: u64,
    pub a3: u64,
    pub a4: u64,
    pub a6: u64,
}

impl LongWeierstrassFp {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => {
                let p = self.p;
                let lhs = mod_add(
                    mod_add(mod_mul(y, y, p), mod_mul(self.a1, mod_mul(x, y, p), p), p),
                    mod_mul(self.a3, y, p),
                    p,
                );
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(
                    mod_add(
                        mod_add(mod_mul(x2, x, p), mod_mul(self.a2, x2, p), p),
                        mod_mul(self.a4, x, p),
                        p,
                    ),
                    self.a6,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => {
                let p = self.p;
                let shift = mod_add(mod_mul(self.a1, x, p), self.a3, p);
                let ny = mod_sub(0, mod_add(y, shift, p), p);
                PointFp::Aff(x, ny)
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, cnt: &mut OpCounter) -> PointFp {
        let p = self.p;
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                cnt.group_ops += 1;
                if x1 == x2 {
                    let neg_y1 = mod_sub(0, mod_add(y1, mod_add(mod_mul(self.a1, x1, p), self.a3, p), p), p);
                    if y2 == neg_y1 {
                        return PointFp::Inf;
                    }
                    let x1_2 = mod_mul(x1, x1, p);
                    let num = mod_sub(
                        mod_add(
                            mod_add(mod_mul(3, x1_2, p), mod_mul(2, mod_mul(self.a2, x1, p), p), p),
                            self.a4,
                            p,
                        ),
                        mod_mul(self.a1, y1, p),
                        p,
                    );
                    let den = mod_add(
                        mod_add(mod_add(y1, y1, p), mod_mul(self.a1, x1, p), p),
                        self.a3,
                        p,
                    );
                    let Some(inv) = mod_inv_u64(den, p) else {
                        return PointFp::Inf;
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(
                        mod_sub(
                            mod_add(mod_mul(lam, lam, p), mod_mul(self.a1, lam, p), p),
                            self.a2,
                            p,
                        ),
                        mod_add(x1, x1, p),
                        p,
                    );
                    let y3 = mod_sub(
                        mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p),
                        mod_add(mod_mul(self.a1, x3, p), self.a3, p),
                        p,
                    );
                    cnt.fp_sqr += 2;
                    cnt.fp_mul += 5;
                    cnt.fp_inv += 1;
                    PointFp::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv_u64(den, p).expect("distinct x");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(
                        mod_sub(
                            mod_sub(
                                mod_add(mod_mul(lam, lam, p), mod_mul(self.a1, lam, p), p),
                                self.a2,
                                p,
                            ),
                            x1,
                            p,
                        ),
                        x2,
                        p,
                    );
                    let y3 = mod_sub(
                        mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p),
                        mod_add(mod_mul(self.a1, x3, p), self.a3, p),
                        p,
                    );
                    cnt.fp_sqr += 1;
                    cnt.fp_mul += 4;
                    cnt.fp_inv += 1;
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_signed(&self, k: i64, base: PointFp, cnt: &mut OpCounter) -> PointFp {
        if k == 0 {
            return PointFp::Inf;
        }
        let mut n = k.unsigned_abs();
        let mut cur = base;
        let mut acc = PointFp::Inf;
        for _ in 0..64 {
            if n == 0 {
                break;
            }
            if n & 1 == 1 {
                acc = self.add(acc, cur, cnt);
            }
            n >>= 1;
            if n > 0 {
                cur = self.add(cur, cur, cnt);
            }
        }
        if k < 0 {
            self.neg(acc)
        } else {
            acc
        }
    }
}

/// Quadratic extension field `F_{p^2} = F_p[u] / (u^2 + c1*u + c0)` (irreducible mod `p`).
#[derive(Clone, Copy, Debug)]
pub struct Fp2Field {
    pub p: u64,
    pub c1: u64, // u^2 = -c1*u - c0
    pub c0: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct Fp2 {
    pub a0: u64,
    pub a1: u64,
}

impl Fp2Field {
    pub fn zero(&self) -> Fp2 {
        Fp2 { a0: 0, a1: 0 }
    }

    pub fn one(&self) -> Fp2 {
        Fp2 { a0: 1, a1: 0 }
    }

    pub fn embed_fp(&self, x: u64) -> Fp2 {
        Fp2 {
            a0: x % self.p,
            a1: 0,
        }
    }

    pub fn add(&self, x: Fp2, y: Fp2) -> Fp2 {
        Fp2 {
            a0: mod_add(x.a0, y.a0, self.p),
            a1: mod_add(x.a1, y.a1, self.p),
        }
    }

    pub fn sub(&self, x: Fp2, y: Fp2) -> Fp2 {
        Fp2 {
            a0: mod_sub(x.a0, y.a0, self.p),
            a1: mod_sub(x.a1, y.a1, self.p),
        }
    }

    pub fn neg(&self, x: Fp2) -> Fp2 {
        Fp2 {
            a0: if x.a0 == 0 { 0 } else { self.p - x.a0 },
            a1: if x.a1 == 0 { 0 } else { self.p - x.a1 },
        }
    }

    pub fn mul(&self, x: Fp2, y: Fp2) -> Fp2 {
        let p = self.p;
        let t0 = mod_mul(x.a0, y.a0, p);
        let t1 = mod_add(mod_mul(x.a0, y.a1, p), mod_mul(x.a1, y.a0, p), p);
        let t2 = mod_mul(x.a1, y.a1, p);
        // u^2 = -c1*u - c0
        let r0 = mod_sub(t0, mod_mul(t2, self.c0, p), p);
        let r1 = mod_sub(t1, mod_mul(t2, self.c1, p), p);
        Fp2 { a0: r0, a1: r1 }
    }

    pub fn inv(&self, x: Fp2) -> Option<Fp2> {
        if x.a0 == 0 && x.a1 == 0 {
            return None;
        }
        let p = self.p;
        // Conjugate of (a0 + a1 u) is (a0 - a1 c1) - a1 u
        let conj = Fp2 {
            a0: mod_sub(x.a0, mod_mul(x.a1, self.c1, p), p),
            a1: if x.a1 == 0 { 0 } else { p - x.a1 },
        };
        let norm = self.mul(x, conj).a0;
        let ninv = mod_inv_u64(norm, p)?;
        Some(Fp2 {
            a0: mod_mul(conj.a0, ninv, p),
            a1: mod_mul(conj.a1, ninv, p),
        })
    }

    pub fn pow(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut acc = self.one();
        for _ in 0..128 {
            if exp == 0 {
                break;
            }
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Square root in `F_{p^2}` via Euler criterion + Tonelli-Shanks-like quadratic norm formula.
    pub fn sqrt(&self, z: Fp2) -> Option<Fp2> {
        if z.a0 == 0 && z.a1 == 0 {
            return Some(z);
        }
        let p = self.p;
        let q = u128::from(p) * u128::from(p);
        if self.pow(z, (q - 1) / 2) != self.one() {
            return None;
        }
        // Standard Tonelli-Shanks in F_{p^2}
        let mut s = 0u32;
        let mut m_odd = q - 1;
        while m_odd & 1 == 0 {
            m_odd >>= 1;
            s += 1;
        }
        let mut non_res = Fp2 { a0: 1, a1: 1 };
        for t0 in 0..32u64 {
            for t1 in 1..32u64 {
                let cand = Fp2 {
                    a0: t0 % p,
                    a1: t1 % p,
                };
                if self.pow(cand, (q - 1) / 2) != self.one() {
                    non_res = cand;
                    break;
                }
            }
            if self.pow(non_res, (q - 1) / 2) != self.one() {
                break;
            }
        }
        let mut m = s;
        let mut c = self.pow(non_res, m_odd);
        let mut t = self.pow(z, m_odd);
        let mut r = self.pow(z, m_odd.div_ceil(2));
        for _ in 0..128 {
            if t == self.one() {
                return Some(r);
            }
            let mut i = 1u32;
            let mut t2 = self.mul(t, t);
            while i < m && t2 != self.one() {
                t2 = self.mul(t2, t2);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        None
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum PointFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp2 {
    pub field: Fp2Field,
    pub a: Fp2,
    pub b: Fp2,
}

impl CurveFp2 {
    pub fn neg(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x, self.field.neg(y)),
        }
    }

    pub fn add(&self, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        let f = self.field;
        match (p1, p2) {
            (PointFp2::Inf, q) | (q, PointFp2::Inf) => q,
            (PointFp2::Aff(x1, y1), PointFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2) == f.zero() {
                        return PointFp2::Inf;
                    }
                    let x1_2 = f.mul(x1, x1);
                    let num = f.add(f.mul(f.embed_fp(3), x1_2), self.a);
                    let den = f.add(y1, y1);
                    let Some(inv) = f.inv(den) else {
                        return PointFp2::Inf;
                    };
                    let lam = f.mul(num, inv);
                    let x3 = f.sub(f.mul(lam, lam), f.add(x1, x1));
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    PointFp2::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1);
                    let den = f.sub(x2, x1);
                    let inv = f.inv(den).expect("distinct x in Fp2");
                    let lam = f.mul(num, inv);
                    let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    PointFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_signed(&self, k: i64, base: PointFp2) -> PointFp2 {
        if k == 0 {
            return PointFp2::Inf;
        }
        let mut n = k.unsigned_abs();
        let mut cur = base;
        let mut acc = PointFp2::Inf;
        for _ in 0..64 {
            if n == 0 {
                break;
            }
            if n & 1 == 1 {
                acc = self.add(acc, cur);
            }
            n >>= 1;
            if n > 0 {
                cur = self.add(cur, cur);
            }
        }
        if k < 0 {
            self.neg(acc)
        } else {
            acc
        }
    }
}

/// Exact Long Weierstrass curve over `Q`: `y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6`.
#[derive(Clone, Debug)]
pub struct LongWeierstrassQ {
    pub a1: BigRat,
    pub a2: BigRat,
    pub a3: BigRat,
    pub a4: BigRat,
    pub a6: BigRat,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum PointQ {
    Inf,
    Aff(BigRat, BigRat),
}

impl LongWeierstrassQ {
    pub fn is_on_curve(&self, pt: &PointQ) -> bool {
        match pt {
            PointQ::Inf => true,
            PointQ::Aff(x, y) => {
                let lhs = y * y + &self.a1 * x * y + &self.a3 * y;
                let x2 = x * x;
                let rhs = &x2 * x + &self.a2 * &x2 + &self.a4 * x + &self.a6;
                lhs == rhs
            }
        }
    }

    /// Exact Tate discriminant `Delta = -b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6`.
    pub fn discriminant(&self) -> BigRat {
        let b2 = &self.a1 * &self.a1 + BigRat::from_i64(4) * &self.a2;
        let b4 = BigRat::from_i64(2) * &self.a4 + &self.a1 * &self.a3;
        let b6 = &self.a3 * &self.a3 + BigRat::from_i64(4) * &self.a6;
        let b8 = &self.a1 * &self.a1 * &self.a6
            + BigRat::from_i64(4) * &self.a2 * &self.a6
            - &self.a1 * &self.a3 * &self.a4
            + &self.a2 * &self.a3 * &self.a3
            - &self.a4 * &self.a4;
        let t1 = -(&b2 * &b2 * &b8);
        let t2 = -(BigRat::from_i64(8) * &b4 * &b4 * &b4);
        let t3 = -(BigRat::from_i64(27) * &b6 * &b6);
        let t4 = BigRat::from_i64(9) * &b2 * &b4 * &b6;
        t1 + t2 + t3 + t4
    }

    /// Integral scaling factor cleared to obtain an integral Long Weierstrass model, returning
    /// `log |Delta_integral|` (always `>= log |Delta_min|`).
    pub fn integral_log_abs_discriminant(&self) -> f64 {
        let mut u = BigInt::one();
        for coeff in [&self.a1, &self.a2, &self.a3, &self.a4, &self.a6] {
            let g = BigInt::gcd(&u, &coeff.den);
            u = &u.div_exact(&g) * &coeff.den;
        }
        let disc = self.discriminant();
        if disc.is_zero() {
            return 0.0;
        }
        // Under (x, y) -> (u^2 x, u^3 y), Delta scales by u^12
        let log_u = u.log_abs();
        (disc.num.log_abs() - disc.den.log_abs() + 12.0 * log_u).max(0.0)
    }

    pub fn reduce_mod_prime(&self, p: u64) -> Option<LongWeierstrassFp> {
        Some(LongWeierstrassFp {
            p,
            a1: self.a1.mod_prime(p)?,
            a2: self.a2.mod_prime(p)?,
            a3: self.a3.mod_prime(p)?,
            a4: self.a4.mod_prime(p)?,
            a6: self.a6.mod_prime(p)?,
        })
    }

    pub fn neg(&self, pt: &PointQ) -> PointQ {
        match pt {
            PointQ::Inf => PointQ::Inf,
            PointQ::Aff(x, y) => PointQ::Aff(x.clone(), -(y + &self.a1 * x + &self.a3)),
        }
    }

    pub fn add(&self, p1: &PointQ, p2: &PointQ) -> PointQ {
        match (p1, p2) {
            (PointQ::Inf, q) | (q, PointQ::Inf) => q.clone(),
            (PointQ::Aff(x1, y1), PointQ::Aff(x2, y2)) => {
                if x1 == x2 {
                    let neg_y1 = -(y1 + &self.a1 * x1 + &self.a3);
                    if y2 == &neg_y1 {
                        return PointQ::Inf;
                    }
                    let num = BigRat::from_i64(3) * x1 * x1
                        + BigRat::from_i64(2) * &self.a2 * x1
                        + &self.a4
                        - &self.a1 * y1;
                    let den = BigRat::from_i64(2) * y1 + &self.a1 * x1 + &self.a3;
                    if den.is_zero() {
                        return PointQ::Inf;
                    }
                    let lam = &num / &den;
                    let x3 = &lam * &lam + &self.a1 * &lam - &self.a2 - x1 - x1;
                    let y3 = &lam * &(x1 - &x3) - y1 - &self.a1 * &x3 - &self.a3;
                    PointQ::Aff(x3, y3)
                } else {
                    let lam = &(y2 - y1) / &(x2 - x1);
                    let x3 = &lam * &lam + &self.a1 * &lam - &self.a2 - x1 - x2;
                    let y3 = &lam * &(x1 - &x3) - y1 - &self.a1 * &x3 - &self.a3;
                    PointQ::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_signed(&self, k: i64, base: &PointQ) -> PointQ {
        if k == 0 {
            return PointQ::Inf;
        }
        let mut n = k.unsigned_abs();
        let mut cur = base.clone();
        let mut acc = PointQ::Inf;
        for _ in 0..64 {
            if n == 0 {
                break;
            }
            if n & 1 == 1 {
                acc = self.add(&acc, &cur);
            }
            n >>= 1;
            if n > 0 {
                cur = self.add(&cur, &cur);
            }
        }
        if k < 0 {
            self.neg(&acc)
        } else {
            acc
        }
    }

    /// Naive logarithmic height `h(x(P))` of a rational point (0 for `Inf`).
    pub fn naive_height(pt: &PointQ) -> f64 {
        match pt {
            PointQ::Inf => 0.0,
            PointQ::Aff(x, _) => x.naive_log_height(),
        }
    }
}

/// Batched `W = 16` Montgomery-inversion cycle-free Pollard rho solver over `E(F_p)`.
pub fn solve_pollard_rho_w16(
    curve: &CurveFp,
    target: PointFp,
    seed: u64,
) -> (u64, OpCounter, bool) {
    const W: usize = 16;
    const R_STEPS: usize = 32;
    let p = curve.p;
    let n = curve.order;
    let g = PointFp::Aff(curve.gen.0, curve.gen.1);

    let mut cnt = OpCounter::default();
    if target == PointFp::Inf {
        return (0, cnt, true);
    }
    if target == g {
        return (1, cnt, true);
    }

    let mut rng = SplitMix64::new(seed);
    let mut step_a = [0u64; R_STEPS];
    let mut step_b = [0u64; R_STEPS];
    let mut step_pt = [PointFp::Inf; R_STEPS];
    for i in 0..R_STEPS {
        step_a[i] = 1 + rng.next_range(n - 1);
        step_b[i] = 1 + rng.next_range(n - 1);
        let p_a = curve.mul(step_a[i], g, &mut cnt);
        let p_b = curve.mul(step_b[i], target, &mut cnt);
        step_pt[i] = curve.add(p_a, p_b, &mut cnt);
    }

    // Distinguished-point mask tuned so DP density ~ 1/4 for small 8b..14b curves
    let dp_mask: u64 = if n < 1024 { 0x1 } else { 0x3 };

    for attempt in 0..16u64 {
        let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
        let mut lane_a = [0u64; W];
        let mut lane_b = [0u64; W];
        let mut lane_pt = [PointFp::Inf; W];
        for w in 0..W {
            lane_a[w] = 1 + rng.next_range(n - 1);
            lane_b[w] = 1 + rng.next_range(n - 1);
            let p_a = curve.mul(lane_a[w], g, &mut cnt);
            let p_b = curve.mul(lane_b[w], target, &mut cnt);
            lane_pt[w] = curve.add(p_a, p_b, &mut cnt);
        }

        let max_iters = ((n as f64).sqrt() as usize * 8).max(256) + (attempt as usize) * 64;
        for _ in 0..max_iters {
            // Check DPs
            for w in 0..W {
                if let PointFp::Aff(x, y) = lane_pt[w] {
                    if (x & dp_mask) == 0 {
                        if let Some(&(oa, ob)) = table.get(&(x, y)) {
                            let da = mod_sub(lane_a[w], oa, n);
                            let db = mod_sub(ob, lane_b[w], n);
                            if db != 0 {
                                if let Some(inv_db) = mod_inv_u64(db, n) {
                                    let k = mod_mul(da, inv_db, n);
                                    let mut vcnt = OpCounter::default();
                                    let ok = curve.mul(k, g, &mut vcnt) == target;
                                    if ok {
                                        return (k, cnt, true);
                                    }
                                }
                            }
                        } else {
                            table.insert((x, y), (lane_a[w], lane_b[w]));
                        }
                    }
                }
            }

            // Batched Montgomery inversion for all W lane additions
            let mut dens = [1u64; W];
            let mut nums = [0u64; W];
            let mut is_batch = [false; W];
            let mut step_idx = [0usize; W];
            for w in 0..W {
                if let PointFp::Aff(x1, y1) = lane_pt[w] {
                    let idx = ((x1 ^ (y1 >> 1)) as usize) & (R_STEPS - 1);
                    step_idx[w] = idx;
                    if let PointFp::Aff(x2, y2) = step_pt[idx] {
                        if x1 != x2 {
                            nums[w] = mod_sub(y2, y1, p);
                            dens[w] = mod_sub(x2, x1, p);
                            is_batch[w] = true;
                        }
                    }
                }
            }

            // Prefix products
            let mut pref = [1u64; W];
            let mut prod = 1u64;
            let mut active = 0u64;
            for w in 0..W {
                if is_batch[w] {
                    pref[w] = prod;
                    prod = mod_mul(prod, dens[w], p);
                    active += 1;
                }
            }
            if active > 0 {
                cnt.fp_mul += active.saturating_sub(1);
                let mut inv_acc = mod_inv_u64(prod, p).expect("batch non-zero prod");
                cnt.fp_inv += 1;
                for w in (0..W).rev() {
                    if is_batch[w] {
                        let inv_d = mod_mul(inv_acc, pref[w], p);
                        inv_acc = mod_mul(inv_acc, dens[w], p);
                        cnt.fp_mul += 2;
                        if let (PointFp::Aff(x1, y1), PointFp::Aff(x2, _)) =
                            (lane_pt[w], step_pt[step_idx[w]])
                        {
                            let lam = mod_mul(nums[w], inv_d, p);
                            let lam2 = mod_mul(lam, lam, p);
                            let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                            let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                            cnt.fp_mul += 2;
                            cnt.fp_sqr += 1;
                            cnt.group_ops += 1;
                            lane_pt[w] = PointFp::Aff(x3, y3);
                            lane_a[w] = mod_add(lane_a[w], step_a[step_idx[w]], n);
                            lane_b[w] = mod_add(lane_b[w], step_b[step_idx[w]], n);
                        }
                    } else {
                        let idx = step_idx[w];
                        lane_pt[w] = curve.add(lane_pt[w], step_pt[idx], &mut cnt);
                        lane_a[w] = mod_add(lane_a[w], step_a[idx], n);
                        lane_b[w] = mod_add(lane_b[w], step_b[idx], n);
                    }
                }
            } else {
                for w in 0..W {
                    let idx = step_idx[w];
                    lane_pt[w] = curve.add(lane_pt[w], step_pt[idx], &mut cnt);
                    lane_a[w] = mod_add(lane_a[w], step_a[idx], n);
                    lane_b[w] = mod_add(lane_b[w], step_b[idx], n);
                }
            }
        }
    }

    (0, cnt, false)
}
