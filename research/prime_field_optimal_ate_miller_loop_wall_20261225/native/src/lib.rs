#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap};

// ============================================================================
// 1. Deterministic SplitMix64 PRNG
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

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo < hi);
        lo + (self.next_u64() % (hi - lo))
    }
}

// ============================================================================
// 2. Exact Prime-Field Arithmetic (F_p) & Number Theory
// ============================================================================

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % p as u128) as u64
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

pub fn fp_pow(mut base: u64, mut exp: u128, p: u64) -> u64 {
    let mut res: u64 = 1 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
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

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn ext_gcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let ns = old_s - q * s;
        old_s = s;
        s = ns;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    (old_r, old_s, old_t)
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let (g, x, _) = ext_gcd_i128((a % m) as i128, m as i128);
    if g != 1 {
        None
    } else {
        Some(x.rem_euclid(m as i128) as u64)
    }
}

#[inline]
pub fn fp_inv(a: u64, p: u64) -> u64 {
    mod_inv_u64(a, p).expect("fp_inv of zero or non-unit")
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = fp_pow(r, ((p - 1) / 2) as u128, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(a, ((p + 1) / 4) as u128, p);
        return Some(r);
    }
    // Tonelli-Shanks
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
    let mut c = fp_pow(z, q as u128, p);
    let mut t = fp_pow(a, q as u128, p);
    let mut r = fp_pow(a, q.div_ceil(2) as u128, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_mul(t, t, p);
        while t2 != 1 {
            t2 = fp_mul(t2, t2, p);
            i += 1;
        }
        let b = fp_pow(c, 1u128 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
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
        let mut x = fp_pow(a, d as u128, n);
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

pub fn prime_factors_u64(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    if n.is_multiple_of(2) {
        out.push(2);
        while n.is_multiple_of(2) {
            n /= 2;
        }
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 2;
    }
    if n > 1 {
        out.push(n);
    }
    out
}

/// Exact multiplicative order of `a` modulo prime `n` (`gcd(a, n) = 1`).
pub fn ord_mod_prime(a: u64, n: u64) -> u64 {
    let mut ord = n - 1;
    let factors = prime_factors_u64(ord);
    for q in factors {
        while ord.is_multiple_of(q) && fp_pow(a % n, (ord / q) as u128, n) == 1 {
            ord /= q;
        }
    }
    ord
}

pub fn bit_length_u64(n: u64) -> u32 {
    64 - n.leading_zeros()
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

// ============================================================================
// 3. Quadratic Extension F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 mod 4
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0 }
    }

    pub fn is_zero(self) -> bool {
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

    pub fn mul(self, rhs: Self, p: u64) -> Self {
        let ac = fp_mul(self.c0, rhs.c0, p);
        let bd = fp_mul(self.c1, rhs.c1, p);
        let ad = fp_mul(self.c0, rhs.c1, p);
        let bc = fp_mul(self.c1, rhs.c0, p);
        Self {
            c0: fp_sub(ac, bd, p),
            c1: fp_add(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64) -> Self {
        self.mul(self, p)
    }

    pub fn inv(self, p: u64) -> Self {
        let norm = fp_add(fp_mul(self.c0, self.c0, p), fp_mul(self.c1, self.c1, p), p);
        let inv_n = fp_inv(norm, p);
        Self {
            c0: fp_mul(self.c0, inv_n, p),
            c1: fp_mul(fp_neg(self.c1, p), inv_n, p),
        }
    }

    pub fn pow(mut self, mut exp: u128, p: u64) -> (Self, u64) {
        let mut res = Self::ONE;
        let mut muls = 0u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(self, p);
                muls += 1;
            }
            exp >>= 1;
            if exp > 0 {
                self = self.sq(p);
                muls += 1;
            }
        }
        (res, muls)
    }
}

// ============================================================================
// 4. Cubic Extension F_{p^3} = F_p[v] / (v^3 + c1*v + c0)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Fp3Field {
    pub p: u64,
    pub c1: u64,
    pub c0: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3 {
    pub a0: u64,
    pub a1: u64,
    pub a2: u64,
}

impl Fp3Field {
    /// Deterministically find an irreducible cubic `v^3 + c1*v + c0` over `F_p`.
    /// Starts at `c1 = 1` because `v^3 + c0` always splits when `p == 2 mod 3`.
    pub fn find_irreducible(p: u64) -> Self {
        for c1 in 1..p {
            for c0 in 1..p {
                let mut has_root = false;
                for x in 0..p {
                    let x2 = fp_mul(x, x, p);
                    let x3 = fp_mul(x2, x, p);
                    let val = fp_add(fp_add(x3, fp_mul(c1, x, p), p), c0, p);
                    if val == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    return Self { p, c1, c0 };
                }
            }
        }
        panic!("no irreducible cubic found over F_p");
    }

    #[inline]
    pub fn add(&self, x: Fp3, y: Fp3) -> Fp3 {
        Fp3 {
            a0: fp_add(x.a0, y.a0, self.p),
            a1: fp_add(x.a1, y.a1, self.p),
            a2: fp_add(x.a2, y.a2, self.p),
        }
    }

    #[inline]
    pub fn sub(&self, x: Fp3, y: Fp3) -> Fp3 {
        Fp3 {
            a0: fp_sub(x.a0, y.a0, self.p),
            a1: fp_sub(x.a1, y.a1, self.p),
            a2: fp_sub(x.a2, y.a2, self.p),
        }
    }

    #[inline]
    pub fn neg(&self, x: Fp3) -> Fp3 {
        Fp3 {
            a0: fp_neg(x.a0, self.p),
            a1: fp_neg(x.a1, self.p),
            a2: fp_neg(x.a2, self.p),
        }
    }

    /// Multiply modulo `v^3 = -c1*v - c0`.
    pub fn mul(&self, x: Fp3, y: Fp3) -> Fp3 {
        let p = self.p;
        let d0 = fp_mul(x.a0, y.a0, p);
        let d1 = fp_add(fp_mul(x.a0, y.a1, p), fp_mul(x.a1, y.a0, p), p);
        let d2 = fp_add(
            fp_add(fp_mul(x.a0, y.a2, p), fp_mul(x.a1, y.a1, p), p),
            fp_mul(x.a2, y.a0, p),
            p,
        );
        let d3 = fp_add(fp_mul(x.a1, y.a2, p), fp_mul(x.a2, y.a1, p), p);
        let d4 = fp_mul(x.a2, y.a2, p);
        // Reduce d4 * v^4 = d4 * (-c1*v^2 - c0*v)
        let nc1 = fp_neg(self.c1, p);
        let nc0 = fp_neg(self.c0, p);
        let r2 = fp_add(d2, fp_mul(d4, nc1, p), p);
        let r1 = fp_add(d1, fp_mul(d4, nc0, p), p);
        // Reduce d3 * v^3 = d3 * (-c1*v - c0)
        let f1 = fp_add(r1, fp_mul(d3, nc1, p), p);
        let f0 = fp_add(d0, fp_mul(d3, nc0, p), p);
        Fp3 {
            a0: f0,
            a1: f1,
            a2: r2,
        }
    }

    pub fn sq(&self, x: Fp3) -> Fp3 {
        self.mul(x, x)
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128) -> (Fp3, u64) {
        let mut res = Fp3::ONE;
        let mut muls = 0u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base);
                muls += 1;
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq(base);
                muls += 1;
            }
        }
        (res, muls)
    }

    pub fn frobenius(&self, x: Fp3) -> Fp3 {
        self.pow(x, self.p as u128).0
    }

    /// Exact inversion in `F_p[v]/(v^3 + c1*v + c0)` via polynomial extended GCD.
    pub fn inv(&self, x: Fp3) -> Fp3 {
        assert!(!x.is_zero(), "Fp3::inv of zero");
        let p = self.p;
        let trim = |v: &mut Vec<u64>| {
            while v.len() > 1 && *v.last().unwrap() == 0 {
                v.pop();
            }
        };
        let mut r0 = vec![self.c0, self.c1, 0, 1];
        let mut r1 = vec![x.a0, x.a1, x.a2];
        trim(&mut r1);
        let mut t0 = vec![0u64];
        let mut t1 = vec![1u64];

        while !(r1.len() == 1 && r1[0] == 0) {
            // Polynomial division r0 = q * r1 + rem
            let mut rem = r0.clone();
            let deg1 = r1.len() - 1;
            let lead1_inv = fp_inv(r1[deg1], p);
            let mut q = if rem.len() >= r1.len() {
                vec![0u64; rem.len() - r1.len() + 1]
            } else {
                vec![0u64]
            };
            while rem.len() >= r1.len() && !(rem.len() == 1 && rem[0] == 0) {
                let d = rem.len() - r1.len();
                let coef = fp_mul(*rem.last().unwrap(), lead1_inv, p);
                q[d] = coef;
                for (i, &ri) in r1.iter().enumerate() {
                    let sub = fp_mul(coef, ri, p);
                    rem[d + i] = fp_sub(rem[d + i], sub, p);
                }
                trim(&mut rem);
            }
            // t_next = t0 - q * t1
            let mut qt1 = vec![0u64; q.len() + t1.len()];
            for (i, &qi) in q.iter().enumerate() {
                if qi == 0 {
                    continue;
                }
                for (j, &tj) in t1.iter().enumerate() {
                    qt1[i + j] = fp_add(qt1[i + j], fp_mul(qi, tj, p), p);
                }
            }
            let len = t0.len().max(qt1.len());
            let mut t_next = vec![0u64; len];
            for (i, val) in t_next.iter_mut().enumerate() {
                let a = if i < t0.len() { t0[i] } else { 0 };
                let b = if i < qt1.len() { qt1[i] } else { 0 };
                *val = fp_sub(a, b, p);
            }
            trim(&mut t_next);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t_next;
        }
        assert!(r0.len() == 1 && r0[0] != 0, "Fp3 polynomial not irreducible");
        let scale = fp_inv(r0[0], p);
        let c = |idx: usize| -> u64 {
            if idx < t0.len() {
                fp_mul(t0[idx], scale, p)
            } else {
                0
            }
        };
        Fp3 {
            a0: c(0),
            a1: c(1),
            a2: c(2),
        }
    }

    pub fn is_square(&self, x: Fp3) -> bool {
        if x.is_zero() {
            return true;
        }
        let q_ord = (self.p as u128).pow(3);
        self.pow(x, (q_ord - 1) / 2).0 == Fp3::ONE
    }

    /// Tonelli-Shanks square root in `F_{p^3}`.
    pub fn sqrt(&self, a: Fp3, rng: &mut SplitMix64) -> Option<Fp3> {
        if a.is_zero() {
            return Some(Fp3::ZERO);
        }
        if !self.is_square(a) {
            return None;
        }
        let q_ord = (self.p as u128).pow(3);
        if q_ord % 4 == 3 {
            return Some(self.pow(a, (q_ord + 1) / 4).0);
        }
        let mut q = q_ord - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let z = loop {
            let cand = Fp3 {
                a0: rng.gen_range(0, self.p),
                a1: rng.gen_range(0, self.p),
                a2: rng.gen_range(0, self.p),
            };
            if !cand.is_zero() && !self.is_square(cand) {
                break cand;
            }
        };
        let mut m = s;
        let mut c = self.pow(z, q).0;
        let mut t = self.pow(a, q).0;
        let mut r = self.pow(a, q.div_ceil(2)).0;
        while t != Fp3::ONE {
            let mut i = 1u32;
            let mut t2 = self.sq(t);
            while t2 != Fp3::ONE {
                t2 = self.sq(t2);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1)).0;
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

impl Fp3 {
    pub const ZERO: Self = Self {
        a0: 0,
        a1: 0,
        a2: 0,
    };
    pub const ONE: Self = Self {
        a0: 1,
        a1: 0,
        a2: 0,
    };

    pub fn from_fp(x: u64) -> Self {
        Self {
            a0: x,
            a1: 0,
            a2: 0,
        }
    }

    pub fn is_zero(self) -> bool {
        self.a0 == 0 && self.a1 == 0 && self.a2 == 0
    }
}

// ============================================================================
// 5. Elliptic Curves over F_p, F_{p^2}, and F_{p^3}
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

impl CurveFp {
    pub fn is_on_curve(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let rhs = fp_add(fp_add(x3, fp_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) | (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return PtFp::Inf;
                    }
                    let num = fp_add(fp_mul(3, fp_mul(x1, x1, p), p), self.a, p);
                    let den = fp_mul(2, y1, p);
                    let lam = fp_mul(num, fp_inv(den, p), p);
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_mul(2, x1, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    PtFp::Aff(x3, y3)
                } else {
                    let lam = fp_mul(fp_sub(y2, y1, p), fp_inv(fp_sub(x2, x1, p), p), p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: PtFp, mut k: u64) -> PtFp {
        let mut acc = PtFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PtFp {
        let p = self.p;
        loop {
            let x = rng.gen_range(0, p);
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = sqrt_mod_p(rhs, p) {
                let y = if (rng.next_u64() & 1) == 0 {
                    y
                } else {
                    fp_neg(y, p)
                };
                return PtFp::Aff(x, y);
            }
        }
    }

    /// Exact point count `#E(F_p)` via Hasse-interval BSGS (fast for `p < 2^22`).
    pub fn count_points(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        let bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let m = isqrt_u64(2 * bound) + 1;

        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..16 {
            let pt = self.random_point(rng);
            if pt == PtFp::Inf {
                continue;
            }
            // Baby steps: j*pt for j in 0..m
            let mut baby: HashMap<PtFp, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = PtFp::Inf;
            for j in 0..m {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, pt);
            }
            let step = cur; // m * pt
            let neg_step = self.neg(step);
            let mut giant = self.scalar_mul(pt, lo);
            let mut found_orders: Vec<u64> = Vec::new();
            let max_i = (hi - lo) / m + 2;
            for i in 0..=max_i {
                if let Some(&j) = baby.get(&self.neg(giant)) {
                    let ord = lo + i * m + j;
                    if ord >= lo && ord <= hi && self.scalar_mul(pt, ord) == PtFp::Inf {
                        found_orders.push(ord);
                    }
                }
                if let Some(&j) = baby.get(&giant) {
                    if lo + i * m >= j {
                        let ord = lo + i * m - j;
                        if ord >= lo && ord <= hi && self.scalar_mul(pt, ord) == PtFp::Inf {
                            found_orders.push(ord);
                        }
                    }
                }
                giant = self.add(giant, step);
            }
            let _ = neg_step;
            found_orders.sort_unstable();
            found_orders.dedup();
            if trial == 0 {
                candidates = found_orders;
            } else {
                candidates.retain(|&o| self.scalar_mul(pt, o) == PtFp::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback exact Legendre sum (always fast for small p <= 2^18)
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(self.a, x, p), p),
                self.b,
                p,
            );
            let l = legendre(rhs, p);
            cnt = (cnt as i64 + 1 + l as i64) as u64;
        }
        cnt
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

/// Distortion map `phi(x, y) = (-x, i*y)` on supersingular `y^2 = x^3 + x` (`p == 3 mod 4`).
pub fn distortion_k2(pt: PtFp, p: u64) -> PtFp2 {
    match pt {
        PtFp::Inf => PtFp2::Inf,
        PtFp::Aff(x, y) => PtFp2::Aff(Fp2 { c0: fp_neg(x, p), c1: 0 }, Fp2 { c0: 0, c1: y }),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

impl CurveFp {
    pub fn is_on_curve_fp3(&self, f3: &Fp3Field, pt: PtFp3) -> bool {
        match pt {
            PtFp3::Inf => true,
            PtFp3::Aff(x, y) => {
                let lhs = f3.sq(y);
                let x2 = f3.sq(x);
                let x3 = f3.mul(x2, x);
                let ax = f3.mul(Fp3::from_fp(self.a), x);
                let rhs = f3.add(f3.add(x3, ax), Fp3::from_fp(self.b));
                lhs == rhs
            }
        }
    }

    pub fn neg_fp3(&self, f3: &Fp3Field, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, f3.neg(y)),
        }
    }

    pub fn frobenius_fp3(&self, f3: &Fp3Field, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(f3.frobenius(x), f3.frobenius(y)),
        }
    }

    pub fn add_fp3(&self, f3: &Fp3Field, p1: PtFp3, p2: PtFp3) -> PtFp3 {
        match (p1, p2) {
            (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f3.add(y1, y2).is_zero() {
                        return PtFp3::Inf;
                    }
                    let num = f3.add(f3.mul(Fp3::from_fp(3), f3.sq(x1)), Fp3::from_fp(self.a));
                    let den = f3.mul(Fp3::from_fp(2), y1);
                    let lam = f3.mul(num, f3.inv(den));
                    let x3 = f3.sub(f3.sq(lam), f3.mul(Fp3::from_fp(2), x1));
                    let y3 = f3.sub(f3.mul(lam, f3.sub(x1, x3)), y1);
                    PtFp3::Aff(x3, y3)
                } else {
                    let lam = f3.mul(f3.sub(y2, y1), f3.inv(f3.sub(x2, x1)));
                    let x3 = f3.sub(f3.sub(f3.sq(lam), x1), x2);
                    let y3 = f3.sub(f3.mul(lam, f3.sub(x1, x3)), y1);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_fp3(&self, f3: &Fp3Field, mut pt: PtFp3, mut k: u128) -> PtFp3 {
        let mut acc = PtFp3::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp3(f3, acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add_fp3(f3, pt, pt);
            }
        }
        acc
    }

    pub fn random_point_fp3(&self, f3: &Fp3Field, rng: &mut SplitMix64) -> PtFp3 {
        loop {
            let x = Fp3 {
                a0: rng.gen_range(0, self.p),
                a1: rng.gen_range(0, self.p),
                a2: rng.gen_range(0, self.p),
            };
            let x2 = f3.sq(x);
            let x3 = f3.mul(x2, x);
            let rhs = f3.add(
                f3.add(x3, f3.mul(Fp3::from_fp(self.a), x)),
                Fp3::from_fp(self.b),
            );
            if let Some(y) = f3.sqrt(rhs, rng) {
                return PtFp3::Aff(x, y);
            }
        }
    }
}

// ============================================================================
// 6. Exact Miller Line-Function Evaluators over F_p, F_{p^2}, and F_{p^3}
// ============================================================================

/// Evaluate normalized Miller function `f_{s, P}(Q) mod p` on `E(F_p)` (`s` signed, `s != 0`).
/// Returns `None` if an intermediate chord/tangent/vertical vanishes at `Q`.
pub fn miller_fp(curve: &CurveFp, s_signed: i64, p_pt: PtFp, q_pt: PtFp) -> Option<(u64, u64)> {
    let (qx, qy) = match q_pt {
        PtFp::Aff(x, y) => (x, y),
        PtFp::Inf => return None,
    };
    let (px, py) = match p_pt {
        PtFp::Aff(x, y) => (x, y),
        PtFp::Inf => return None,
    };
    if s_signed == 0 {
        return Some((1, 0));
    }
    let neg = s_signed < 0;
    let s = s_signed.unsigned_abs();
    let p = curve.p;
    let bits = bit_length_u64(s);

    let mut t_pt = p_pt;
    let mut num: u64 = 1;
    let mut den: u64 = 1;
    let mut ops: u64 = 0;

    for i in (0..bits - 1).rev() {
        // Doubling step: t_pt -> 2 * t_pt
        num = fp_mul(num, num, p);
        den = fp_mul(den, den, p);
        ops += 1;
        match t_pt {
            PtFp::Inf => {}
            PtFp::Aff(tx, ty) => {
                if ty == 0 {
                    let l = fp_sub(qx, tx, p);
                    if l == 0 {
                        return None;
                    }
                    num = fp_mul(num, l, p);
                    t_pt = PtFp::Inf;
                } else {
                    let lam = fp_mul(
                        fp_add(fp_mul(3, fp_mul(tx, tx, p), p), curve.a, p),
                        fp_inv(fp_mul(2, ty, p), p),
                        p,
                    );
                    let x3 = fp_sub(fp_mul(lam, lam, p), fp_mul(2, tx, p), p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(tx, x3, p), p), ty, p);
                    let l = fp_sub(fp_sub(qy, ty, p), fp_mul(lam, fp_sub(qx, tx, p), p), p);
                    let v = fp_sub(qx, x3, p);
                    if l == 0 || v == 0 {
                        return None;
                    }
                    num = fp_mul(num, l, p);
                    den = fp_mul(den, v, p);
                    t_pt = PtFp::Aff(x3, y3);
                }
            }
        }
        ops += 1;

        if ((s >> i) & 1) == 1 {
            // Addition step: t_pt -> t_pt + p_pt
            match t_pt {
                PtFp::Inf => {
                    t_pt = p_pt;
                }
                PtFp::Aff(tx, ty) => {
                    if tx == px {
                        if fp_add(ty, py, p) == 0 {
                            let l = fp_sub(qx, tx, p);
                            if l == 0 {
                                return None;
                            }
                            num = fp_mul(num, l, p);
                            t_pt = PtFp::Inf;
                        } else {
                            let lam = fp_mul(
                                fp_add(fp_mul(3, fp_mul(tx, tx, p), p), curve.a, p),
                                fp_inv(fp_mul(2, ty, p), p),
                                p,
                            );
                            let x3 = fp_sub(fp_mul(lam, lam, p), fp_mul(2, tx, p), p);
                            let y3 = fp_sub(fp_mul(lam, fp_sub(tx, x3, p), p), ty, p);
                            let l =
                                fp_sub(fp_sub(qy, ty, p), fp_mul(lam, fp_sub(qx, tx, p), p), p);
                            let v = fp_sub(qx, x3, p);
                            if l == 0 || v == 0 {
                                return None;
                            }
                            num = fp_mul(num, l, p);
                            den = fp_mul(den, v, p);
                            t_pt = PtFp::Aff(x3, y3);
                        }
                    } else {
                        let lam = fp_mul(fp_sub(py, ty, p), fp_inv(fp_sub(px, tx, p), p), p);
                        let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), tx, p), px, p);
                        let y3 = fp_sub(fp_mul(lam, fp_sub(tx, x3, p), p), ty, p);
                        let l = fp_sub(fp_sub(qy, ty, p), fp_mul(lam, fp_sub(qx, tx, p), p), p);
                        let v = fp_sub(qx, x3, p);
                        if l == 0 || v == 0 {
                            return None;
                        }
                        num = fp_mul(num, l, p);
                        den = fp_mul(den, v, p);
                        t_pt = PtFp::Aff(x3, y3);
                    }
                }
            }
            ops += 1;
        }
    }

    if neg {
        // f_{-s, P}(Q) = (f_{s, P}(Q) * v_{[s]P}(Q))^{-1}
        if let PtFp::Aff(tx, _) = t_pt {
            let v = fp_sub(qx, tx, p);
            if v == 0 {
                return None;
            }
            num = fp_mul(num, v, p);
        }
        std::mem::swap(&mut num, &mut den);
    }

    if num == 0 || den == 0 {
        return None;
    }
    Some((fp_mul(num, fp_inv(den, p), p), ops))
}

/// Evaluate `f_{s, P}(Q) in F_{p^2}` for `P in E(F_p)` and `Q in E(F_{p^2})`.
pub fn miller_fp2_g1_g2(curve: &CurveFp, s: u64, p_pt: PtFp, q_pt: PtFp2) -> (Fp2, u64) {
    let (qx, qy) = match q_pt {
        PtFp2::Aff(x, y) => (x, y),
        PtFp2::Inf => return (Fp2::ONE, 0),
    };
    let (px, py) = match p_pt {
        PtFp::Aff(x, y) => (x, y),
        PtFp::Inf => return (Fp2::ONE, 0),
    };
    let p = curve.p;
    let bits = bit_length_u64(s);
    let mut t_pt = p_pt;
    let mut num = Fp2::ONE;
    let mut den = Fp2::ONE;
    let mut ops = 0u64;

    for i in (0..bits - 1).rev() {
        num = num.sq(p);
        den = den.sq(p);
        ops += 2;
        if let PtFp::Aff(tx, ty) = t_pt {
            if ty == 0 {
                let l = qx.sub(Fp2::from_fp(tx), p);
                num = num.mul(l, p);
                t_pt = PtFp::Inf;
            } else {
                let lam = fp_mul(
                    fp_add(fp_mul(3, fp_mul(tx, tx, p), p), curve.a, p),
                    fp_inv(fp_mul(2, ty, p), p),
                    p,
                );
                let x3 = fp_sub(fp_mul(lam, lam, p), fp_mul(2, tx, p), p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(tx, x3, p), p), ty, p);
                let l = qy
                    .sub(Fp2::from_fp(ty), p)
                    .sub(Fp2::from_fp(lam).mul(qx.sub(Fp2::from_fp(tx), p), p), p);
                let v = qx.sub(Fp2::from_fp(x3), p);
                num = num.mul(l, p);
                den = den.mul(v, p);
                t_pt = PtFp::Aff(x3, y3);
            }
            ops += 2;
        }
        if ((s >> i) & 1) == 1 {
            match t_pt {
                PtFp::Inf => t_pt = p_pt,
                PtFp::Aff(tx, ty) => {
                    if tx == px {
                        if fp_add(ty, py, p) == 0 {
                            let l = qx.sub(Fp2::from_fp(tx), p);
                            num = num.mul(l, p);
                            t_pt = PtFp::Inf;
                        } else {
                            let lam = fp_mul(
                                fp_add(fp_mul(3, fp_mul(tx, tx, p), p), curve.a, p),
                                fp_inv(fp_mul(2, ty, p), p),
                                p,
                            );
                            let x3 = fp_sub(fp_mul(lam, lam, p), fp_mul(2, tx, p), p);
                            let y3 = fp_sub(fp_mul(lam, fp_sub(tx, x3, p), p), ty, p);
                            let l = qy
                                .sub(Fp2::from_fp(ty), p)
                                .sub(Fp2::from_fp(lam).mul(qx.sub(Fp2::from_fp(tx), p), p), p);
                            let v = qx.sub(Fp2::from_fp(x3), p);
                            num = num.mul(l, p);
                            den = den.mul(v, p);
                            t_pt = PtFp::Aff(x3, y3);
                        }
                    } else {
                        let lam = fp_mul(fp_sub(py, ty, p), fp_inv(fp_sub(px, tx, p), p), p);
                        let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), tx, p), px, p);
                        let y3 = fp_sub(fp_mul(lam, fp_sub(tx, x3, p), p), ty, p);
                        let l = qy
                            .sub(Fp2::from_fp(ty), p)
                            .sub(Fp2::from_fp(lam).mul(qx.sub(Fp2::from_fp(tx), p), p), p);
                        let v = qx.sub(Fp2::from_fp(x3), p);
                        num = num.mul(l, p);
                        den = den.mul(v, p);
                        t_pt = PtFp::Aff(x3, y3);
                    }
                    ops += 2;
                }
            }
        }
    }
    (num.mul(den.inv(p), p), ops)
}

/// Reduced Tate pairing `e_N(P, Q) = f_{N, P}(Q)^{(p^2 - 1)/N}` on `k = 2` curve.
pub fn tate_k2(curve: &CurveFp, order_n: u64, p_pt: PtFp, q_pt: PtFp2) -> (Fp2, u64) {
    if p_pt == PtFp::Inf || q_pt == PtFp2::Inf {
        return (Fp2::ONE, 0);
    }
    let (raw, m_ops) = miller_fp2_g1_g2(curve, order_n, p_pt, q_pt);
    let final_exp = ((curve.p as u128) * (curve.p as u128) - 1) / (order_n as u128);
    let (val, e_ops) = raw.pow(final_exp, curve.p);
    (val, m_ops + e_ops)
}

/// Evaluate `f_{s, Q}(P) in F_{p^3}` for `Q in G_2 subset E(F_{p^3})[N]` and `P in G_1 subset E(F_p)[N]`.
/// Supports signed `s_signed` (`s > 0` for Tate `N` or positive `t - 1`, `s < 0` for negative `t - 1`).
pub fn miller_fp3_g2_g1(
    curve: &CurveFp,
    f3: &Fp3Field,
    s_signed: i64,
    q_pt: PtFp3,
    p_pt: PtFp,
) -> (Fp3, u64) {
    let (px, py) = match p_pt {
        PtFp::Aff(x, y) => (Fp3::from_fp(x), Fp3::from_fp(y)),
        PtFp::Inf => return (Fp3::ONE, 0),
    };
    let (qx, qy) = match q_pt {
        PtFp3::Aff(x, y) => (x, y),
        PtFp3::Inf => return (Fp3::ONE, 0),
    };
    if s_signed == 0 {
        return (Fp3::ONE, 0);
    }
    let neg = s_signed < 0;
    let s = s_signed.unsigned_abs();
    let bits = bit_length_u64(s);
    let mut t_pt = q_pt;
    let mut num = Fp3::ONE;
    let mut den = Fp3::ONE;
    let mut ops = 0u64;

    for i in (0..bits - 1).rev() {
        num = f3.sq(num);
        den = f3.sq(den);
        ops += 2;
        if let PtFp3::Aff(tx, ty) = t_pt {
            if ty.is_zero() {
                let l = f3.sub(px, tx);
                num = f3.mul(num, l);
                t_pt = PtFp3::Inf;
            } else {
                let lam = f3.mul(
                    f3.add(f3.mul(Fp3::from_fp(3), f3.sq(tx)), Fp3::from_fp(curve.a)),
                    f3.inv(f3.mul(Fp3::from_fp(2), ty)),
                );
                let x3 = f3.sub(f3.sq(lam), f3.mul(Fp3::from_fp(2), tx));
                let y3 = f3.sub(f3.mul(lam, f3.sub(tx, x3)), ty);
                let l = f3.sub(f3.sub(py, ty), f3.mul(lam, f3.sub(px, tx)));
                let v = f3.sub(px, x3);
                num = f3.mul(num, l);
                den = f3.mul(den, v);
                t_pt = PtFp3::Aff(x3, y3);
            }
            ops += 2;
        }
        if ((s >> i) & 1) == 1 {
            match t_pt {
                PtFp3::Inf => t_pt = q_pt,
                PtFp3::Aff(tx, ty) => {
                    if tx == qx {
                        if f3.add(ty, qy).is_zero() {
                            let l = f3.sub(px, tx);
                            num = f3.mul(num, l);
                            t_pt = PtFp3::Inf;
                        } else {
                            let lam = f3.mul(
                                f3.add(f3.mul(Fp3::from_fp(3), f3.sq(tx)), Fp3::from_fp(curve.a)),
                                f3.inv(f3.mul(Fp3::from_fp(2), ty)),
                            );
                            let x3 = f3.sub(f3.sq(lam), f3.mul(Fp3::from_fp(2), tx));
                            let y3 = f3.sub(f3.mul(lam, f3.sub(tx, x3)), ty);
                            let l = f3.sub(f3.sub(py, ty), f3.mul(lam, f3.sub(px, tx)));
                            let v = f3.sub(px, x3);
                            num = f3.mul(num, l);
                            den = f3.mul(den, v);
                            t_pt = PtFp3::Aff(x3, y3);
                        }
                    } else {
                        let lam = f3.mul(f3.sub(qy, ty), f3.inv(f3.sub(qx, tx)));
                        let x3 = f3.sub(f3.sub(f3.sq(lam), tx), qx);
                        let y3 = f3.sub(f3.mul(lam, f3.sub(tx, x3)), ty);
                        let l = f3.sub(f3.sub(py, ty), f3.mul(lam, f3.sub(px, tx)));
                        let v = f3.sub(px, x3);
                        num = f3.mul(num, l);
                        den = f3.mul(den, v);
                        t_pt = PtFp3::Aff(x3, y3);
                    }
                    ops += 2;
                }
            }
        }
    }

    if neg {
        if let PtFp3::Aff(tx, _) = t_pt {
            let v = f3.sub(px, tx);
            num = f3.mul(num, v);
        }
        std::mem::swap(&mut num, &mut den);
    }

    (f3.mul(num, f3.inv(den)), ops)
}

/// Reduced Tate pairing on `k = 3` MNT curve: `e_N(Q, P) = f_{N, Q}(P)^{(p^3 - 1)/N}`.
pub fn tate_k3(
    curve: &CurveFp,
    f3: &Fp3Field,
    order_n: u64,
    q_pt: PtFp3,
    p_pt: PtFp,
) -> (Fp3, u64) {
    if p_pt == PtFp::Inf || q_pt == PtFp3::Inf {
        return (Fp3::ONE, 0);
    }
    let (raw, m_ops) = miller_fp3_g2_g1(curve, f3, order_n as i64, q_pt, p_pt);
    let final_exp = ((curve.p as u128).pow(3) - 1) / (order_n as u128);
    let (val, e_ops) = f3.pow(raw, final_exp);
    (val, m_ops + e_ops)
}

/// Shortened Ate pairing on `k = 3` MNT curve: `a_T(Q, P) = f_{t-1, Q}(P)^{(p^3 - 1)/N}`.
pub fn ate_k3(
    curve: &CurveFp,
    f3: &Fp3Field,
    order_n: u64,
    t_minus_1: i64,
    q_pt: PtFp3,
    p_pt: PtFp,
) -> (Fp3, u64) {
    if p_pt == PtFp::Inf || q_pt == PtFp3::Inf {
        return (Fp3::ONE, 0);
    }
    let (raw, m_ops) = miller_fp3_g2_g1(curve, f3, t_minus_1, q_pt, p_pt);
    let final_exp = ((curve.p as u128).pow(3) - 1) / (order_n as u128);
    let (val, e_ops) = f3.pow(raw, final_exp);
    (val, m_ops + e_ops)
}

// ============================================================================
// 7. Live T_2(F_p) Z[i] 1LP Quadratic-Line-Sieve Index Calculus (k = 2 Control)
// ============================================================================

#[derive(Clone, Debug)]
struct GaussianFbPrime {
    q: u64,
    xq: i128,
    yq: i128,
    sq: u64,
    log_q: i32,
}

fn build_gaussian_fb(b_bound: u64) -> Vec<GaussianFbPrime> {
    let mut fb = Vec::new();
    let mut q = 5u64;
    while q <= b_bound {
        if is_prime_u64(q) {
            let mut found = None;
            let lim = isqrt_u64(q);
            for y in 1..=lim {
                let x2 = q - y * y;
                let x = isqrt_u64(x2);
                if x * x == x2 && x > y {
                    let sq = fp_mul(x, fp_inv(y, q), q);
                    found = Some((x as i128, y as i128, sq));
                    break;
                }
            }
            if let Some((xq, yq, sq)) = found {
                fb.push(GaussianFbPrime {
                    q,
                    xq,
                    yq,
                    sq,
                    log_q: ((q as f64).log2() * 16.0).round() as i32,
                });
            }
        }
        q += 4;
    }
    fb
}

fn gauss_reduce_2d(p: i128, t0: i128) -> ((i128, i128), (i128, i128), u64) {
    let (mut a1, mut b1) = (p, 0i128);
    let (mut a2, mut b2) = (t0, 1i128);
    let mut steps = 0u64;
    loop {
        steps += 1;
        let n1 = a1 * a1 + b1 * b1;
        let n2 = a2 * a2 + b2 * b2;
        if n2 < n1 {
            std::mem::swap(&mut a1, &mut a2);
            std::mem::swap(&mut b1, &mut b2);
        }
        let n1 = a1 * a1 + b1 * b1;
        let dot = a1 * a2 + b1 * b2;
        let q = ((dot as f64) / (n1 as f64)).round() as i128;
        if q == 0 {
            break;
        }
        a2 -= q * a1;
        b2 -= q * b1;
    }
    ((a1, b1), (a2, b2), steps)
}

type ExpVec = Vec<(usize, i32)>;
type Factor1Lp = (ExpVec, u64, i32);
type PartialMap = HashMap<u64, (ExpVec, i32, u64)>;
type PivotMap = BTreeMap<usize, (Vec<u64>, u64)>;

fn factor_gaussian_1lp(
    mut a: i128,
    mut b: i128,
    fb: &[GaussianFbPrime],
    lp_bound: u64,
) -> (Option<Factor1Lp>, u64) {
    let g = gcd_u128(a.unsigned_abs(), b.unsigned_abs()) as i128;
    if g > 1 {
        a /= g;
        b /= g;
    }
    let mut norm = a.unsigned_abs() * a.unsigned_abs() + b.unsigned_abs() * b.unsigned_abs();
    if norm == 0 {
        return (None, 1);
    }
    while (norm & 1) == 0 {
        norm >>= 1;
    }
    let mut rem = norm;
    let mut exps = Vec::new();
    let mut ops = 0u64;
    for (idx, fp) in fb.iter().enumerate() {
        ops += 1;
        let q128 = fp.q as u128;
        let mut v = 0i32;
        while rem.is_multiple_of(q128) {
            rem /= q128;
            v += 1;
        }
        if v > 0 {
            let qi = fp.q as i128;
            let c1 = (a * fp.xq + b * fp.yq).rem_euclid(qi);
            let c2 = (b * fp.xq - a * fp.yq).rem_euclid(qi);
            if c1 == 0 && c2 == 0 {
                exps.push((idx, v));
            } else {
                exps.push((idx, -v));
            }
        }
        if rem == 1 {
            break;
        }
    }
    if rem == 1 {
        return (Some((exps, 1, 0)), ops);
    }
    if rem <= lp_bound as u128 && is_prime_u64(rem as u64) {
        let lp = rem as u64;
        let b_mod = b.rem_euclid(lp as i128) as u64;
        if b_mod != 0 {
            let a_mod = a.rem_euclid(lp as i128) as u64;
            let r = fp_mul(a_mod, fp_inv(b_mod, lp), lp);
            let canon = r.min(lp - r);
            let sgn = if r == canon { 1 } else { -1 };
            return (Some((exps, lp, sgn)), ops);
        }
    }
    (None, ops)
}

#[derive(Clone, Debug)]
pub struct T2IcResult {
    pub k_rec: u64,
    pub grp_la_ops: u64,
    pub total_ops: u64,
    pub rounds: u64,
    pub fb_len: usize,
    pub b_bound: u64,
}

/// Live `T_2(F_p)` `Z[i]` 1LP quadratic-line-sieve index calculus for `g^k == h` in `mu_N subset F_{p^2}^*`.
pub fn solve_t2_ic_1lp(
    p: u64,
    order_n: u64,
    g: Fp2,
    h: Fp2,
    pairing_ops: u64,
    seed: u64,
) -> T2IcResult {
    let mut rng = SplitMix64::new(seed);
    let lnp = (p as f64).ln();
    let b_bound = ((1.9 * (0.75 * (lnp * lnp.ln()).sqrt()).exp()).round() as u64).max(29);
    let fb = build_gaussian_fb(b_bound);
    let ncols = fb.len();
    let lp_bound = (b_bound * b_bound).min(p);
    let lp_log = ((lp_bound as f64).log2() * 16.0).round() as i32;

    let mut grp_ops = pairing_ops;
    let mut sieve_ops = 0u64;
    let mut la_ops = 0u64;
    let mut rounds = 0u64;

    let mut pivots: PivotMap = BTreeMap::new();
    let mut partials: PartialMap = HashMap::new();

    let add_row = |exps: &[(usize, i32)],
                   b_val: u64,
                   pivots: &mut BTreeMap<usize, (Vec<u64>, u64)>,
                   la_ops: &mut u64| {
        let mut row = vec![0u64; ncols];
        for &(j, v) in exps {
            let v_mod = (v as i128).rem_euclid(order_n as i128) as u64;
            row[j] = fp_add(row[j], v_mod, order_n);
        }
        let mut rhs = b_val % order_n;
        for col in 0..ncols {
            let v = row[col];
            if v == 0 {
                continue;
            }
            if let Some((prow, prhs)) = pivots.get(&col) {
                for (c, &pc) in prow.iter().enumerate().skip(col) {
                    if pc != 0 {
                        row[c] = fp_sub(row[c], fp_mul(v, pc, order_n), order_n);
                        *la_ops += 1;
                    }
                }
                rhs = fp_sub(rhs, fp_mul(v, *prhs, order_n), order_n);
            } else {
                let inv = fp_inv(v, order_n);
                for cell in row.iter_mut().skip(col) {
                    if *cell != 0 {
                        *cell = fp_mul(*cell, inv, order_n);
                        *la_ops += 1;
                    }
                }
                rhs = fp_mul(rhs, inv, order_n);
                pivots.insert(col, (row, rhs));
                return;
            }
        }
    };

    let m_half: i128 = 6;
    let width = (2 * m_half + 1) as usize;
    let step = rng.gen_range(2, order_n - 1);
    let (g_step, m0) = g.pow(step as u128, p);
    grp_ops += m0;
    let mut e = rng.gen_range(1, order_n);
    let (mut ge, m1) = g.pow(e as u128, p);
    grp_ops += m1;

    while pivots.len() < ncols {
        rounds += 1;
        e = (e + step) % order_n;
        if e == 0 {
            e = step;
            ge = g_step;
        } else {
            ge = ge.mul(g_step, p);
            grp_ops += 1;
        }
        if ge.c1 == 0 {
            continue;
        }
        let t0 = fp_mul(ge.c0, fp_inv(ge.c1, p), p) as i128;
        let ((a1, b1), (a2, b2), gsteps) = gauss_reduce_2d(p as i128, t0);
        grp_ops += gsteps;

        let handle_cand = |a: i128,
                           b: i128,
                           pivots: &mut PivotMap,
                           partials: &mut PartialMap,
                           sieve_ops: &mut u64,
                           la_ops: &mut u64| {
            let (res, fops) = factor_gaussian_1lp(a, b, &fb, lp_bound);
            *sieve_ops += fops;
            if let Some((exps, lp, sgn)) = res {
                if lp == 1 {
                    add_row(&exps, e, pivots, la_ops);
                } else if let Some((p_exps, p_sgn, p_e)) = partials.get(&lp) {
                    let mut comb = exps.clone();
                    if sgn == *p_sgn {
                        for &(j, v) in p_exps {
                            comb.push((j, -v));
                        }
                        add_row(&comb, fp_sub(e, *p_e, order_n), pivots, la_ops);
                    } else {
                        for &(j, v) in p_exps {
                            comb.push((j, v));
                        }
                        add_row(&comb, fp_add(e, *p_e, order_n), pivots, la_ops);
                    }
                } else {
                    partials.insert(lp, (exps, sgn, e));
                }
            }
        };

        handle_cand(
            a1,
            b1,
            &mut pivots,
            &mut partials,
            &mut sieve_ops,
            &mut la_ops,
        );
        for c2 in [1i128, 2i128] {
            if pivots.len() >= ncols {
                break;
            }
            let mut sieve = vec![0i32; width];
            for fp in &fb {
                let qi = fp.q as i128;
                let sq = fp.sq as i128;
                for sgn in [1i128, -1i128] {
                    let c_coef = (a1 + sgn * sq * b1).rem_euclid(qi) as u64;
                    let d_coef = (c2 * (a2 + sgn * sq * b2)).rem_euclid(qi) as u64;
                    if c_coef == 0 {
                        continue;
                    }
                    let r = fp_mul(fp_neg(d_coef, fp.q), fp_inv(c_coef, fp.q), fp.q);
                    let mut idx = ((r as i128 + m_half).rem_euclid(qi)) as usize;
                    while idx < width {
                        sieve[idx] += fp.log_q;
                        sieve_ops += 1;
                        idx += fp.q as usize;
                    }
                }
            }
            for (idx, &sv) in sieve.iter().enumerate() {
                if pivots.len() >= ncols {
                    break;
                }
                let c1 = idx as i128 - m_half;
                if c2 == 2 && (c1 & 1) == 0 {
                    continue;
                }
                let a = c1 * a1 + c2 * a2;
                let b = c1 * b1 + c2 * b2;
                let mut norm =
                    a.unsigned_abs() * a.unsigned_abs() + b.unsigned_abs() * b.unsigned_abs();
                if norm == 0 {
                    continue;
                }
                while (norm & 1) == 0 {
                    norm >>= 1;
                }
                let tlog = ((norm as f64).log2() * 16.0) as i32;
                if sv + lp_log + 8 >= tlog {
                    handle_cand(
                        a,
                        b,
                        &mut pivots,
                        &mut partials,
                        &mut sieve_ops,
                        &mut la_ops,
                    );
                }
            }
        }
    }

    // Back-substitution
    let mut sol = vec![0u64; ncols];
    for col in (0..ncols).rev() {
        let (prow, prhs) = &pivots[&col];
        let mut val = *prhs;
        for c in (col + 1)..ncols {
            if prow[c] != 0 {
                val = fp_sub(val, fp_mul(prow[c], sol[c], order_n), order_n);
                la_ops += 1;
            }
        }
        sol[col] = val;
    }

    // Target descent using incremental step
    let mut r_exp = rng.gen_range(1, order_n);
    let (gr, m2) = g.pow(r_exp as u128, p);
    grp_ops += m2;
    let mut hr = h.mul(gr, p);
    grp_ops += 1;

    loop {
        rounds += 1;
        r_exp = (r_exp + step) % order_n;
        hr = hr.mul(g_step, p);
        grp_ops += 1;
        if hr.c1 == 0 {
            continue;
        }
        let t0 = fp_mul(hr.c0, fp_inv(hr.c1, p), p) as i128;
        let ((a1, b1), (a2, b2), gsteps) = gauss_reduce_2d(p as i128, t0);
        grp_ops += gsteps;

        let mut cands = Vec::with_capacity(width * 2 + 1);
        cands.push((a1, b1));
        for c2 in [1i128, 2i128] {
            for c1 in -m_half..=m_half {
                if c2 == 2 && (c1 & 1) == 0 {
                    continue;
                }
                cands.push((c1 * a1 + c2 * a2, c1 * b1 + c2 * b2));
            }
        }
        for (a, b) in cands {
            let (res, fops) = factor_gaussian_1lp(a, b, &fb, lp_bound);
            sieve_ops += fops;
            if let Some((exps, lp, sgn)) = res {
                let eval_log = |es: &[(usize, i32)]| -> u64 {
                    let mut tot = 0u64;
                    for &(j, v) in es {
                        let vm = (v as i128).rem_euclid(order_n as i128) as u64;
                        tot = fp_add(tot, fp_mul(vm, sol[j], order_n), order_n);
                    }
                    tot
                };
                if lp == 1 {
                    let k_rec = fp_sub(eval_log(&exps), r_exp, order_n);
                    return T2IcResult {
                        k_rec,
                        grp_la_ops: grp_ops + la_ops,
                        total_ops: grp_ops + la_ops + sieve_ops,
                        rounds,
                        fb_len: ncols,
                        b_bound,
                    };
                } else if let Some((p_exps, p_sgn, p_e)) = partials.get(&lp) {
                    let tot1 = eval_log(&exps);
                    let tot2 = eval_log(p_exps);
                    let k_rec = if sgn == *p_sgn {
                        fp_sub(fp_add(fp_sub(tot1, tot2, order_n), *p_e, order_n), r_exp, order_n)
                    } else {
                        fp_sub(fp_sub(fp_add(tot1, tot2, order_n), *p_e, order_n), r_exp, order_n)
                    };
                    return T2IcResult {
                        k_rec,
                        grp_la_ops: grp_ops + la_ops,
                        total_ops: grp_ops + la_ops + sieve_ops,
                        rounds,
                        fb_len: ncols,
                        b_bound,
                    };
                }
            }
        }
    }
}

// ============================================================================
// 8. W = 16 Negation Pollard Rho (O(1) RAM, Brent Cycle Detection)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub ops: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

pub fn pollard_rho_w16_neg(
    curve: &CurveFp,
    order_n: u64,
    g_pt: PtFp,
    q_pt: PtFp,
    seed: u64,
) -> RhoResult {
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u64;
    let p = curve.p;
    // State size: 16 table entries * (16B pt + 16B coeffs) + 2 walkers * 32B = 576 B
    let ram_bytes = 16 * 32 + 2 * 32;

    loop {
        let mut table = [(PtFp::Inf, 0u64, 0u64); 16];
        for slot in &mut table {
            let a = rng.gen_range(1, order_n);
            let b = rng.gen_range(1, order_n);
            let pt = curve.add(curve.scalar_mul(g_pt, a), curve.scalar_mul(q_pt, b));
            *slot = (pt, a, b);
        }

        let raw_add_canon = |pt: PtFp, a: u64, b: u64, idx: usize| -> (PtFp, u64, u64, bool) {
            let (t_pt, ta, tb) = table[idx];
            let nxt = curve.add(pt, t_pt);
            let na = fp_add(a, ta, order_n);
            let nb = fp_add(b, tb, order_n);
            if let PtFp::Aff(nx, ny) = nxt {
                let neg_y = fp_neg(ny, p);
                if neg_y < ny {
                    return (
                        PtFp::Aff(nx, neg_y),
                        fp_neg(na, order_n),
                        fp_neg(nb, order_n),
                        true,
                    );
                }
            }
            (nxt, na, nb, false)
        };

        // Purely state-dependent cycle-free negation step (eliminates Wiener-Zuccherato 2-cycles):
        // if adding table[idx] and negating lands back in bucket idx, deterministically advance idx.
        let step = |pt: PtFp, a: u64, b: u64| -> (PtFp, u64, u64) {
            let base_idx = match pt {
                PtFp::Inf => 0usize,
                PtFp::Aff(x, _) => (x as usize) & 15,
            };
            for off in 0..16usize {
                let idx = (base_idx + off) & 15;
                let (npt, na, nb, negated) = raw_add_canon(pt, a, b, idx);
                let next_idx = match npt {
                    PtFp::Inf => 0usize,
                    PtFp::Aff(x, _) => (x as usize) & 15,
                };
                if !(negated && next_idx == idx) {
                    return (npt, na, nb);
                }
            }
            let (npt, na, nb, _) = raw_add_canon(pt, a, b, base_idx);
            (npt, na, nb)
        };

        let a0 = rng.gen_range(1, order_n);
        let b0 = rng.gen_range(1, order_n);
        let mut p0 = curve.add(curve.scalar_mul(g_pt, a0), curve.scalar_mul(q_pt, b0));
        let (mut sa, mut sb) = (a0, b0);
        if let PtFp::Aff(nx, ny) = p0 {
            let neg_y = fp_neg(ny, p);
            if neg_y < ny {
                p0 = PtFp::Aff(nx, neg_y);
                sa = fp_neg(sa, order_n);
                sb = fp_neg(sb, order_n);
            }
        }

        let mut tort = (p0, sa, sb);
        let mut hare = step(p0, sa, sb);
        total_ops += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (12 * isqrt_u64(order_n)).max(2048);
        let mut steps_this_try = 0u64;

        while tort.0 != hare.0 && steps_this_try < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            lam += 1;
            total_ops += 1;
            steps_this_try += 1;
        }

        if tort.0 == hare.0 {
            // Since canonical negation keeps y <= p-y, matching x,y means exact point equality.
            // Also check both signs defensively.
            for &sign in &[1i32, -1i32] {
                let (da, db) = if sign == 1 {
                    (
                        fp_sub(tort.1, hare.1, order_n),
                        fp_sub(hare.2, tort.2, order_n),
                    )
                } else {
                    (
                        fp_add(tort.1, hare.1, order_n),
                        fp_neg(fp_add(tort.2, hare.2, order_n), order_n),
                    )
                };
                if db != 0 {
                    let cand = fp_mul(da, fp_inv(db, order_n), order_n);
                    if curve.scalar_mul(g_pt, cand) == q_pt {
                        return RhoResult {
                            k_rec: cand,
                            ops: total_ops,
                            restarts,
                            ram_bytes,
                        };
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 9. Curve Corpus Generators (k=2 Supersingular, k=3 MNT, Cold Prime-Order)
// ============================================================================

#[derive(Clone, Debug)]
pub struct K2Curve {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub curve: CurveFp,
    pub gen_g: PtFp,
}

pub fn generate_k2_curves(bit_schedule: &[u32], seed: u64) -> Vec<K2Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p: Vec<u64> = Vec::new();
    let mut out = Vec::with_capacity(bit_schedule.len());

    for &b in bit_schedule {
        let lo = (1u64 << (b - 1)) + 3;
        let hi = 1u64 << b;
        let mut p = lo;
        while p < hi {
            if p % 4 == 3 && !used_p.contains(&p) && is_prime_u64(p) && is_prime_u64((p + 1) / 4) {
                let order_n = (p + 1) / 4;
                let curve = CurveFp { p, a: 1, b: 0 };
                // Find generator of prime order N in E(F_p)
                let gen_g = loop {
                    let r = curve.random_point(&mut rng);
                    let g = curve.scalar_mul(r, 4);
                    if g != PtFp::Inf && curve.scalar_mul(g, order_n) == PtFp::Inf {
                        break g;
                    }
                };
                used_p.push(p);
                out.push(K2Curve {
                    bits: b,
                    p,
                    order_n,
                    curve,
                    gen_g,
                });
                break;
            }
            p += 4;
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct K3MntCurve {
    pub bits: u32,
    pub ell: u64,
    pub p: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub curve: CurveFp,
    pub f3: Fp3Field,
    pub gen_p: PtFp,
    pub gen_q2: PtFp3,
}

pub fn generate_k3_mnt_curves(mnt_ells: &[(u64, i64)], seed: u64) -> Vec<K3MntCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(mnt_ells.len());

    for &(ell, sign) in mnt_ells {
        let p = 12 * ell * ell - 1;
        let trace_t = -1 + sign * 6 * (ell as i64);
        let order_n = ((p as i64) + 1 - trace_t) as u64;
        assert!(is_prime_u64(p) && is_prime_u64(order_n));
        // Verify embedding degree k = 3
        assert_eq!(ord_mod_prime(p, order_n), 3);

        // Find short-Weierstrass curve y^2 = x^3 + a*x + b with #E(F_p) = order_n
        let mut found_curve = None;
        'search: for a in 1..p {
            for b in 1..p {
                let disc = fp_add(
                    fp_mul(4, fp_mul(fp_mul(a, a, p), a, p), p),
                    fp_mul(27, fp_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let c = CurveFp { p, a, b };
                let pt = c.random_point(&mut rng);
                if pt != PtFp::Inf && c.scalar_mul(pt, order_n) == PtFp::Inf {
                    let pt2 = c.random_point(&mut rng);
                    if c.scalar_mul(pt2, order_n) == PtFp::Inf {
                        found_curve = Some((c, pt));
                        break 'search;
                    }
                }
            }
        }
        let (curve, gen_p) =
            found_curve.unwrap_or_else(|| panic!("failed to find k=3 MNT curve for ell={ell}"));

        let f3 = Fp3Field::find_irreducible(p);
        // Compute #E(F_{p^3}) = p^3 + 1 - (t^3 - 3*p*t)
        let p128 = p as i128;
        let t128 = trace_t as i128;
        let t3 = t128 * t128 * t128 - 3 * p128 * t128;
        let ord_e3 = (p128 * p128 * p128 + 1 - t3) as u128;
        let n128 = order_n as u128;
        assert!(ord_e3.is_multiple_of(n128 * n128));
        let mut h3 = ord_e3 / (n128 * n128);
        while h3.is_multiple_of(n128) {
            h3 /= n128;
        }
        let p_mod_n = (p % order_n) as u128;
        // Sample Q in G_2 = E(F_{p^3})[N] cap ker(pi - [p]) via Q = pi(S) - S
        let gen_q2 = loop {
            let r = curve.random_point_fp3(&f3, &mut rng);
            let s = curve.scalar_mul_fp3(&f3, r, h3);
            if s == PtFp3::Inf {
                continue;
            }
            // Ensure S has order N (not N^2)
            let s = if curve.scalar_mul_fp3(&f3, s, n128) == PtFp3::Inf {
                s
            } else {
                curve.scalar_mul_fp3(&f3, s, n128)
            };
            if s == PtFp3::Inf {
                continue;
            }
            let pi_s = curve.frobenius_fp3(&f3, s);
            let q = curve.add_fp3(&f3, pi_s, curve.neg_fp3(&f3, s));
            if q != PtFp3::Inf
                && curve.scalar_mul_fp3(&f3, q, n128) == PtFp3::Inf
                && curve.frobenius_fp3(&f3, q) == curve.scalar_mul_fp3(&f3, q, p_mod_n)
            {
                break q;
            }
        };

        out.push(K3MntCurve {
            bits: bit_length_u64(p),
            ell,
            p,
            order_n,
            trace_t,
            curve,
            f3,
            gen_p,
            gen_q2,
        });
    }
    out
}

#[derive(Clone, Debug)]
pub struct ColdCurve {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub emb_deg_k: u64,
    pub coprime_all_d: bool,
    pub curve: CurveFp,
    pub gen_g: PtFp,
}

pub fn generate_cold_curves(
    bit_schedule: &[u32],
    coprime_degrees: &[u64],
    seed: u64,
) -> Vec<ColdCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p: Vec<u64> = Vec::new();
    let mut out = Vec::with_capacity(bit_schedule.len());

    for &b in bit_schedule {
        let lo = 1u64 << (b - 1);
        let hi = 1u64 << b;
        let curve_rec = loop {
            let cand_p = rng.gen_range(lo, hi) | 1;
            if !is_prime_u64(cand_p) || used_p.contains(&cand_p) {
                continue;
            }
            let a = rng.gen_range(1, cand_p);
            let bv = rng.gen_range(1, cand_p);
            let disc = fp_add(
                fp_mul(4, fp_mul(fp_mul(a, a, cand_p), a, cand_p), cand_p),
                fp_mul(27, fp_mul(bv, bv, cand_p), cand_p),
                cand_p,
            );
            if disc == 0 {
                continue;
            }
            let c = CurveFp {
                p: cand_p,
                a,
                b: bv,
            };
            let n = c.count_points(&mut rng);
            if n == cand_p || !is_prime_u64(n) {
                continue;
            }
            let coprime_all = coprime_degrees
                .iter()
                .all(|&d| fp_pow(cand_p % n, d as u128, n) != 1);
            if !coprime_all {
                continue;
            }
            let k_ord = ord_mod_prime(cand_p, n);
            if k_ord <= 12 {
                continue;
            }
            let gen_g = loop {
                let g = c.random_point(&mut rng);
                if g != PtFp::Inf {
                    break g;
                }
            };
            let trace_t = (cand_p as i64) + 1 - (n as i64);
            used_p.push(cand_p);
            break ColdCurve {
                bits: b,
                p: cand_p,
                order_n: n,
                trace_t,
                emb_deg_k: k_ord,
                coprime_all_d: coprime_all,
                curve: c,
                gen_g,
            };
        };
        out.push(curve_rec);
    }
    out
}

// ============================================================================
// 10. Exact Statistical Utilities (OLS, ROC AUC, Miller-Madow MI_bc, Z-score)
// ============================================================================

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let num: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = xs.iter().map(|&x| (x - mx) * (x - mx)).sum();
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&l| l).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum - n_pos * (n_pos + 1.0) * 0.5) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information in bits on `bins x bins` quantile grid.
pub fn mi_bc_quantile(xs: &[f64], ys: &[f64], bins: usize) -> (f64, f64) {
    let n = xs.len();
    if n == 0 || bins < 2 {
        return (0.0, 0.0);
    }
    let bin_vec = |vals: &[f64]| -> Vec<usize> {
        let mut order: Vec<usize> = (0..vals.len()).collect();
        order.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
        let mut out = vec![0usize; vals.len()];
        for (rank, &idx) in order.iter().enumerate() {
            out[idx] = (rank * bins) / vals.len();
        }
        out
    };
    let bx = bin_vec(xs);
    let by = bin_vec(ys);
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for i in 0..n {
        joint[bx[i] * bins + by[i]] += 1;
        mx[bx[i]] += 1;
        my[by[i]] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0f64;
    let mut k_xy = 0usize;
    for ix in 0..bins {
        for iy in 0..bins {
            let c = joint[ix * bins + iy];
            if c > 0 {
                k_xy += 1;
                let pxy = c as f64 / nf;
                let px = mx[ix] as f64 / nf;
                let py = my[iy] as f64 / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let k_x = mx.iter().filter(|&&c| c > 0).count();
    let k_y = my.iter().filter(|&&c| c > 0).count();
    let df = (k_xy as f64) - (k_x as f64) - (k_y as f64) + 1.0;
    let bias = df.max(0.0) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}

/// Two-proportion Z-score for Legendre symbol `+1` predicting high-bit label `k > N/2`.
pub fn legendre_z_score(syms: &[i32], labels: &[bool]) -> f64 {
    let mut matches = 0usize;
    let mut total = 0usize;
    for (&s, &lbl) in syms.iter().zip(labels.iter()) {
        if s == 0 {
            continue;
        }
        total += 1;
        if (s > 0) == lbl {
            matches += 1;
        }
    }
    if total == 0 {
        return 0.0;
    }
    let n = total as f64;
    let p_hat = matches as f64 / n;
    (p_hat - 0.5) / (0.5 / n.sqrt())
}

// ============================================================================
// 11. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp_and_ord_mod_prime() {
        assert!(is_prime_u64(587));
        assert!(is_prime_u64(547));
        assert_eq!(ord_mod_prime(587, 547), 3);
        assert_eq!(fp_mul(123, fp_inv(123, 587), 587), 1);
    }

    #[test]
    fn test_fp2_field_axioms() {
        let p = 2083u64; // 3 mod 4
        let a = Fp2 { c0: 123, c1: 456 };
        let b = Fp2 { c0: 789, c1: 1011 };
        assert_eq!(a.mul(a.inv(p), p), Fp2::ONE);
        assert_eq!(a.mul(b, p), b.mul(a, p));
        let (ap, _) = a.pow((p as u128) * (p as u128) - 1, p);
        assert_eq!(ap, Fp2::ONE);
    }

    #[test]
    fn test_fp3_field_and_sqrt() {
        let p = 587u64;
        let f3 = Fp3Field::find_irreducible(p);
        let mut rng = SplitMix64::new(42);
        for _ in 0..20 {
            let a = Fp3 {
                a0: rng.gen_range(1, p),
                a1: rng.gen_range(0, p),
                a2: rng.gen_range(0, p),
            };
            assert_eq!(f3.mul(a, f3.inv(a)), Fp3::ONE);
            let sq = f3.sq(a);
            let r = f3.sqrt(sq, &mut rng).expect("square must have sqrt");
            assert_eq!(f3.sq(r), sq);
        }
    }

    #[test]
    fn test_k2_tate_bilinearity_and_t2_ic() {
        let curves = generate_k2_curves(&[12, 14], 101);
        assert_eq!(curves.len(), 2);
        let mut rng = SplitMix64::new(202);
        for c in &curves {
            let g_pair = tate_k2(&c.curve, c.order_n, c.gen_g, distortion_k2(c.gen_g, c.p)).0;
            assert_ne!(g_pair, Fp2::ONE);
            assert_eq!(g_pair.pow(c.order_n as u128, c.p).0, Fp2::ONE);
            for _ in 0..10 {
                let a = rng.gen_range(1, c.order_n);
                let b = rng.gen_range(1, c.order_n);
                let pa = c.curve.scalar_mul(c.gen_g, a);
                let pb = c.curve.scalar_mul(c.gen_g, b);
                let lhs = tate_k2(&c.curve, c.order_n, pa, distortion_k2(pb, c.p)).0;
                let rhs = g_pair.pow((a as u128 * b as u128) % c.order_n as u128, c.p).0;
                assert_eq!(lhs, rhs);
            }
            let k_true = rng.gen_range(2, c.order_n - 1);
            let q = c.curve.scalar_mul(c.gen_g, k_true);
            let (h_pair, p_ops) = tate_k2(&c.curve, c.order_n, q, distortion_k2(c.gen_g, c.p));
            let res = solve_t2_ic_1lp(c.p, c.order_n, g_pair, h_pair, p_ops * 2, c.p * 7 + 3);
            assert_eq!(res.k_rec, k_true);
            assert_eq!(c.curve.scalar_mul(c.gen_g, res.k_rec), q);
        }
    }

    #[test]
    fn test_k3_mnt_tate_and_shortened_ate_both_signs() {
        // Test BOTH positive (t - 1 > 0) and negative (t - 1 < 0) MNT k = 3 curves!
        let curves = generate_k3_mnt_curves(&[(7, 1), (7, -1)], 303);
        assert_eq!(curves.len(), 2);
        let mut rng = SplitMix64::new(404);
        for c in &curves {
            let t_m1 = c.trace_t - 1;
            let (e_base, t_ops) = tate_k3(&c.curve, &c.f3, c.order_n, c.gen_q2, c.gen_p);
            let (a_base, a_ops) = ate_k3(&c.curve, &c.f3, c.order_n, t_m1, c.gen_q2, c.gen_p);
            assert_ne!(e_base, Fp3::ONE);
            assert_ne!(a_base, Fp3::ONE);
            assert!(a_ops < t_ops);
            // Exact Ate-vs-Tate identity: a_T^{3 T^2 mod N} == e_N^{(T^3 - 1)/N mod N}
            let t128 = t_m1 as i128;
            let n128 = c.order_n as i128;
            let t3_m1 = t128 * t128 * t128 - 1;
            assert_eq!(t3_m1 % n128, 0);
            let m_mod = (t3_m1 / n128).rem_euclid(n128) as u128;
            let ct_mod = (3 * t128 * t128).rem_euclid(n128) as u128;
            assert_eq!(
                c.f3.pow(a_base, ct_mod).0,
                c.f3.pow(e_base, m_mod).0,
                "Ate vs Tate algebraic consistency failed for ell={} t={}",
                c.ell,
                c.trace_t
            );
            for _ in 0..8 {
                let a = rng.gen_range(1, c.order_n);
                let b = rng.gen_range(1, c.order_n);
                let qa = c.curve.scalar_mul_fp3(&c.f3, c.gen_q2, a as u128);
                let pb = c.curve.scalar_mul(c.gen_p, b);
                let exp = (a as u128 * b as u128) % (c.order_n as u128);
                assert_eq!(
                    ate_k3(&c.curve, &c.f3, c.order_n, t_m1, qa, pb).0,
                    c.f3.pow(a_base, exp).0
                );
                assert_eq!(
                    tate_k3(&c.curve, &c.f3, c.order_n, qa, pb).0,
                    c.f3.pow(e_base, exp).0
                );
            }
        }
    }

    #[test]
    fn test_cold_curve_trivial_codomain_and_pollard_rho() {
        let cold = generate_cold_curves(&[12, 13], &[1, 2, 3, 4, 6, 12], 505);
        assert_eq!(cold.len(), 2);
        let mut rng = SplitMix64::new(606);
        for c in &cold {
            assert!(c.coprime_all_d);
            assert!(c.emb_deg_k > 12);
            let e_inv = mod_inv_u64(c.order_n, c.p - 1).expect("gcd(N, p-1) == 1");
            for _ in 0..20 {
                let k = rng.gen_range(2, c.order_n - 1);
                let q = c.curve.scalar_mul(c.gen_g, k);
                if let Some((f_val, _)) = miller_fp(&c.curve, c.order_n as i64, c.gen_g, q) {
                    assert_eq!(fp_pow(f_val, (c.p - 1) as u128, c.p), 1);
                    let root = fp_pow(f_val, e_inv as u128, c.p);
                    assert_eq!(fp_pow(root, c.order_n as u128, c.p), f_val);
                }
            }
            let k_true = rng.gen_range(2, c.order_n - 1);
            let q = c.curve.scalar_mul(c.gen_g, k_true);
            let rho = pollard_rho_w16_neg(&c.curve, c.order_n, c.gen_g, q, c.p * 13 + 7);
            assert_eq!(rho.k_rec, k_true);
            assert_eq!(c.curve.scalar_mul(c.gen_g, rho.k_rec), q);
        }
    }
}
