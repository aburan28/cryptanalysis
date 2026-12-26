#![forbid(unsafe_code)]

//! Exact finite-field (`F_p`, `F_{p^2}`, `F_{p^3}`), univariate polynomial (`F_p[T]`),
//! Cantor-Zassenhaus root-finding, Berlekamp-Massey minimal polynomial, and `splitmix64-v1`
//! PRNG primitives with zero external dependencies.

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
        debug_assert!(upper > 0);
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

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub invs: u64,
    pub adds: u64,
}

impl OpCounter {
    #[inline]
    pub fn add_mul(&mut self, n: u64) {
        self.muls = self.muls.saturating_add(n);
    }

    #[inline]
    pub fn add_inv(&mut self, n: u64) {
        self.invs = self.invs.saturating_add(n);
    }

    #[inline]
    pub fn add_add(&mut self, n: u64) {
        self.adds = self.adds.saturating_add(n);
    }

    #[inline]
    pub fn merge(&mut self, other: &OpCounter) {
        self.muls = self.muls.saturating_add(other.muls);
        self.invs = self.invs.saturating_add(other.invs);
        self.adds = self.adds.saturating_add(other.adds);
    }

    #[inline]
    pub fn ops30(&self) -> u64 {
        self.muls.saturating_add(30u64.saturating_mul(self.invs))
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let r = if s >= p as u128 { s - p as u128 } else { s };
    r as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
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

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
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
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn find_non_residue(p: u64) -> u64 {
    for c in 2..p {
        if legendre_symbol(c, p) == -1 {
            return c;
        }
    }
    panic!("no quadratic non-residue mod {p}");
}

/// Tonelli-Shanks square root mod odd prime `p`, counting field multiplications.
pub fn sqrt_mod(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    let ls = pow_mod_counted(a, (p - 1) / 2, p, ops);
    if ls != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_counted(a, (p + 1) / 4, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let z = find_non_residue(p);
    let mut c = pow_mod_counted(z, q, p, ops);
    let mut r = pow_mod_counted(a, q.div_ceil(2), p, ops);
    let mut t = pow_mod_counted(a, q, p, ops);
    let mut m = s;
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        ops.add_mul(1);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            ops.add_mul(1);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mul_mod(b, b, p);
            ops.add_mul(1);
        }
        let b2 = mul_mod(b, b, p);
        r = mul_mod(r, b, p);
        t = mul_mod(t, b2, p);
        ops.add_mul(3);
        c = b2;
        m = i;
    }
    Some(r)
}

pub fn pow_mod_counted(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
            ops.add_mul(1);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
            ops.add_mul(1);
        }
    }
    res
}

// ============================================================================
// Extension fields F_{p^2} and F_{p^3}
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, o.c0, p),
            c1: add_mod(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, o.c0, p),
            c1: sub_mod(self.c1, o.c1, p),
        }
    }

    pub fn scale(self, s: u64, p: u64) -> Self {
        Self {
            c0: mul_mod(self.c0, s, p),
            c1: mul_mod(self.c1, s, p),
        }
    }

    pub fn mul(self, o: Self, nr: u64, p: u64) -> Self {
        let a0 = mul_mod(self.c0, o.c0, p);
        let a1 = mul_mod(self.c1, o.c1, p);
        let c0 = add_mod(a0, mul_mod(nr, a1, p), p);
        let c1 = add_mod(mul_mod(self.c0, o.c1, p), mul_mod(self.c1, o.c0, p), p);
        Self { c0, c1 }
    }
}

/// F_{p^3} = F_p[t] / (t^3 - lin * t - con), where `t^3 - lin * t - con` is irreducible over F_p.
/// Supports ALL odd primes `p >= 5` (including `p == 2 mod 3` where `t^3 - con` is reducible).
#[derive(Clone, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub lin: u64,
    pub con: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl Fp3 {
    pub const ZERO: Self = Self {
        c0: 0,
        c1: 0,
        c2: 0,
    };
    pub const ONE: Self = Self {
        c0: 1,
        c1: 0,
        c2: 0,
    };

    pub fn from_fp(x: u64, p: u64) -> Self {
        Self {
            c0: x % p,
            c1: 0,
            c2: 0,
        }
    }

    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0 && self.c2 == 0
    }
}

impl Fp3Ctx {
    pub fn new(p: u64) -> Self {
        // First try t^3 - c (lin = 0), then t^3 - a*t - c (lin = a)
        for lin in 0..p {
            for con in 1..p {
                let mut has_root = false;
                for x in 0..p {
                    let x3 = mul_mod(mul_mod(x, x, p), x, p);
                    let rhs = add_mod(mul_mod(lin, x, p), con, p);
                    if x3 == rhs {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    return Self { p, lin, con };
                }
            }
        }
        panic!("no irreducible cubic found over F_{p}");
    }

    #[inline]
    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
            c2: add_mod(a.c2, b.c2, self.p),
        }
    }

    #[inline]
    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
            c2: sub_mod(a.c2, b.c2, self.p),
        }
    }

    #[inline]
    pub fn neg(&self, a: Fp3) -> Fp3 {
        Fp3 {
            c0: neg_mod(a.c0, self.p),
            c1: neg_mod(a.c1, self.p),
            c2: neg_mod(a.c2, self.p),
        }
    }

    #[inline]
    pub fn scale(&self, a: Fp3, s: u64) -> Fp3 {
        let s = s % self.p;
        Fp3 {
            c0: mul_mod(a.c0, s, self.p),
            c1: mul_mod(a.c1, s, self.p),
            c2: mul_mod(a.c2, s, self.p),
        }
    }

    /// Exact multiplication in `F_p[t] / (t^3 - lin * t - con)`:
    /// `t^3 = lin * t + con`, `t^4 = lin * t^2 + con * t`.
    pub fn mul(&self, a: Fp3, b: Fp3, ops: &mut OpCounter) -> Fp3 {
        let p = self.p;
        let p0 = mul_mod(a.c0, b.c0, p);
        let p1 = add_mod(mul_mod(a.c0, b.c1, p), mul_mod(a.c1, b.c0, p), p);
        let p2 = add_mod(
            add_mod(mul_mod(a.c0, b.c2, p), mul_mod(a.c1, b.c1, p), p),
            mul_mod(a.c2, b.c0, p),
            p,
        );
        let p3 = add_mod(mul_mod(a.c1, b.c2, p), mul_mod(a.c2, b.c1, p), p);
        let p4 = mul_mod(a.c2, b.c2, p);
        ops.add_mul(9);

        let c0 = add_mod(p0, mul_mod(p3, self.con, p), p);
        let c1 = add_mod(
            add_mod(p1, mul_mod(p3, self.lin, p), p),
            mul_mod(p4, self.con, p),
            p,
        );
        let c2 = add_mod(p2, mul_mod(p4, self.lin, p), p);
        ops.add_mul(4);
        Fp3 { c0, c1, c2 }
    }

    pub fn sqr(&self, a: Fp3, ops: &mut OpCounter) -> Fp3 {
        self.mul(a, a, ops)
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128, ops: &mut OpCounter) -> Fp3 {
        let mut res = Fp3::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        res
    }

    /// Exact inverse in `F_{p^3}` via extended Euclidean algorithm in `F_p[t]`.
    pub fn inv(&self, a: Fp3, ops: &mut OpCounter) -> Option<Fp3> {
        if a.is_zero() {
            return None;
        }
        let p = self.p;
        let modulus = UniPoly::from_coeffs(vec![neg_mod(self.con, p), neg_mod(self.lin, p), 0, 1], p);
        let poly_a = UniPoly::from_coeffs(vec![a.c0, a.c1, a.c2], p);
        let (g, s, _) = UniPoly::ext_gcd(&poly_a, &modulus, p, ops);
        if g.deg() != Some(0) {
            return None;
        }
        let inv_g = inv_mod(g.coeffs[0], p)?;
        ops.add_inv(1);
        let res = s.scale(inv_g, p, ops);
        Some(Fp3 {
            c0: res.coeff(0),
            c1: res.coeff(1),
            c2: res.coeff(2),
        })
    }

    pub fn is_square(&self, a: Fp3, ops: &mut OpCounter) -> bool {
        if a.is_zero() {
            return true;
        }
        let q = (self.p as u128) * (self.p as u128) * (self.p as u128);
        self.pow(a, (q - 1) / 2, ops) == Fp3::ONE
    }

    pub fn sqrt(&self, a: Fp3, ops: &mut OpCounter) -> Option<Fp3> {
        if a.is_zero() {
            return Some(Fp3::ZERO);
        }
        let q = (self.p as u128) * (self.p as u128) * (self.p as u128);
        if self.pow(a, (q - 1) / 2, ops) != Fp3::ONE {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow(a, (q + 1) / 4, ops));
        }
        // Tonelli-Shanks in F_{p^3}
        let mut s = 0u32;
        let mut q_odd = q - 1;
        while q_odd.is_multiple_of(2) {
            q_odd >>= 1;
            s += 1;
        }
        let mut rng = SplitMix64::new(0x5a17_3333 ^ self.p);
        let z = loop {
            let cand = Fp3 {
                c0: rng.gen_range(self.p),
                c1: rng.gen_range(self.p),
                c2: rng.gen_range(self.p),
            };
            if !cand.is_zero() && !self.is_square(cand, ops) {
                break cand;
            }
        };
        let mut c = self.pow(z, q_odd, ops);
        let mut r = self.pow(a, q_odd.div_ceil(2), ops);
        let mut t = self.pow(a, q_odd, ops);
        let mut m = s;
        while t != Fp3::ONE {
            let mut i = 1u32;
            let mut tt = self.sqr(t, ops);
            while tt != Fp3::ONE {
                tt = self.sqr(tt, ops);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, ops);
            }
            let b2 = self.sqr(b, ops);
            r = self.mul(r, b, ops);
            t = self.mul(t, b2, ops);
            c = b2;
            m = i;
        }
        Some(r)
    }
}

// ============================================================================
// Univariate Polynomials F_p[T], Cantor-Zassenhaus, & Berlekamp-Massey
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UniPoly {
    /// Coefficients in ascending degree order: `coeffs[i]` is coeff of `T^i`.
    /// Canonical: no trailing zeros (`zero` polynomial has empty `coeffs`).
    pub coeffs: Vec<u64>,
}

impl UniPoly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn coeff(&self, i: usize) -> u64 {
        self.coeffs.get(i).copied().unwrap_or(0)
    }

    pub fn lc(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn scale(&self, s: u64, p: u64, ops: &mut OpCounter) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        if s == 1 {
            return self.clone();
        }
        let mut out = Vec::with_capacity(self.coeffs.len());
        for &c in &self.coeffs {
            if c != 0 {
                out.push(mul_mod(c, s, p));
                ops.add_mul(1);
            } else {
                out.push(0);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lc();
        if lc == 1 {
            return self.clone();
        }
        let inv = inv_mod(lc, p).expect("nonzero lc");
        ops.add_inv(1);
        self.scale(inv, p, ops)
    }

    pub fn add(&self, o: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = add_mod(self.coeff(i), o.coeff(i), p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, o: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = sub_mod(self.coeff(i), o.coeff(i), p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, o: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + o.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in o.coeffs.iter().enumerate() {
                if b != 0 {
                    out[i + j] = add_mod(out[i + j], mul_mod(a, b, p), p);
                    ops.add_mul(1);
                }
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn div_rem(&self, d: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!d.is_zero(), "division by zero polynomial");
        let Some(deg_d) = d.deg() else {
            unreachable!();
        };
        let mut rem = self.coeffs.clone();
        if rem.len() <= deg_d {
            return (Self::zero(), Self::from_coeffs(rem, p));
        }
        let inv_lc = if d.lc() == 1 {
            1
        } else {
            ops.add_inv(1);
            inv_mod(d.lc(), p).expect("nonzero divisor lc")
        };
        let mut quo = vec![0u64; rem.len() - deg_d];
        for i in (deg_d..rem.len()).rev() {
            let c = rem[i];
            if c == 0 {
                continue;
            }
            let q = if inv_lc == 1 {
                c
            } else {
                ops.add_mul(1);
                mul_mod(c, inv_lc, p)
            };
            quo[i - deg_d] = q;
            rem[i] = 0;
            for j in 0..deg_d {
                let dj = d.coeffs[j];
                if dj != 0 {
                    rem[i - deg_d + j] = sub_mod(rem[i - deg_d + j], mul_mod(q, dj, p), p);
                    ops.add_mul(1);
                }
            }
        }
        (Self::from_coeffs(quo, p), Self::from_coeffs(rem, p))
    }

    pub fn rem(&self, d: &Self, p: u64, ops: &mut OpCounter) -> Self {
        self.div_rem(d, p, ops).1
    }

    pub fn gcd(a: &Self, b: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let r = x.rem(&y, p, ops);
            x = y;
            y = r;
        }
        x.make_monic(p, ops)
    }

    /// Extended Euclidean algorithm: returns `(g, s, t)` with `g` monic and `s * a + t * b = g`.
    pub fn ext_gcd(a: &Self, b: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self, Self) {
        let (mut r0, mut r1) = (a.clone(), b.clone());
        let (mut s0, mut s1) = (Self::constant(1, p), Self::zero());
        let (mut t0, mut t1) = (Self::zero(), Self::constant(1, p));
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(&r1, p, ops);
            let s2 = s0.sub(&q.mul(&s1, p, ops), p);
            let t2 = t0.sub(&q.mul(&t1, p, ops), p);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (r0, s0, t0);
        }
        let lc = r0.lc();
        if lc == 1 {
            return (r0, s0, t0);
        }
        let inv = inv_mod(lc, p).expect("nonzero lc");
        ops.add_inv(1);
        (
            r0.scale(inv, p, ops),
            s0.scale(inv, p, ops),
            t0.scale(inv, p, ops),
        )
    }

    pub fn deriv(&self, p: u64) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mul_mod(c, (i as u64) % p, p));
        }
        Self::from_coeffs(out, p)
    }

    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod(acc, x, p), c, p);
            ops.add_mul(1);
        }
        acc
    }

    /// Build monic vanishing polynomial `prod_{b in pts} (T - b)`.
    pub fn from_roots(pts: &[u64], p: u64, ops: &mut OpCounter) -> Self {
        let mut cur = vec![1u64];
        for &b in pts {
            let nb = neg_mod(b % p, p);
            let mut next = vec![0u64; cur.len() + 1];
            for (i, &c) in cur.iter().enumerate() {
                next[i] = add_mod(next[i], mul_mod(c, nb, p), p);
                next[i + 1] = add_mod(next[i + 1], c, p);
                ops.add_mul(1);
            }
            cur = next;
        }
        Self::from_coeffs(cur, p)
    }

    pub fn pow_mod_poly(&self, mut exp: u64, modulus: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut res = Self::constant(1, p);
        let mut base = self.rem(modulus, p, ops);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base, p, ops).rem(modulus, p, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, p, ops).rem(modulus, p, ops);
            }
        }
        res
    }

    /// Extract all distinct `F_p`-rational roots of `self` via Cantor-Zassenhaus (`gcd(f, T^p - T)`
    /// + recursive equal-degree splitting), returning them sorted ascending.
    pub fn distinct_fp_roots(&self, p: u64, ops: &mut OpCounter) -> Vec<u64> {
        let f = self.make_monic(p, ops);
        let Some(d) = f.deg() else {
            return Vec::new();
        };
        if d == 0 {
            return Vec::new();
        }
        if d == 1 {
            return vec![neg_mod(f.coeff(0), p)];
        }
        let x_poly = Self::from_coeffs(vec![0, 1], p);
        let xp = x_poly.pow_mod_poly(p, &f, p, ops);
        let xp_minus_x = xp.sub(&x_poly, p);
        let split_target = Self::gcd(&f, &xp_minus_x, p, ops);
        let mut roots = Vec::new();
        let mut rng = SplitMix64::new(0xc2_f901_u64 ^ p ^ (d as u64).wrapping_mul(0x9e37_79b9));
        cz_split(&split_target, p, &mut rng, ops, &mut roots);
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

fn cz_split(
    f: &UniPoly,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
    out: &mut Vec<u64>,
) {
    let Some(d) = f.deg() else {
        return;
    };
    if d == 0 {
        return;
    }
    if d == 1 {
        out.push(neg_mod(f.coeff(0), p));
        return;
    }
    if d == 2 {
        // Quadratic formula for monic T^2 + b T + c = 0
        let b = f.coeff(1);
        let c = f.coeff(0);
        let disc = sub_mod(mul_mod(b, b, p), mul_mod(4 % p, c, p), p);
        ops.add_mul(2);
        if let Some(sr) = sqrt_mod(disc, p, ops) {
            let inv2 = p.div_ceil(2);
            let r1 = mul_mod(sub_mod(sr, b, p), inv2, p);
            let r2 = mul_mod(sub_mod(neg_mod(sr, p), b, p), inv2, p);
            ops.add_mul(2);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
        }
        return;
    }
    // Check root 0
    if f.coeff(0) == 0 {
        out.push(0);
        let shifted = UniPoly::from_coeffs(f.coeffs[1..].to_vec(), p);
        cz_split(&shifted, p, rng, ops, out);
        return;
    }
    let exp = (p - 1) / 2;
    loop {
        let a = rng.gen_range(p);
        let lin = UniPoly::from_coeffs(vec![a, 1], p);
        let g = lin
            .pow_mod_poly(exp, f, p, ops)
            .sub(&UniPoly::constant(1, p), p);
        let h = UniPoly::gcd(f, &g, p, ops);
        let dh = h.deg().unwrap_or(0);
        if dh > 0 && dh < d {
            let (q, _) = f.div_rem(&h, p, ops);
            cz_split(&h, p, rng, ops, out);
            cz_split(&q, p, rng, ops, out);
            return;
        }
    }
}

/// Exact Berlekamp-Massey algorithm over `F_p` in `O(L^2)` field multiplications.
/// Given sequence `s[0..2D]`, returns the monic minimal linear recurrence polynomial `chi(T)`
/// of degree `L` such that `sum_{j=0}^L chi_j * s[k + j] == 0` for all `k`.
pub fn berlekamp_massey(seq: &[u64], p: u64, ops: &mut OpCounter) -> UniPoly {
    let mut c = vec![1u64]; // connection polynomial C(z) = sum c_i z^i
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bv = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % p;
        for i in 1..=l {
            if c[i] != 0 && seq[n - i] != 0 {
                d = add_mod(d, mul_mod(c[i], seq[n - i], p), p);
                ops.add_mul(1);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_bv = inv_mod(bv, p).expect("nonzero bv");
            ops.add_inv(1);
            let coef = mul_mod(d, inv_bv, p);
            ops.add_mul(1);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                if bi != 0 {
                    c[i + m] = sub_mod(c[i + m], mul_mod(coef, bi, p), p);
                    ops.add_mul(1);
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bv = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }

    // Reverse connection polynomial C(z) of degree <= L to get monic minimal poly chi(T) = T^L C(1/T)
    let mut chi = vec![0u64; l + 1];
    for i in 0..=l {
        chi[l - i] = c.get(i).copied().unwrap_or(0);
    }
    UniPoly::from_coeffs(chi, p).make_monic(p, ops)
}
