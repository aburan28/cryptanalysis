#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet, VecDeque};

// ============================================================================
// Deterministic SplitMix64 PRNG (splitmix64-v1)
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = (0u64.wrapping_sub(bound)) % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

// ============================================================================
// Cost Accounting & Prime-Field Arithmetic F_p
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCost {
    pub fmul: u64,
    pub finv: u64,
    pub group_ops: u64,
}

impl OpCost {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn add_assign(&mut self, other: &OpCost) {
        self.fmul += other.fmul;
        self.finv += other.finv;
        self.group_ops += other.group_ops;
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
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
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, cost: &mut OpCost) -> u64 {
    cost.fmul += 1;
    mod_mul(a, b, p)
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_pow_c(mut base: u64, mut exp: u64, p: u64, cost: &mut OpCost) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_c(res, base, p, cost);
        }
        if exp > 1 {
            base = mod_mul_c(base, base, p, cost);
        }
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "mod_inv of zero");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
    assert!(r == 1, "not invertible");
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn mod_inv_c(a: u64, p: u64, cost: &mut OpCost) -> u64 {
    cost.finv += 1;
    mod_inv(a, p)
}

pub fn legendre(a: u64, p: u64) -> i8 {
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

pub fn legendre_c(a: u64, p: u64, cost: &mut OpCost) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow_c(a, (p - 1) / 2, p, cost);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p. Returns canonical root <= (p-1)/2 if it exists.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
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
    Some(r.min(p - r))
}

pub fn mod_sqrt_c(n: u64, p: u64, cost: &mut OpCost) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow_c(n, (p - 1) / 2, p, cost) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow_c(n, (p + 1) / 4, p, cost);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_c(z, q, p, cost);
    let mut t = mod_pow_c(n, q, p, cost);
    let mut r = mod_pow_c(n, q.div_ceil(2), p, cost);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul_c(t, t, p, cost);
        while t2 != 1 {
            t2 = mod_mul_c(t2, t2, p, cost);
            i += 1;
        }
        let b = mod_pow_c(c, 1u64 << (m - i - 1), p, cost);
        m = i;
        c = mod_mul_c(b, b, p, cost);
        t = mod_mul_c(t, c, p, cost);
        r = mod_mul_c(r, b, p, cost);
    }
    Some(r.min(p - r))
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    const WITNESSES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &WITNESSES {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((5..=30).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.next_range(span)) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// Zero-Heap Fixed-Capacity Polynomials over F_p (degree <= 14)
// ============================================================================

const POLY_CAP: usize = 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    pub c: [u64; POLY_CAP],
    pub len: usize,
}

impl Poly {
    pub fn zero() -> Self {
        Self {
            c: [0; POLY_CAP],
            len: 0,
        }
    }

    pub fn one() -> Self {
        let mut p = Self::zero();
        p.c[0] = 1;
        p.len = 1;
        p
    }

    pub fn x_poly() -> Self {
        let mut p = Self::zero();
        p.c[1] = 1;
        p.len = 2;
        p
    }

    pub fn from_slice(s: &[u64], p: u64) -> Self {
        assert!(s.len() <= POLY_CAP);
        let mut out = Self::zero();
        for (i, &v) in s.iter().enumerate() {
            out.c[i] = v % p;
        }
        out.len = s.len();
        out.trim();
        out
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.len > 0 && self.c[self.len - 1] == 0 {
            self.len -= 1;
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub fn deg(&self) -> i32 {
        self.len as i32 - 1
    }

    #[inline]
    pub fn lc(&self) -> u64 {
        if self.len == 0 {
            0
        } else {
            self.c[self.len - 1]
        }
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for i in (0..self.len).rev() {
            acc = mod_add(mod_mul(acc, x, p), self.c[i], p);
        }
        acc
    }

    pub fn eval_c(&self, x: u64, p: u64, cost: &mut OpCost) -> u64 {
        let mut acc = 0u64;
        for i in (0..self.len).rev() {
            acc = mod_add(mod_mul_c(acc, x, p, cost), self.c[i], p);
        }
        acc
    }

    pub fn deriv(&self, p: u64) -> Self {
        if self.len <= 1 {
            return Self::zero();
        }
        let mut out = Self::zero();
        for i in 1..self.len {
            out.c[i - 1] = mod_mul(self.c[i], (i as u64) % p, p);
        }
        out.len = self.len - 1;
        out.trim();
        out
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let n = self.len.max(rhs.len);
        let mut out = Self::zero();
        for i in 0..n {
            let a = if i < self.len { self.c[i] } else { 0 };
            let b = if i < rhs.len { rhs.c[i] } else { 0 };
            out.c[i] = mod_add(a, b, p);
        }
        out.len = n;
        out.trim();
        out
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let n = self.len.max(rhs.len);
        let mut out = Self::zero();
        for i in 0..n {
            let a = if i < self.len { self.c[i] } else { 0 };
            let b = if i < rhs.len { rhs.c[i] } else { 0 };
            out.c[i] = mod_sub(a, b, p);
        }
        out.len = n;
        out.trim();
        out
    }

    pub fn neg(&self, p: u64) -> Self {
        let mut out = *self;
        for i in 0..out.len {
            out.c[i] = mod_neg(out.c[i], p);
        }
        out
    }

    pub fn scale_c(&self, s: u64, p: u64, cost: &mut OpCost) -> Self {
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        if s == 1 {
            return *self;
        }
        let mut out = Self::zero();
        for i in 0..self.len {
            out.c[i] = mod_mul_c(self.c[i], s, p, cost);
        }
        out.len = self.len;
        out.trim();
        out
    }

    pub fn monic_c(&self, p: u64, cost: &mut OpCost) -> Self {
        if self.is_zero() {
            return *self;
        }
        let lc = self.lc();
        if lc == 1 {
            return *self;
        }
        let inv = mod_inv_c(lc, p, cost);
        self.scale_c(inv, p, cost)
    }

    pub fn mul_c(&self, rhs: &Self, p: u64, cost: &mut OpCost) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let n = self.len + rhs.len - 1;
        assert!(n <= POLY_CAP, "Poly degree overflow: {n}");
        let mut out = Self::zero();
        for i in 0..self.len {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..rhs.len {
                let bj = rhs.c[j];
                if bj == 0 {
                    continue;
                }
                let prod = mod_mul_c(ai, bj, p, cost);
                out.c[i + j] = mod_add(out.c[i + j], prod, p);
            }
        }
        out.len = n;
        out.trim();
        out
    }

    pub fn div_rem_c(&self, divisor: &Self, p: u64, cost: &mut OpCost) -> (Self, Self) {
        assert!(!divisor.is_zero(), "Poly division by zero");
        let mut rem = *self;
        if rem.len < divisor.len {
            return (Self::zero(), rem);
        }
        let d_lc = divisor.lc();
        let inv_lc = if d_lc == 1 {
            1
        } else {
            mod_inv_c(d_lc, p, cost)
        };
        let mut q = Self::zero();
        q.len = rem.len - divisor.len + 1;
        while rem.len >= divisor.len {
            let shift = rem.len - divisor.len;
            let coef = if inv_lc == 1 {
                rem.lc()
            } else {
                mod_mul_c(rem.lc(), inv_lc, p, cost)
            };
            q.c[shift] = coef;
            for i in 0..divisor.len {
                let di = divisor.c[i];
                if di != 0 {
                    let sub = mod_mul_c(coef, di, p, cost);
                    rem.c[shift + i] = mod_sub(rem.c[shift + i], sub, p);
                }
            }
            rem.trim();
        }
        q.trim();
        (q, rem)
    }

    pub fn rem_c(&self, divisor: &Self, p: u64, cost: &mut OpCost) -> Self {
        self.div_rem_c(divisor, p, cost).1
    }

    pub fn gcd_c(a: &Self, b: &Self, p: u64, cost: &mut OpCost) -> Self {
        let mut r0 = *a;
        let mut r1 = *b;
        while !r1.is_zero() {
            let r2 = r0.rem_c(&r1, p, cost);
            r0 = r1;
            r1 = r2;
        }
        r0.monic_c(p, cost)
    }

    pub fn xgcd_c(a: &Self, b: &Self, p: u64, cost: &mut OpCost) -> (Self, Self, Self) {
        let mut r0 = *a;
        let mut r1 = *b;
        let mut s0 = Self::one();
        let mut s1 = Self::zero();
        let mut t0 = Self::zero();
        let mut t1 = Self::one();
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem_c(&r1, p, cost);
            let s2 = s0.sub(&q.mul_c(&s1, p, cost), p);
            let t2 = t0.sub(&q.mul_c(&t1, p, cost), p);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if !r0.is_zero() && r0.lc() != 1 {
            let inv = mod_inv_c(r0.lc(), p, cost);
            r0 = r0.scale_c(inv, p, cost);
            s0 = s0.scale_c(inv, p, cost);
            t0 = t0.scale_c(inv, p, cost);
        }
        (r0, s0, t0)
    }

    pub fn inv_mod_c(&self, modulus: &Self, p: u64, cost: &mut OpCost) -> Option<Self> {
        let (g, s, _) = Self::xgcd_c(self, modulus, p, cost);
        if g.len == 1 && g.c[0] == 1 {
            Some(s.rem_c(modulus, p, cost))
        } else {
            None
        }
    }

    pub fn pow_mod_c(&self, mut exp: u64, modulus: &Self, p: u64, cost: &mut OpCost) -> Self {
        let mut res = Self::one();
        let mut base = self.rem_c(modulus, p, cost);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul_c(&base, p, cost).rem_c(modulus, p, cost);
            }
            if exp > 1 {
                base = base.mul_c(&base, p, cost).rem_c(modulus, p, cost);
            }
            exp >>= 1;
        }
        res
    }

    pub fn is_squarefree(&self, p: u64) -> bool {
        if self.len <= 1 {
            return false;
        }
        let mut c = OpCost::default();
        let d = self.deriv(p);
        if d.is_zero() {
            return false;
        }
        let g = Self::gcd_c(self, &d, p, &mut c);
        g.len == 1 && g.c[0] == 1
    }

    pub fn is_irreducible(&self, p: u64) -> bool {
        let deg = self.deg();
        if deg <= 0 {
            return false;
        }
        if deg == 1 {
            return true;
        }
        let mut c = OpCost::default();
        let x = Self::x_poly();
        let mut xp = x;
        for d in 1..=(deg as usize / 2) {
            xp = xp.pow_mod_c(p, self, p, &mut c);
            let diff = xp.sub(&x, p);
            let g = Self::gcd_c(self, &diff, p, &mut c);
            if g.deg() > 0 {
                return false;
            }
            let _ = d;
        }
        true
    }
}

// ============================================================================
// Fast Exact Algebraic Root Splitting for Degree <= 3 Monic Polynomials
// ============================================================================

#[inline]
fn mul_mod_cubic_c(
    a: [u64; 3],
    b: [u64; 3],
    c0: u64,
    c1: u64,
    c2: u64,
    p: u64,
    cost: &mut OpCost,
) -> [u64; 3] {
    let t0 = mod_mul_c(a[0], b[0], p, cost);
    let mut t1 = mod_add(
        mod_mul_c(a[0], b[1], p, cost),
        mod_mul_c(a[1], b[0], p, cost),
        p,
    );
    let mut t2 = mod_add(
        mod_add(
            mod_mul_c(a[0], b[2], p, cost),
            mod_mul_c(a[1], b[1], p, cost),
            p,
        ),
        mod_mul_c(a[2], b[0], p, cost),
        p,
    );
    let mut t3 = mod_add(
        mod_mul_c(a[1], b[2], p, cost),
        mod_mul_c(a[2], b[1], p, cost),
        p,
    );
    let t4 = mod_mul_c(a[2], b[2], p, cost);

    if t4 != 0 {
        t3 = mod_sub(t3, mod_mul_c(t4, c2, p, cost), p);
        t2 = mod_sub(t2, mod_mul_c(t4, c1, p, cost), p);
        t1 = mod_sub(t1, mod_mul_c(t4, c0, p, cost), p);
    }
    let r0 = if t3 != 0 {
        t2 = mod_sub(t2, mod_mul_c(t3, c2, p, cost), p);
        t1 = mod_sub(t1, mod_mul_c(t3, c1, p, cost), p);
        mod_sub(t0, mod_mul_c(t3, c0, p, cost), p)
    } else {
        t0
    };
    [r0, t1, t2]
}

fn pow_mod_cubic_c(
    mut base: [u64; 3],
    mut exp: u64,
    c0: u64,
    c1: u64,
    c2: u64,
    p: u64,
    cost: &mut OpCost,
) -> [u64; 3] {
    let mut res = [1u64, 0, 0];
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_cubic_c(res, base, c0, c1, c2, p, cost);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_cubic_c(base, base, c0, c1, c2, p, cost);
        }
    }
    res
}

/// Returns Some(roots_with_mult) iff monic polynomial `u` (deg 0..=3) splits completely
/// into linear factors over F_p. Returns None if `u` has an irreducible factor of deg >= 2.
pub fn split_linear_roots_c(
    u: &Poly,
    p: u64,
    rng: &mut SplitMix64,
    cost: &mut OpCost,
) -> Option<[(u64, u8); 3]> {
    let d = u.deg();
    if d <= 0 {
        return Some([(0, 0); 3]);
    }
    if d == 1 {
        let r = mod_neg(u.c[0], p);
        return Some([(r, 1), (0, 0), (0, 0)]);
    }
    if d == 2 {
        // x^2 + b*x + c = 0 => disc = b^2 - 4*c
        let b = u.c[1];
        let c = u.c[0];
        let b2 = mod_mul_c(b, b, p, cost);
        let four_c = mod_mul_c(4 % p, c, p, cost);
        let disc = mod_sub(b2, four_c, p);
        let sqrt_d = mod_sqrt_c(disc, p, cost)?;
        let inv2 = p.div_ceil(2);
        let r1 = mod_mul_c(mod_sub(sqrt_d, b, p), inv2, p, cost);
        let r2 = mod_mul_c(mod_sub(mod_neg(sqrt_d, p), b, p), inv2, p, cost);
        if r1 == r2 {
            return Some([(r1, 2), (0, 0), (0, 0)]);
        } else {
            return Some([(r1, 1), (r2, 1), (0, 0)]);
        }
    }
    assert!(d == 3, "split_linear_roots_c supports deg <= 3");
    let c0 = u.c[0];
    let c1 = u.c[1];
    let c2 = u.c[2];

    // Fast path: compute x^p mod u in specialized register cubic arithmetic.
    // A cubic splits into 3 distinct roots in F_p iff x^p == x (mod u).
    let xp = pow_mod_cubic_c([0, 1, 0], p, c0, c1, c2, p, cost);
    if xp != [0, 1, 0] {
        // Check cubic discriminant for rare repeated roots (prob 1/p):
        // Delta = c2^2 c1^2 - 4 c1^3 - 4 c2^3 c0 - 27 c0^2 + 18 c2 c1 c0
        let c2_2 = mod_mul_c(c2, c2, p, cost);
        let c1_2 = mod_mul_c(c1, c1, p, cost);
        let t1 = mod_mul_c(c2_2, c1_2, p, cost);
        let t2 = mod_mul_c(4 % p, mod_mul_c(c1_2, c1, p, cost), p, cost);
        let t3 = mod_mul_c(
            4 % p,
            mod_mul_c(mod_mul_c(c2_2, c2, p, cost), c0, p, cost),
            p,
            cost,
        );
        let t4 = mod_mul_c(27 % p, mod_mul_c(c0, c0, p, cost), p, cost);
        let t5 = mod_mul_c(
            18 % p,
            mod_mul_c(mod_mul_c(c2, c1, p, cost), c0, p, cost),
            p,
            cost,
        );
        let disc = mod_add(
            mod_sub(mod_sub(mod_sub(t1, t2, p), t3, p), t4, p),
            t5,
            p,
        );
        if disc != 0 {
            return None;
        }
        let du = u.deriv(p);
        let g = Poly::gcd_c(u, &du, p, cost);
        if g.deg() == 2 {
            let inv3 = mod_inv_c(3 % p, p, cost);
            let r = mod_mul_c(mod_neg(c2, p), inv3, p, cost);
            return Some([(r, 3), (0, 0), (0, 0)]);
        }
        if g.deg() == 1 {
            let r1 = mod_neg(g.c[0], p);
            let two_r1 = mod_add(r1, r1, p);
            let r2 = mod_sub(mod_neg(c2, p), two_r1, p);
            return Some([(r1, 2), (r2, 1), (0, 0)]);
        }
        return None;
    }

    // u is squarefree and splits into 3 distinct roots in F_p: Cantor-Zassenhaus
    let half = (p - 1) / 2;
    let mut r1 = 0u64;
    let mut quad = Poly::zero();
    for _ in 0..64 {
        let a = rng.next_range(p);
        let pw_arr = pow_mod_cubic_c([a, 1, 0], half, c0, c1, c2, p, cost);
        let pw = Poly::from_slice(&[mod_sub(pw_arr[0], 1, p), pw_arr[1], pw_arr[2]], p);
        if pw.is_zero() {
            continue;
        }
        let fac = Poly::gcd_c(u, &pw, p, cost);
        if fac.deg() == 1 {
            r1 = mod_neg(fac.c[0], p);
            quad = u.div_rem_c(&fac, p, cost).0;
            break;
        } else if fac.deg() == 2 {
            let lin = u.div_rem_c(&fac, p, cost).0;
            r1 = mod_neg(lin.c[0], p);
            quad = fac;
            break;
        }
    }
    assert!(quad.deg() == 2, "CZ failed to split known splitting cubic");
    let q_roots = split_linear_roots_c(&quad, p, rng, cost)?;
    Some([(r1, 1), q_roots[0], q_roots[1]])
}

// ============================================================================
// Exact Cantor Composition & Reduction on Odd-Degree Hyperelliptic C_g: y^2 = f(x)
// ============================================================================

#[derive(Clone, Debug)]
pub struct HyperCurve {
    pub p: u64,
    pub g: usize,
    pub f: Poly,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Divisor {
    pub u: Poly,
    pub v: Poly,
}

impl Divisor {
    pub fn zero() -> Self {
        Self {
            u: Poly::one(),
            v: Poly::zero(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.u.len == 1 && self.u.c[0] == 1 && self.v.is_zero()
    }

    pub fn neg(&self, p: u64) -> Self {
        if self.is_zero() {
            return *self;
        }
        Self {
            u: self.u,
            v: self.v.neg(p),
        }
    }

    pub fn from_point(x: u64, y: u64, p: u64) -> Self {
        let u = Poly::from_slice(&[mod_neg(x % p, p), 1], p);
        let v = if y.is_multiple_of(p) {
            Poly::zero()
        } else {
            Poly::from_slice(&[y % p], p)
        };
        Self { u, v }
    }
}

impl HyperCurve {
    pub fn new(p: u64, g: usize, f: Poly) -> Self {
        assert!(g == 2 || g == 3);
        assert_eq!(f.deg(), (2 * g + 1) as i32);
        assert_eq!(f.lc(), 1);
        Self { p, g, f }
    }

    pub fn is_valid_reduced(&self, d: &Divisor) -> bool {
        if d.u.is_zero() || d.u.lc() != 1 {
            return false;
        }
        if d.u.deg() > self.g as i32 {
            return false;
        }
        if !d.v.is_zero() && d.v.deg() >= d.u.deg() {
            return false;
        }
        let mut c = OpCost::default();
        let v2 = d.v.mul_c(&d.v, self.p, &mut c);
        let diff = v2.sub(&self.f, self.p);
        diff.rem_c(&d.u, self.p, &mut c).is_zero()
    }

    pub fn reduce_c(&self, mut u: Poly, mut v: Poly, cost: &mut OpCost) -> Divisor {
        u = u.monic_c(self.p, cost);
        v = v.rem_c(&u, self.p, cost);
        while u.deg() > self.g as i32 {
            let v2 = v.mul_c(&v, self.p, cost);
            let num = self.f.sub(&v2, self.p);
            let (u_next, _rem) = num.div_rem_c(&u, self.p, cost);
            let u_next = u_next.monic_c(self.p, cost);
            let v_next = v.neg(self.p).rem_c(&u_next, self.p, cost);
            u = u_next;
            v = v_next;
        }
        Divisor { u, v }
    }

    pub fn add_c(&self, d1: &Divisor, d2: &Divisor, cost: &mut OpCost) -> Divisor {
        cost.group_ops += 1;
        if d1.is_zero() {
            return *d2;
        }
        if d2.is_zero() {
            return *d1;
        }
        let p = self.p;
        let (d_1, e1, e2) = Poly::xgcd_c(&d1.u, &d2.u, p, cost);
        if d_1.len == 1 && d_1.c[0] == 1 {
            // Coprime fast path (99.9% of Cantor additions):
            // e1*u1 + e2*u2 = 1 => v == v1 + e1*u1*(v2 - v1) (mod u1*u2)
            let u = d1.u.mul_c(&d2.u, p, cost);
            let dv = d2.v.sub(&d1.v, p);
            let s = e1.mul_c(&dv, p, cost).rem_c(&d2.u, p, cost);
            let v_raw = d1.v.add(&s.mul_c(&d1.u, p, cost), p);
            return self.reduce_c(u, v_raw, cost);
        }
        let v_sum = d1.v.add(&d2.v, p);
        let (d, c1, c2) = Poly::xgcd_c(&d_1, &v_sum, p, cost);
        let s1 = c1.mul_c(&e1, p, cost);
        let s2 = c1.mul_c(&e2, p, cost);
        let s3 = c2;

        let u1u2 = d1.u.mul_c(&d2.u, p, cost);
        let dd = d.mul_c(&d, p, cost);
        let u = if dd.len == 1 && dd.c[0] == 1 {
            u1u2
        } else {
            u1u2.div_rem_c(&dd, p, cost).0
        };

        let term1 = s1.mul_c(&d1.u, p, cost).mul_c(&d2.v, p, cost);
        let term2 = s2.mul_c(&d2.u, p, cost).mul_c(&d1.v, p, cost);
        let v1v2_f = d1.v.mul_c(&d2.v, p, cost).add(&self.f, p);
        let term3 = s3.mul_c(&v1v2_f, p, cost);
        let num = term1.add(&term2, p).add(&term3, p);
        let v_raw = if d.len == 1 && d.c[0] == 1 {
            num
        } else {
            num.div_rem_c(&d, p, cost).0
        };
        self.reduce_c(u, v_raw, cost)
    }

    pub fn mul_c(&self, mut k: u64, d: &Divisor, cost: &mut OpCost) -> Divisor {
        let mut res = Divisor::zero();
        let mut base = *d;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_c(&res, &base, cost);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(&base, &base, cost);
            }
        }
        res
    }

    pub fn mul(&self, k: u64, d: &Divisor) -> Divisor {
        let mut c = OpCost::default();
        self.mul_c(k, d, &mut c)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> (u64, u64) {
        loop {
            let x = rng.next_range(self.p);
            let rhs = self.f.eval(x, self.p);
            if rhs == 0 {
                return (x, 0);
            }
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 { y } else { self.p - y };
                return (x, y);
            }
        }
    }

    pub fn random_divisor(&self, rng: &mut SplitMix64) -> Divisor {
        let mut c = OpCost::default();
        let mut acc = Divisor::zero();
        for _ in 0..self.g {
            let (x, y) = self.random_point(rng);
            let pt = Divisor::from_point(x, y, self.p);
            acc = self.add_c(&acc, &pt, &mut c);
        }
        acc
    }

    pub fn count_points_fp(&self) -> u64 {
        let mut cnt = 1u64; // point at infinity
        for x in 0..self.p {
            let val = self.f.eval(x, self.p);
            if val == 0 {
                cnt += 1;
            } else if legendre(val, self.p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    /// Count #C_3(F_{p^2}) exactly in O(p^2) time using a quadratic nonresidue n.
    pub fn count_points_fp2(&self) -> u64 {
        let p = self.p;
        let mut nr = 2u64;
        while legendre(nr, p) != -1 {
            nr += 1;
        }
        let mut cnt = 1u64; // infinity
        let p1 = p;
        // Iterate over x = a + b*sqrt(nr) in F_{p^2}
        for a in 0..p1 {
            for b in 0..p1 {
                // Evaluate f(a + b*w) where w^2 = nr
                let mut r0 = 0u64;
                let mut r1 = 0u64;
                for i in (0..self.f.len).rev() {
                    // (r0 + r1 w) * (a + b w) = (r0 a + r1 b nr) + (r0 b + r1 a) w
                    let t0 = mod_add(
                        mod_mul(r0, a, p),
                        mod_mul(mod_mul(r1, b, p), nr, p),
                        p,
                    );
                    let t1 = mod_add(mod_mul(r0, b, p), mod_mul(r1, a, p), p);
                    r0 = mod_add(t0, self.f.c[i], p);
                    r1 = t1;
                }
                if r0 == 0 && r1 == 0 {
                    cnt += 1;
                } else {
                    // Norm in F_p: N(r0 + r1 w) = r0^2 - nr * r1^2.
                    // z in F_{p^2}^* is a square iff N(z) is a square in F_p^*!
                    let norm = mod_sub(
                        mod_mul(r0, r0, p),
                        mod_mul(nr, mod_mul(r1, r1, p), p),
                        p,
                    );
                    if legendre(norm, p) == 1 {
                        cnt += 2;
                    }
                }
            }
        }
        cnt
    }

    /// Exact order #Jac(C_3)(F_p) = L(1) via M_1, M_2, and BSGS for c_3 in [-20 p^{3/2}, 20 p^{3/2}].
    pub fn exact_jacobian_order_g3(&self, rng: &mut SplitMix64) -> Option<u64> {
        assert_eq!(self.g, 3);
        let p = self.p as i128;
        let m1 = self.count_points_fp() as i128;
        let m2 = self.count_points_fp2() as i128;
        let c1 = m1 - (p + 1);
        let s2 = p * p + 1 - m2;
        let c2 = (c1 * c1 - s2) / 2;
        let base_order = (p * p * p + 1) + c1 * (p * p + 1) + c2 * (p + 1);
        let bound = (20.0 * (self.p as f64).powf(1.5)).ceil() as i128 + 2;

        // Pick a random nontrivial divisor D and run BSGS for c_3 in [-bound, bound]
        let mut d = Divisor::zero();
        for _ in 0..32 {
            let cand = self.random_divisor(rng);
            if !cand.is_zero() {
                d = cand;
                break;
            }
        }
        if d.is_zero() {
            return None;
        }
        let target = if base_order >= 0 {
            self.mul(base_order as u64, &d).neg(self.p)
        } else {
            self.mul((-base_order) as u64, &d)
        };
        // Find c_3 in [-bound, bound] such that [c_3] D == target
        let step = ((2 * bound + 1) as f64).sqrt().ceil() as i128 + 1;
        let mut c = OpCost::default();
        let mut table: HashMap<Divisor, Vec<i128>> = HashMap::new();
        let mut cur = Divisor::zero();
        for j in 0..step {
            table.entry(cur).or_default().push(j);
            cur = self.add_c(&cur, &d, &mut c);
        }
        let giant = self.mul(step as u64, &d);
        let giant_neg = giant.neg(self.p);

        let mut candidates: Vec<u64> = Vec::new();
        let max_i = (bound / step) + 2;
        // Positive i: c_3 = i*step + j => [j]D == target - [i*step]D
        let mut cur_pos = target;
        for i in 0..=max_i {
            if let Some(js) = table.get(&cur_pos) {
                for &j in js {
                    let c3 = i * step + j;
                    if c3.abs() <= bound {
                        let ord = base_order + c3;
                        if ord > 0 {
                            candidates.push(ord as u64);
                        }
                    }
                }
            }
            cur_pos = self.add_c(&cur_pos, &giant_neg, &mut c);
        }
        // Negative i: c_3 = -i*step + j => [j]D == target + [i*step]D
        let mut cur_neg = self.add_c(&target, &giant, &mut c);
        for i in 1..=max_i {
            if let Some(js) = table.get(&cur_neg) {
                for &j in js {
                    let c3 = -i * step + j;
                    if c3.abs() <= bound {
                        let ord = base_order + c3;
                        if ord > 0 {
                            candidates.push(ord as u64);
                        }
                    }
                }
            }
            cur_neg = self.add_c(&cur_neg, &giant, &mut c);
        }
        candidates.sort_unstable();
        candidates.dedup();
        // Filter candidates by annihilating 8 independent random divisors
        let tests: Vec<Divisor> = (0..8).map(|_| self.random_divisor(rng)).collect();
        let valid: Vec<u64> = candidates
            .into_iter()
            .filter(|&ord| tests.iter().all(|td| self.mul(ord, td).is_zero()))
            .collect();
        if valid.len() == 1 {
            Some(valid[0])
        } else {
            None
        }
    }
}

// ============================================================================
// Elliptic Curves E: Y^2 = X^3 + a2*X^2 + a4*X + a6 over F_p
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct EllipticCurve {
    pub p: u64,
    pub a2: u64,
    pub a4: u64,
    pub a6: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

impl EllipticCurve {
    pub fn short_weierstrass(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a2: 0,
            a4: a % p,
            a6: b % p,
        }
    }

    pub fn from_cubic(p: u64, a2: u64, a4: u64, a6: u64) -> Self {
        Self {
            p,
            a2: a2 % p,
            a4: a4 % p,
            a6: a6 % p,
        }
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(
            mod_add(x3, mod_mul(self.a2, x2, p), p),
            mod_add(mod_mul(self.a4, x, p), self.a6, p),
            p,
        )
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add_c(&self, p1: EcPoint, p2: EcPoint, cost: &mut OpCost) -> EcPoint {
        cost.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                let lam = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let x1_2 = mod_mul_c(x1, x1, p, cost);
                    let three_x2 = mod_add(mod_add(x1_2, x1_2, p), x1_2, p);
                    let two_a2_x = if self.a2 == 0 {
                        0
                    } else {
                        let t = mod_mul_c(self.a2, x1, p, cost);
                        mod_add(t, t, p)
                    };
                    let num = mod_add(mod_add(three_x2, two_a2_x, p), self.a4, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv_c(den, p, cost);
                    mod_mul_c(num, inv, p, cost)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv_c(den, p, cost);
                    mod_mul_c(num, inv, p, cost)
                };
                let lam2 = mod_mul_c(lam, lam, p, cost);
                let x3 = mod_sub(mod_sub(mod_sub(lam2, self.a2, p), x1, p), x2, p);
                let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, cost), y1, p);
                EcPoint::Aff(x3, y3)
            }
        }
    }

    pub fn mul_c(&self, mut k: u64, pt: EcPoint, cost: &mut OpCost) -> EcPoint {
        let mut res = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_c(res, base, cost);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(base, base, cost);
            }
        }
        res
    }

    pub fn mul(&self, k: u64, pt: EcPoint) -> EcPoint {
        let mut c = OpCost::default();
        self.mul_c(k, pt, &mut c)
    }

    pub fn count_points(&self) -> u64 {
        let mut cnt = 1u64;
        for x in 0..self.p {
            let val = self.rhs(x);
            if val == 0 {
                cnt += 1;
            } else if legendre(val, self.p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.next_range(self.p);
            let rhs = self.rhs(x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 { y } else { self.p - y };
                return EcPoint::Aff(x, y);
            }
        }
    }
}

// ============================================================================
// Panel 2: Explicit Bielliptic Genus-3 Cover pi_2 : C_3 -> E over F_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct BiellipticCoverG3 {
    pub ec: EllipticCurve,
    pub order_e: u64,
    pub d_param: u64,
    pub c3: HyperCurve,
}

impl BiellipticCoverG3 {
    pub fn build(ec: EllipticCurve, order_e: u64) -> Option<Self> {
        let p = ec.p;
        assert_eq!(ec.a2, 0);
        let a = ec.a4;
        let b = ec.a6;
        for d in 1..p {
            let a_plus_3d = mod_add(a, mod_mul(3 % p, d, p), p);
            let d3 = mod_mul(mod_mul(d, d, p), d, p);
            let f7 = Poly::from_slice(
                &[0, d3, 0, mod_mul(d, a_plus_3d, p), b, a_plus_3d, 0, 1],
                p,
            );
            if f7.is_squarefree(p) {
                return Some(Self {
                    ec,
                    order_e,
                    d_param: d,
                    c3: HyperCurve::new(p, 3, f7),
                });
            }
        }
        None
    }

    /// Exact Mumford pullback pi_2^*(X_0, Y_0) = (x^3 - X_0 x^2 + d x, Y_0 x^2).
    pub fn pullback(&self, pt: EcPoint) -> Divisor {
        match pt {
            EcPoint::Inf => Divisor::zero(),
            EcPoint::Aff(x0, y0) => {
                let p = self.p();
                let u = Poly::from_slice(&[0, self.d_param, mod_neg(x0, p), 1], p);
                let v = if y0 == 0 {
                    Poly::zero()
                } else {
                    Poly::from_slice(&[0, 0, y0], p)
                };
                Divisor { u, v }
            }
        }
    }

    /// Involution sigma(x, y) = (d/x, d^2 y / x^4) on an affine point of C_3 (x != 0).
    pub fn sigma_point(&self, x: u64, y: u64) -> (u64, u64) {
        let p = self.p();
        let inv_x = mod_inv(x, p);
        let x2 = mod_mul(self.d_param, inv_x, p);
        let inv_x2 = mod_mul(inv_x, inv_x, p);
        let inv_x4 = mod_mul(inv_x2, inv_x2, p);
        let d2 = mod_mul(self.d_param, self.d_param, p);
        let y2 = mod_mul(mod_mul(d2, y, p), inv_x4, p);
        (x2, y2)
    }

    /// Sample a random divisor in Prym(C_3 / E) = ker(pi_{2*}) via D_Prym = sum (P_i - sigma(P_i)).
    pub fn random_prym_divisor(&self, rng: &mut SplitMix64) -> Divisor {
        let mut c = OpCost::default();
        let mut acc = Divisor::zero();
        for _ in 0..3 {
            loop {
                let (x, y) = self.c3.random_point(rng);
                if x == 0 || y == 0 {
                    continue;
                }
                let (sx, sy) = self.sigma_point(x, y);
                let dp = Divisor::from_point(x, y, self.p());
                let ds = Divisor::from_point(sx, mod_neg(sy, self.p()), self.p());
                let diff = self.c3.add_c(&dp, &ds, &mut c);
                acc = self.c3.add_c(&acc, &diff, &mut c);
                break;
            }
        }
        acc
    }

    pub fn p(&self) -> u64 {
        self.ec.p
    }
}

// ============================================================================
// Panel 3: Explicit (3, 3)-Split Genus-2 Kuhn Cover pi_3 : C_2 -> E over F_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct KuhnCoverG2 {
    pub p: u64,
    pub alpha: u64,
    pub beta: u64,
    pub gamma: u64,
    pub poly_p: Poly,
    pub poly_q: Poly,
    pub poly_q2: Poly,
    pub poly_s: Poly,
    pub ec: EllipticCurve,
    pub order_e: u64,
    pub order_ep: u64,
    pub c2: HyperCurve,
}

impl KuhnCoverG2 {
    pub fn try_build(p: u64, alpha: u64, beta: u64, gamma: u64) -> Option<Self> {
        if alpha == 0 || gamma == 0 {
            return None;
        }
        let mut c = OpCost::default();
        let poly_p = Poly::from_slice(&[0, 0, alpha, 1], p); // x^3 + alpha x^2
        let poly_q = Poly::from_slice(&[gamma, beta, 1], p); // x^2 + beta x + gamma
        let s0 = mod_mul(2, mod_mul(alpha, gamma, p), p);
        let s1 = mod_add(mod_mul(3, gamma, p), mod_mul(alpha, beta, p), p);
        let s2 = mod_mul(2, beta, p);
        let poly_s = Poly::from_slice(&[s0, s1, s2, 1], p);

        if !poly_q.is_squarefree(p) {
            return None;
        }
        let q_inv = poly_q.inv_mod_c(&poly_s, p, &mut c)?;
        let phi_mod_s = poly_p.mul_c(&q_inv, p, &mut c).rem_c(&poly_s, p, &mut c);

        // 3x3 multiplication matrix of phi_mod_s on F_p[x]/(S(x))
        let mut m = [[0u64; 3]; 3];
        for col in 0..3 {
            let mut basis = Poly::zero();
            basis.c[col] = 1;
            basis.len = col + 1;
            let prod = phi_mod_s.mul_c(&basis, p, &mut c).rem_c(&poly_s, p, &mut c);
            for (row, m_row) in m.iter_mut().enumerate().take(prod.len) {
                m_row[col] = prod.c[row];
            }
        }
        let tr = mod_add(mod_add(m[0][0], m[1][1], p), m[2][2], p);
        let m01 = mod_sub(mod_mul(m[0][0], m[1][1], p), mod_mul(m[0][1], m[1][0], p), p);
        let m02 = mod_sub(mod_mul(m[0][0], m[2][2], p), mod_mul(m[0][2], m[2][0], p), p);
        let m12 = mod_sub(mod_mul(m[1][1], m[2][2], p), mod_mul(m[1][2], m[2][1], p), p);
        let c1 = mod_add(mod_add(m01, m02, p), m12, p);
        let det = {
            let d0 = mod_mul(
                m[0][0],
                mod_sub(mod_mul(m[1][1], m[2][2], p), mod_mul(m[1][2], m[2][1], p), p),
                p,
            );
            let d1 = mod_mul(
                m[0][1],
                mod_sub(mod_mul(m[1][0], m[2][2], p), mod_mul(m[1][2], m[2][0], p), p),
                p,
            );
            let d2 = mod_mul(
                m[0][2],
                mod_sub(mod_mul(m[1][0], m[2][1], p), mod_mul(m[1][1], m[2][0], p), p),
                p,
            );
            mod_add(mod_sub(d0, d1, p), d2, p)
        };
        let a2 = mod_neg(tr, p);
        let a4 = c1;
        let a6 = mod_neg(det, p);
        let h = Poly::from_slice(&[a6, a4, a2, 1], p);
        if !h.is_squarefree(p) {
            return None;
        }
        let ec = EllipticCurve::from_cubic(p, a2, a4, a6);
        let order_e = ec.count_points();
        if order_e <= 3 || !is_prime_u64(order_e) {
            return None;
        }

        let poly_p2 = poly_p.mul_c(&poly_p, p, &mut c);
        let poly_p3 = poly_p2.mul_c(&poly_p, p, &mut c);
        let poly_q2 = poly_q.mul_c(&poly_q, p, &mut c);
        let poly_q3 = poly_q2.mul_c(&poly_q, p, &mut c);
        let n_poly = poly_p3
            .add(&poly_p2.mul_c(&poly_q, p, &mut c).scale_c(a2, p, &mut c), p)
            .add(&poly_p.mul_c(&poly_q2, p, &mut c).scale_c(a4, p, &mut c), p)
            .add(&poly_q3.scale_c(a6, p, &mut c), p);
        let s2 = poly_s.mul_c(&poly_s, p, &mut c);
        let (g3, rem) = n_poly.div_rem_c(&s2, p, &mut c);
        if !rem.is_zero() || g3.deg() != 3 {
            return None;
        }
        let f5 = poly_q.mul_c(&g3, p, &mut c);
        if f5.deg() != 5 || !f5.is_squarefree(p) {
            return None;
        }
        let c2 = HyperCurve::new(p, 2, f5);
        let n_c2 = c2.count_points_fp();
        let order_ep = (p + 1 + n_c2).checked_sub(order_e)?;
        if order_ep == 0 || order_ep % order_e == 0 {
            return None;
        }
        Some(Self {
            p,
            alpha,
            beta,
            gamma,
            poly_p,
            poly_q,
            poly_q2,
            poly_s,
            ec,
            order_e,
            order_ep,
            c2,
        })
    }

    /// Exact degree-3 Mumford pullback pi_3^*: E(F_p) -> Jac(C_2)(F_p).
    pub fn pullback(&self, pt: EcPoint) -> Divisor {
        match pt {
            EcPoint::Inf => Divisor::zero(),
            EcPoint::Aff(x0, y0) => {
                let mut c = OpCost::default();
                let u0 = self.poly_p.sub(&self.poly_q.scale_c(x0, self.p, &mut c), self.p);
                let s_inv = self
                    .poly_s
                    .inv_mod_c(&u0, self.p, &mut c)
                    .expect("gcd(S, P - X_0 Q) == 1 for odd-order E");
                let v0 = self
                    .poly_q2
                    .scale_c(y0, self.p, &mut c)
                    .mul_c(&s_inv, self.p, &mut c)
                    .rem_c(&u0, self.p, &mut c);
                let d_p = self.c2.reduce_c(u0, v0, &mut c);
                let d_q = Divisor {
                    u: self.poly_q,
                    v: Poly::zero(),
                };
                self.c2.add_c(&d_p, &d_q, &mut c)
            }
        }
    }

    /// Sample a random divisor in complementary factor E'(F_p) via [N_E] D_rand.
    pub fn random_ep_divisor(&self, rng: &mut SplitMix64) -> Divisor {
        for _ in 0..32 {
            let d = self.c2.random_divisor(rng);
            let proj = self.c2.mul(self.order_e, &d);
            if !proj.is_zero() {
                return proj;
            }
        }
        Divisor::zero()
    }
}

// ============================================================================
// Teske W = 16 Brent Pollard Rho on E(F_p) and Jac(C_g)(F_p)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub cost: OpCost,
    pub wall_ms: f64,
    pub la_fmul: u64,
    pub relations_collected: usize,
    pub fb_size: usize,
    pub active_cols: usize,
}

fn ec_hash_walk_idx(pt: EcPoint, width: usize) -> usize {
    match pt {
        EcPoint::Inf => 0,
        EcPoint::Aff(x, y) => {
            let h = x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y.wrapping_mul(0xBF58_476D_1CE4_E5B9);
            ((h ^ (h >> 33)) as usize) % width
        }
    }
}

fn div_hash_walk_idx(d: &Divisor, width: usize) -> usize {
    let mut h = d.u.len as u64;
    for i in 0..d.u.len {
        h = h
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .wrapping_add(d.u.c[i].wrapping_add(1));
    }
    for i in 0..d.v.len {
        h = h
            .wrapping_mul(0xBF58_476D_1CE4_E5B9)
            .wrapping_add(d.v.c[i].wrapping_add(1));
    }
    ((h ^ (h >> 33)) as usize) % width
}

pub fn pollard_rho_ec(
    ec: &EllipticCurve,
    order: u64,
    g: EcPoint,
    q: EcPoint,
    width: usize,
    rng: &mut SplitMix64,
) -> SolveResult {
    let t0 = std::time::Instant::now();
    let mut cost = OpCost::default();
    let mut k_rec = 0u64;
    let mut solved = false;

    for _restart in 0..32 {
        // O(W) additive Teske step table construction (avoids O(W log N) setup inflation)
        let mut step_a = vec![0u64; width];
        let mut step_b = vec![0u64; width];
        let mut step_p = vec![EcPoint::Inf; width];
        step_a[0] = 1;
        step_b[0] = 0;
        step_p[0] = g;
        step_a[1] = 0;
        step_b[1] = 1;
        step_p[1] = q;
        for i in 2..width {
            let u = rng.next_range(i as u64) as usize;
            let v = rng.next_range(i as u64) as usize;
            step_a[i] = mod_add(step_a[u], step_a[v], order);
            step_b[i] = mod_add(step_b[u], step_b[v], order);
            step_p[i] = ec.add_c(step_p[u], step_p[v], &mut cost);
        }
        // One O(W) mixing pass so every table entry is randomized
        for i in 0..width {
            let u = rng.next_range(width as u64) as usize;
            step_a[i] = mod_add(step_a[i], step_a[u], order);
            step_b[i] = mod_add(step_b[i], step_b[u], order);
            step_p[i] = ec.add_c(step_p[i], step_p[u], &mut cost);
        }

        let s0 = rng.next_range(width as u64) as usize;
        let s1 = rng.next_range(width as u64) as usize;
        let mut hare = ec.add_c(step_p[s0], step_p[s1], &mut cost);
        let mut ha = mod_add(step_a[s0], step_a[s1], order);
        let mut hb = mod_add(step_b[s0], step_b[s1], order);

        let mut tort = hare;
        let mut ta = ha;
        let mut tb = hb;
        let mut power = 1u64;
        let mut lam = 0u64;

        let max_steps = (order as f64).sqrt() as u64 * 40 + 2000;
        for _ in 0..max_steps {
            if lam == power {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let idx = ec_hash_walk_idx(hare, width);
            hare = ec.add_c(hare, step_p[idx], &mut cost);
            ha = mod_add(ha, step_a[idx], order);
            hb = mod_add(hb, step_b[idx], order);
            lam += 1;

            if hare == tort {
                let db = mod_sub(hb, tb, order);
                if db != 0 {
                    let da = mod_sub(ta, ha, order);
                    let k = mod_mul(da, mod_inv(db, order), order);
                    if ec.mul(k, g) == q {
                        k_rec = k;
                        solved = true;
                    }
                }
                break;
            }
        }
        if solved {
            break;
        }
    }

    SolveResult {
        k_rec,
        verified: solved && ec.mul(k_rec, g) == q,
        cost,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        la_fmul: 0,
        relations_collected: 0,
        fb_size: 0,
        active_cols: 0,
    }
}

pub fn pollard_rho_jac(
    hc: &HyperCurve,
    order: u64,
    d1: &Divisor,
    d2: &Divisor,
    width: usize,
    rng: &mut SplitMix64,
) -> SolveResult {
    let t0 = std::time::Instant::now();
    let mut cost = OpCost::default();
    let mut k_rec = 0u64;
    let mut solved = false;

    for _restart in 0..32 {
        // O(W) additive Teske step table construction
        let mut step_a = vec![0u64; width];
        let mut step_b = vec![0u64; width];
        let mut step_d = vec![Divisor::zero(); width];
        step_a[0] = 1;
        step_b[0] = 0;
        step_d[0] = *d1;
        step_a[1] = 0;
        step_b[1] = 1;
        step_d[1] = *d2;
        for i in 2..width {
            let u = rng.next_range(i as u64) as usize;
            let v = rng.next_range(i as u64) as usize;
            step_a[i] = mod_add(step_a[u], step_a[v], order);
            step_b[i] = mod_add(step_b[u], step_b[v], order);
            step_d[i] = hc.add_c(&step_d[u], &step_d[v], &mut cost);
        }
        for i in 0..width {
            let u = rng.next_range(width as u64) as usize;
            step_a[i] = mod_add(step_a[i], step_a[u], order);
            step_b[i] = mod_add(step_b[i], step_b[u], order);
            step_d[i] = hc.add_c(&step_d[i], &step_d[u], &mut cost);
        }

        let s0 = rng.next_range(width as u64) as usize;
        let s1 = rng.next_range(width as u64) as usize;
        let mut hare = hc.add_c(&step_d[s0], &step_d[s1], &mut cost);
        let mut ha = mod_add(step_a[s0], step_a[s1], order);
        let mut hb = mod_add(step_b[s0], step_b[s1], order);

        let mut tort = hare;
        let mut ta = ha;
        let mut tb = hb;
        let mut power = 1u64;
        let mut lam = 0u64;

        let max_steps = (order as f64).sqrt() as u64 * 40 + 4000;
        for _ in 0..max_steps {
            if lam == power {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let idx = div_hash_walk_idx(&hare, width);
            hare = hc.add_c(&hare, &step_d[idx], &mut cost);
            ha = mod_add(ha, step_a[idx], order);
            hb = mod_add(hb, step_b[idx], order);
            lam += 1;

            if hare == tort {
                let db = mod_sub(hb, tb, order);
                if db != 0 {
                    let da = mod_sub(ta, ha, order);
                    let k = mod_mul(da, mod_inv(db, order), order);
                    if hc.mul(k, d1) == *d2 {
                        k_rec = k;
                        solved = true;
                    }
                }
                break;
            }
        }
        if solved {
            break;
        }
    }

    SolveResult {
        k_rec,
        verified: solved && hc.mul(k_rec, d1) == *d2,
        cost,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        la_fmul: 0,
        relations_collected: 0,
        fb_size: 0,
        active_cols: 0,
    }
}

// ============================================================================
// Sparse Wiedemann Linear Algebra over F_ell (Berlekamp-Massey + Krylov)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SparseRow {
    pub a: u64,
    pub b: u64,
    pub terms: Vec<(usize, u64)>, // (col_idx, coeff mod ell), sorted by col_idx
}

impl SparseRow {
    pub fn canonicalize(&mut self, ell: u64) {
        self.terms.sort_unstable_by_key(|&(c, _)| c);
        let mut out: Vec<(usize, u64)> = Vec::with_capacity(self.terms.len());
        for &(col, val) in &self.terms {
            let v = val % ell;
            if v == 0 {
                continue;
            }
            if let Some(last) = out.last_mut() {
                if last.0 == col {
                    last.1 = mod_add(last.1, v, ell);
                    if last.1 == 0 {
                        out.pop();
                    }
                    continue;
                }
            }
            out.push((col, v));
        }
        self.terms = out;
    }

    pub fn add_scaled(&self, scale: u64, other: &Self, ell: u64) -> Self {
        let mut out = Self {
            a: mod_add(self.a, mod_mul(scale, other.a, ell), ell),
            b: mod_add(self.b, mod_mul(scale, other.b, ell), ell),
            terms: Vec::with_capacity(self.terms.len() + other.terms.len()),
        };
        out.terms.extend_from_slice(&self.terms);
        for &(col, val) in &other.terms {
            out.terms.push((col, mod_mul(scale, val, ell)));
        }
        out.canonicalize(ell);
        out
    }

    pub fn scale(&self, s: u64, ell: u64) -> Self {
        let mut out = Self {
            a: mod_mul(self.a, s, ell),
            b: mod_mul(self.b, s, ell),
            terms: self
                .terms
                .iter()
                .map(|&(c, v)| (c, mod_mul(v, s, ell)))
                .collect(),
        };
        out.canonicalize(ell);
        out
    }
}

/// Berlekamp-Massey over F_ell.
/// Returns connection polynomial C = [1, C_1, ..., C_L] such that
/// s_n + C_1 s_{n-1} + ... + C_L s_{n-L} == 0 for all n >= L.
pub fn berlekamp_massey(s: &[u64], ell: u64, cost: &mut OpCost) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for n in 0..s.len() {
        let mut d = s[n];
        for i in 1..=l {
            if i < c.len() {
                d = mod_add(d, mod_mul_c(c[i], s[n - i], ell, cost), ell);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = mod_mul_c(d, mod_inv_c(bb, ell, cost), ell, cost);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                let sub = mod_mul_c(coef, b[i], ell, cost);
                c[i + m] = mod_sub(c[i + m], sub, ell);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// Sparse matrix-vector product y = M_0^T * x where M_0 has n rows and n cols.
fn spmv_transpose(rows: &[SparseRow], x: &[u64], n: usize, ell: u64, cost: &mut OpCost) -> Vec<u64> {
    let mut y = vec![0u64; n];
    for (r_idx, row) in rows.iter().enumerate() {
        let xr = x[r_idx];
        if xr == 0 {
            continue;
        }
        for &(col, val) in &row.terms {
            let prod = mod_mul_c(xr, val, ell, cost);
            y[col] = mod_add(y[col], prod, ell);
        }
    }
    y
}

fn dot_mod(u: &[u64], v: &[u64], ell: u64, cost: &mut OpCost) -> u64 {
    let mut acc = 0u64;
    for i in 0..u.len() {
        if u[i] != 0 && v[i] != 0 {
            acc = mod_add(acc, mod_mul_c(u[i], v[i], ell, cost), ell);
        }
    }
    acc
}

/// Find a nontrivial left kernel vector w (len = rows.len()) of `rows` (n_rows x n_cols, n_rows > n_cols)
/// over F_ell using sparse Wiedemann (Krylov + Berlekamp-Massey).
pub fn sparse_wiedemann_left_kernel(
    rows: &[SparseRow],
    n_cols: usize,
    ell: u64,
    rng: &mut SplitMix64,
    cost: &mut OpCost,
) -> Option<Vec<u64>> {
    let n_rows = rows.len();
    if n_cols == 0 || n_rows <= n_cols {
        return None;
    }
    let m0 = &rows[0..n_cols];
    let extra = &rows[n_cols..];

    for attempt in 0..12 {
        let mut gamma = vec![0u64; extra.len()];
        let mut y = vec![0u64; n_cols];
        for (j, erow) in extra.iter().enumerate() {
            let g = 1 + rng.next_range(ell - 1);
            gamma[j] = g;
            for &(col, val) in &erow.terms {
                y[col] = mod_add(y[col], mod_mul_c(g, val, ell, cost), ell);
            }
        }
        // If y == 0, then (0, gamma) is already a left kernel vector!
        if y.iter().all(|&v| v == 0) {
            let mut w = vec![0u64; n_rows];
            w[n_cols..].copy_from_slice(&gamma);
            return Some(w);
        }

        // On later attempts, if M_0^T is singular and y not in range, also probe random vector to get ker(M_0^T)
        let probe_ker_only = attempt >= 4 && attempt % 2 == 1;
        let y0: Vec<u64> = if probe_ker_only {
            (0..n_cols).map(|_| rng.next_range(ell)).collect()
        } else {
            y.clone()
        };

        let u: Vec<u64> = (0..n_cols).map(|_| 1 + rng.next_range(ell - 1)).collect();
        let seq_len = 2 * n_cols + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = y0.clone();
        for _ in 0..seq_len {
            seq.push(dot_mod(&u, &cur, ell, cost));
            cur = spmv_transpose(m0, &cur, n_cols, ell, cost);
        }

        let conn = berlekamp_massey(&seq, ell, cost);
        let deg = conn.len() - 1;
        if deg == 0 {
            continue;
        }
        // f(z) = sum_{j=0..=deg} f_j z^j where f_j = conn[deg - j]
        let mut f = vec![0u64; deg + 1];
        for j in 0..=deg {
            f[j] = conn[deg - j];
        }

        if f[0] != 0 && !probe_ker_only {
            // x = -f_0^{-1} * sum_{j=1..=deg} f_j * T^{j-1} y0
            let mut x = vec![0u64; n_cols];
            let mut tv = y0.clone();
            for (j, &fj) in f.iter().enumerate().take(deg + 1).skip(1) {
                if fj != 0 {
                    for i in 0..n_cols {
                        if tv[i] != 0 {
                            x[i] = mod_add(x[i], mod_mul_c(fj, tv[i], ell, cost), ell);
                        }
                    }
                }
                if j < deg {
                    tv = spmv_transpose(m0, &tv, n_cols, ell, cost);
                }
            }
            let scale = mod_neg(mod_inv_c(f[0], ell, cost), ell);
            for xi in &mut x {
                *xi = mod_mul_c(*xi, scale, ell, cost);
            }
            // Verify M_0^T x == y
            let check = spmv_transpose(m0, &x, n_cols, ell, cost);
            if check == y {
                let mut w = vec![0u64; n_rows];
                w[0..n_cols].copy_from_slice(&x);
                for j in 0..extra.len() {
                    w[n_cols + j] = mod_neg(gamma[j], ell);
                }
                return Some(w);
            }
        } else {
            // f_0 == 0: extract nontrivial kernel vector of M_0^T
            let mut t = 0usize;
            while t <= deg && f[t] == 0 {
                t += 1;
            }
            if t >= 1 && t <= deg {
                let mut v = vec![0u64; n_cols];
                let mut tv = y0.clone();
                for (j, &fj) in f.iter().enumerate().take(deg + 1).skip(t) {
                    if fj != 0 {
                        for i in 0..n_cols {
                            if tv[i] != 0 {
                                v[i] = mod_add(v[i], mod_mul_c(fj, tv[i], ell, cost), ell);
                            }
                        }
                    }
                    if j < deg {
                        tv = spmv_transpose(m0, &tv, n_cols, ell, cost);
                    }
                }
                if v.iter().any(|&z| z != 0) {
                    for _ in 0..=t {
                        let nxt = spmv_transpose(m0, &v, n_cols, ell, cost);
                        if nxt.iter().all(|&z| z == 0) {
                            let mut w = vec![0u64; n_rows];
                            w[0..n_cols].copy_from_slice(&v);
                            return Some(w);
                        }
                        v = nxt;
                    }
                }
            }
        }
    }
    None
}

// ============================================================================
// GTTD 2LP + 1LP + Full Cantor-Mumford Index Calculus + Sparse Wiedemann LA
// ============================================================================

struct SignedGraphResolver {
    ell: u64,
    inv2: u64,
    max_row_weight: usize,
    resolved: HashMap<u64, SparseRow>, // lp_x -> exact expression of L_{lp_x} in terms of (a,b,fb)
    adj: HashMap<u64, Vec<(u64, u64, u64, SparseRow)>>, // u -> [(v, s_u, s_v, rel): rel = s_u*L_u + s_v*L_v]
    uf_parent: HashMap<u64, u64>,
    pure_rows: Vec<SparseRow>,
}

impl SignedGraphResolver {
    fn new(ell: u64, max_row_weight: usize) -> Self {
        Self {
            ell,
            inv2: ell.div_ceil(2),
            max_row_weight,
            resolved: HashMap::new(),
            adj: HashMap::new(),
            uf_parent: HashMap::new(),
            pure_rows: Vec::new(),
        }
    }

    fn uf_find(&mut self, x: u64) -> u64 {
        let p = *self.uf_parent.entry(x).or_insert(x);
        if p == x {
            return x;
        }
        let r = self.uf_find(p);
        self.uf_parent.insert(x, r);
        r
    }

    fn emit_pure(&mut self, mut row: SparseRow) {
        row.canonicalize(self.ell);
        if row.terms.len() <= self.max_row_weight && (!row.terms.is_empty() || row.b != 0) {
            self.pure_rows.push(row);
        }
    }

    fn resolve_vertex_and_bfs(&mut self, start_lp: u64, expr: SparseRow) {
        if expr.terms.len() > self.max_row_weight || self.resolved.contains_key(&start_lp) {
            return;
        }
        self.resolved.insert(start_lp, expr);
        let mut q = VecDeque::new();
        q.push_back(start_lp);
        while let Some(u) = q.pop_front() {
            let neighbors = match self.adj.remove(&u) {
                Some(v) => v,
                None => continue,
            };
            let expr_u = self.resolved[&u].clone();
            for (v, su, sv, rel) in neighbors {
                // rel = su * L_u + sv * L_v  (where su, sv in {1, ell-1})
                // => sv * L_v = rel - su * expr_u
                let neg_su = mod_neg(su, self.ell);
                let rhs = rel.add_scaled(neg_su, &expr_u, self.ell);
                if self.resolved.contains_key(&v) {
                    let expr_v = &self.resolved[&v];
                    let neg_sv = mod_neg(sv, self.ell);
                    let pure = rhs.add_scaled(neg_sv, expr_v, self.ell);
                    self.emit_pure(pure);
                } else {
                    let expr_v = if sv == 1 {
                        rhs
                    } else {
                        rhs.scale(mod_inv(sv, self.ell), self.ell)
                    };
                    if expr_v.terms.len() <= self.max_row_weight {
                        self.resolved.insert(v, expr_v);
                        q.push_back(v);
                    }
                }
            }
        }
    }

    /// Ingest relation: [a]D_1 + [b]D_2 - sum fb_terms = sum lp_terms (0, 1, or 2 distinct LPs).
    /// Note: `row` stores (a, b, fb_terms) where [a]D_1 + [b]D_2 = sum fb_terms + sum lp_terms.
    /// Wait: let's keep uniform sign convention:
    /// `row` represents the divisor value `R = [a]D_1 + [b]D_2 - sum fb_terms`,
    /// so a pure relation means `R = 0`, i.e., `[a]D_1 + [b]D_2 = sum fb_terms`,
    /// a 1LP relation means `R = s1 * L_1`, and a 2LP relation means `R = s1 * L_1 + s2 * L_2`.
    fn ingest(&mut self, row: SparseRow, lps: &[(u64, u64)]) {
        match lps.len() {
            0 => self.emit_pure(row),
            1 => {
                let (lp, s) = lps[0];
                if s == 0 {
                    self.emit_pure(row);
                    return;
                }
                if let Some(expr) = self.resolved.get(&lp) {
                    let pure = row.add_scaled(mod_neg(s, self.ell), expr, self.ell);
                    self.emit_pure(pure);
                } else {
                    let expr = if s == 1 {
                        row
                    } else {
                        row.scale(mod_inv(s, self.ell), self.ell)
                    };
                    self.resolve_vertex_and_bfs(lp, expr);
                }
            }
            2 => {
                let (u, su) = lps[0];
                let (v, sv) = lps[1];
                if su == 0 {
                    self.ingest(row, &[(v, sv)]);
                    return;
                }
                if sv == 0 {
                    self.ingest(row, &[(u, su)]);
                    return;
                }
                let ru = self.resolved.get(&u).cloned();
                let rv = self.resolved.get(&v).cloned();
                match (ru, rv) {
                    (Some(eu), Some(ev)) => {
                        let tmp = row.add_scaled(mod_neg(su, self.ell), &eu, self.ell);
                        let pure = tmp.add_scaled(mod_neg(sv, self.ell), &ev, self.ell);
                        self.emit_pure(pure);
                    }
                    (Some(eu), None) => {
                        let rhs = row.add_scaled(mod_neg(su, self.ell), &eu, self.ell);
                        self.ingest(rhs, &[(v, sv)]);
                    }
                    (None, Some(ev)) => {
                        let rhs = row.add_scaled(mod_neg(sv, self.ell), &ev, self.ell);
                        self.ingest(rhs, &[(u, su)]);
                    }
                    (None, None) => {
                        let root_u = self.uf_find(u);
                        let root_v = self.uf_find(v);
                        if root_u != root_v {
                            self.uf_parent.insert(root_u, root_v);
                            self.adj.entry(u).or_default().push((v, su, sv, row.clone()));
                            self.adj.entry(v).or_default().push((u, sv, su, row));
                        } else {
                            // Find short path from u to v in unresolved forest (max depth 10)
                            if let Some((path_rel, coeff_u, coeff_v)) = self.find_path_relation(u, v)
                            {
                                // path_rel = coeff_u * L_u + coeff_v * L_v (with coeff_u == 1)
                                // row      = su * L_u + sv * L_v
                                // Eliminate L_u: comb = row - su * path_rel = (sv - su*coeff_v) * L_v
                                let comb = row.add_scaled(mod_neg(su, self.ell), &path_rel, self.ell);
                                let rem_v = mod_sub(sv, mod_mul(su, coeff_v, self.ell), self.ell);
                                let _ = coeff_u;
                                if rem_v == 0 {
                                    self.emit_pure(comb);
                                } else {
                                    let expr_v = if rem_v == 2 {
                                        comb.scale(self.inv2, self.ell)
                                    } else {
                                        comb.scale(mod_inv(rem_v, self.ell), self.ell)
                                    };
                                    self.resolve_vertex_and_bfs(v, expr_v);
                                }
                            }
                        }
                    }
                }
            }
            _ => {}
        }
    }

    /// BFS path from u to v in unresolved forest (max depth 10).
    /// Returns (rel, 1, coeff_v) such that rel = 1*L_u + coeff_v*L_v.
    fn find_path_relation(&self, start: u64, goal: u64) -> Option<(SparseRow, u64, u64)> {
        let mut visited: HashSet<u64> = HashSet::new();
        let mut q: VecDeque<(u64, SparseRow, u64, usize)> = VecDeque::new();
        // State (node, rel, coeff_node, depth) satisfies: rel = 1*L_start + coeff_node*L_node
        visited.insert(start);
        for &(nbr, s_start, s_nbr, ref edge_rel) in self.adj.get(&start)? {
            let inv_s = if s_start == 1 {
                1
            } else {
                mod_inv(s_start, self.ell)
            };
            let r = edge_rel.scale(inv_s, self.ell);
            let cn = mod_mul(s_nbr, inv_s, self.ell);
            if nbr == goal {
                return Some((r, 1, cn));
            }
            if visited.insert(nbr) {
                q.push_back((nbr, r, cn, 1));
            }
        }
        while let Some((cur, cur_rel, cur_c, depth)) = q.pop_front() {
            if depth >= 10 || cur_rel.terms.len() > self.max_row_weight {
                continue;
            }
            if let Some(nbrs) = self.adj.get(&cur) {
                for &(nbr, s_cur, s_nbr, ref edge_rel) in nbrs {
                    if !visited.insert(nbr) {
                        continue;
                    }
                    // cur_rel  = 1*L_start + cur_c * L_cur
                    // edge_rel = s_cur * L_cur + s_nbr * L_nbr
                    // Eliminate L_cur: next_rel = cur_rel - (cur_c / s_cur) * edge_rel
                    //                           = 1*L_start + (-cur_c * s_nbr / s_cur) * L_nbr
                    let factor = mod_mul(cur_c, mod_inv(s_cur, self.ell), self.ell);
                    let next_rel = cur_rel.add_scaled(mod_neg(factor, self.ell), edge_rel, self.ell);
                    let next_c = mod_neg(mod_mul(factor, s_nbr, self.ell), self.ell);
                    if nbr == goal {
                        return Some((next_rel, 1, next_c));
                    }
                    if next_rel.terms.len() <= self.max_row_weight {
                        q.push_back((nbr, next_rel, next_c, depth + 1));
                    }
                }
            }
        }
        None
    }
}

/// Live GTTD 2LP + 1LP + Full Cantor-Mumford Index Calculus on Jac(C_g)(F_p) (g in {2, 3}),
/// solving [k]D_1 = D_2 (mod prime `ell`, optionally randomized with `d_aux` in ker(pi_*)).
/// Verifies `[k_rec]D_1 == D_2` (or via caller-supplied verifier closure).
#[allow(clippy::too_many_arguments)]
pub fn gttd_cantor_index_calculus<F>(
    hc: &HyperCurve,
    ell: u64,
    d1: &Divisor,
    d2: &Divisor,
    d_aux: Option<&Divisor>,
    fb_size_target: usize,
    oversample: usize,
    rng: &mut SplitMix64,
    verify_k: F,
) -> SolveResult
where
    F: Fn(u64) -> bool,
{
    let t0 = std::time::Instant::now();
    let p = hc.p;
    let mut cost = OpCost::default();

    // Build factor base of conjugate-pair abscissas x where f(x) is a nonzero QR mod p
    let mut fb_map = vec![usize::MAX; p as usize];
    let mut fb_count = 0usize;
    for x in 0..p {
        if fb_count >= fb_size_target {
            break;
        }
        let val = hc.f.eval(x, p);
        if val != 0 && legendre(val, p) == 1 {
            fb_map[x as usize] = fb_count;
            fb_count += 1;
        }
    }
    let fb_size = fb_count;
    let half_p = (p - 1) / 2;

    // Precompute W = 16 additive random-walk step divisors in O(W) Cantor ops
    const WALK_W: usize = 16;
    let mut step_a = [0u64; WALK_W];
    let mut step_b = [0u64; WALK_W];
    let mut step_d = [Divisor::zero(); WALK_W];
    step_a[0] = 1;
    step_b[0] = 0;
    step_d[0] = *d1;
    step_a[1] = 0;
    step_b[1] = 1;
    step_d[1] = *d2;
    let start_i = if let Some(aux) = d_aux {
        step_a[2] = 0;
        step_b[2] = 0;
        step_d[2] = *aux;
        3
    } else {
        2
    };
    for i in start_i..WALK_W {
        let u = rng.next_range(i as u64) as usize;
        let v = rng.next_range(i as u64) as usize;
        step_a[i] = mod_add(step_a[u], step_a[v], ell);
        step_b[i] = mod_add(step_b[u], step_b[v], ell);
        step_d[i] = hc.add_c(&step_d[u], &step_d[v], &mut cost);
    }
    for i in 0..WALK_W {
        let u = rng.next_range(WALK_W as u64) as usize;
        step_a[i] = mod_add(step_a[i], step_a[u], ell);
        step_b[i] = mod_add(step_b[i], step_b[u], ell);
        step_d[i] = hc.add_c(&step_d[i], &step_d[u], &mut cost);
    }

    let mut cur_a = step_a[0];
    let mut cur_b = step_b[0];
    let mut cur_d = step_d[0];

    let mut resolver = SignedGraphResolver::new(ell, 24);
    let mut seen_cols = vec![false; fb_size];
    let mut active_cols = 0usize;
    let mut la_cost = OpCost::default();
    let mut k_rec = 0u64;
    let mut verified = false;

    let min_rows_before_solve = (fb_size / 2).max(8);
    let mut next_solve_target = min_rows_before_solve;

    let max_walk_steps = 8_000_000usize;
    for _step in 0..max_walk_steps {
        let idx = (rng.next_u64() as usize) & (WALK_W - 1);
        cur_d = hc.add_c(&cur_d, &step_d[idx], &mut cost);
        cur_a = mod_add(cur_a, step_a[idx], ell);
        cur_b = mod_add(cur_b, step_b[idx], ell);

        if cur_d.is_zero() {
            if cur_b != 0 {
                let k = mod_mul(mod_neg(cur_a, ell), mod_inv(cur_b, ell), ell);
                if verify_k(k) {
                    k_rec = k;
                    verified = true;
                    break;
                }
            }
            continue;
        }

        if let Some(roots) = split_linear_roots_c(&cur_d.u, p, rng, &mut cost) {
            let mut fb_terms: Vec<(usize, u64)> = Vec::with_capacity(3);
            let mut lp_map: Vec<(u64, u64)> = Vec::with_capacity(3);
            let mut too_many_lps = false;

            for &(r, mult) in &roots {
                if mult == 0 {
                    continue;
                }
                let y = cur_d.v.eval_c(r, p, &mut cost);
                if y == 0 {
                    // 2-torsion Weierstrass point vanishes mod odd prime ell
                    continue;
                }
                let coeff = if y <= half_p {
                    (mult as u64) % ell
                } else {
                    mod_neg((mult as u64) % ell, ell)
                };
                if coeff == 0 {
                    continue;
                }
                let col = fb_map[r as usize];
                if col != usize::MAX {
                    fb_terms.push((col, coeff));
                } else {
                    if let Some(entry) = lp_map.iter_mut().find(|e| e.0 == r) {
                        entry.1 = mod_add(entry.1, coeff, ell);
                    } else {
                        lp_map.push((r, coeff));
                    }
                }
            }
            lp_map.retain(|&(_, c)| c != 0);
            if lp_map.len() > 2 {
                too_many_lps = true;
            }
            if !too_many_lps {
                let before = resolver.pure_rows.len();
                let mut row = SparseRow {
                    a: cur_a,
                    b: cur_b,
                    terms: fb_terms,
                };
                row.canonicalize(ell);
                resolver.ingest(row, &lp_map);
                for new_row in &resolver.pure_rows[before..] {
                    for &(col, _) in &new_row.terms {
                        if !seen_cols[col] {
                            seen_cols[col] = true;
                            active_cols += 1;
                        }
                    }
                }

                let target_rows = (active_cols + oversample).max(next_solve_target);
                if active_cols > 0 && resolver.pure_rows.len() >= target_rows {
                    // Compact active columns to 0..active_cols
                    let mut col_remap = vec![usize::MAX; fb_size];
                    let mut next_c = 0usize;
                    for c_idx in 0..fb_size {
                        if seen_cols[c_idx] {
                            col_remap[c_idx] = next_c;
                            next_c += 1;
                        }
                    }
                    let compacted: Vec<SparseRow> = resolver
                        .pure_rows
                        .iter()
                        .map(|r| SparseRow {
                            a: r.a,
                            b: r.b,
                            terms: r.terms.iter().map(|&(c, v)| (col_remap[c], v)).collect(),
                        })
                        .collect();

                    if let Some(w) =
                        sparse_wiedemann_left_kernel(&compacted, next_c, ell, rng, &mut la_cost)
                    {
                        let mut sum_a = 0u64;
                        let mut sum_b = 0u64;
                        for (i, &wi) in w.iter().enumerate() {
                            if wi != 0 {
                                sum_a = mod_add(sum_a, mod_mul(wi, compacted[i].a, ell), ell);
                                sum_b = mod_add(sum_b, mod_mul(wi, compacted[i].b, ell), ell);
                            }
                        }
                        if sum_b != 0 {
                            let k = mod_mul(mod_neg(sum_a, ell), mod_inv(sum_b, ell), ell);
                            if verify_k(k) {
                                k_rec = k;
                                verified = true;
                                break;
                            }
                        } else if let Some(drop_idx) = w.iter().rposition(|&wi| wi != 0) {
                            // Redundant linear dependency (sum_a = sum_b = 0): prune it so M_0 gains rank
                            resolver.pure_rows.swap_remove(drop_idx);
                        }
                    }
                    next_solve_target = resolver.pure_rows.len() + oversample;
                }
            }
        }
    }

    cost.add_assign(&la_cost);
    SolveResult {
        k_rec,
        verified,
        cost,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        la_fmul: la_cost.fmul,
        relations_collected: resolver.pure_rows.len(),
        fb_size,
        active_cols,
    }
}

// ============================================================================
// Statistics: OLS with 95% CI & Binomial Z-Score
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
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
        _ => 1.960 + 2.4 / (df as f64),
    }
}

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
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = ((sse / (df as f64)) / sxx).sqrt();
    let tc = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - tc * se_slope,
        ci95_high: slope + tc * se_slope,
        n,
    }
}

pub fn binomial_z(hits: u64, trials: u64, expected_p: f64) -> f64 {
    let n = trials as f64;
    let mu = n * expected_p;
    let sd = (n * expected_p * (1.0 - expected_p)).sqrt();
    if sd == 0.0 {
        0.0
    } else {
        (hits as f64 - mu) / sd
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cantor_g3_axioms_and_order() {
        let p = 47u64;
        let mut rng = SplitMix64::new(12345);
        // Find an irreducible deg-7 polynomial over F_47
        let f = loop {
            let mut cs = [0u64; 8];
            for c in cs.iter_mut().take(7) {
                *c = rng.next_range(p);
            }
            cs[7] = 1;
            let cand = Poly::from_slice(&cs, p);
            if cand.is_irreducible(p) {
                break cand;
            }
        };
        let hc = HyperCurve::new(p, 3, f);
        let mut cost = OpCost::default();
        for _ in 0..100 {
            let a = hc.random_divisor(&mut rng);
            let b = hc.random_divisor(&mut rng);
            let c = hc.random_divisor(&mut rng);
            assert!(hc.is_valid_reduced(&a));
            assert!(hc.is_valid_reduced(&b));
            let ab = hc.add_c(&a, &b, &mut cost);
            let ba = hc.add_c(&b, &a, &mut cost);
            assert_eq!(ab, ba);
            assert!(hc.is_valid_reduced(&ab));
            let lhs = hc.add_c(&ab, &c, &mut cost);
            let bc = hc.add_c(&b, &c, &mut cost);
            let rhs = hc.add_c(&a, &bc, &mut cost);
            assert_eq!(lhs, rhs);
            let inv = a.neg(p);
            assert!(hc.add_c(&a, &inv, &mut cost).is_zero());
            assert_eq!(hc.add_c(&a, &Divisor::zero(), &mut cost), a);
            let k1 = 1 + rng.next_range(50);
            let k2 = 1 + rng.next_range(50);
            assert_eq!(
                hc.mul(k1 + k2, &a),
                hc.add_c(&hc.mul(k1, &a), &hc.mul(k2, &a), &mut cost)
            );
        }
        let ord = hc.exact_jacobian_order_g3(&mut rng).expect("order");
        let d = hc.random_divisor(&mut rng);
        assert!(hc.mul(ord, &d).is_zero());
    }

    #[test]
    fn test_bielliptic_g3_pullback_homomorphism() {
        let p = 1009u64;
        let ec = EllipticCurve::short_weierstrass(p, 7, 11);
        let ord = ec.count_points();
        let cov = BiellipticCoverG3::build(ec, ord).expect("bielliptic cover");
        let mut rng = SplitMix64::new(777);
        let mut cost = OpCost::default();
        for _ in 0..100 {
            let p1 = ec.random_point(&mut rng);
            let p2 = ec.random_point(&mut rng);
            let lhs = cov.pullback(ec.add_c(p1, p2, &mut cost));
            let rhs = cov.c3.add_c(&cov.pullback(p1), &cov.pullback(p2), &mut cost);
            assert_eq!(lhs, rhs);
            assert!(cov.c3.is_valid_reduced(&lhs));
        }
    }

    #[test]
    fn test_kuhn_g2_pullback_homomorphism_and_order() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(888);
        let mut cov = None;
        for _ in 0..500 {
            let a = 1 + rng.next_range(p - 1);
            let b = rng.next_range(p);
            let g = 1 + rng.next_range(p - 1);
            if let Some(c) = KuhnCoverG2::try_build(p, a, b, g) {
                cov = Some(c);
                break;
            }
        }
        let cov = cov.expect("kuhn cover");
        let mut cost = OpCost::default();
        for _ in 0..100 {
            let p1 = cov.ec.random_point(&mut rng);
            let p2 = cov.ec.random_point(&mut rng);
            let lhs = cov.pullback(cov.ec.add_c(p1, p2, &mut cost));
            let rhs = cov.c2.add_c(&cov.pullback(p1), &cov.pullback(p2), &mut cost);
            assert_eq!(lhs, rhs);
            assert!(cov.c2.is_valid_reduced(&lhs));
        }
        let d = cov.c2.random_divisor(&mut rng);
        assert!(cov.c2.mul(cov.order_e * cov.order_ep, &d).is_zero());
    }

    #[test]
    fn test_wiedemann_and_gttd_ic_g3_live_solve() {
        let p = 31u64;
        let mut rng = SplitMix64::new(9999);
        let (hc, ell) = loop {
            let mut cs = [0u64; 8];
            for c in cs.iter_mut().take(7) {
                *c = rng.next_range(p);
            }
            cs[7] = 1;
            let cand = Poly::from_slice(&cs, p);
            if !cand.is_irreducible(p) {
                continue;
            }
            let hc = HyperCurve::new(p, 3, cand);
            if let Some(ord) = hc.exact_jacobian_order_g3(&mut rng) {
                if is_prime_u64(ord) {
                    break (hc, ord);
                }
            }
        };
        let d1 = hc.random_divisor(&mut rng);
        assert!(!d1.is_zero());
        let secret = 2 + rng.next_range(ell - 3);
        let d2 = hc.mul(secret, &d1);
        let res_ic = gttd_cantor_index_calculus(&hc, ell, &d1, &d2, None, 10, 6, &mut rng, |k| {
            hc.mul(k, &d1) == d2
        });
        assert!(res_ic.verified);
        assert_eq!(res_ic.k_rec, secret);
        let res_rho = pollard_rho_jac(&hc, ell, &d1, &d2, 16, &mut rng);
        assert!(res_rho.verified);
        assert_eq!(res_rho.k_rec, secret);
    }

    #[test]
    fn test_gttd_ic_g2_kuhn_transfer_live_solve() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(4242);
        let cov = loop {
            let a = 1 + rng.next_range(p - 1);
            let b = rng.next_range(p);
            let g = 1 + rng.next_range(p - 1);
            if let Some(c) = KuhnCoverG2::try_build(p, a, b, g) {
                break c;
            }
        };
        let g_pt = cov.ec.random_point(&mut rng);
        let secret = 2 + rng.next_range(cov.order_e - 3);
        let q_pt = cov.ec.mul(secret, g_pt);
        let d1 = cov.pullback(g_pt);
        let d2 = cov.pullback(q_pt);
        let d_aux = cov.random_ep_divisor(&mut rng);
        let res = gttd_cantor_index_calculus(
            &cov.c2,
            cov.order_e,
            &d1,
            &d2,
            Some(&d_aux),
            32,
            6,
            &mut rng,
            |k| cov.ec.mul(k, g_pt) == q_pt,
        );
        assert!(res.verified);
        assert_eq!(res.k_rec, secret);
    }

    #[test]
    fn test_gttd_ic_g3_bielliptic_transfer_live_solve() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(5151);
        let cov = loop {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let ec = EllipticCurve::short_weierstrass(p, a, b);
            let ord = ec.count_points();
            if ord > 3 && ord != p && is_prime_u64(ord) {
                if let Some(c) = BiellipticCoverG3::build(ec, ord) {
                    break c;
                }
            }
        };
        let g_pt = cov.ec.random_point(&mut rng);
        let secret = 2 + rng.next_range(cov.order_e - 3);
        let q_pt = cov.ec.mul(secret, g_pt);
        let d1 = cov.pullback(g_pt);
        let d2 = cov.pullback(q_pt);
        let d_aux = cov.random_prym_divisor(&mut rng);
        let res = gttd_cantor_index_calculus(
            &cov.c3,
            cov.order_e,
            &d1,
            &d2,
            Some(&d_aux),
            90,
            6,
            &mut rng,
            |k| cov.ec.mul(k, g_pt) == q_pt,
        );
        assert!(res.verified);
        assert_eq!(res.k_rec, secret);
    }
}
