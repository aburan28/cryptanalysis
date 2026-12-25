#![forbid(unsafe_code)]

//! Core prime-field arithmetic, stack polynomial root-finding, Short-Weierstrass
//! elliptic-curve operations, Montgomery batch inversion, certified Hasse-BSGS
//! twist-verified point counting, and Semaev polynomials for
//! CONORMAL-WNU-TORSOR-DESCENT-20261223.

use std::collections::HashMap;

/// Deterministic domain-keyed SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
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
        if bound <= 1 {
            return 0;
        }
        self.next_u64() % bound
    }
}

/// Exact field, scalar-ring, and hash-probe operation counter (`ops30`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub hash_probes: u64,
}

impl OpCounter {
    pub const fn ops30(&self) -> u64 {
        self.fp_mul
            + self.fp_sqr
            + 30 * self.fp_inv
            + self.fr_mul
            + 30 * self.fr_inv
            + self.hash_probes
    }

    pub fn merge(&mut self, other: &Self) {
        self.fp_mul += other.fp_mul;
        self.fp_sqr += other.fp_sqr;
        self.fp_inv += other.fp_inv;
        self.fr_mul += other.fr_mul;
        self.fr_inv += other.fr_inv;
        self.hash_probes += other.hash_probes;
    }
}

#[inline]
pub const fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub const fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub const fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_mul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub const fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_sqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

#[inline]
pub const fn fp_sqr_raw(a: u64, p: u64) -> u64 {
    ((a as u128 * a as u128) % (p as u128)) as u64
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_sqr_raw(base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p, ops);
        }
    }
    acc
}

/// Extended Euclidean modular inverse modulo `m` (`0` if non-invertible).
pub fn mod_inv_raw(a: u64, m: u64) -> u64 {
    let a = a % m;
    if a == 0 || m <= 1 {
        return 0;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
    for _ in 0..128 {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return 0;
    }
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_inv += 1;
    mod_inv_raw(a, p)
}

#[inline]
pub fn fr_inv(a: u64, r: u64, ops: &mut OpCounter) -> u64 {
    ops.fr_inv += 1;
    mod_inv_raw(a, r)
}

#[inline]
pub fn fr_mul(a: u64, b: u64, r: u64, ops: &mut OpCounter) -> u64 {
    ops.fr_mul += 1;
    ((a as u128 * b as u128) % (r as u128)) as u64
}

/// Montgomery batch inversion over `F_p` (leaves `0` entries as `0`).
pub fn fp_batch_inv(vals: &[u64], out: &mut [u64], p: u64, ops: &mut OpCounter) {
    assert_eq!(vals.len(), out.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for (i, &v) in vals.iter().enumerate() {
        out[i] = acc;
        if v != 0 {
            acc = if nz_count == 0 {
                v
            } else {
                fp_mul(acc, v, p, ops)
            };
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        out.fill(0);
        return;
    }
    let mut inv_acc = fp_inv(acc, p, ops);
    let mut seen_rev = 0usize;
    for i in (0..vals.len()).rev() {
        let v = vals[i];
        if v == 0 {
            out[i] = 0;
        } else {
            seen_rev += 1;
            if seen_rev == nz_count {
                out[i] = inv_acc;
            } else {
                let prefix = out[i];
                out[i] = fp_mul(inv_acc, prefix, p, ops);
                inv_acc = fp_mul(inv_acc, v, p, ops);
            }
        }
    }
}

/// Deterministic Miller-Rabin / trial primality test for `u64`.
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
    let s = d.trailing_zeros();
    d >>= s;
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let base = a % n;
        if base == 0 {
            continue;
        }
        let mut x = fp_pow_raw(base, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_sqr_raw(x, n);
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

/// Tonelli-Shanks square root over odd prime `p` (`Some(y)` with `y <= p - y`).
pub fn fp_sqrt_counted(n: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p, ops);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    for _ in 0..p.min(512) {
        if fp_pow(z, (p - 1) / 2, p, ops) == p - 1 {
            break;
        }
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, ops);
    let mut t = fp_pow(n, q, p, ops);
    let mut r = fp_pow(n, q.div_ceil(2), p, ops);
    for _ in 0..64 {
        if t == 1 {
            return Some(r.min(p - r));
        }
        let mut i = 1u32;
        let mut tt = fp_sqr(t, p, ops);
        while i < m && tt != 1 {
            tt = fp_sqr(tt, p, ops);
            i += 1;
        }
        if i >= m {
            return None;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_sqr(b, p, ops);
        }
        m = i;
        c = fp_sqr(b, p, ops);
        t = fp_mul(t, c, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    None
}

pub fn fp_sqrt_raw(n: u64, p: u64) -> Option<u64> {
    let mut dummy = OpCounter::default();
    fp_sqrt_counted(n, p, &mut dummy)
}

/// Zero-allocation stack polynomial over `F_p` for degrees `<= 15`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SmallPoly {
    pub c: [u64; 16],
    pub len: usize,
}

impl SmallPoly {
    pub const fn zero() -> Self {
        Self {
            c: [0; 16],
            len: 0,
        }
    }

    pub const fn one() -> Self {
        let mut c = [0; 16];
        c[0] = 1;
        Self { c, len: 1 }
    }

    pub fn from_slice(s: &[u64], p: u64) -> Self {
        assert!(s.len() <= 16);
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
    pub const fn deg(&self) -> isize {
        if self.len == 0 {
            -1
        } else {
            (self.len - 1) as isize
        }
    }

    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
        if self.len == 0 {
            return 0;
        }
        let mut acc = self.c[self.len - 1];
        for i in (0..self.len - 1).rev() {
            acc = fp_add(fp_mul(acc, x, p, ops), self.c[i], p);
        }
        acc
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.len == 0 {
            return *self;
        }
        let lead = self.c[self.len - 1];
        if lead == 1 {
            return *self;
        }
        let inv = fp_inv(lead, p, ops);
        let mut out = *self;
        for i in 0..out.len - 1 {
            out.c[i] = fp_mul(out.c[i], inv, p, ops);
        }
        out.c[out.len - 1] = 1;
        out
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        let n = self.len.max(rhs.len);
        for i in 0..n {
            let a = if i < self.len { self.c[i] } else { 0 };
            let b = if i < rhs.len { rhs.c[i] } else { 0 };
            out.c[i] = fp_add(a, b, p);
        }
        out.len = n;
        out.trim();
        out
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        let n = self.len.max(rhs.len);
        for i in 0..n {
            let a = if i < self.len { self.c[i] } else { 0 };
            let b = if i < rhs.len { rhs.c[i] } else { 0 };
            out.c[i] = fp_sub(a, b, p);
        }
        out.len = n;
        out.trim();
        out
    }

    pub fn mul(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.len == 0 || rhs.len == 0 {
            return Self::zero();
        }
        assert!(self.len + rhs.len - 1 <= 16);
        let mut out = Self::zero();
        out.len = self.len + rhs.len - 1;
        for i in 0..self.len {
            if self.c[i] == 0 {
                continue;
            }
            for j in 0..rhs.len {
                if rhs.c[j] == 0 {
                    continue;
                }
                let prod = fp_mul(self.c[i], rhs.c[j], p, ops);
                out.c[i + j] = fp_add(out.c[i + j], prod, p);
            }
        }
        out.trim();
        out
    }

    pub fn div_rem(&self, den: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        assert!(den.len > 0);
        if self.len < den.len {
            return (Self::zero(), *self);
        }
        let mut rem = *self;
        let mut quo = Self::zero();
        quo.len = self.len - den.len + 1;
        let lead = den.c[den.len - 1];
        let inv_lead = if lead == 1 { 1 } else { fp_inv(lead, p, ops) };
        for k in (0..=(self.len - den.len)).rev() {
            let top_idx = k + den.len - 1;
            if rem.len <= top_idx || rem.c[top_idx] == 0 {
                continue;
            }
            let qk = if inv_lead == 1 {
                rem.c[top_idx]
            } else {
                fp_mul(rem.c[top_idx], inv_lead, p, ops)
            };
            quo.c[k] = qk;
            rem.c[top_idx] = 0;
            for j in 0..den.len - 1 {
                if den.c[j] != 0 {
                    let sub_v = fp_mul(qk, den.c[j], p, ops);
                    rem.c[k + j] = fp_sub(rem.c[k + j], sub_v, p);
                }
            }
            rem.trim();
        }
        quo.trim();
        rem.trim();
        (quo, rem)
    }

    pub fn rem_monic(&self, modulus: &Self, p: u64, ops: &mut OpCounter) -> Self {
        debug_assert!(modulus.len > 0 && modulus.c[modulus.len - 1] == 1);
        if self.len < modulus.len {
            return *self;
        }
        let mut rem = *self;
        for k in (0..=(self.len - modulus.len)).rev() {
            let top_idx = k + modulus.len - 1;
            if rem.len <= top_idx || rem.c[top_idx] == 0 {
                continue;
            }
            let qk = rem.c[top_idx];
            rem.c[top_idx] = 0;
            for j in 0..modulus.len - 1 {
                if modulus.c[j] != 0 {
                    let sub_v = fp_mul(qk, modulus.c[j], p, ops);
                    rem.c[k + j] = fp_sub(rem.c[k + j], sub_v, p);
                }
            }
            rem.trim();
        }
        rem
    }

    pub fn mul_mod_monic(&self, rhs: &Self, modulus: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let prod = self.mul(rhs, p, ops);
        prod.rem_monic(modulus, p, ops)
    }

    pub fn pow_mod_monic(&self, mut exp: u64, modulus: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut acc = Self::one().rem_monic(modulus, p, ops);
        let mut base = self.rem_monic(modulus, p, ops);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul_mod_monic(&base, modulus, p, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul_mod_monic(&base, modulus, p, ops);
            }
        }
        acc
    }

    pub fn gcd(&self, other: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut a = *self;
        let mut b = *other;
        for _ in 0..32 {
            if b.len == 0 {
                break;
            }
            let (_, r) = a.div_rem(&b, p, ops);
            a = b;
            b = r;
        }
        a.make_monic(p, ops)
    }

    /// Extract one `F_p`-rational root of a polynomial known to have at least one rational root
    /// (`deg >= 1`), using quadratic formula for `deg == 2` and Cantor-Zassenhaus EDF for `deg >= 3`.
    pub fn find_one_fp_root(
        &self,
        p: u64,
        rng: &mut SplitMix64,
        ops: &mut OpCounter,
    ) -> Option<u64> {
        let mut cur = self.make_monic(p, ops);
        // Strip square factors via gcd(cur, cur') if any ramified root occurs.
        if cur.deg() >= 2 {
            let mut deriv = Self::zero();
            deriv.len = cur.len - 1;
            for i in 1..cur.len {
                deriv.c[i - 1] = fp_mul(cur.c[i], i as u64 % p, p, ops);
            }
            deriv.trim();
            if deriv.len > 0 {
                let g = cur.gcd(&deriv, p, ops);
                if g.deg() >= 1 && g.deg() < cur.deg() {
                    // `g` already has strictly smaller positive degree and splits over F_p!
                    cur = g;
                }
            }
        }
        for _ in 0..128 {
            match cur.deg() {
                d if d <= 0 => return None,
                1 => {
                    // x + c0 = 0 -> x = -c0
                    return Some(fp_neg(cur.c[0], p));
                }
                2 => {
                    // x^2 + b1 x + b0 = 0 -> (2x + b1)^2 = b1^2 - 4 b0
                    let b1 = cur.c[1];
                    let b0 = cur.c[0];
                    let b1_sq = fp_sqr(b1, p, ops);
                    let four_b0 = fp_mul(4 % p, b0, p, ops);
                    let disc = fp_sub(b1_sq, four_b0, p);
                    let s = fp_sqrt_counted(disc, p, ops)?;
                    let inv2 = p.div_ceil(2);
                    ops.fp_mul += 1;
                    let r = fp_mul_raw(fp_sub(s, b1, p), inv2, p);
                    return Some(r);
                }
                _ => {
                    let shift = rng.next_range(p);
                    if cur.eval(fp_neg(shift, p), p, ops) == 0 {
                        return Some(fp_neg(shift, p));
                    }
                    let lin = Self::from_slice(&[shift, 1], p);
                    let half = lin.pow_mod_monic((p - 1) / 2, &cur, p, ops);
                    let half_m1 = half.sub(&Self::one(), p);
                    if half_m1.len == 0 {
                        continue;
                    }
                    let g = cur.gcd(&half_m1, p, ops);
                    if g.deg() >= 1 && g.deg() < cur.deg() {
                        let (q, _) = cur.div_rem(&g, p, ops);
                        cur = if g.deg() <= q.deg() { g } else { q };
                    }
                }
            }
        }
        None
    }
}

/// Affine or point-at-infinity point on Short-Weierstrass `E(F_p)`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Pt {
    #[default]
    Inf,
    Aff(u64, u64),
}

/// Short-Weierstrass elliptic curve `y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        if p <= 5 {
            return None;
        }
        let a = a % p;
        let b = b % p;
        // Non-singular: 4 a^3 + 27 b^2 != 0 mod p; ordinary non-special: a != 0 and b != 0 (j != 0, 1728).
        let a3 = fp_mul_raw(fp_sqr_raw(a, p), a, p);
        let b2 = fp_sqr_raw(b, p);
        let disc = fp_add(fp_mul_raw(4 % p, a3, p), fp_mul_raw(27 % p, b2, p), p);
        if disc == 0 || a == 0 || b == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    #[inline]
    pub const fn rhs_raw(&self, x: u64) -> u64 {
        let x2 = fp_sqr_raw(x, self.p);
        let x3 = fp_mul_raw(x2, x, self.p);
        let ax = fp_mul_raw(self.a, x, self.p);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff(x, y) => x < self.p && y < self.p && fp_sqr_raw(y, self.p) == self.rhs_raw(x),
        }
    }

    #[inline]
    pub const fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => Pt::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn dbl(&self, pt: Pt, ops: &mut OpCounter) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => {
                if y == 0 {
                    return Pt::Inf;
                }
                let x2 = fp_sqr(x, self.p, ops);
                let three_x2 = fp_add(fp_add(x2, x2, self.p), x2, self.p);
                let num = fp_add(three_x2, self.a, self.p);
                let den = fp_add(y, y, self.p);
                let inv = fp_inv(den, self.p, ops);
                let lam = fp_mul(num, inv, self.p, ops);
                let lam2 = fp_sqr(lam, self.p, ops);
                let x3 = fp_sub(fp_sub(lam2, x, self.p), x, self.p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x, x3, self.p), self.p, ops), y, self.p);
                Pt::Aff(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Pt, p2: Pt, ops: &mut OpCounter) -> Pt {
        match (p1, p2) {
            (Pt::Inf, q) => q,
            (p, Pt::Inf) => p,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.dbl(p1, ops);
                    }
                    return Pt::Inf;
                }
                let num = fp_sub(y2, y1, self.p);
                let den = fp_sub(x2, x1, self.p);
                let inv = fp_inv(den, self.p, ops);
                let lam = fp_mul(num, inv, self.p, ops);
                let lam2 = fp_sqr(lam, self.p, ops);
                let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                Pt::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn sub(&self, p1: Pt, p2: Pt, ops: &mut OpCounter) -> Pt {
        self.add(p1, self.neg(p2), ops)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Pt, ops: &mut OpCounter) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.dbl(base, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_raw(&self, k: u64, base: Pt) -> Pt {
        let mut dummy = OpCounter::default();
        self.scalar_mul(k, base, &mut dummy)
    }

    pub fn add_raw(&self, p1: Pt, p2: Pt) -> Pt {
        let mut dummy = OpCounter::default();
        self.add(p1, p2, &mut dummy)
    }

    /// Montgomery-batched pairwise elliptic-curve additions `[(P_i, Q_i) -> P_i + Q_i]`.
    pub fn batch_add_pairs(&self, pairs: &[(Pt, Pt)], out: &mut [Pt], ops: &mut OpCounter) {
        assert_eq!(pairs.len(), out.len());
        let n = pairs.len();
        let mut dens = vec![0u64; n];
        for (i, &(p1, p2)) in pairs.iter().enumerate() {
            if let (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) = (p1, p2) {
                if x1 != x2 {
                    dens[i] = fp_sub(x2, x1, self.p);
                } else if y1 == y2 && y1 != 0 {
                    dens[i] = fp_add(y1, y1, self.p);
                }
            }
        }
        let mut invs = vec![0u64; n];
        fp_batch_inv(&dens, &mut invs, self.p, ops);
        for (i, &(p1, p2)) in pairs.iter().enumerate() {
            match (p1, p2) {
                (Pt::Inf, q) => out[i] = q,
                (p, Pt::Inf) => out[i] = p,
                (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                    if x1 != x2 {
                        let num = fp_sub(y2, y1, self.p);
                        let lam = fp_mul(num, invs[i], self.p, ops);
                        let lam2 = fp_sqr(lam, self.p, ops);
                        let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                        let y3 =
                            fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                        out[i] = Pt::Aff(x3, y3);
                    } else if y1 == y2 && y1 != 0 {
                        let x2_sq = fp_sqr(x1, self.p, ops);
                        let three = fp_add(fp_add(x2_sq, x2_sq, self.p), x2_sq, self.p);
                        let num = fp_add(three, self.a, self.p);
                        let lam = fp_mul(num, invs[i], self.p, ops);
                        let lam2 = fp_sqr(lam, self.p, ops);
                        let x3 = fp_sub(fp_sub(lam2, x1, self.p), x1, self.p);
                        let y3 =
                            fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                        out[i] = Pt::Aff(x3, y3);
                    } else {
                        out[i] = Pt::Inf;
                    }
                }
            }
        }
    }

    /// Sample a deterministic affine point on `E(F_p)`.
    pub fn sample_point(&self, rng: &mut SplitMix64) -> Pt {
        for _ in 0..512 {
            let x = rng.next_range(self.p);
            if let Some(y) = fp_sqrt_raw(self.rhs_raw(x), self.p) {
                let y_signed = if y != 0 && (rng.next_u64() & 1 == 1) {
                    self.p - y
                } else {
                    y
                };
                return Pt::Aff(x, y_signed);
            }
        }
        for x in 0..self.p {
            if let Some(y) = fp_sqrt_raw(self.rhs_raw(x), self.p) {
                return Pt::Aff(x, y);
            }
        }
        Pt::Inf
    }

    /// Candidate group orders `N in [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` annihilating sampled points.
    fn hasse_annihilators(&self, rng: &mut SplitMix64) -> Vec<u64> {
        let bound = (2.0 * (self.p as f64).sqrt()).ceil() as u64 + 2;
        let lo = (self.p + 1).saturating_sub(bound).max(1);
        let hi = self.p + 1 + bound;
        let width = hi - lo + 1;
        let m_step = ((width as f64).sqrt().ceil() as u64).max(2);

        // First point BSGS filter over [lo, hi]
        let pt0 = self.sample_point(rng);
        let mut baby: HashMap<Pt, Vec<u64>> = HashMap::new();
        let mut cur = Pt::Inf;
        for j in 0..m_step {
            baby.entry(cur).or_default().push(j);
            cur = self.add_raw(cur, pt0);
        }
        let step_giant = self.scalar_mul_raw(m_step, pt0);
        let mut giant = self.scalar_mul_raw(lo, pt0);
        let k_steps = width.div_ceil(m_step) + 1;
        let mut candidates = Vec::new();
        for i in 0..k_steps {
            if let Some(js) = baby.get(&giant) {
                for &j in js {
                    let base = lo + i * m_step;
                    if base >= j {
                        let cand = base - j;
                        if cand >= lo && cand <= hi {
                            candidates.push(cand);
                        }
                    }
                }
            }
            giant = self.add_raw(giant, step_giant);
        }
        candidates.sort_unstable();
        candidates.dedup();

        for _ in 0..10 {
            if candidates.len() <= 1 {
                break;
            }
            let pt = self.sample_point(rng);
            candidates.retain(|&n| self.scalar_mul_raw(n, pt) == Pt::Inf);
        }
        candidates
    }

    /// Twist-verified exact group order `#E(F_p)` using Hasse-BSGS on `E` and its quadratic twist `E_d`
    /// (`#E(F_p) + #E_d(F_p) == 2*(p + 1)`).
    pub fn count_points_certified(&self) -> Option<u64> {
        if self.p <= 2048 {
            let mut count = 1u64;
            for x in 0..self.p {
                let rhs = self.rhs_raw(x);
                if rhs == 0 {
                    count += 1;
                } else if fp_pow_raw(rhs, (self.p - 1) / 2, self.p) == 1 {
                    count += 2;
                }
            }
            return Some(count);
        }
        let mut rng = SplitMix64::new(
            self.p
                .wrapping_mul(0x517C_C1B7_2722_0A95)
                .wrapping_add(self.a << 16)
                .wrapping_add(self.b),
        );
        let cands_e = self.hasse_annihilators(&mut rng);
        if cands_e.is_empty() {
            return None;
        }
        let mut nr = 2u64;
        for _ in 0..512 {
            if fp_pow_raw(nr, (self.p - 1) / 2, self.p) == self.p - 1 {
                break;
            }
            nr += 1;
        }
        let nr2 = fp_sqr_raw(nr, self.p);
        let nr3 = fp_mul_raw(nr2, nr, self.p);
        let twist = CurveFp {
            p: self.p,
            a: fp_mul_raw(self.a, nr2, self.p),
            b: fp_mul_raw(self.b, nr3, self.p),
        };
        let cands_t = twist.hasse_annihilators(&mut rng);
        let sum_target = 2 * (self.p + 1);
        let mut valid = Vec::new();
        for &ne in &cands_e {
            if ne < sum_target && cands_t.binary_search(&(sum_target - ne)).is_ok() {
                valid.push(ne);
            }
        }
        if valid.len() == 1 {
            Some(valid[0])
        } else {
            None
        }
    }
}

/// Ordinary prime-order elliptic curve fixture `#E(F_p) = n_order` (prime, `n_order != p`).
#[derive(Clone, Copy, Debug)]
pub struct OrdinaryPrimeCurve {
    pub curve: CurveFp,
    pub order: u64,
    pub gen: Pt,
}

/// Deterministically generate `count` distinct ordinary prime-order curves over `F_p`.
pub fn generate_ordinary_prime_curves(
    p: u64,
    count: usize,
    seed: u64,
) -> Vec<OrdinaryPrimeCurve> {
    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut out = Vec::with_capacity(count);
    let mut seen = Vec::new();
    for _ in 0..100_000 {
        if out.len() >= count {
            break;
        }
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        if seen.contains(&(a, b)) {
            continue;
        }
        let Some(curve) = CurveFp::new(p, a, b) else {
            continue;
        };
        let Some(order) = curve.count_points_certified() else {
            continue;
        };
        if order == p || order <= 5 || !is_prime_u64(order) {
            continue;
        }
        let mut gen = Pt::Inf;
        for _ in 0..64 {
            let cand = curve.sample_point(&mut rng);
            if cand != Pt::Inf && curve.scalar_mul_raw(order, cand) == Pt::Inf {
                gen = cand;
                break;
            }
        }
        if gen == Pt::Inf {
            continue;
        }
        seen.push((a, b));
        out.push(OrdinaryPrimeCurve { curve, order, gen });
    }
    assert_eq!(out.len(), count, "failed to generate required prime-order curves at p={p}");
    out
}

/// Auxiliary curve fixture with an explicit `F_p`-rational 2-torsion point `(x0, 0)`.
#[derive(Clone, Copy, Debug)]
pub struct TwoTorsionCurve {
    pub curve: CurveFp,
    pub x0_2tors: u64,
}

pub fn generate_two_torsion_curves(p: u64, count: usize, seed: u64) -> Vec<TwoTorsionCurve> {
    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0xD1B5_4A32_D192_ED03));
    let mut out = Vec::with_capacity(count);
    for _ in 0..10_000 {
        if out.len() >= count {
            break;
        }
        let x0 = 1 + rng.next_range(p - 1);
        let a = 1 + rng.next_range(p - 1);
        // Force x0^3 + a*x0 + b == 0 mod p -> b = -(x0^3 + a*x0) mod p
        let x0_3 = fp_mul_raw(fp_sqr_raw(x0, p), x0, p);
        let ax0 = fp_mul_raw(a, x0, p);
        let b = fp_neg(fp_add(x0_3, ax0, p), p);
        if let Some(curve) = CurveFp::new(p, a, b) {
            debug_assert!(curve.on_curve(Pt::Aff(x0, 0)));
            out.push(TwoTorsionCurve {
                curve,
                x0_2tors: x0,
            });
        }
    }
    assert_eq!(out.len(), count);
    out
}

/// Semaev third summation polynomial `S_3(x_1, x_2, x_3) mod p`.
pub fn semaev3_fp(a: u64, b: u64, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let dx = fp_sub(x1, x2, p);
    let dx2 = fp_sqr_raw(dx, p);
    let x3_2 = fp_sqr_raw(x3, p);
    let t2 = fp_mul_raw(dx2, x3_2, p);

    let sum12 = fp_add(x1, x2, p);
    let prod12 = fp_mul_raw(x1, x2, p);
    let lin_inner = fp_add(
        fp_mul_raw(sum12, fp_add(prod12, a, p), p),
        fp_add(b, b, p),
        p,
    );
    let t1 = fp_mul_raw(fp_add(lin_inner, lin_inner, p), x3, p);

    let pm_a = fp_sub(prod12, a, p);
    let pm_a2 = fp_sqr_raw(pm_a, p);
    let four_b = fp_mul_raw(4 % p, b, p);
    let t0 = fp_sub(pm_a2, fp_mul_raw(four_b, sum12, p), p);

    fp_add(fp_sub(t2, t1, p), t0, p)
}

/// Partial derivative `\partial S_3 / \partial x_3 (x_1, x_2, x_3) mod p`.
pub fn semaev3_partial3_fp(a: u64, b: u64, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let dx = fp_sub(x1, x2, p);
    let dx2 = fp_sqr_raw(dx, p);
    let two_dx2_x3 = fp_mul_raw(fp_add(dx2, dx2, p), x3, p);

    let sum12 = fp_add(x1, x2, p);
    let prod12 = fp_mul_raw(x1, x2, p);
    let lin_inner = fp_add(
        fp_mul_raw(sum12, fp_add(prod12, a, p), p),
        fp_add(b, b, p),
        p,
    );
    fp_sub(two_dx2_x3, fp_add(lin_inner, lin_inner, p), p)
}

/// Gradient `(\partial_{x_1} S_3, \partial_{x_2} S_3, \partial_{x_3} S_3) mod p` via permutation symmetry.
pub fn semaev3_grad_fp(a: u64, b: u64, x1: u64, x2: u64, x3: u64, p: u64) -> [u64; 3] {
    [
        semaev3_partial3_fp(a, b, x2, x3, x1, p),
        semaev3_partial3_fp(a, b, x1, x3, x2, p),
        semaev3_partial3_fp(a, b, x1, x2, x3, p),
    ]
}

/// 3-division polynomial `\psi_3(u) = 3 u^4 + 6 a u^2 + 12 b u - a^2 mod p`.
pub fn psi3_fp(a: u64, b: u64, u: u64, p: u64) -> u64 {
    let u2 = fp_sqr_raw(u, p);
    let u4 = fp_sqr_raw(u2, p);
    let t4 = fp_mul_raw(3 % p, u4, p);
    let t2 = fp_mul_raw(fp_mul_raw(6 % p, a, p), u2, p);
    let t1 = fp_mul_raw(fp_mul_raw(12 % p, b, p), u, p);
    let a2 = fp_sqr_raw(a, p);
    fp_sub(fp_add(fp_add(t4, t2, p), t1, p), a2, p)
}

/// Exact Gaussian-elimination determinant of an `n x n` matrix over `F_p` (`n <= 6`).
pub fn det_fp(mat: &[Vec<u64>], p: u64) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut a = mat.to_vec();
    let mut det = 1u64;
    for col in 0..n {
        let Some(piv) = (col..n).find(|&r| a[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            a.swap(piv, col);
            det = fp_neg(det, p);
        }
        let pv = a[col][col];
        det = fp_mul_raw(det, pv, p);
        let inv_pv = mod_inv_raw(pv, p);
        let (top, rest) = a.split_at_mut(col + 1);
        let piv_row = &top[col];
        for row_r in rest {
            let factor = fp_mul_raw(row_r[col], inv_pv, p);
            if factor == 0 {
                continue;
            }
            row_r[col] = 0;
            for (slot, &pv_c) in row_r.iter_mut().zip(piv_row.iter()).skip(col + 1) {
                let sub_v = fp_mul_raw(factor, pv_c, p);
                *slot = fp_sub(*slot, sub_v, p);
            }
        }
    }
    det
}

/// Exact matrix rank of an `m x n` matrix over `F_p`.
pub fn rank_fp(mat: &[Vec<u64>], p: u64) -> usize {
    if mat.is_empty() || mat[0].is_empty() {
        return 0;
    }
    let rows = mat.len();
    let cols = mat[0].len();
    let mut a = mat.to_vec();
    let mut r_idx = 0usize;
    for col in 0..cols {
        if r_idx >= rows {
            break;
        }
        let Some(piv) = (r_idx..rows).find(|&r| a[r][col] != 0) else {
            continue;
        };
        a.swap(piv, r_idx);
        let inv_pv = mod_inv_raw(a[r_idx][col], p);
        for val in a[r_idx].iter_mut().take(cols).skip(col) {
            *val = fp_mul_raw(*val, inv_pv, p);
        }
        let piv_snapshot = a[r_idx][col..cols].to_vec();
        for (r, row_r) in a.iter_mut().enumerate() {
            if r != r_idx && row_r[col] != 0 {
                let factor = row_r[col];
                for (slot, &pv_c) in row_r[col..cols].iter_mut().zip(piv_snapshot.iter()) {
                    let sub_v = fp_mul_raw(factor, pv_c, p);
                    *slot = fp_sub(*slot, sub_v, p);
                }
            }
        }
        r_idx += 1;
    }
    r_idx
}
