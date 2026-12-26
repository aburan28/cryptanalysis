#![forbid(unsafe_code)]

//! Wave 101B (`PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225`, `EXP-PKUM-001`):
//! Exact zero-dependency Rust library implementing:
//! - Finite field arithmetic over `F_p`, quadratic extension `F_{p^2} = F_p[i]/(i^2 - delta)`,
//!   and cubic splitting field `L = F_{p^3} = F_p[t]/(t^3 + a*t + b)`;
//! - Constructive Hilbert's Theorem 90 norm-1 factorization `u = alpha / alpha^p` in `O(1)`;
//! - Polynomial arithmetic over `F_p[x]`, irreducibility / `gcd(f, x^p - x)` checks, and
//!   exact `3`-division polynomial `psi_3(x) = 3x^4 + 6ax^2 + 12bx - a^2`;
//! - Short-Weierstrass elliptic curves `E(F_p)` and `E(F_{p^3})` with exact Hasse-BSGS order;
//! - Exact Kummer `2`-descent coboundary `delta_2`, Kummer `3`-descent cubic-residue coboundary
//!   `delta_3`, combined `2+3` Kummer CRT extraction, and base-changed `L = F_{p^3}` coboundary
//!   `delta_2^L(P) = (x(P) - t)^{(p^3 - 1)/2}`;
//! - Cycle-free `W = 16` negation Pollard rho solver and discrete `MI_bc` / `H` / `AUC` / `OLS`.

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

// ============================================================================
// Modular arithmetic over F_p
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    let a = a % p;
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_pow_counted(mut base: u64, mut exp: u64, p: u64) -> (u64, usize) {
    let mut acc = 1u64 % p;
    let mut fmuls = 0usize;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
            fmuls += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, p);
            fmuls += 1;
        }
    }
    (acc, fmuls)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = m as i128;
    let mut new_r = a as i128;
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

pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else if v == p - 1 {
        -1
    } else {
        0
    }
}

pub fn legendre_u64_counted(a: u64, p: u64) -> (i8, usize) {
    let a = a % p;
    if a == 0 {
        return (0, 0);
    }
    let (v, fmuls) = mod_pow_counted(a, (p - 1) / 2, p);
    let s = if v == 1 {
        1
    } else if v == p - 1 {
        -1
    } else {
        0
    };
    (s, fmuls)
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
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

pub fn tonelli_shanks_fp(n: u64, p: u64) -> Option<u64> {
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
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let z = find_qnr_fp(p);
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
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

pub fn find_qnr_fp(p: u64) -> u64 {
    for z in 2..p {
        if legendre_u64(z, p) == -1 {
            return z;
        }
    }
    panic!("no QNR found for prime p={p}");
}

pub fn sample_prime(rng: &mut SplitMix64, bits: u32, require_mod3_eq_1: bool) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand <= 13 {
            continue;
        }
        if require_mod3_eq_1 && cand % 3 != 1 {
            continue;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

// ============================================================================
// Polynomial arithmetic over F_p[x]
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    /// Coefficients c[0] + c[1]*x + ... + c[d]*x^d, trimmed so top coeff != 0.
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn new(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), c, p);
        }
        acc
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = mod_inv(*self.coeffs.last().unwrap(), p).unwrap();
        let coeffs = self.coeffs.iter().map(|&c| mod_mul(c, inv, p)).collect();
        Self::new(coeffs, p)
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, &c) in self.coeffs.iter().enumerate() {
            out[i] = c;
        }
        for (i, &c) in other.coeffs.iter().enumerate() {
            out[i] = mod_add(out[i], c, p);
        }
        Self::new(out, p)
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, &c) in self.coeffs.iter().enumerate() {
            out[i] = c;
        }
        for (i, &c) in other.coeffs.iter().enumerate() {
            out[i] = mod_sub(out[i], c, p);
        }
        Self::new(out, p)
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b != 0 {
                    out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
                }
            }
        }
        Self::new(out, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero());
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(), self.clone());
        }
        let d_deg = divisor.deg();
        let inv_lead = mod_inv(*divisor.coeffs.last().unwrap(), p).unwrap();
        let mut rem = self.coeffs.clone();
        let q_len = self.coeffs.len() - divisor.coeffs.len() + 1;
        let mut q = vec![0u64; q_len];
        for i in (0..q_len).rev() {
            let lead = rem[i + d_deg];
            if lead != 0 {
                let factor = mod_mul(lead, inv_lead, p);
                q[i] = factor;
                for j in 0..=d_deg {
                    let sub = mod_mul(factor, divisor.coeffs[j], p);
                    rem[i + j] = mod_sub(rem[i + j], sub, p);
                }
            }
        }
        (Self::new(q, p), Self::new(rem, p))
    }

    pub fn rem(&self, divisor: &Self, p: u64) -> Self {
        self.div_rem(divisor, p).1
    }

    pub fn gcd(a: &Self, b: &Self, p: u64) -> Self {
        let mut r0 = a.clone();
        let mut r1 = b.clone();
        while !r1.is_zero() {
            let rem = r0.rem(&r1, p);
            r0 = r1;
            r1 = rem;
        }
        r0.make_monic(p)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut acc = Self::one().rem(modulus, p);
        let mut base = self.rem(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base, p).rem(modulus, p);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, p).rem(modulus, p);
            }
        }
        acc
    }
}

/// Exact degree of `gcd(f(x), x^p - x)` over `F_p[x]`.
/// Equals the number of distinct roots of `f(x)` in `F_p`.
pub fn deg_gcd_xp_minus_x(f: &PolyFp, p: u64) -> usize {
    if f.is_zero() {
        return 0;
    }
    let x_poly = PolyFp::new(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, f, p);
    let xp_minus_x = xp.sub(&x_poly, p).rem(f, p);
    let g = PolyFp::gcd(f, &xp_minus_x, p);
    if g.is_zero() {
        f.deg()
    } else {
        g.deg()
    }
}

/// Exact short-Weierstrass cubic `f(x) = x^3 + a*x + b` in `F_p[x]`.
pub fn weierstrass_cubic(a: u64, b: u64, p: u64) -> PolyFp {
    PolyFp::new(vec![b % p, a % p, 0, 1], p)
}

/// Exact 3-division polynomial `psi_3(x) = 3x^4 + 6ax^2 + 12bx - a^2` in `F_p[x]`.
pub fn psi3_poly(a: u64, b: u64, p: u64) -> PolyFp {
    let c0 = mod_neg(mod_mul(a, a, p), p);
    let c1 = mod_mul(12 % p, b, p);
    let c2 = mod_mul(6 % p, a, p);
    let c4 = 3 % p;
    PolyFp::new(vec![c0, c1, c2, 0, c4], p)
}

/// Find all distinct roots of a completely split square-free polynomial in `F_p[x]`
/// via Cantor-Zassenhaus.
pub fn find_fp_roots_split(f: &PolyFp, p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let f = f.make_monic(p);
    if f.deg() == 0 {
        return Vec::new();
    }
    if f.deg() == 1 {
        return vec![mod_neg(f.coeffs[0], p)];
    }
    let mut stack = vec![f];
    let mut roots = Vec::new();
    while let Some(cur) = stack.pop() {
        if cur.deg() == 1 {
            roots.push(mod_neg(cur.coeffs[0], p));
            continue;
        }
        loop {
            let r = rng.gen_range(p);
            let lin = PolyFp::new(vec![r, 1], p);
            let h = lin.pow_mod((p - 1) / 2, &cur, p).sub(&PolyFp::one(), p);
            let g = PolyFp::gcd(&cur, &h, p);
            if g.deg() > 0 && g.deg() < cur.deg() {
                let (q, rem) = cur.div_rem(&g, p);
                debug_assert!(rem.is_zero());
                stack.push(g);
                stack.push(q);
                break;
            }
        }
    }
    roots.sort_unstable();
    roots
}

// ============================================================================
// Quadratic extension F_{p^2} = F_p[i] / (i^2 - delta) and Hilbert's Theorem 90
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub fn zero() -> Self {
        Self { c0: 0, c1: 0 }
    }

    pub fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    pub fn neg_one(p: u64) -> Self {
        Self { c0: p - 1, c1: 0 }
    }

    pub fn imag_unit() -> Self {
        Self { c0: 0, c1: 1 }
    }

    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_add(self.c0, o.c0, p),
            c1: mod_add(self.c1, o.c1, p),
        }
    }

    pub fn mul(self, o: Self, delta: u64, p: u64) -> Self {
        let a0b0 = mod_mul(self.c0, o.c0, p);
        let a1b1 = mod_mul(self.c1, o.c1, p);
        let c0 = mod_add(a0b0, mod_mul(delta, a1b1, p), p);
        let c1 = mod_add(mod_mul(self.c0, o.c1, p), mod_mul(self.c1, o.c0, p), p);
        Self { c0, c1 }
    }

    /// Frobenius automorphism `sigma(a + b*i) = (a + b*i)^p = a - b*i`.
    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: mod_neg(self.c1, p),
        }
    }

    /// Field norm `N_{F_{p^2}/F_p}(a + b*i) = a^2 - delta * b^2 mod p`.
    pub fn norm(self, delta: u64, p: u64) -> u64 {
        let a2 = mod_mul(self.c0, self.c0, p);
        let db2 = mod_mul(delta, mod_mul(self.c1, self.c1, p), p);
        mod_sub(a2, db2, p)
    }

    pub fn inv(self, delta: u64, p: u64) -> Option<Self> {
        let n = self.norm(delta, p);
        let n_inv = mod_inv(n, p)?;
        let conj = self.frob(p);
        Some(Self {
            c0: mod_mul(conj.c0, n_inv, p),
            c1: mod_mul(conj.c1, n_inv, p),
        })
    }

    pub fn div(self, o: Self, delta: u64, p: u64) -> Option<Self> {
        Some(self.mul(o.inv(delta, p)?, delta, p))
    }

    pub fn pow(mut self, mut exp: u64, delta: u64, p: u64) -> Self {
        let mut acc = Self::one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, delta, p);
            }
            exp >>= 1;
            if exp > 0 {
                self = self.mul(self, delta, p);
            }
        }
        acc
    }
}

/// Constructive Hilbert's Theorem 90 factorization in `O(1)` over `F_{p^2}^*`:
/// Given `u` with `Norm(u) = 1`, returns `alpha != 0` such that `u = alpha / alpha^p`.
/// - For `u != -1`: `alpha = 1 + u`, since `(1 + u)^p = 1 + u^{-1} = u^{-1}(1 + u)`.
/// - For `u == -1`: `alpha = i`, since `i / i^p = i / (-i) = -1`.
pub fn hilbert90_factor_fp2(u: Fp2, p: u64) -> Fp2 {
    if u == Fp2::neg_one(p) {
        Fp2::imag_unit()
    } else {
        Fp2::one().add(u, p)
    }
}

// ============================================================================
// Cubic splitting field L = F_{p^3} = F_p[t] / (t^3 + a*t + b)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub ma: u64, // (-a) mod p
    pub mb: u64, // (-b) mod p
    pub q: u128, // p^3
    pub half_qm1: u128,
}

impl Fp3Ctx {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        let a = a % p;
        let b = b % p;
        let p128 = p as u128;
        let q = p128 * p128 * p128;
        Self {
            p,
            a,
            b,
            ma: mod_neg(a, p),
            mb: mod_neg(b, p),
            q,
            half_qm1: (q - 1) / 2,
        }
    }

    pub fn zero(&self) -> Fp3 {
        Fp3 { c0: 0, c1: 0, c2: 0 }
    }

    pub fn one(&self) -> Fp3 {
        Fp3 { c0: 1, c1: 0, c2: 0 }
    }

    pub fn neg_one(&self) -> Fp3 {
        Fp3 {
            c0: self.p - 1,
            c1: 0,
            c2: 0,
        }
    }

    pub fn from_fp(&self, c: u64) -> Fp3 {
        Fp3 {
            c0: c % self.p,
            c1: 0,
            c2: 0,
        }
    }

    /// Generator `t` satisfying `t^3 + a*t + b = 0` in `L = F_{p^3}`.
    pub fn gen_t(&self) -> Fp3 {
        Fp3 { c0: 0, c1: 1, c2: 0 }
    }

    pub fn is_zero(&self, u: Fp3) -> bool {
        u.c0 == 0 && u.c1 == 0 && u.c2 == 0
    }

    pub fn add(&self, u: Fp3, v: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_add(u.c0, v.c0, self.p),
            c1: mod_add(u.c1, v.c1, self.p),
            c2: mod_add(u.c2, v.c2, self.p),
        }
    }

    pub fn sub(&self, u: Fp3, v: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_sub(u.c0, v.c0, self.p),
            c1: mod_sub(u.c1, v.c1, self.p),
            c2: mod_sub(u.c2, v.c2, self.p),
        }
    }

    pub fn neg(&self, u: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_neg(u.c0, self.p),
            c1: mod_neg(u.c1, self.p),
            c2: mod_neg(u.c2, self.p),
        }
    }

    pub fn mul(&self, u: Fp3, v: Fp3) -> Fp3 {
        let p = self.p as u128;
        let d0 = (u.c0 as u128) * (v.c0 as u128) % p;
        let d1 = ((u.c0 as u128) * (v.c1 as u128) + (u.c1 as u128) * (v.c0 as u128)) % p;
        let d2 = ((u.c0 as u128) * (v.c2 as u128)
            + (u.c1 as u128) * (v.c1 as u128)
            + (u.c2 as u128) * (v.c0 as u128))
            % p;
        let d3 = ((u.c1 as u128) * (v.c2 as u128) + (u.c2 as u128) * (v.c1 as u128)) % p;
        let d4 = (u.c2 as u128) * (v.c2 as u128) % p;

        let ma = self.ma as u128;
        let mb = self.mb as u128;
        let r0 = (d0 + d3 * mb) % p;
        let r1 = (d1 + d3 * ma + d4 * mb) % p;
        let r2 = (d2 + d4 * ma) % p;
        Fp3 {
            c0: r0 as u64,
            c1: r1 as u64,
            c2: r2 as u64,
        }
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut acc = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base);
            }
        }
        acc
    }

    pub fn frob(&self, u: Fp3) -> Fp3 {
        self.pow(u, self.p as u128)
    }

    /// Exact field norm `N_{F_{p^3}/F_p}(u) = u * u^p * u^{p^2} in F_p`.
    pub fn norm(&self, u: Fp3) -> u64 {
        let u1 = self.frob(u);
        let u2 = self.frob(u1);
        let prod = self.mul(u, self.mul(u1, u2));
        debug_assert_eq!(prod.c1, 0);
        debug_assert_eq!(prod.c2, 0);
        prod.c0
    }

    pub fn inv(&self, u: Fp3) -> Option<Fp3> {
        if self.is_zero(u) {
            return None;
        }
        let u1 = self.frob(u);
        let u2 = self.frob(u1);
        let conj = self.mul(u1, u2);
        let norm = self.mul(u, conj);
        debug_assert_eq!(norm.c1, 0);
        debug_assert_eq!(norm.c2, 0);
        let n_inv = mod_inv(norm.c0, self.p)?;
        Some(Fp3 {
            c0: mod_mul(conj.c0, n_inv, self.p),
            c1: mod_mul(conj.c1, n_inv, self.p),
            c2: mod_mul(conj.c2, n_inv, self.p),
        })
    }

    /// Legendre symbol in `L = F_{p^3}`: `u^{(p^3 - 1)/2} in {+1, -1, 0}`.
    pub fn legendre(&self, u: Fp3) -> i8 {
        if self.is_zero(u) {
            return 0;
        }
        let v = self.pow(u, self.half_qm1);
        if v == self.one() {
            1
        } else if v == self.neg_one() {
            -1
        } else {
            panic!("non-unit Legendre output in F_{{p^3}} (reducible modulus?)");
        }
    }

    pub fn find_qnr(&self) -> Fp3 {
        for c0 in 0..self.p {
            for c1 in 0..self.p {
                let cand = Fp3 { c0, c1, c2: 1 % self.p };
                if self.legendre(cand) == -1 {
                    return cand;
                }
            }
        }
        panic!("no QNR found in F_{{p^3}}");
    }

    /// Exact Tonelli-Shanks square root in `L = F_{p^3}`.
    pub fn sqrt(&self, u: Fp3, qnr: Fp3) -> Option<Fp3> {
        if self.is_zero(u) {
            return Some(self.zero());
        }
        if self.legendre(u) != 1 {
            return None;
        }
        let mut odd = self.q - 1;
        let mut s = 0u32;
        while (odd & 1) == 0 {
            odd >>= 1;
            s += 1;
        }
        let mut m = s;
        let mut c = self.pow(qnr, odd);
        let mut t = self.pow(u, odd);
        let mut r = self.pow(u, odd.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut tmp = self.mul(t, t);
            while tmp != self.one() {
                tmp = self.mul(tmp, tmp);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        debug_assert_eq!(self.mul(r, r), u);
        Some(r)
    }

    /// Evaluate `f(x) = x^3 + a*x + b` in `L = F_{p^3}`.
    pub fn eval_cubic(&self, x: Fp3) -> Fp3 {
        let x2 = self.mul(x, x);
        let x3 = self.mul(x2, x);
        let ax = self.mul(self.from_fp(self.a), x);
        self.add(self.add(x3, ax), self.from_fp(self.b))
    }

    /// Exact `L`-rational Kummer 2-descent coboundary `delta_2^L(x) = (x - t)^{(p^3-1)/2}`.
    pub fn delta2_x(&self, x: Fp3, e1: Fp3, e2: Fp3, e3: Fp3) -> i8 {
        if x == e1 {
            let prod = self.mul(self.sub(e1, e2), self.sub(e1, e3));
            self.legendre(prod)
        } else {
            self.legendre(self.sub(x, e1))
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPt3 {
    Inf,
    Aff(Fp3, Fp3),
}

impl Fp3Ctx {
    pub fn is_on_curve_fp3(&self, pt: EcPt3) -> bool {
        match pt {
            EcPt3::Inf => true,
            EcPt3::Aff(x, y) => self.mul(y, y) == self.eval_cubic(x),
        }
    }

    pub fn add_fp3(&self, p1: EcPt3, p2: EcPt3) -> EcPt3 {
        match (p1, p2) {
            (EcPt3::Inf, q) => q,
            (p, EcPt3::Inf) => p,
            (EcPt3::Aff(x1, y1), EcPt3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.add(y1, y2) == self.zero() {
                        return EcPt3::Inf;
                    }
                    let num = self.add(
                        self.mul(self.from_fp(3 % self.p), self.mul(x1, x1)),
                        self.from_fp(self.a),
                    );
                    let den = self.add(y1, y1);
                    let lam = self.mul(num, self.inv(den).unwrap());
                    let x3 = self.sub(self.sub(self.mul(lam, lam), x1), x2);
                    let y3 = self.sub(self.mul(lam, self.sub(x1, x3)), y1);
                    EcPt3::Aff(x3, y3)
                } else {
                    let num = self.sub(y2, y1);
                    let den = self.sub(x2, x1);
                    let lam = self.mul(num, self.inv(den).unwrap());
                    let x3 = self.sub(self.sub(self.mul(lam, lam), x1), x2);
                    let y3 = self.sub(self.mul(lam, self.sub(x1, x3)), y1);
                    EcPt3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn delta2_pt(&self, pt: EcPt3, e1: Fp3, e2: Fp3, e3: Fp3) -> i8 {
        match pt {
            EcPt3::Inf => 1,
            EcPt3::Aff(x, _) => self.delta2_x(x, e1, e2, e3),
        }
    }
}

// ============================================================================
// Elliptic Curve E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPt {
    Inf,
    Aff(u64, u64),
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn eval_rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: EcPt) -> bool {
        match pt {
            EcPt::Inf => true,
            EcPt::Aff(x, y) => mod_mul(y, y, self.p) == self.eval_rhs(x),
        }
    }

    pub fn neg(&self, pt: EcPt) -> EcPt {
        match pt {
            EcPt::Inf => EcPt::Inf,
            EcPt::Aff(x, y) => EcPt::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPt, p2: EcPt) -> EcPt {
        match (p1, p2) {
            (EcPt::Inf, q) => q,
            (p, EcPt::Inf) => p,
            (EcPt::Aff(x1, y1), EcPt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPt::Inf;
                    }
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPt::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut base: EcPt, mut k: u64) -> EcPt {
        let mut acc = EcPt::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn sample_point(&self, rng: &mut SplitMix64) -> EcPt {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.eval_rhs(x);
            if rhs == 0 {
                return EcPt::Aff(x, 0);
            }
            if let Some(y) = tonelli_shanks_fp(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    mod_neg(y, self.p)
                } else {
                    y
                };
                return EcPt::Aff(x, y);
            }
        }
    }

    /// Quadratic twist `E^d: y^2 = x^3 + a*d^2*x + b*d^3`.
    pub fn quadratic_twist(&self, d: u64) -> Self {
        let d2 = mod_mul(d, d, self.p);
        let d3 = mod_mul(d2, d, self.p);
        Self::new(self.p, mod_mul(self.a, d2, self.p), mod_mul(self.b, d3, self.p))
    }

    /// Exact order of a point `pt` given a known multiple `m` of `ord(pt)`.
    pub fn exact_point_order(&self, pt: EcPt, mut ord: u64) -> u64 {
        debug_assert_eq!(self.scalar_mul(pt, ord), EcPt::Inf);
        for (q, _) in factor_u64(ord) {
            while ord.is_multiple_of(q) && self.scalar_mul(pt, ord / q) == EcPt::Inf {
                ord /= q;
            }
        }
        ord
    }

    /// Find all multiples `m` of `ord(pt)` in `[lo, hi]` via BSGS.
    fn point_order_multiples_in_range(&self, pt: EcPt, lo: u64, hi: u64) -> Vec<u64> {
        use std::collections::HashMap;
        let width = hi - lo + 1;
        let step = ((width as f64).sqrt().ceil() as u64).max(1);
        let mut baby: HashMap<EcPt, Vec<u64>> = HashMap::with_capacity((step as usize) + 1);
        let mut cur = EcPt::Inf;
        for j in 0..step {
            baby.entry(cur).or_default().push(j);
            cur = self.add(cur, pt);
        }
        let giant_step = self.neg(cur); // -[step]pt
        let mut gamma = self.scalar_mul(pt, lo);
        let mut hits = Vec::new();
        let max_i = (width / step) + 2;
        for i in 0..=max_i {
            if let Some(js) = baby.get(&gamma) {
                for &j in js {
                    let cand = lo + i * step + j;
                    if cand >= lo && cand <= hi && self.scalar_mul(pt, cand) == EcPt::Inf {
                        hits.push(cand);
                    }
                }
            }
            gamma = self.add(gamma, giant_step);
        }
        hits.sort_unstable();
        hits.dedup();
        hits
    }

    /// Exact group order `#E(F_p)` using Mestre's Hasse-interval BSGS on `E` and `E^d`.
    pub fn group_order_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        let two_sqrt = ((2.0 * (self.p as f64).sqrt()).floor() as u64) + 1;
        let lo = (self.p + 1).saturating_sub(two_sqrt);
        let hi = self.p + 1 + two_sqrt;
        let d = find_qnr_fp(self.p);
        let twist = self.quadratic_twist(d);
        let mut cands: Vec<u64> = (lo..=hi).collect();

        for round in 0..40 {
            if cands.len() == 1 {
                return cands[0];
            }
            if round % 2 == 0 {
                let pt = self.sample_point(rng);
                if cands.len() > 64 {
                    let hits = self.point_order_multiples_in_range(pt, lo, hi);
                    cands.retain(|c| hits.binary_search(c).is_ok());
                } else {
                    cands.retain(|&c| self.scalar_mul(pt, c) == EcPt::Inf);
                }
            } else {
                let pt = twist.sample_point(rng);
                // If #E = c, then #E^d = 2(p+1) - c
                let two_p1 = 2 * (self.p + 1);
                if cands.len() > 64 {
                    let hits = twist.point_order_multiples_in_range(pt, lo, hi);
                    cands.retain(|&c| {
                        let tc = two_p1 - c;
                        hits.binary_search(&tc).is_ok()
                    });
                } else {
                    cands.retain(|&c| twist.scalar_mul(pt, two_p1 - c) == EcPt::Inf);
                }
            }
        }
        if cands.len() == 1 {
            cands[0]
        } else {
            self.group_order_naive()
        }
    }

    /// Exact brute-force Legendre sum `#E(F_p) = 1 + sum_{x=0}^{p-1} (1 + Leg(x^3+ax+b, p))`.
    pub fn group_order_naive(&self) -> u64 {
        let mut count = 1i64;
        for x in 0..self.p {
            let rhs = self.eval_rhs(x);
            count += 1 + (legendre_u64(rhs, self.p) as i64);
        }
        count as u64
    }
}

// ============================================================================
// Kummer 2-descent & 3-descent coboundaries on E(F_p)
// ============================================================================

/// Exact Kummer 2-descent coboundary on `y^2 = (x - e1)(x - e2)(x - e3)`:
/// `delta_2(P) = (Leg(x - e1, p), Leg(x - e2, p)) in {+1, -1}^2`.
/// Returns `((s1, s2), fmuls)`.
pub fn kummer_delta2_fp(pt: EcPt, e1: u64, e2: u64, e3: u64, p: u64) -> ((i8, i8), usize) {
    match pt {
        EcPt::Inf => ((1, 1), 0),
        EcPt::Aff(x, _) => {
            if x == e1 {
                let d12 = mod_sub(e1, e2, p);
                let d13 = mod_sub(e1, e3, p);
                let (s1, m1) = legendre_u64_counted(mod_mul(d12, d13, p), p);
                let (s2, m2) = legendre_u64_counted(d12, p);
                ((s1, s2), m1 + m2 + 1)
            } else if x == e2 {
                let d21 = mod_sub(e2, e1, p);
                let d23 = mod_sub(e2, e3, p);
                let (s1, m1) = legendre_u64_counted(d21, p);
                let (s2, m2) = legendre_u64_counted(mod_mul(d21, d23, p), p);
                ((s1, s2), m1 + m2 + 1)
            } else {
                let (s1, m1) = legendre_u64_counted(mod_sub(x, e1, p), p);
                let (s2, m2) = legendre_u64_counted(mod_sub(x, e2, p), p);
                ((s1, s2), m1 + m2)
            }
        }
    }
}

/// Rational 3-torsion curve parameters:
/// `x_t = lam^2 / 3`, `a = 3*x_t^2 + 2*lam*nu`, `b = nu^2 - x_t^3`, `y_t = lam*x_t + nu`.
/// Satisfies `x^3 + a*x + b - (lam*x + nu)^2 = (x - x_t)^3` and `[3](x_t, y_t) = O`.
#[derive(Clone, Copy, Debug)]
pub struct Torsion3Curve {
    pub curve: CurveFp,
    pub x_t: u64,
    pub y_t: u64,
    pub lam: u64,
    pub nu: u64,
}

impl Torsion3Curve {
    pub fn from_params(p: u64, lam: u64, nu: u64) -> Option<Self> {
        let inv3 = mod_inv(3, p)?;
        let lam2 = mod_mul(lam, lam, p);
        let x_t = mod_mul(lam2, inv3, p);
        let y_t = mod_add(mod_mul(lam, x_t, p), nu, p);
        if y_t == 0 {
            return None;
        }
        let x_t2 = mod_mul(x_t, x_t, p);
        let x_t3 = mod_mul(x_t2, x_t, p);
        let a = mod_add(mod_mul(3, x_t2, p), mod_mul(2, mod_mul(lam, nu, p), p), p);
        let b = mod_sub(mod_mul(nu, nu, p), x_t3, p);
        let curve = CurveFp::new(p, a, b);
        if !curve.is_nonsingular() {
            return None;
        }
        Some(Self {
            curve,
            x_t,
            y_t,
            lam,
            nu,
        })
    }

    /// Exact Kummer 3-descent cubic-residue coboundary `delta_3(P) in mu_3(F_p)`:
    /// `f_T(P) = y(P) - lam*x(P) - nu`, `delta_3(P) = f_T(P)^{(p-1)/3}`.
    /// At `P = T`, uses the exact local uniformizer leading value `(-2*y_T)^{-1}`.
    pub fn delta3(&self, pt: EcPt) -> (u64, usize) {
        let p = self.curve.p;
        let exp = (p - 1) / 3;
        match pt {
            EcPt::Inf => (1, 0),
            EcPt::Aff(x, y) => {
                if x == self.x_t && y == self.y_t {
                    let neg_2yt = mod_neg(mod_mul(2, self.y_t, p), p);
                    let inv = mod_inv(neg_2yt, p).unwrap();
                    let (v, fmuls) = mod_pow_counted(inv, exp, p);
                    (v, fmuls + 2)
                } else {
                    let line = mod_add(mod_mul(self.lam, x, p), self.nu, p);
                    let val = mod_sub(y, line, p);
                    debug_assert_ne!(val, 0);
                    let (v, fmuls) = mod_pow_counted(val, exp, p);
                    (v, fmuls + 1)
                }
            }
        }
    }
}

/// Exact CRT combination of `r2 = k mod 2` and `r3 = k mod 3` into `k mod 6`.
#[inline]
pub fn crt_mod6(r2: u64, r3: u64) -> u64 {
    (3 * (r2 % 2) + 4 * (r3 % 3)) % 6
}

// ============================================================================
// Panel 4: W = 16 Negation Pollard Rho (Teske 16-adding + Brent cycle detection)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ops: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: EcPt,
    a: u64,
    b: u64,
}

fn canonicalize_neg(curve: &CurveFp, n: u64, st: WalkState) -> WalkState {
    match st.pt {
        EcPt::Inf => st,
        EcPt::Aff(x, y) => {
            if y > curve.p / 2 {
                WalkState {
                    pt: EcPt::Aff(x, curve.p - y),
                    a: mod_neg(st.a, n),
                    b: mod_neg(st.b, n),
                }
            } else {
                st
            }
        }
    }
}

pub fn pollard_rho_w16_negation(
    curve: &CurveFp,
    g: EcPt,
    q: EcPt,
    n: u64,
    rng: &mut SplitMix64,
) -> RhoResult {
    const W: usize = 16;
    let ram_bytes = W * std::mem::size_of::<WalkState>() + 2 * std::mem::size_of::<WalkState>();
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut table = [WalkState {
            pt: EcPt::Inf,
            a: 0,
            b: 0,
        }; W];
        for entry in &mut table {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.scalar_mul(g, a), curve.scalar_mul(q, b));
            *entry = WalkState { pt, a, b };
        }

        let step_fn = |st: WalkState, ops: &mut u64| -> WalkState {
            let idx = match st.pt {
                EcPt::Inf => 0usize,
                EcPt::Aff(x, _) => (x as usize) & (W - 1),
            };
            let s = table[idx];
            *ops += 1;
            let raw_pt = curve.add(st.pt, s.pt);
            let flipped = match raw_pt {
                EcPt::Inf => false,
                EcPt::Aff(_, y) => y > curve.p / 2,
            };
            let next_idx = match raw_pt {
                EcPt::Inf => 0usize,
                EcPt::Aff(x, _) => (x as usize) & (W - 1),
            };
            if flipped && next_idx == idx {
                // Memoryless 2-cycle escape: double st instead of bouncing back to -st ~ st.
                *ops += 1;
                let dbl = WalkState {
                    pt: curve.add(st.pt, st.pt),
                    a: mod_add(st.a, st.a, n),
                    b: mod_add(st.b, st.b, n),
                };
                canonicalize_neg(curve, n, dbl)
            } else {
                let nxt = WalkState {
                    pt: raw_pt,
                    a: mod_add(st.a, s.a, n),
                    b: mod_add(st.b, s.b, n),
                };
                canonicalize_neg(curve, n, nxt)
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(g, a0), curve.scalar_mul(q, b0));
        let start = canonicalize_neg(curve, n, WalkState { pt: p0, a: a0, b: b0 });

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = step_fn(start, &mut total_ops);
        let max_steps = ((n as f64).sqrt() * 20.0) as u64 + 256;
        let mut steps_this_try = 0u64;

        while tortoise.pt != hare.pt && steps_this_try < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_ops);
            lam += 1;
            steps_this_try += 1;
        }

        if tortoise.pt == hare.pt {
            let da = mod_sub(tortoise.a, hare.a, n);
            let db = mod_sub(hare.b, tortoise.b, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_rec = mod_mul(da, inv_db, n);
                    if curve.scalar_mul(g, k_rec) == q {
                        return RhoResult {
                            k_rec,
                            verified: true,
                            ops: total_ops,
                            restarts,
                            ram_bytes,
                        };
                    }
                }
            }
        }
        restarts += 1;
        assert!(restarts < 500, "Pollard rho exceeded 500 restarts");
    }
}

// ============================================================================
// Exact discrete entropy, Miller-Madow MI_bc, ROC AUC, and OLS slope
// ============================================================================

pub fn discrete_entropy_bits(ys: &[usize], ny: usize) -> f64 {
    if ys.is_empty() {
        return 0.0;
    }
    let n = ys.len() as f64;
    let mut cnt = vec![0usize; ny];
    for &y in ys {
        cnt[y] += 1;
    }
    let mut h = 0.0;
    for &c in &cnt {
        if c > 0 {
            let p = (c as f64) / n;
            h -= p * p.log2();
        }
    }
    h
}

/// Exact discrete mutual information `(MI_raw, MI_bc)` in bits with Miller-Madow bias correction:
/// `MI_bc = clamp(MI_raw + (K_X + K_Y - K_{XY} - 1) / (2 * n * ln 2), 0.0, log2(min(K_X, K_Y)))`.
/// Note: when `Y` is constant (`K_Y = 1`), `MI_raw = 0` and `K_X + 1 - K_X - 1 = 0`, so `MI_bc = 0.0`.
pub fn discrete_mi_mm_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let n = xs.len() as f64;
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    let mut cxy = vec![0usize; nx * ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        cx[x] += 1;
        cy[y] += 1;
        cxy[x * ny + y] += 1;
    }
    let mut mi_raw = 0.0;
    let mut kx = 0usize;
    let mut ky = 0usize;
    let mut kxy = 0usize;
    for &c in &cx {
        if c > 0 {
            kx += 1;
        }
    }
    for &c in &cy {
        if c > 0 {
            ky += 1;
        }
    }
    for i in 0..nx {
        if cx[i] == 0 {
            continue;
        }
        let px = (cx[i] as f64) / n;
        for j in 0..ny {
            let c = cxy[i * ny + j];
            if c > 0 {
                kxy += 1;
                let pxy = (c as f64) / n;
                let py = (cy[j] as f64) / n;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    if mi_raw < 0.0 {
        mi_raw = 0.0;
    }
    let corr = ((kx as isize) + (ky as isize) - (kxy as isize) - 1) as f64
        / (2.0 * n * std::f64::consts::LN_2);
    let max_mi = (kx.min(ky) as f64).log2().max(0.0);
    let mi_bc = (mi_raw + corr).clamp(0.0, max_mi);
    (mi_raw, mi_bc)
}

pub fn binary_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&b| b).count();
    let n_neg = labels.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

// ============================================================================
// Unit tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hilbert90_fp2_exact() {
        let p = 4099u64;
        let delta = find_qnr_fp(p);
        let mut rng = SplitMix64::new(12345);
        // Boundary cases u = 1 and u = -1
        for u in [Fp2::one(), Fp2::neg_one(p)] {
            assert_eq!(u.norm(delta, p), 1);
            let alpha = hilbert90_factor_fp2(u, p);
            assert!(!alpha.is_zero());
            assert_eq!(alpha.div(alpha.frob(p), delta, p).unwrap(), u);
        }
        // 500 random norm-1 elements
        for _ in 0..500 {
            let z = Fp2 {
                c0: 1 + rng.gen_range(p - 1),
                c1: rng.gen_range(p),
            };
            let u = z.div(z.frob(p), delta, p).unwrap();
            assert_eq!(u.norm(delta, p), 1);
            let alpha = hilbert90_factor_fp2(u, p);
            assert!(!alpha.is_zero());
            assert_eq!(alpha.div(alpha.frob(p), delta, p).unwrap(), u);
        }
    }

    #[test]
    fn test_kummer_2descent_homomorphism() {
        let p = 4099u64;
        let e1 = 10u64;
        let e2 = 25u64;
        let e3 = mod_neg(mod_add(e1, e2, p), p);
        let a = mod_add(
            mod_add(mod_mul(e1, e2, p), mod_mul(e2, e3, p), p),
            mod_mul(e3, e1, p),
            p,
        );
        let b = mod_neg(mod_mul(mod_mul(e1, e2, p), e3, p), p);
        let curve = CurveFp::new(p, a, b);
        assert!(curve.is_nonsingular());
        let mut rng = SplitMix64::new(777);
        let ord = curve.group_order_bsgs(&mut rng);
        assert_eq!(ord, curve.group_order_naive());
        assert_eq!(ord % 4, 0);

        for _ in 0..50 {
            let p1 = curve.sample_point(&mut rng);
            let p2 = curve.sample_point(&mut rng);
            let p3 = curve.add(p1, p2);
            let (d1, _) = kummer_delta2_fp(p1, e1, e2, e3, p);
            let (d2, _) = kummer_delta2_fp(p2, e1, e2, e3, p);
            let (d3, _) = kummer_delta2_fp(p3, e1, e2, e3, p);
            assert_eq!(d3, (d1.0 * d2.0, d1.1 * d2.1));
        }
    }

    #[test]
    fn test_kummer_3descent_homomorphism_and_boundary() {
        let p = 4111u64; // 4111 == 1 mod 3
        assert_eq!(p % 3, 1);
        let t3 = Torsion3Curve::from_params(p, 7, 19).unwrap();
        let t_pt = EcPt::Aff(t3.x_t, t3.y_t);
        assert!(t3.curve.is_on_curve(t_pt));
        assert_eq!(t3.curve.scalar_mul(t_pt, 3), EcPt::Inf);

        let mut rng = SplitMix64::new(888);
        let ord = t3.curve.group_order_bsgs(&mut rng);
        assert_eq!(ord, t3.curve.group_order_naive());
        assert_eq!(ord % 3, 0);

        // Verify boundary value delta3(T) satisfies homomorphism with random points
        let (dt, _) = t3.delta3(t_pt);
        for _ in 0..50 {
            let p1 = t3.curve.sample_point(&mut rng);
            let p2 = t3.curve.sample_point(&mut rng);
            let p3 = t3.curve.add(p1, p2);
            let (d1, _) = t3.delta3(p1);
            let (d2, _) = t3.delta3(p2);
            let (d3, _) = t3.delta3(p3);
            assert_eq!(d3, mod_mul(d1, d2, p));

            let pt_plus_t = t3.curve.add(p1, t_pt);
            let (d_pt_t, _) = t3.delta3(pt_plus_t);
            assert_eq!(d_pt_t, mod_mul(d1, dt, p));
        }
    }

    #[test]
    fn test_fp3_splitting_field_coboundary_vanishing_vs_nontrivial() {
        let mut rng = SplitMix64::new(999);
        let p = 4099u64;
        // Find a prime-order curve over F_4099
        let (curve, n) = loop {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = CurveFp::new(p, a, b);
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.group_order_bsgs(&mut rng);
            if ord > 12 && ord != p && is_prime_u64(ord) {
                break (c, ord);
            }
        };
        assert_eq!(deg_gcd_xp_minus_x(&weierstrass_cubic(curve.a, curve.b, p), p), 0);

        let ctx = Fp3Ctx::new(p, curve.a, curve.b);
        let e1 = ctx.gen_t();
        let e2 = ctx.frob(e1);
        let e3 = ctx.frob(e2);
        assert_eq!(ctx.eval_cubic(e1), ctx.zero());
        assert_eq!(ctx.eval_cubic(e2), ctx.zero());
        assert_eq!(ctx.eval_cubic(e3), ctx.zero());
        assert_ne!(e1, e2);
        assert_ne!(e2, e3);
        assert_ne!(e1, e3);

        // Non-triviality on E(F_{p^3})
        let qnr = ctx.find_qnr();
        let mut seen_pos = 0usize;
        let mut seen_neg = 0usize;
        let mut pts = Vec::new();
        while pts.len() < 40 {
            let x = Fp3 {
                c0: rng.gen_range(p),
                c1: rng.gen_range(p),
                c2: rng.gen_range(p),
            };
            let rhs = ctx.eval_cubic(x);
            if let Some(y) = ctx.sqrt(rhs, qnr) {
                let pt = EcPt3::Aff(x, y);
                assert!(ctx.is_on_curve_fp3(pt));
                let s = ctx.delta2_pt(pt, e1, e2, e3);
                if s == 1 {
                    seen_pos += 1;
                } else {
                    seen_neg += 1;
                }
                pts.push(pt);
            }
        }
        assert!(seen_pos > 0 && seen_neg > 0);
        // Check homomorphism on E(F_{p^3})
        for i in 0..10 {
            let r1 = pts[2 * i];
            let r2 = pts[2 * i + 1];
            let r3 = ctx.add_fp3(r1, r2);
            assert_eq!(
                ctx.delta2_pt(r3, e1, e2, e3),
                ctx.delta2_pt(r1, e1, e2, e3) * ctx.delta2_pt(r2, e1, e2, e3)
            );
        }

        // Exact vanishing on cold F_p-rational points
        let g = loop {
            let pt = curve.sample_point(&mut rng);
            if pt != EcPt::Inf {
                break pt;
            }
        };
        for _ in 0..100 {
            let k = 1 + rng.gen_range(n - 1);
            let q_pt = curve.scalar_mul(g, k);
            let EcPt::Aff(xq, yq) = q_pt else { unreachable!() };
            let x_l = ctx.from_fp(xq);
            assert_eq!(ctx.delta2_x(x_l, e1, e2, e3), 1);
            assert_eq!(ctx.norm(ctx.sub(x_l, e1)), mod_mul(yq, yq, p));
        }
    }

    #[test]
    fn test_pollard_rho_w16_negation_solves() {
        let mut rng = SplitMix64::new(4242);
        let p = 4099u64;
        let (curve, n) = loop {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = CurveFp::new(p, a, b);
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.group_order_bsgs(&mut rng);
            if ord > 12 && ord != p && is_prime_u64(ord) {
                break (c, ord);
            }
        };
        let g = curve.sample_point(&mut rng);
        for _ in 0..4 {
            let k = 1 + rng.gen_range(n - 1);
            let q = curve.scalar_mul(g, k);
            let res = pollard_rho_w16_negation(&curve, g, q, n, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
        }
    }

    #[test]
    fn test_crt_mod6_all_pairs() {
        for k in 0..6u64 {
            assert_eq!(crt_mod6(k % 2, k % 3), k);
        }
    }
}
