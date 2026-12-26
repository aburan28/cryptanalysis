#![forbid(unsafe_code)]

//! Wave 100A (`EXP-PBCZ-001`): Zero-dependency prime-field `F_p[x]` Berlekamp Frobenius
//! kernel (`Q - I`), Cantor-Zassenhaus equal-degree splitting, exact short-Weierstrass
//! division polynomials (`psi_m`, `phi_m`, `F_k`), Schoof `t mod ell` trace recovery,
//! cold statistical independence wall, and `W = 16` negation Pollard rho engine.

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[must_use]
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
}

/// Shared counted `F_p` arithmetic cost tracker (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpsCounter {
    #[must_use]
    pub const fn ops30(self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
#[must_use]
pub const fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
#[must_use]
pub const fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
#[must_use]
pub const fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[must_use]
pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    let mut acc = 1 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_c(acc, base, p, ops);
        }
        base = mul_mod_c(base, base, p, ops);
        exp >>= 1;
    }
    acc
}

/// Extended Euclidean modular inverse `a^{-1} mod m` (returns `None` if `gcd(a, m) != 1`).
#[must_use]
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (i128::from(m), i128::from(a % m));
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn inv_mod_c(a: u64, m: u64, ops: &mut OpsCounter) -> Option<u64> {
    ops.finv += 1;
    inv_mod(a, m)
}

#[must_use]
pub const fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Deterministic Miller-Rabin primality test for all `u64`.
#[must_use]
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

/// Legendre symbol `(a / p) in {-1, 0, +1}` for odd prime `p`.
#[must_use]
pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = pow_mod(r, (p - 1) >> 1, p);
    if e == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks square root mod odd prime `p`.
#[must_use]
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// Sample a prime of exact bit-length `bits` (`bits >= 7`).
pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 37 && is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// Univariate Polynomial Ring F_p[x]
// ============================================================================

/// Dense univariate polynomial over `F_p[x]`, stored lowest-degree first, trimmed.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    #[must_use]
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    #[must_use]
    pub fn constant(v: u64, p: u64) -> Self {
        let r = v % p;
        if r == 0 {
            Self::zero()
        } else {
            Self { c: vec![r] }
        }
    }

    #[must_use]
    pub fn one() -> Self {
        Self { c: vec![1] }
    }

    #[must_use]
    pub fn x() -> Self {
        Self { c: vec![0, 1] }
    }

    #[must_use]
    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut poly = Self { c };
        poly.trim();
        poly
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    #[must_use]
    pub fn deg(&self) -> Option<usize> {
        if self.c.is_empty() {
            None
        } else {
            Some(self.c.len() - 1)
        }
    }

    #[must_use]
    pub fn deg_usize(&self) -> usize {
        self.deg().unwrap_or(0)
    }

    #[must_use]
    pub fn lc(&self) -> u64 {
        self.c.last().copied().unwrap_or(0)
    }

    #[must_use]
    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = add_mod(mul_mod(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn eval_c(&self, x: u64, p: u64, ops: &mut OpsCounter) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = add_mod(mul_mod_c(acc, x, p, ops), coeff, p);
        }
        acc
    }

    #[must_use]
    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = add_mod(a, b, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    #[must_use]
    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = sub_mod(a, b, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    #[must_use]
    pub fn scale(&self, s: u64, p: u64) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let out: Vec<u64> = self.c.iter().map(|&v| mul_mod(v, s, p)).collect();
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn scale_c(&self, s: u64, p: u64, ops: &mut OpsCounter) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let out: Vec<u64> = self.c.iter().map(|&v| mul_mod_c(v, s, p, ops)).collect();
        let mut res = Self { c: out };
        res.trim();
        res
    }

    /// Fast exact multiplication with lazy accumulation (1 `% p` per output coeff).
    pub fn mul_c(&self, other: &Self, p: u64, ops: &mut OpsCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let na = self.c.len();
        let nb = other.c.len();
        ops.fmul += (na * nb) as u64;
        if p < (1u64 << 24) && na.min(nb) < 1024 {
            let mut acc = vec![0u64; na + nb - 1];
            for (i, &ai) in self.c.iter().enumerate() {
                if ai == 0 {
                    continue;
                }
                for (j, &bj) in other.c.iter().enumerate() {
                    acc[i + j] += ai * bj;
                }
            }
            for v in &mut acc {
                *v %= p;
            }
            let mut res = Self { c: acc };
            res.trim();
            return res;
        }
        let mut acc = vec![0u128; na + nb - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            let a128 = u128::from(ai);
            for (j, &bj) in other.c.iter().enumerate() {
                acc[i + j] += a128 * u128::from(bj);
            }
        }
        let p128 = u128::from(p);
        let out: Vec<u64> = acc.into_iter().map(|v| (v % p128) as u64).collect();
        let mut res = Self { c: out };
        res.trim();
        res
    }

    #[must_use]
    pub fn mul(&self, other: &Self, p: u64) -> Self {
        let mut dummy = OpsCounter::default();
        self.mul_c(other, p, &mut dummy)
    }

    #[must_use]
    pub fn monic_c(&self, p: u64, ops: &mut OpsCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lc();
        if lc == 1 {
            return self.clone();
        }
        let inv = inv_mod_c(lc, p, ops).expect("p is prime and lc != 0");
        self.scale_c(inv, p, ops)
    }

    #[must_use]
    pub fn monic(&self, p: u64) -> Self {
        let mut dummy = OpsCounter::default();
        self.monic_c(p, &mut dummy)
    }

    #[must_use]
    pub fn deriv(&self, p: u64) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for (i, &v) in self.c.iter().enumerate().skip(1) {
            out.push(mul_mod(v, (i as u64) % p, p));
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    /// Exact polynomial Euclidean division `self = q * rhs + r`, `deg(r) < deg(rhs)`.
    pub fn div_rem_c(&self, rhs: &Self, p: u64, ops: &mut OpsCounter) -> (Self, Self) {
        assert!(!rhs.is_zero(), "polynomial division by zero");
        let db = rhs.c.len() - 1;
        if self.c.len() <= db {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.c.clone();
        let q_len = self.c.len() - db;
        let mut q = vec![0u64; q_len];
        let inv_lc = if rhs.lc() == 1 {
            1
        } else {
            inv_mod_c(rhs.lc(), p, ops).expect("p is prime")
        };
        if p < (1u64 << 24) && q_len < 1024 {
            for i in (0..q_len).rev() {
                let lead = rem[i + db] % p;
                rem[i + db] = 0;
                if lead == 0 {
                    continue;
                }
                let factor = if inv_lc == 1 {
                    lead
                } else {
                    ops.fmul += 1;
                    (lead * inv_lc) % p
                };
                q[i] = factor;
                ops.fmul += db as u64;
                let neg_factor = p - factor;
                for j in 0..db {
                    rem[i + j] += neg_factor * rhs.c[j];
                }
            }
            for v in rem.iter_mut().take(db) {
                *v %= p;
            }
            let mut qp = Self { c: q };
            qp.trim();
            let mut rp = Self { c: rem };
            rp.trim();
            return (qp, rp);
        }
        let p128 = u128::from(p);
        for i in (0..q_len).rev() {
            let lead = rem[i + db];
            if lead == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                lead
            } else {
                mul_mod_c(lead, inv_lc, p, ops)
            };
            q[i] = factor;
            ops.fmul += db as u64;
            let f128 = u128::from(factor);
            rem[i + db] = 0;
            for j in 0..db {
                let prod = (f128 * u128::from(rhs.c[j])) % p128;
                rem[i + j] = sub_mod(rem[i + j], prod as u64, p);
            }
        }
        let mut qp = Self { c: q };
        qp.trim();
        let mut rp = Self { c: rem };
        rp.trim();
        (qp, rp)
    }

    pub fn rem_c(&self, rhs: &Self, p: u64, ops: &mut OpsCounter) -> Self {
        self.div_rem_c(rhs, p, ops).1
    }

    #[must_use]
    pub fn div_rem(&self, rhs: &Self, p: u64) -> (Self, Self) {
        let mut dummy = OpsCounter::default();
        self.div_rem_c(rhs, p, &mut dummy)
    }

    /// Monic `gcd(a, b)` in `F_p[x]`.
    pub fn gcd_c(a: &Self, b: &Self, p: u64, ops: &mut OpsCounter) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let r = x.rem_c(&y, p, ops);
            x = y;
            y = r;
        }
        x.monic_c(p, ops)
    }

    /// Extended Euclidean algorithm `(g, u, v)` with `g` monic and `u*a + v*b = g`.
    pub fn ext_gcd_c(a: &Self, b: &Self, p: u64, ops: &mut OpsCounter) -> (Self, Self, Self) {
        let (mut old_r, mut r) = (a.clone(), b.clone());
        let (mut old_s, mut s) = (Self::one(), Self::zero());
        let (mut old_t, mut t) = (Self::zero(), Self::one());
        while !r.is_zero() {
            let (q, rem) = old_r.div_rem_c(&r, p, ops);
            old_r = r;
            r = rem;
            let qs = q.mul_c(&s, p, ops);
            let ns = old_s.sub(&qs, p);
            old_s = s;
            s = ns;
            let qt = q.mul_c(&t, p, ops);
            let nt = old_t.sub(&qt, p);
            old_t = t;
            t = nt;
        }
        if old_r.is_zero() {
            return (Self::zero(), Self::zero(), Self::zero());
        }
        let inv = inv_mod_c(old_r.lc(), p, ops).expect("p is prime");
        (
            old_r.scale_c(inv, p, ops),
            old_s.scale_c(inv, p, ops),
            old_t.scale_c(inv, p, ops),
        )
    }

    #[must_use]
    pub fn is_squarefree(&self, p: u64) -> bool {
        if self.deg_usize() <= 1 {
            return !self.is_zero();
        }
        let mut ops = OpsCounter::default();
        let d = self.deriv(p);
        if d.is_zero() {
            return false;
        }
        Self::gcd_c(self, &d, p, &mut ops).deg_usize() == 0
    }

    /// Modular exponentiation `base^exp mod modulus` in `F_p[x]`.
    pub fn pow_mod_c(base: &Self, mut exp: u64, modulus: &Self, p: u64, ops: &mut OpsCounter) -> Self {
        let mut res = Self::one().rem_c(modulus, p, ops);
        let mut cur = base.rem_c(modulus, p, ops);
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul_c(&cur, p, ops).rem_c(modulus, p, ops);
            }
            exp >>= 1;
            if exp > 0 {
                cur = cur.mul_c(&cur, p, ops).rem_c(modulus, p, ops);
            }
        }
        res
    }

    /// Exact `base^{(p^deg - 1)/2} mod modulus` without bigints:
    /// `(p^deg - 1)/2 = ((p-1)/2) * (1 + p + p^2 + ... + p^{deg-1})`.
    pub fn pow_half_pm_minus_one_c(
        base: &Self,
        deg: usize,
        modulus: &Self,
        p: u64,
        ops: &mut OpsCounter,
    ) -> Self {
        let b0 = Self::pow_mod_c(base, (p - 1) >> 1, modulus, p, ops);
        let mut prod = b0.clone();
        let mut cur = b0;
        for _ in 1..deg {
            cur = Self::pow_mod_c(&cur, p, modulus, p, ops);
            prod = prod.mul_c(&cur, p, ops).rem_c(modulus, p, ops);
        }
        prod
    }
}

/// Fast specialized `deg(gcd(f, x^p - x))` and linear-factor extraction for monic `f` of degree `d`.
/// Returns `(g1 = gcd(f, x^p - x), roots_if_requested)`.
pub fn linear_split_gcd_c(f: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    let f_monic = f.monic_c(p, ops);
    if f_monic.deg_usize() == 0 {
        return Poly::one();
    }
    let xp = Poly::pow_mod_c(&Poly::x(), p, &f_monic, p, ops);
    let xp_minus_x = xp.sub(&Poly::x(), p);
    Poly::gcd_c(&f_monic, &xp_minus_x, p, ops)
}

/// Berlekamp Frobenius matrix `Q - I` rank and nullity `dim ker(Q - I)` over `F_p`.
/// For squarefree `f` of degree `d`, `dim ker(Q - I)` equals the exact number of irreducible factors.
pub fn berlekamp_kernel_dim_c(f: &Poly, p: u64, ops: &mut OpsCounter) -> (usize, usize) {
    let f_m = f.monic_c(p, ops);
    let d = f_m.deg_usize();
    if d == 0 {
        return (0, 0);
    }
    let xp = Poly::pow_mod_c(&Poly::x(), p, &f_m, p, ops);
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(d);
    let mut cur = Poly::one();
    for i in 0..d {
        let mut row = vec![0u64; d];
        for (j, &val) in cur.c.iter().enumerate() {
            if j < d {
                row[j] = val;
            }
        }
        row[i] = sub_mod(row[i], 1, p);
        rows.push(row);
        if i + 1 < d {
            cur = cur.mul_c(&xp, p, ops).rem_c(&f_m, p, ops);
        }
    }

    // Exact Gaussian elimination over F_p to compute rank(Q - I).
    let mut rank = 0usize;
    for col in 0..d {
        let mut pivot = None;
        for (r, row) in rows.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(piv_row) = pivot else {
            continue;
        };
        rows.swap(rank, piv_row);
        let inv = inv_mod_c(rows[rank][col], p, ops).expect("pivot nonzero");
        for val in &mut rows[rank][col..d] {
            *val = mul_mod_c(*val, inv, p, ops);
        }
        let piv_slice = rows[rank].clone();
        for (r, row) in rows.iter_mut().enumerate() {
            if r == rank || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            for c_idx in col..d {
                let prod = mul_mod_c(factor, piv_slice[c_idx], p, ops);
                row[c_idx] = sub_mod(row[c_idx], prod, p);
            }
        }
        rank += 1;
    }
    let nullity = d - rank;
    (rank, nullity)
}

/// Cantor-Zassenhaus Equal-Degree Factorization (EDF): splits monic `g` consisting of
/// distinct irreducible factors of degree `deg` into all its irreducible factors.
pub fn cz_equal_degree_split_c(
    g: &Poly,
    deg: usize,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpsCounter,
) -> Vec<Poly> {
    let mut out = Vec::new();
    let mut stack = vec![g.monic_c(p, ops)];
    while let Some(u) = stack.pop() {
        let du = u.deg_usize();
        if du == 0 {
            continue;
        }
        if du == deg {
            out.push(u);
            continue;
        }
        // Sample random polynomial a of degree < du (for deg == 1, linear x + r suffices).
        let a = if deg == 1 {
            let r = rng.gen_range(p);
            Poly::from_coeffs(vec![r, 1], p)
        } else {
            let adeg = 1 + (rng.gen_range((du - 1) as u64) as usize);
            let mut coeffs = Vec::with_capacity(adeg + 1);
            for _ in 0..adeg {
                coeffs.push(rng.gen_range(p));
            }
            coeffs.push(1 + rng.gen_range(p - 1));
            Poly::from_coeffs(coeffs, p)
        };
        let g1 = Poly::gcd_c(&u, &a, p, ops);
        if g1.deg_usize() > 0 && g1.deg_usize() < du {
            let (q, rem) = u.div_rem_c(&g1, p, ops);
            debug_assert!(rem.is_zero());
            stack.push(g1);
            stack.push(q.monic_c(p, ops));
            continue;
        }
        let b = Poly::pow_half_pm_minus_one_c(&a, deg, &u, p, ops).sub(&Poly::one(), p);
        let g2 = Poly::gcd_c(&u, &b, p, ops);
        if g2.deg_usize() > 0 && g2.deg_usize() < du {
            let (q, rem) = u.div_rem_c(&g2, p, ops);
            debug_assert!(rem.is_zero());
            stack.push(g2);
            stack.push(q.monic_c(p, ops));
        } else {
            stack.push(u);
        }
    }
    out.sort();
    out
}

/// Complete Cantor-Zassenhaus factorization (DDF + EDF) of a monic squarefree polynomial in `F_p[x]`.
pub fn cz_factor_squarefree_c(
    f: &Poly,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpsCounter,
) -> Vec<Poly> {
    let mut f_rem = f.monic_c(p, ops);
    let mut factors = Vec::new();
    let mut h = Poly::x();
    let mut deg = 1usize;
    while f_rem.deg_usize() >= 2 * deg {
        h = Poly::pow_mod_c(&h, p, &f_rem, p, ops);
        let h_minus_x = h.sub(&Poly::x(), p);
        let g = Poly::gcd_c(&f_rem, &h_minus_x, p, ops);
        if g.deg_usize() > 0 {
            let split = cz_equal_degree_split_c(&g, deg, p, rng, ops);
            factors.extend(split);
            let (q, rem) = f_rem.div_rem_c(&g, p, ops);
            debug_assert!(rem.is_zero());
            f_rem = q.monic_c(p, ops);
            if !f_rem.is_zero() && f_rem.deg_usize() > 0 {
                h = h.rem_c(&f_rem, p, ops);
            }
        }
        deg += 1;
    }
    if f_rem.deg_usize() > 0 {
        factors.push(f_rem);
    }
    factors.sort();
    factors
}

/// Extract all distinct `F_p`-rational roots of `f` via `gcd(f, x^p - x)` + Cantor-Zassenhaus EDF.
/// Returns `(deg_gcd, sorted_roots)`.
pub fn extract_fp_roots_c(
    f: &Poly,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpsCounter,
) -> (usize, Vec<u64>) {
    let g1 = linear_split_gcd_c(f, p, ops);
    let d1 = g1.deg_usize();
    if d1 == 0 {
        return (0, Vec::new());
    }
    if d1 == 1 {
        let root = sub_mod(0, g1.c[0], p);
        return (1, vec![root]);
    }
    let lin_factors = cz_equal_degree_split_c(&g1, 1, p, rng, ops);
    let mut roots: Vec<u64> = lin_factors
        .into_iter()
        .map(|lf| sub_mod(0, lf.c[0], p))
        .collect();
    roots.sort_unstable();
    (d1, roots)
}

// ============================================================================
// Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: EcPoint,
}

impl Curve {
    #[must_use]
    pub fn rhs_x(p: u64, a: u64, b: u64, x: u64) -> u64 {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let ax = mul_mod(a, x, p);
        add_mod(add_mod(x3, ax, p), b, p)
    }

    #[must_use]
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        disc != 0
    }

    #[must_use]
    pub fn on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                x < self.p
                    && y < self.p
                    && mul_mod(y, y, self.p) == Self::rhs_x(self.p, self.a, self.b, x)
            }
        }
    }

    #[must_use]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    #[must_use]
    pub fn add_raw(p: u64, a: u64, p1: EcPoint, p2: EcPoint, ops: &mut OpsCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(mul_mod_c(3, mul_mod_c(x1, x1, p, ops), p, ops), a, p);
                    let den = add_mod(y1, y1, p);
                    let Some(inv) = inv_mod_c(den, p, ops) else {
                        return EcPoint::Inf;
                    };
                    let lam = mul_mod_c(num, inv, p, ops);
                    let x3 = sub_mod(mul_mod_c(lam, lam, p, ops), add_mod(x1, x2, p), p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, ops), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let Some(inv) = inv_mod_c(den, p, ops) else {
                        return EcPoint::Inf;
                    };
                    let lam = mul_mod_c(num, inv, p, ops);
                    let x3 = sub_mod(mul_mod_c(lam, lam, p, ops), add_mod(x1, x2, p), p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, ops), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    #[must_use]
    pub fn add_c(&self, p1: EcPoint, p2: EcPoint, ops: &mut OpsCounter) -> EcPoint {
        Self::add_raw(self.p, self.a, p1, p2, ops)
    }

    #[must_use]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut dummy = OpsCounter::default();
        self.add_c(p1, p2, &mut dummy)
    }

    #[must_use]
    pub fn mul_raw(p: u64, a: u64, mut pt: EcPoint, mut k: u64, ops: &mut OpsCounter) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = Self::add_raw(p, a, acc, pt, ops);
            }
            k >>= 1;
            if k > 0 {
                pt = Self::add_raw(p, a, pt, pt, ops);
            }
        }
        acc
    }

    #[must_use]
    pub fn mul_c(&self, pt: EcPoint, k: u64, ops: &mut OpsCounter) -> EcPoint {
        Self::mul_raw(self.p, self.a, pt, k, ops)
    }

    #[must_use]
    pub fn mul(&self, pt: EcPoint, k: u64) -> EcPoint {
        let mut dummy = OpsCounter::default();
        self.mul_c(pt, k, &mut dummy)
    }

    /// Exact point count via Hasse-interval BSGS (or exhaustive for `p <= 2000`), returning
    /// `Some(order)` iff `#E(F_p)` is prime (valid for all `p >= 101`).
    #[must_use]
    pub fn prime_order_exact(p: u64, a: u64, b: u64, g: EcPoint) -> Option<u64> {
        if p <= 2000 {
            let mut cnt = 1u64; // point at infinity
            for x in 0..p {
                let rhs = Self::rhs_x(p, a, b, x);
                match legendre(rhs, p) {
                    0 => cnt += 1,
                    1 => cnt += 2,
                    _ => {}
                }
            }
            if is_prime_u64(cnt) {
                return Some(cnt);
            }
            return None;
        }
        // Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
        let mut ops = OpsCounter::default();
        let hasse_rad = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
        let lo = (p + 1).saturating_sub(hasse_rad);
        let hi = p + 1 + hasse_rad;
        let span = hi - lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64).max(2);

        // Baby steps: j*g for j in 0..m
        let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = Self::add_raw(p, a, cur, g, &mut ops);
        }
        let mg = cur; // m*g
        let neg_mg = match mg {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, if y == 0 { 0 } else { p - y }),
        };

        // Giant steps starting at lo*g: lo*g + i*(m*g) == -(j*g) => (lo + i*m + j)*g == Inf
        // Better: search (lo + i*m)*g == (-j)*g, i.e. -(lo + i*m)*g in table.
        let mut gamma = Self::mul_raw(p, a, g, lo, &mut ops);
        let steps = span / m + 2;
        let mut found: Option<u64> = None;
        for i in 0..=steps {
            let neg_gamma = match gamma {
                EcPoint::Inf => EcPoint::Inf,
                EcPoint::Affine(x, y) => EcPoint::Affine(x, if y == 0 { 0 } else { p - y }),
            };
            if let Some(&j) = table.get(&neg_gamma) {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi && Self::mul_raw(p, a, g, cand, &mut ops) == EcPoint::Inf
                {
                    if found.is_some() {
                        // Multiple candidates in Hasse interval => order < 4*sqrt(p) => not prime order
                        return None;
                    }
                    found = Some(cand);
                }
            }
            gamma = Self::add_raw(p, a, gamma, mg, &mut ops);
            let _ = neg_mg;
        }
        let n = found?;
        if n > 4 * hasse_rad && is_prime_u64(n) {
            Some(n)
        } else {
            None
        }
    }

    /// Deterministically sample a non-singular prime-order curve over `F_p` with `j not in {0, 1728}`.
    pub fn sample_prime_order_on_p(p: u64, rng: &mut SplitMix64) -> Option<Self> {
        for _ in 0..2500 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Self::is_nonsingular(p, a, b) {
                continue;
            }
            // Find an affine point with y != 0
            let mut g_opt = None;
            for _ in 0..32 {
                let x = rng.gen_range(p);
                let rhs = Self::rhs_x(p, a, b, x);
                if rhs != 0
                    && let Some(y) = sqrt_mod(rhs, p)
                {
                    g_opt = Some(EcPoint::Affine(x, y));
                    break;
                }
            }
            let Some(g) = g_opt else {
                continue;
            };
            if let Some(order) = Self::prime_order_exact(p, a, b, g)
                && order != p
            {
                return Some(Self {
                    p,
                    a,
                    b,
                    order,
                    generator: g,
                });
            }
        }
        None
    }

    /// Sample a prime-order curve with exact `p` bit-length `bits`.
    pub fn sample_prime_order_bits(bits: u32, rng: &mut SplitMix64) -> Self {
        loop {
            let p = sample_prime_bits(bits, rng);
            if let Some(c) = Self::sample_prime_order_on_p(p, rng) {
                return c;
            }
        }
    }
}

// ============================================================================
// Exact Division Polynomials psi_m, psi_m^2, phi_m, F_k
// ============================================================================

/// Table of reduced univariate division polynomials `f_m(x) in F_p[x]` up to `max_m`,
/// where `psi_m(x, y) = f_m(x)` (odd `m`) and `psi_m(x, y) = 2 y f_m(x)` (even `m`).
#[derive(Clone, Debug)]
pub struct DivPolyTable {
    pub p: u64,
    pub f_curve: Poly,   // x^3 + a x + b
    pub four_f: Poly,    // 4 (x^3 + a x + b)
    pub sixteen_f2: Poly, // (4 f)^2
    pub f: Vec<Poly>,
}

impl DivPolyTable {
    pub fn build(curve: &Curve, max_m: usize, ops: &mut OpsCounter) -> Self {
        let p = curve.p;
        let a = curve.a;
        let b = curve.b;
        let f_curve = Poly::from_coeffs(vec![b, a, 0, 1], p);
        let four_f = f_curve.scale_c(4 % p, p, ops);
        let sixteen_f2 = four_f.mul_c(&four_f, p, ops);

        let sz = max_m.max(4) + 2;
        let mut f = vec![Poly::zero(); sz];
        f[0] = Poly::zero();
        f[1] = Poly::one();
        f[2] = Poly::one();

        // f_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
        let a2 = mul_mod_c(a, a, p, ops);
        let c0_3 = sub_mod(0, a2, p);
        let c1_3 = mul_mod_c(12 % p, b, p, ops);
        let c2_3 = mul_mod_c(6 % p, a, p, ops);
        f[3] = Poly::from_coeffs(vec![c0_3, c1_3, c2_3, 0, 3 % p], p);

        // f_4 = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2
        let a3 = mul_mod_c(a2, a, p, ops);
        let b2 = mul_mod_c(b, b, p, ops);
        let ab = mul_mod_c(a, b, p, ops);
        let c0_4 = sub_mod(
            0,
            add_mod(mul_mod_c(2, a3, p, ops), mul_mod_c(16 % p, b2, p, ops), p),
            p,
        );
        let c1_4 = sub_mod(0, mul_mod_c(8 % p, ab, p, ops), p);
        let c2_4 = sub_mod(0, mul_mod_c(10 % p, a2, p, ops), p);
        let c3_4 = mul_mod_c(40 % p, b, p, ops);
        let c4_4 = mul_mod_c(10 % p, a, p, ops);
        f[4] = Poly::from_coeffs(vec![c0_4, c1_4, c2_4, c3_4, c4_4, 0, 2 % p], p);

        for n in 5..sz {
            if (n & 1) == 1 {
                let m = n >> 1;
                let fm2 = f[m].mul_c(&f[m], p, ops);
                let fm3 = fm2.mul_c(&f[m], p, ops);
                let fp1_2 = f[m + 1].mul_c(&f[m + 1], p, ops);
                let fp1_3 = fp1_2.mul_c(&f[m + 1], p, ops);
                let t1 = f[m + 2].mul_c(&fm3, p, ops);
                let t2 = f[m - 1].mul_c(&fp1_3, p, ops);
                if (m & 1) == 1 {
                    let t2_scaled = sixteen_f2.mul_c(&t2, p, ops);
                    f[n] = t1.sub(&t2_scaled, p);
                } else {
                    let t1_scaled = sixteen_f2.mul_c(&t1, p, ops);
                    f[n] = t1_scaled.sub(&t2, p);
                }
            } else {
                let m = n >> 1;
                let fm1_2 = f[m - 1].mul_c(&f[m - 1], p, ops);
                let fp1_2 = f[m + 1].mul_c(&f[m + 1], p, ops);
                let t1 = f[m + 2].mul_c(&fm1_2, p, ops);
                let t2 = f[m - 2].mul_c(&fp1_2, p, ops);
                let diff = t1.sub(&t2, p);
                f[n] = f[m].mul_c(&diff, p, ops);
            }
        }
        Self {
            p,
            f_curve,
            four_f,
            sixteen_f2,
            f,
        }
    }

    /// Univariate `psi_m^2(x)` of exact degree `m^2 - 1`.
    pub fn psi_sq(&self, m: usize, ops: &mut OpsCounter) -> Poly {
        let sq = self.f[m].mul_c(&self.f[m], self.p, ops);
        if (m & 1) == 1 {
            sq
        } else {
            self.four_f.mul_c(&sq, self.p, ops)
        }
    }

    /// Monic univariate `phi_m(x)` of exact degree `m^2`.
    pub fn phi(&self, m: usize, ops: &mut OpsCounter) -> Poly {
        let psi2 = self.psi_sq(m, ops);
        let x_psi2 = Poly::x().mul_c(&psi2, self.p, ops);
        let prod = self.f[m - 1].mul_c(&self.f[m + 1], self.p, ops);
        let sub_term = if (m & 1) == 1 {
            self.four_f.mul_c(&prod, self.p, ops)
        } else {
            prod
        };
        x_psi2.sub(&sub_term, self.p)
    }

    /// Division-polynomial root equation `F_m(x) = phi_m(x) - x_q * psi_m^2(x)` (exact deg `m^2`).
    pub fn fk_poly(&self, m: usize, x_q: u64, ops: &mut OpsCounter) -> Poly {
        let phi_m = self.phi(m, ops);
        let psi2_m = self.psi_sq(m, ops);
        phi_m.sub(&psi2_m.scale_c(x_q, self.p, ops), self.p)
    }
}

// ============================================================================
// Schoof Trace t mod ell over F_p[x] / (h(x)) where h | psi_ell is irreducible
// ============================================================================

/// Curve point `(X, C * y)` over `K = F_p[x]/(h(x))`, `y^2 = f_curve(x)`.
#[derive(Clone, Debug, PartialEq, Eq)]
enum ExtPoint {
    Inf,
    Aff(Poly, Poly),
}

fn ext_inv(a: &Poly, h: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    let (g, u, _) = Poly::ext_gcd_c(a, h, p, ops);
    assert_eq!(g.deg_usize(), 0, "h must be irreducible and a != 0 mod h");
    u.rem_c(h, p, ops)
}

fn ext_add(
    p1: &ExtPoint,
    p2: &ExtPoint,
    curve: &Curve,
    f_curve_mod_h: &Poly,
    h: &Poly,
    ops: &mut OpsCounter,
) -> ExtPoint {
    let p = curve.p;
    match (p1, p2) {
        (ExtPoint::Inf, q) | (q, ExtPoint::Inf) => q.clone(),
        (ExtPoint::Aff(x1, c1), ExtPoint::Aff(x2, c2)) => {
            if x1 == x2 {
                if c1.add(c2, p).is_zero() {
                    return ExtPoint::Inf;
                }
                // Doubling: L = (3 x1^2 + a) / (2 c1 f)
                let x1_sq = x1.mul_c(x1, p, ops).rem_c(h, p, ops);
                let num = x1_sq
                    .scale_c(3 % p, p, ops)
                    .add(&Poly::constant(curve.a, p), p)
                    .rem_c(h, p, ops);
                let den = c1
                    .scale_c(2 % p, p, ops)
                    .mul_c(f_curve_mod_h, p, ops)
                    .rem_c(h, p, ops);
                let inv = ext_inv(&den, h, p, ops);
                let lam = num.mul_c(&inv, p, ops).rem_c(h, p, ops);
                let lam2_f = lam
                    .mul_c(&lam, p, ops)
                    .rem_c(h, p, ops)
                    .mul_c(f_curve_mod_h, p, ops)
                    .rem_c(h, p, ops);
                let x3 = lam2_f.sub(&x1.add(x2, p), p).rem_c(h, p, ops);
                let c3 = lam
                    .mul_c(&x1.sub(&x3, p), p, ops)
                    .rem_c(h, p, ops)
                    .sub(c1, p)
                    .rem_c(h, p, ops);
                ExtPoint::Aff(x3, c3)
            } else {
                // Addition: L = (c2 - c1) / (x2 - x1)
                let num = c2.sub(c1, p).rem_c(h, p, ops);
                let den = x2.sub(x1, p).rem_c(h, p, ops);
                let inv = ext_inv(&den, h, p, ops);
                let lam = num.mul_c(&inv, p, ops).rem_c(h, p, ops);
                let lam2_f = lam
                    .mul_c(&lam, p, ops)
                    .rem_c(h, p, ops)
                    .mul_c(f_curve_mod_h, p, ops)
                    .rem_c(h, p, ops);
                let x3 = lam2_f.sub(&x1.add(x2, p), p).rem_c(h, p, ops);
                let c3 = lam
                    .mul_c(&x1.sub(&x3, p), p, ops)
                    .rem_c(h, p, ops)
                    .sub(c1, p)
                    .rem_c(h, p, ops);
                ExtPoint::Aff(x3, c3)
            }
        }
    }
}

fn ext_mul(
    pt: &ExtPoint,
    mut k: u64,
    curve: &Curve,
    f_curve_mod_h: &Poly,
    h: &Poly,
    ops: &mut OpsCounter,
) -> ExtPoint {
    let mut acc = ExtPoint::Inf;
    let mut cur = pt.clone();
    while k > 0 {
        if (k & 1) == 1 {
            acc = ext_add(&acc, &cur, curve, f_curve_mod_h, h, ops);
        }
        k >>= 1;
        if k > 0 {
            cur = ext_add(&cur, &cur, curve, f_curve_mod_h, h, ops);
        }
    }
    acc
}

/// Compute exact Frobenius trace `t mod ell` using an irreducible factor `h | psi_ell`
/// obtained from Berlekamp/Cantor-Zassenhaus factorization!
pub fn schoof_trace_mod_ell_c(
    curve: &Curve,
    ell: usize,
    h_irred: &Poly,
    ops: &mut OpsCounter,
) -> u64 {
    let p = curve.p;
    let h = h_irred.monic_c(p, ops);
    let f_curve = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    let f_mod_h = f_curve.rem_c(&h, p, ops);

    let x_mod_h = Poly::x().rem_c(&h, p, ops);
    let xp = Poly::pow_mod_c(&x_mod_h, p, &h, p, ops);
    let xp2 = Poly::pow_mod_c(&xp, p, &h, p, ops);

    let y1 = Poly::pow_mod_c(&f_mod_h, (p - 1) >> 1, &h, p, ops);
    let y1_p = Poly::pow_mod_c(&y1, p, &h, p, ops);
    let y2 = y1.mul_c(&y1_p, p, ops).rem_c(&h, p, ops);

    let pt = ExtPoint::Aff(x_mod_h, Poly::one().rem_c(&h, p, ops));
    let pi_pt = ExtPoint::Aff(xp, y1);
    let pi2_pt = ExtPoint::Aff(xp2, y2);

    let p_bar = p % (ell as u64);
    let p_bar_pt = ext_mul(&pt, p_bar, curve, &f_mod_h, &h, ops);
    let lhs = ext_add(&pi2_pt, &p_bar_pt, curve, &f_mod_h, &h, ops);

    let mut rhs = ExtPoint::Inf;
    for tau in 0..(ell as u64) {
        if lhs == rhs {
            return tau;
        }
        rhs = ext_add(&rhs, &pi_pt, curve, &f_mod_h, &h, ops);
    }
    unreachable!("Schoof trace must match unique tau in 0..ell")
}

// ============================================================================
// Solvers: W = 16 Negation Pollard Rho & Live Division-Polynomial Sequential k-Scan
// ============================================================================

/// `W = 16` negation Pollard rho solver on prime-order `E(F_p)` with `O(1)` working memory.
/// Uses `12` adding steps (`2`-cycle-free Wiener-Zuccherato escape) + `4` doubling steps
/// (eliminating short fruitless negation cycles).
/// Returns `(k_rec, walk_ops, steps, restarts, peak_bytes)`.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    q: EcPoint,
    seed: u64,
) -> (u64, OpsCounter, u64, u64, usize) {
    const W: usize = 16;
    const N_ADD: usize = 12;
    let p = curve.p;
    let n = curve.order;
    let mut walk_ops = OpsCounter::default();
    let mut setup_ops = OpsCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    // Constant O(1) memory: 12 adding-table entries * (EcPoint + a + b) + 2 walk states
    let peak_bytes = N_ADD * 32 + 128;

    loop {
        let mut r_pts = [EcPoint::Inf; N_ADD];
        let mut r_a = [0u64; N_ADD];
        let mut r_b = [0u64; N_ADD];
        for i in 0..N_ADD {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            let pa = curve.mul_c(curve.generator, a, &mut setup_ops);
            let pb = curve.mul_c(q, b, &mut setup_ops);
            r_pts[i] = curve.add_c(pa, pb, &mut setup_ops);
            r_a[i] = a;
            r_b[i] = b;
        }
        let mix_salt = rng.next_u64();

        let canon = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            match pt {
                EcPoint::Inf => (EcPoint::Inf, a, b),
                EcPoint::Affine(x, y) => {
                    if y > p - y {
                        let na = if a == 0 { 0 } else { n - a };
                        let nb = if b == 0 { 0 } else { n - b };
                        (EcPoint::Affine(x, p - y), na, nb)
                    } else {
                        (EcPoint::Affine(x, y), a, b)
                    }
                }
            }
        };

        let partition = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, _) => {
                    let h = x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ mix_salt;
                    ((h >> 32) as usize) & (W - 1)
                }
            }
        };

        // Teske W=16 negation walk: partitions 0..12 add R_w (with 2-cycle escape to 2*P),
        // partitions 12..16 double 2*P (breaking fruitless 4-cycles). Pure memoryless map.
        let step = |pt: EcPoint, a: u64, b: u64, ops: &mut OpsCounter| -> (EcPoint, u64, u64) {
            let w = partition(pt);
            if w < N_ADD {
                let np = curve.add_c(pt, r_pts[w], ops);
                let flipped = matches!(np, EcPoint::Affine(_, y) if y > p - y);
                let na = add_mod(a, r_a[w], n);
                let nb = add_mod(b, r_b[w], n);
                let (cp, ca, cb) = canon(np, na, nb);
                if !(flipped && partition(cp) == w) {
                    return (cp, ca, cb);
                }
            }
            let dp = curve.add_c(pt, pt, ops);
            canon(dp, add_mod(a, a, n), add_mod(b, b, n))
        };

        let start_idx = (rng.next_u64() as usize) % N_ADD;
        let (mut tort_p, mut tort_a, mut tort_b) =
            canon(r_pts[start_idx], r_a[start_idx], r_b[start_idx]);
        let (mut hare_p, mut hare_a, mut hare_b) = step(tort_p, tort_a, tort_b, &mut walk_ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps_restart = (16.0 * (n as f64).sqrt()).ceil() as u64 + 64;
        let mut run_steps = 1u64;

        while tort_p != hare_p && run_steps < max_steps_restart {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            (hare_p, hare_a, hare_b) = step(hare_p, hare_a, hare_b, &mut walk_ops);
            lam += 1;
            total_steps += 1;
            run_steps += 1;
        }

        if tort_p == hare_p {
            let candidates = [
                (sub_mod(tort_a, hare_a, n), sub_mod(hare_b, tort_b, n)),
                (add_mod(tort_a, hare_a, n), sub_mod(0, add_mod(tort_b, hare_b, n), n)),
            ];
            for (da, db) in candidates {
                if db != 0
                    && let Some(inv_db) = inv_mod(db, n)
                {
                    let k_cand = mul_mod(da, inv_db, n);
                    if curve.mul(curve.generator, k_cand) == q {
                        return (k_cand, walk_ops, total_steps, restarts, peak_bytes);
                    }
                }
            }
        }
        restarts += 1;
    }
}

/// Live exact sequential `k`-scan via scalar division-polynomial evaluation at `x(G)`:
/// evaluates `f_m(x(G)) mod p` for `m = 1, 2, ...` in `O(1)` ops/step and checks
/// `phi_m(x(G)) == x(Q) * psi_m^2(x(G)) mod p`, returning exact verified `k_rec`.
/// Also computes the exact polynomial-level degree sum `sum_{m=1}^{m_stop} m^2` and
/// `sum_{m=1}^{m_stop} m^4 * log2(p)`.
pub fn divpoly_seq_k_scan(
    curve: &Curve,
    q: EcPoint,
) -> (u64, OpsCounter, u64, u128) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let EcPoint::Affine(xg, _) = curve.generator else {
        unreachable!("generator is affine");
    };
    let EcPoint::Affine(xq, _) = q else {
        unreachable!("target Q is affine");
    };

    let mut ops = OpsCounter::default();
    let f_val = Curve::rhs_x(p, a, b, xg);
    let four_f = mul_mod_c(4 % p, f_val, p, &mut ops);
    let sixteen_f2 = mul_mod_c(four_f, four_f, p, &mut ops);

    let xg2 = mul_mod_c(xg, xg, p, &mut ops);
    let xg3 = mul_mod_c(xg2, xg, p, &mut ops);
    let xg4 = mul_mod_c(xg2, xg2, p, &mut ops);
    let xg6 = mul_mod_c(xg4, xg2, p, &mut ops);
    let a2 = mul_mod_c(a, a, p, &mut ops);
    let a3 = mul_mod_c(a2, a, p, &mut ops);
    let b2 = mul_mod_c(b, b, p, &mut ops);
    let ab = mul_mod_c(a, b, p, &mut ops);

    // f_3(xg) = 3 xg^4 + 6 a xg^2 + 12 b xg - a^2
    let f3 = sub_mod(
        add_mod(
            add_mod(
                mul_mod_c(3 % p, xg4, p, &mut ops),
                mul_mod_c(mul_mod_c(6 % p, a, p, &mut ops), xg2, p, &mut ops),
                p,
            ),
            mul_mod_c(mul_mod_c(12 % p, b, p, &mut ops), xg, p, &mut ops),
            p,
        ),
        a2,
        p,
    );
    // f_4(xg) = 2 xg^6 + 10 a xg^4 + 40 b xg^3 - 10 a^2 xg^2 - 8 a b xg - 2 a^3 - 16 b^2
    let pos4 = add_mod(
        add_mod(
            mul_mod_c(2 % p, xg6, p, &mut ops),
            mul_mod_c(mul_mod_c(10 % p, a, p, &mut ops), xg4, p, &mut ops),
            p,
        ),
        mul_mod_c(mul_mod_c(40 % p, b, p, &mut ops), xg3, p, &mut ops),
        p,
    );
    let neg4 = add_mod(
        add_mod(
            mul_mod_c(mul_mod_c(10 % p, a2, p, &mut ops), xg2, p, &mut ops),
            mul_mod_c(mul_mod_c(8 % p, ab, p, &mut ops), xg, p, &mut ops),
            p,
        ),
        add_mod(
            mul_mod_c(2 % p, a3, p, &mut ops),
            mul_mod_c(16 % p, b2, p, &mut ops),
            p,
        ),
        p,
    );
    let f4 = sub_mod(pos4, neg4, p);

    let max_m = (curve.order as usize) / 2 + 2;
    let mut fv: Vec<u64> = Vec::with_capacity(max_m + 3);
    fv.push(0);
    fv.push(1);
    fv.push(1);
    fv.push(f3);
    fv.push(f4);

    let ensure_to = |target: usize, fv: &mut Vec<u64>, ops: &mut OpsCounter| {
        while fv.len() <= target {
            let n = fv.len();
            if (n & 1) == 1 {
                let m = n >> 1;
                let fm = fv[m];
                let fp1 = fv[m + 1];
                let fm3 = mul_mod_c(mul_mod_c(fm, fm, p, ops), fm, p, ops);
                let fp1_3 = mul_mod_c(mul_mod_c(fp1, fp1, p, ops), fp1, p, ops);
                let t1 = mul_mod_c(fv[m + 2], fm3, p, ops);
                let t2 = mul_mod_c(fv[m - 1], fp1_3, p, ops);
                let val = if (m & 1) == 1 {
                    sub_mod(t1, mul_mod_c(sixteen_f2, t2, p, ops), p)
                } else {
                    sub_mod(mul_mod_c(sixteen_f2, t1, p, ops), t2, p)
                };
                fv.push(val);
            } else {
                let m = n >> 1;
                let fm1_2 = mul_mod_c(fv[m - 1], fv[m - 1], p, ops);
                let fp1_2 = mul_mod_c(fv[m + 1], fv[m + 1], p, ops);
                let t1 = mul_mod_c(fv[m + 2], fm1_2, p, ops);
                let t2 = mul_mod_c(fv[m - 2], fp1_2, p, ops);
                let val = mul_mod_c(fv[m], sub_mod(t1, t2, p), p, ops);
                fv.push(val);
            }
        }
    };

    let mut poly_deg_sum = 0u128;
    for m in 1..=max_m {
        ensure_to(m + 1, &mut fv, &mut ops);
        let mu = m as u128;
        poly_deg_sum += mu * mu;

        let fm_sq = mul_mod_c(fv[m], fv[m], p, &mut ops);
        let psi_sq = if (m & 1) == 1 {
            fm_sq
        } else {
            mul_mod_c(four_f, fm_sq, p, &mut ops)
        };
        let x_psi_sq = mul_mod_c(xg, psi_sq, p, &mut ops);
        let prod = mul_mod_c(fv[m - 1], fv[m + 1], p, &mut ops);
        let sub_term = if (m & 1) == 1 {
            mul_mod_c(four_f, prod, p, &mut ops)
        } else {
            prod
        };
        let phi_m = sub_mod(x_psi_sq, sub_term, p);
        let rhs = mul_mod_c(xq, psi_sq, p, &mut ops);
        if phi_m == rhs {
            let k1 = m as u64;
            if curve.mul(curve.generator, k1) == q {
                return (k1, ops, k1, poly_deg_sum);
            }
            let k2 = curve.order - k1;
            if curve.mul(curve.generator, k2) == q {
                return (k2, ops, k1, poly_deg_sum);
            }
        }
    }
    unreachable!("sequential k-scan must find k or N-k in 1..=N/2")
}

// ============================================================================
// Statistics Helpers: OLS, ROC AUC, Miller-Madow MI_bc, Pearson Z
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

#[must_use]
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        rss += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 0.0 };
    let df = (n - 2) as f64;
    let se = if sxx > 0.0 {
        (rss / (df * sxx)).sqrt()
    } else {
        0.0
    };
    // Exact 97.5% t-critical values for common df, normal approx for large df
    let t_crit = match n - 2 {
        14 => 2.1448,
        26 => 2.0555,
        46 => 2.0129,
        _ => 1.96 + 2.37 / df,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - t_crit * se,
        ci_high: slope + t_crit * se,
        n,
    }
}

/// ROC AUC for predicting binary label `y in {0, 1}` from real-valued score `s`.
#[must_use]
pub fn roc_auc(scores: &[u64], labels: &[u8]) -> (f64, f64) {
    let mut pairs: Vec<(u64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, l) in &pairs {
        if l == 1 {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return (0.5, 0.0);
    }
    // Mann-Whitney U with exact tie averaging
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_group = pairs[i..j].iter().filter(|&&(_, l)| l == 1).count();
        rank_sum_pos += (pos_in_group as f64) * avg_rank;
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    let denom = (n_pos as f64) * (n_neg as f64);
    let auc = u / denom;
    let var_u = denom * ((n_pos + n_neg + 1) as f64) / 12.0;
    let z = if var_u > 0.0 {
        (u - 0.5 * denom) / var_u.sqrt()
    } else {
        0.0
    };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between discrete `x` and `y`.
#[must_use]
pub fn mi_miller_madow_bits(xs: &[usize], nx: usize, ys: &[usize], ny: usize) -> f64 {
    let n = xs.len();
    if n == 0 {
        return 0.0;
    }
    let mut joint = vec![0usize; nx * ny];
    let mut px = vec![0usize; nx];
    let mut py = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    let mut nz_joint = 0usize;
    let nz_x = px.iter().filter(|&&c| c > 0).count();
    let nz_y = py.iter().filter(|&&c| c > 0).count();
    for x in 0..nx {
        if px[x] == 0 {
            continue;
        }
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c == 0 {
                continue;
            }
            nz_joint += 1;
            let pxy = (c as f64) / nf;
            let pxv = (px[x] as f64) / nf;
            let pyv = (py[y] as f64) / nf;
            mi += pxy * (pxy / (pxv * pyv)).log2();
        }
    }
    // Miller-Madow correction: - (nz_joint - nz_x - nz_y + 1) / (2 * N * ln 2)
    let dof = (nz_joint as isize - nz_x as isize - nz_y as isize + 1).max(0) as f64;
    let corr = dof / (2.0 * nf * std::f64::consts::LN_2);
    (mi - corr).max(0.0)
}

/// Pearson correlation and standardized `Z`-score `r * sqrt(n - 1)`.
#[must_use]
pub fn pearson_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len();
    if n < 3 {
        return (0.0, 0.0);
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        return (0.0, 0.0);
    }
    let r = sxy / (sxx * syy).sqrt();
    let z = r * ((n - 1) as f64).sqrt();
    (r, z)
}

// ============================================================================
// Unit Tests (zero-dep release verification < 1 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_berlekamp_and_cz_exact_parity() {
        let mut rng = SplitMix64::new(0x100A_0001);
        for &bits in &[12u32, 16, 20] {
            let p = sample_prime_bits(bits, &mut rng);
            for &deg in &[6usize, 10, 14] {
                let mut f = loop {
                    let mut coeffs = Vec::with_capacity(deg + 1);
                    for _ in 0..deg {
                        coeffs.push(rng.gen_range(p));
                    }
                    coeffs.push(1);
                    let cand = Poly::from_coeffs(coeffs, p);
                    if cand.is_squarefree(p) {
                        break cand;
                    }
                };
                f = f.monic(p);
                let mut ops = OpsCounter::default();
                let (_rank, nullity) = berlekamp_kernel_dim_c(&f, p, &mut ops);
                let factors = cz_factor_squarefree_c(&f, p, &mut rng, &mut ops);
                assert_eq!(factors.len(), nullity, "Berlekamp nullity must equal CZ factor count");
                let mut prod = Poly::one();
                for fac in &factors {
                    let (_, f_null) = berlekamp_kernel_dim_c(fac, p, &mut ops);
                    assert_eq!(f_null, 1, "each factor must be irreducible");
                    prod = prod.mul(fac, p);
                }
                assert_eq!(prod, f, "product of factors must equal original polynomial");
            }
        }
    }

    #[test]
    fn test_division_polynomials_match_ec_scalar_mul() {
        let mut rng = SplitMix64::new(0x100A_0002);
        let curve = Curve::sample_prime_order_bits(14, &mut rng);
        let mut ops = OpsCounter::default();
        let tab = DivPolyTable::build(&curve, 10, &mut ops);
        let EcPoint::Affine(xg, _) = curve.generator else {
            panic!("generator affine");
        };
        for k in 2..=10usize {
            let phi_k = tab.phi(k, &mut ops);
            let psi2_k = tab.psi_sq(k, &mut ops);
            assert_eq!(phi_k.deg_usize(), k * k, "deg(phi_k) == k^2");
            assert_eq!(phi_k.lc(), 1, "phi_k is monic");
            assert_eq!(psi2_k.deg_usize(), k * k - 1, "deg(psi_k^2) == k^2 - 1");

            let num = phi_k.eval(xg, curve.p);
            let den = psi2_k.eval(xg, curve.p);
            let inv = inv_mod(den, curve.p).expect("den nonzero");
            let x_from_divpoly = mul_mod(num, inv, curve.p);
            let EcPoint::Affine(x_ec, _) = curve.mul(curve.generator, k as u64) else {
                panic!("k*G affine");
            };
            assert_eq!(x_from_divpoly, x_ec, "phi_k(x)/psi_k^2(x) must equal x([k]G)");
        }
    }

    #[test]
    fn test_schoof_trace_mod_ell_exact() {
        let mut rng = SplitMix64::new(0x100A_0003);
        for _ in 0..5 {
            let curve = Curve::sample_prime_order_bits(14, &mut rng);
            let mut ops = OpsCounter::default();
            let tab = DivPolyTable::build(&curve, 7, &mut ops);
            let true_t = (i128::from(curve.p) + 1) - i128::from(curve.order);
            for &ell in &[3usize, 5, 7] {
                let psi = tab.f[ell].monic(curve.p);
                let facs = cz_factor_squarefree_c(&psi, curve.p, &mut rng, &mut ops);
                let h = facs.iter().min_by_key(|f| f.deg_usize()).expect("nonempty");
                let got = schoof_trace_mod_ell_c(&curve, ell, h, &mut ops);
                let expected = true_t.rem_euclid(ell as i128) as u64;
                assert_eq!(got, expected, "Schoof trace mod {ell} must match p+1-N mod {ell}");
            }
        }
    }

    #[test]
    fn test_small_k_fk_unique_root_and_recovery() {
        let mut rng = SplitMix64::new(0x100A_0004);
        let curve = Curve::sample_prime_order_bits(15, &mut rng);
        let mut ops = OpsCounter::default();
        let tab = DivPolyTable::build(&curve, 7, &mut ops);
        let EcPoint::Affine(xg, _) = curve.generator else {
            panic!("G affine");
        };
        for k in 2..=7usize {
            let q = curve.mul(curve.generator, k as u64);
            let EcPoint::Affine(xq, _) = q else {
                panic!("Q affine");
            };
            let fk = tab.fk_poly(k, xq, &mut ops);
            assert_eq!(fk.deg_usize(), k * k);
            let (d1, roots) = extract_fp_roots_c(&fk, curve.p, &mut rng, &mut ops);
            assert_eq!(d1, 1, "unique F_p-rational root when gcd(N, k) = 1");
            assert_eq!(roots, vec![xg]);
        }
    }

    #[test]
    fn test_pollard_rho_and_seq_k_scan_exact() {
        let mut rng = SplitMix64::new(0x100A_0005);
        let curve = Curve::sample_prime_order_bits(14, &mut rng);
        let k_true = 2 + rng.gen_range(curve.order - 3);
        let q = curve.mul(curve.generator, k_true);

        let (k_rho, _ops_r, _steps_r, _restarts, ram) =
            pollard_rho_w16_neg(&curve, q, 0x100A_0099);
        assert_eq!(k_rho, k_true);
        assert!(ram < 2048);

        let (k_seq, _ops_s, _m_stop, _deg_sum) = divpoly_seq_k_scan(&curve, q);
        assert_eq!(k_seq, k_true);
    }

    #[test]
    fn test_frobenius_triviality_on_small_curve() {
        let mut rng = SplitMix64::new(0x100A_0006);
        let p = 197u64;
        let curve = Curve::sample_prime_order_on_p(p, &mut rng).expect("curve on p=197");
        let mut count = 0u64;
        for x in 0..p {
            let rhs = Curve::rhs_x(p, curve.a, curve.b, x);
            if let Some(y) = sqrt_mod(rhs, p) {
                let ys = if y == 0 { vec![0] } else { vec![y, p - y] };
                for yy in ys {
                    assert_eq!(pow_mod(x, p, p), x);
                    assert_eq!(pow_mod(yy, p, p), yy);
                    count += 1;
                }
            }
        }
        assert_eq!(count + 1, curve.order);
    }
}
