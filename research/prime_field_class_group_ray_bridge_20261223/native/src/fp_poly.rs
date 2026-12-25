//! Prime-field arithmetic, operation counter, deterministic SplitMix64 PRNG,
//! and Cantor-Zassenhaus polynomial root/factor routines over F_p[x].

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform integer in `[lo, hi]` inclusive (`lo <= hi`).
    pub fn range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        let span = hi - lo + 1;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % span);
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.range_inclusive(0, i as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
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
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_mul += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr(a: u64, p: u64) -> u64 {
    ((a as u128 * a as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_sqr += 1;
    fp_sqr(a, p)
}

#[inline]
pub fn fp_from_i128(v: i128, p: u64) -> u64 {
    let m = p as i128;
    let r = v % m;
    if r < 0 {
        (r + m) as u64
    } else {
        r as u64
    }
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_sqr(base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
pub fn fp_inv(a: u64, p: u64) -> u64 {
    mod_inv_u64(a, p).expect("non-zero F_p element expected")
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_inv += 1;
    fp_inv(a, p)
}

/// Montgomery batch inversion of non-zero field elements (zeros left as 0).
pub fn batch_inv_c(vals: &[u64], out: &mut [u64], p: u64, ops: &mut OpCounter) {
    assert_eq!(vals.len(), out.len());
    let mut prefix = [0u64; 32];
    assert!(vals.len() <= prefix.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for (i, &v) in vals.iter().enumerate() {
        prefix[i] = acc;
        if v != 0 {
            if nz_count > 0 {
                acc = fp_mul_c(acc, v, p, ops);
            } else {
                acc = v;
            }
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        out.fill(0);
        return;
    }
    let mut inv_acc = fp_inv_c(acc, p, ops);
    let mut rem_nz = nz_count;
    for i in (0..vals.len()).rev() {
        let v = vals[i];
        if v == 0 {
            out[i] = 0;
        } else if rem_nz > 1 {
            out[i] = fp_mul_c(inv_acc, prefix[i], p, ops);
            inv_acc = fp_mul_c(inv_acc, v, p, ops);
            rem_nz -= 1;
        } else {
            out[i] = inv_acc;
            rem_nz -= 1;
        }
    }
}

/// Legendre symbol `(a / p) in {-1, 0, +1}`.
pub fn legendre(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root in `F_p`, returning the smaller root in `[0, (p-1)/2]`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_sqr(t, p);
        while tt != 1 {
            tt = fp_sqr(tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_sqr(b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r.min(p - r))
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

/// Dense univariate polynomial over `F_p` (`coeffs[i]` is coefficient of `x^i`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub p: u64,
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn new(p: u64, mut coeffs: Vec<u64>) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut poly = Self { p, coeffs };
        poly.trim();
        poly
    }

    pub fn zero(p: u64) -> Self {
        Self { p, coeffs: Vec::new() }
    }

    pub fn one(p: u64) -> Self {
        Self { p, coeffs: vec![1] }
    }

    pub fn x_poly(p: u64) -> Self {
        Self { p, coeffs: vec![0, 1] }
    }

    fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        self.coeffs.len().saturating_sub(1)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn make_monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc_inv = fp_inv(*self.coeffs.last().unwrap(), self.p);
        let coeffs = self.coeffs.iter().map(|&c| fp_mul(c, lc_inv, self.p)).collect();
        Self::new(self.p, coeffs)
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut c = vec![0u64; n];
        for (i, slot) in c.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = fp_add(a, b, self.p);
        }
        Self::new(self.p, c)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut c = vec![0u64; n];
        for (i, slot) in c.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = fp_sub(a, b, self.p);
        }
        Self::new(self.p, c)
    }

    pub fn scale(&self, k: u64) -> Self {
        Self::new(
            self.p,
            self.coeffs.iter().map(|&c| fp_mul(c, k, self.p)).collect(),
        )
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let mut c = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                c[i + j] = fp_add(c[i + j], fp_mul(a, b, self.p), self.p);
            }
        }
        Self::new(self.p, c)
    }

    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "division by zero polynomial");
        if self.is_zero() || self.coeffs.len() < rhs.coeffs.len() {
            return (Self::zero(self.p), self.clone());
        }
        let p = self.p;
        let mut rem = self.coeffs.clone();
        let d_rhs = rhs.deg();
        let inv_lc = fp_inv(*rhs.coeffs.last().unwrap(), p);
        let q_len = rem.len() - rhs.coeffs.len() + 1;
        let mut q = vec![0u64; q_len];
        for k in (0..q_len).rev() {
            let top = rem[k + d_rhs];
            if top == 0 {
                continue;
            }
            let factor = fp_mul(top, inv_lc, p);
            q[k] = factor;
            for (j, &rc) in rhs.coeffs.iter().enumerate() {
                rem[k + j] = fp_sub(rem[k + j], fp_mul(factor, rc, p), p);
            }
        }
        (Self::new(p, q), Self::new(p, rem))
    }

    pub fn rem_mod(&self, modulus: &Self) -> Self {
        self.div_rem(modulus).1
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let r = x.rem_mod(&y);
            x = y;
            y = r;
        }
        x.make_monic()
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self) -> Self {
        let mut acc = Self::one(self.p).rem_mod(modulus);
        let mut base = self.rem_mod(modulus);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base).rem_mod(modulus);
            }
            base = base.mul(&base).rem_mod(modulus);
            exp >>= 1;
        }
        acc
    }
}

/// Cantor-Zassenhaus linear root finder over `F_p`, returning sorted distinct roots.
pub fn poly_roots_fp(poly: &PolyFp) -> Vec<u64> {
    let p = poly.p;
    if poly.is_zero() {
        return Vec::new();
    }
    let f = poly.make_monic();
    let x = PolyFp::x_poly(p);
    let xp = x.pow_mod(p, &f);
    let g = PolyFp::gcd(&f, &xp.sub(&x));
    let mut roots = Vec::new();
    let mut rng = SplitMix64::new(0x524F_4F54_5F43_5A31 ^ p);
    split_linear_rec(&g, &mut roots, &mut rng);
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn split_linear_rec(f: &PolyFp, out: &mut Vec<u64>, rng: &mut SplitMix64) {
    if f.is_zero() || f.deg() == 0 {
        return;
    }
    let p = f.p;
    if f.deg() == 1 {
        out.push(fp_neg(f.coeffs[0], p));
        return;
    }
    if f.deg() == 2 {
        // x^2 + b x + c = 0 => (x + b/2)^2 = (b/2)^2 - c
        let inv2 = p.div_ceil(2);
        let half_b = fp_mul(f.coeffs[1], inv2, p);
        let disc = fp_sub(fp_sqr(half_b, p), f.coeffs[0], p);
        if let Some(s) = fp_sqrt(disc, p) {
            out.push(fp_sub(s, half_b, p));
            out.push(fp_sub(fp_neg(s, p), half_b, p));
        }
        return;
    }
    loop {
        let a = rng.range_inclusive(0, p - 1);
        let lin = PolyFp::new(p, vec![a, 1]);
        let h = lin.pow_mod((p - 1) / 2, f).sub(&PolyFp::one(p));
        let d = PolyFp::gcd(f, &h);
        if d.deg() > 0 && d.deg() < f.deg() {
            let (q, _) = f.div_rem(&d);
            split_linear_rec(&d, out, rng);
            split_linear_rec(&q, out, rng);
            return;
        }
    }
}

/// Cantor-Zassenhaus equal-degree quadratic factorization: returns all monic irreducible
/// degree-2 factors over `F_p` (sorted lexicographically by `(c0, c1)`).
pub fn poly_irred_deg2_factors_fp(poly: &PolyFp) -> Vec<PolyFp> {
    let p = poly.p;
    let mut f = poly.make_monic();
    // Strip all linear factors mod (x^p - x)
    let x = PolyFp::x_poly(p);
    let xp = x.pow_mod(p, &f);
    let lin_prod = PolyFp::gcd(&f, &xp.sub(&x));
    if lin_prod.deg() > 0 {
        f = f.div_rem(&lin_prod).0;
    }
    if f.deg() < 2 {
        return Vec::new();
    }
    let xp2 = xp.pow_mod(p, &f);
    let deg2_prod = PolyFp::gcd(&f, &xp2.sub(&x));
    let mut out = Vec::new();
    let mut rng = SplitMix64::new(0x4445_4732_5F43_5A32 ^ p);
    let exp = (p as u128 * p as u128 - 1) / 2;
    split_deg2_rec(&deg2_prod, exp, &mut out, &mut rng);
    out.sort_by_key(|q| (q.coeffs[0], q.coeffs[1]));
    out
}

fn pow_mod_u128(base: &PolyFp, mut exp: u128, modulus: &PolyFp) -> PolyFp {
    let mut acc = PolyFp::one(base.p).rem_mod(modulus);
    let mut b = base.rem_mod(modulus);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = acc.mul(&b).rem_mod(modulus);
        }
        b = b.mul(&b).rem_mod(modulus);
        exp >>= 1;
    }
    acc
}

fn split_deg2_rec(f: &PolyFp, exp: u128, out: &mut Vec<PolyFp>, rng: &mut SplitMix64) {
    if f.deg() == 0 {
        return;
    }
    if f.deg() == 2 {
        out.push(f.make_monic());
        return;
    }
    let p = f.p;
    loop {
        let r0 = rng.range_inclusive(0, p - 1);
        let r1 = rng.range_inclusive(1, p - 1);
        let r2 = rng.range_inclusive(0, p - 1);
        let rnd = PolyFp::new(p, vec![r0, r1, r2]);
        let h = pow_mod_u128(&rnd, exp, f).sub(&PolyFp::one(p));
        let d = PolyFp::gcd(f, &h);
        if d.deg() > 0 && d.deg() < f.deg() {
            let (q, _) = f.div_rem(&d);
            split_deg2_rec(&d, exp, out, rng);
            split_deg2_rec(&q, exp, out, rng);
            return;
        }
    }
}
