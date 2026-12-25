#![forbid(unsafe_code)]

//! Exact prime-field F_p arithmetic, SplitMix64 deterministic PRNG, and univariate
//! polynomial ring F_p[x] with Cantor-Zassenhaus complete factorization.

#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    let aa = a % p;
    let bb = b % p;
    if aa >= bb {
        aa - bb
    } else {
        p - (bb - aa)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    let aa = a % p;
    if aa == 0 {
        0
    } else {
        p - aa
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let aa = a % p;
    if aa == 0 {
        return None;
    }
    Some(mod_pow(aa, p - 2, p))
}

pub fn mod_inv_general(a: u64, m: u64) -> Option<u64> {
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn is_prime(n: u64) -> bool {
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn next_prime(mut n: u64) -> u64 {
    if n <= 2 {
        return 2;
    }
    if n.is_multiple_of(2) {
        n += 1;
    }
    while !is_prime(n) {
        n += 2;
    }
    n
}

/// Legendre symbol (a | p) in {-1, 0, 1} for odd prime p.
pub fn legendre(a: u64, p: u64) -> i8 {
    let aa = a % p;
    if aa == 0 {
        return 0;
    }
    let r = mod_pow(aa, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let aa = a % p;
    if aa == 0 {
        return Some(0);
    }
    if legendre(aa, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(aa, (p + 1) / 4, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(aa, q, p);
    let mut r = mod_pow(aa, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

/// Univariate polynomial over F_p stored in ascending degree order (`coeffs[i]` is coeff of x^i).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub p: u64,
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero(p: u64) -> Self {
        Self {
            p,
            coeffs: Vec::new(),
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let r = c % p;
        if r == 0 {
            Self::zero(p)
        } else {
            Self { p, coeffs: vec![r] }
        }
    }

    pub fn x(p: u64) -> Self {
        Self {
            p,
            coeffs: vec![0, 1],
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut poly = Self { p, coeffs };
        poly.trim();
        poly
    }

    fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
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

    pub fn lead(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = mod_inv(self.lead(), self.p).expect("nonzero lead");
        self.scale(inv)
    }

    pub fn scale(&self, s: u64) -> Self {
        let ss = s % self.p;
        if ss == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        let coeffs = self
            .coeffs
            .iter()
            .map(|&c| mod_mul(c, ss, self.p))
            .collect();
        Self::from_coeffs(coeffs, self.p)
    }

    pub fn add(&self, other: &Self) -> Self {
        debug_assert_eq!(self.p, other.p);
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = mod_add(a, b, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        debug_assert_eq!(self.p, other.p);
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = mod_sub(a, b, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn mul(&self, other: &Self) -> Self {
        debug_assert_eq!(self.p, other.p);
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, self.p), self.p);
            }
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let p = self.p;
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(p), self.clone());
        }
        let inv_lead = mod_inv(divisor.lead(), p).expect("nonzero lead");
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.deg();
        let mut q = vec![0u64; self.deg() - d_deg + 1];
        while rem.len() >= divisor.coeffs.len() {
            let shift = rem.len() - divisor.coeffs.len();
            let lc = rem[rem.len() - 1];
            if lc != 0 {
                let factor = mod_mul(lc, inv_lead, p);
                q[shift] = factor;
                for (i, &dc) in divisor.coeffs.iter().enumerate() {
                    let sub = mod_mul(factor, dc, p);
                    rem[shift + i] = mod_sub(rem[shift + i], sub, p);
                }
            }
            rem.pop();
        }
        (Self::from_coeffs(q, p), Self::from_coeffs(rem, p))
    }

    pub fn rem(&self, divisor: &Self) -> Self {
        self.div_rem(divisor).1
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a.monic()
    }

    pub fn deriv(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mod_mul(c, (i as u64) % self.p, self.p));
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self) -> Self {
        let mut acc = Self::constant(1, self.p).rem(modulus);
        let mut base = self.rem(modulus);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base).rem(modulus);
            }
            base = base.mul(&base).rem(modulus);
            exp >>= 1;
        }
        acc
    }

    /// Compute x^{p^k} mod self using repeated Frobenius powering.
    pub fn x_pow_p_mod(&self) -> Self {
        Self::x(self.p).pow_mod(self.p, self)
    }

    /// Exact resultant Res(self, other) in F_p via Euclidean subresultant recursion.
    pub fn resultant(&self, other: &Self) -> u64 {
        let p = self.p;
        if self.is_zero() || other.is_zero() {
            return 0;
        }
        let mut a = self.clone();
        let mut b = other.clone();
        let mut res = 1u64;
        while !b.is_zero() {
            let da = a.deg();
            let db = b.deg();
            if db == 0 {
                res = mod_mul(res, mod_pow(b.lead(), da as u64, p), p);
                return res;
            }
            let r = a.rem(&b);
            if r.is_zero() {
                return 0;
            }
            let dr = r.deg();
            if (da * db) % 2 == 1 {
                res = mod_neg(res, p);
            }
            res = mod_mul(res, mod_pow(b.lead(), (da - dr) as u64, p), p);
            a = b;
            b = r;
        }
        if a.deg() == 0 {
            res
        } else {
            0
        }
    }

    /// Square-free factorization of a monic polynomial over F_p (char p > deg).
    pub fn square_free_part(&self) -> Self {
        if self.is_zero() || self.deg() == 0 {
            return self.monic();
        }
        let g = self.gcd(&self.deriv());
        if g.deg() == 0 {
            self.monic()
        } else {
            self.div_rem(&g).0.monic()
        }
    }

    /// Distinct-degree factorization of a square-free monic polynomial over F_p.
    /// Returns list of (factor_of_all_irreducibles_of_degree_d, d).
    pub fn distinct_degree_factorization(&self) -> Vec<(Self, usize)> {
        let p = self.p;
        let mut f = self.square_free_part();
        let mut h = Self::x(p).rem(&f);
        let mut out = Vec::new();
        let mut d = 1usize;
        while f.deg() >= 2 * d {
            h = h.pow_mod(p, &f);
            let diff = h.sub(&Self::x(p)).rem(&f);
            let g = diff.gcd(&f);
            if g.deg() > 0 {
                out.push((g.clone(), d));
                f = f.div_rem(&g).0.monic();
                h = h.rem(&f);
            }
            d += 1;
        }
        if f.deg() > 0 {
            let df = f.deg();
            out.push((f, df));
        }
        out
    }

    /// Equal-degree factorization (Cantor-Zassenhaus) for a monic product of distinct
    /// irreducibles each of exact degree `d` over odd prime F_p.
    pub fn equal_degree_factorization(&self, d: usize, rng: &mut Rng) -> Vec<Self> {
        let p = self.p;
        let mut factors = vec![self.monic()];
        let mut out = Vec::new();
        while let Some(f) = factors.pop() {
            if f.deg() == d {
                out.push(f);
                continue;
            }
            let mut split_done = false;
            for _ in 0..256 {
                let rand_deg = rng.gen_range(f.deg() as u64) as usize;
                let mut coeffs = Vec::with_capacity(rand_deg + 1);
                for _ in 0..=rand_deg {
                    coeffs.push(rng.gen_range(p));
                }
                let mut a = Self::from_coeffs(coeffs, p);
                if a.deg() == 0 {
                    a = Self::from_coeffs(vec![rng.gen_range(p), 1], p);
                }
                let g1 = a.gcd(&f);
                if g1.deg() > 0 && g1.deg() < f.deg() {
                    let g2 = f.div_rem(&g1).0.monic();
                    factors.push(g1);
                    factors.push(g2);
                    split_done = true;
                    break;
                }
                // Compute a^{(p^d - 1)/2} - 1 mod f using big exponent (p^d - 1)/2
                let b = poly_pow_pd_minus_1_half(&a, d, &f).sub(&Self::constant(1, p));
                let g = b.gcd(&f);
                if g.deg() > 0 && g.deg() < f.deg() {
                    let g2 = f.div_rem(&g).0.monic();
                    factors.push(g);
                    factors.push(g2);
                    split_done = true;
                    break;
                }
            }
            assert!(split_done, "Cantor-Zassenhaus failed to split degree-{} factor", d);
        }
        out.sort_by(|a, b| a.coeffs.cmp(&b.coeffs));
        out
    }

    /// Complete factorization of a square-free polynomial over F_p into monic irreducibles.
    pub fn factor_square_free(&self, rng: &mut Rng) -> Vec<Self> {
        let mut res = Vec::new();
        for (ddf_poly, d) in self.distinct_degree_factorization() {
            let mut edf = ddf_poly.equal_degree_factorization(d, rng);
            res.append(&mut edf);
        }
        res.sort_by(|a, b| a.deg().cmp(&b.deg()).then_with(|| a.coeffs.cmp(&b.coeffs)));
        res
    }

    /// All distinct F_p-rational roots of self.
    pub fn roots_fp(&self, rng: &mut Rng) -> Vec<u64> {
        let p = self.p;
        let f = self.square_free_part();
        if f.deg() == 0 {
            return Vec::new();
        }
        let xp = Self::x(p).pow_mod(p, &f);
        let lin = xp.sub(&Self::x(p)).gcd(&f);
        if lin.deg() == 0 {
            return Vec::new();
        }
        let factors = lin.equal_degree_factorization(1, rng);
        let mut roots: Vec<u64> = factors
            .into_iter()
            .map(|lf| mod_neg(lf.coeffs[0], p))
            .collect();
        roots.sort_unstable();
        roots
    }
}

/// Compute a^{(p^d - 1)/2} mod f over F_p without overflowing u128:
/// Since (p^d - 1)/2 = ((p - 1)/2) * (1 + p + p^2 + ... + p^{d-1}),
/// compute t = a^{(p-1)/2} mod f, then prod_{i=0}^{d-1} t^{p^i} mod f.
fn poly_pow_pd_minus_1_half(a: &PolyFp, d: usize, f: &PolyFp) -> PolyFp {
    let p = f.p;
    let t = a.pow_mod((p - 1) / 2, f);
    let mut acc = PolyFp::constant(1, p);
    let mut cur = t;
    for i in 0..d {
        acc = acc.mul(&cur).rem(f);
        if i + 1 < d {
            cur = cur.pow_mod(p, f);
        }
    }
    acc
}
