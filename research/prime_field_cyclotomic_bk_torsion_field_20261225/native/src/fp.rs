//! Exact prime-field, polynomial, finite-field F_{p^d}, and F_{p^6} arithmetic (zero deps).

/// Deterministic SplitMix64 PRNG for reproducible algebraic randomized algorithms (e.g. CZ splitting).
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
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
        self.next_u64() % bound
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    let p128 = p as u128;
    (if s >= p128 { s - p128 } else { s }) as u64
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
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

pub fn pow_mod(mut base: u64, mut exp: u128, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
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

pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u128)
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, ((p - 1) / 2) as u128, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn prime_factors_u64(mut n: u64) -> Vec<(u64, u32)> {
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
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn mult_order_mod_prime(a: u64, n_prime: u64) -> u64 {
    let a = a % n_prime;
    if a == 0 {
        return 0;
    }
    let phi = n_prime - 1;
    let factors = prime_factors_u64(phi);
    let mut ord = phi;
    for (q, _) in factors {
        while ord.is_multiple_of(q) && pow_mod(a, (ord / q) as u128, n_prime) == 1 {
            ord /= q;
        }
    }
    ord
}

pub fn primitive_root_small_prime(m: u64) -> u64 {
    let phi = m - 1;
    let factors = prime_factors_u64(phi);
    for g in 2..m {
        if factors
            .iter()
            .all(|&(q, _)| pow_mod(g, (phi / q) as u128, m) != 1)
        {
            return g;
        }
    }
    1
}

/// Exact polynomial over F_p (little-endian coefficients, trimmed).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn constant(v: u64, p: u64) -> Self {
        let v = v % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { c: vec![v] }
        }
    }

    pub fn x_poly() -> Self {
        Self { c: vec![0, 1] }
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut poly = Self { c };
        poly.trim();
        poly
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn is_scalar(&self) -> bool {
        self.c.len() <= 1
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let len = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            *slot = add_mod(a, b, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let len = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            *slot = sub_mod(a, b, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = add_mod(out[i + j], mul_mod(a, b, p), p);
            }
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = *self.c.last().unwrap();
        let inv = inv_mod(lc, p).unwrap();
        let c = self.c.iter().map(|&v| mul_mod(v, inv, p)).collect();
        Self { c }
    }

    pub fn div_rem(&self, d: &Self, p: u64) -> (Self, Self) {
        assert!(!d.is_zero());
        let mut rem = self.clone();
        let dd = d.c.len() - 1;
        let inv_lc = inv_mod(*d.c.last().unwrap(), p).unwrap();
        if rem.c.len() < d.c.len() {
            return (Self::zero(), rem);
        }
        let mut q = vec![0u64; rem.c.len() - dd];
        while rem.c.len() >= d.c.len() {
            let shift = rem.c.len() - d.c.len();
            let coeff = mul_mod(*rem.c.last().unwrap(), inv_lc, p);
            q[shift] = coeff;
            for (i, &dc) in d.c.iter().enumerate() {
                let sub_val = mul_mod(coeff, dc, p);
                rem.c[shift + i] = sub_mod(rem.c[shift + i], sub_val, p);
            }
            rem.trim();
        }
        let mut q_poly = Self { c: q };
        q_poly.trim();
        (q_poly, rem)
    }

    pub fn rem(&self, d: &Self, p: u64) -> Self {
        self.div_rem(d, p).1
    }

    pub fn gcd(mut a: Self, mut b: Self, p: u64) -> Self {
        while !b.is_zero() {
            let r = a.rem(&b, p);
            a = b;
            b = r;
        }
        a.make_monic(p)
    }

    pub fn mul_mod(&self, rhs: &Self, modulus: &Self, p: u64) -> Self {
        self.mul(rhs, p).rem(modulus, p)
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self, p: u64) -> Self {
        let mut res = Self::constant(1, p);
        let mut base = self.rem(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul_mod(&base, modulus, p);
            }
            base = base.mul_mod(&base, modulus, p);
            exp >>= 1;
        }
        res
    }

    pub fn inv_mod_poly(&self, modulus: &Self, p: u64) -> Option<Self> {
        let mut t = Self::zero();
        let mut new_t = Self::constant(1, p);
        let mut r = modulus.clone();
        let mut new_r = self.rem(modulus, p);
        while !new_r.is_zero() {
            let (q, rem) = r.div_rem(&new_r, p);
            let next_t = t.sub(&q.mul(&new_t, p), p);
            t = new_t;
            new_t = next_t;
            r = new_r;
            new_r = rem;
        }
        if r.deg() != 0 {
            return None;
        }
        let inv_lc = inv_mod(r.c[0], p)?;
        let scaled = Self::from_coeffs(t.c.iter().map(|&v| mul_mod(v, inv_lc, p)).collect(), p);
        Some(scaled.rem(modulus, p))
    }
}

/// Extract one monic irreducible factor of `Phi_m(X) = 1 + X + ... + X^{m-1}` over F_p
/// of exact degree `d = ord_m(p)` via exact Cantor-Zassenhaus equal-degree splitting.
pub fn irreducible_factor_of_phi_m(m: u64, p: u64, seed: u64) -> (Poly, u64) {
    let d = mult_order_mod_prime(p, m);
    let mut f = Poly::from_coeffs(vec![1u64; m as usize], p);
    let mut rng = Rng64::new(seed ^ (m << 32) ^ p);
    let exp_half = {
        let mut pd = 1u128;
        for _ in 0..d {
            pd = pd.saturating_mul(p as u128);
        }
        (pd - 1) / 2
    };
    while f.deg() as u64 > d {
        // Random nonzero polynomial a(X) of degree < deg(f)
        let deg_f = f.deg() as usize;
        let mut coeffs = vec![0u64; deg_f];
        for slot in &mut coeffs {
            *slot = rng.gen_range(p);
        }
        let a = Poly::from_coeffs(coeffs, p);
        if a.deg() < 1 {
            continue;
        }
        let g1 = Poly::gcd(a.clone(), f.clone(), p);
        if g1.deg() > 0 && g1.deg() < f.deg() {
            f = if g1.deg() <= f.deg() - g1.deg() {
                g1
            } else {
                f.div_rem(&g1, p).0
            };
            continue;
        }
        // For odd p, compute a^{(p^d - 1)/2} - 1 mod f using repeated p-power if p^d > u128::MAX
        let ap = if (d as u32) * (64 - p.leading_zeros()) <= 120 {
            a.pow_mod(exp_half, &f, p)
        } else {
            // Compute a^{(p-1)/2 * (1 + p + ... + p^{d-1})} mod f safely without u128 overflow
            let half_p = ((p - 1) / 2) as u128;
            let mut term = a.pow_mod(half_p, &f, p);
            let mut prod = term.clone();
            for _ in 1..d {
                term = term.pow_mod(p as u128, &f, p);
                prod = prod.mul_mod(&term, &f, p);
            }
            prod
        };
        let g2 = Poly::gcd(ap.sub(&Poly::constant(1, p), p), f.clone(), p);
        if g2.deg() > 0 && g2.deg() < f.deg() {
            let q = f.div_rem(&g2, p).0;
            f = if g2.deg() <= q.deg() { g2 } else { q };
        }
    }
    (f.make_monic(p), d)
}

/// Exact extension field F_{p^6} = F_p[X] / (X^6 - xi) where X^6 - xi is irreducible.
/// Subfield F_{p^2} = F_p[X^3] (indices 0, 3); Subfield F_{p^3} = F_p[X^2] (indices 0, 2, 4).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp6 {
    pub c: [u64; 6],
}

impl Fp6 {
    pub fn zero() -> Self {
        Self { c: [0; 6] }
    }

    pub fn one() -> Self {
        Self {
            c: [1, 0, 0, 0, 0, 0],
        }
    }

    pub fn mul(self, rhs: Self, p: u64, xi: u64) -> Self {
        let mut t = [0u128; 11];
        for i in 0..6 {
            let a = self.c[i] as u128;
            if a == 0 {
                continue;
            }
            for j in 0..6 {
                t[i + j] += a * (rhs.c[j] as u128);
            }
        }
        let p128 = p as u128;
        let xi128 = xi as u128;
        let mut out = [0u64; 6];
        for i in 0..6 {
            let hi = if i + 6 < 11 { (t[i + 6] % p128) * xi128 } else { 0 };
            out[i] = ((t[i] + hi) % p128) as u64;
        }
        Self { c: out }
    }

    pub fn pow(mut self, mut exp: u128, p: u64, xi: u64) -> Self {
        let mut res = Self::one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(self, p, xi);
            }
            self = self.mul(self, p, xi);
            exp >>= 1;
        }
        res
    }

    /// Frobenius alpha -> alpha^p in F_{p^6}.
    pub fn frob(self, p: u64, xi: u64) -> Self {
        self.pow(p as u128, p, xi)
    }

    /// Norm N_{F_{p^6}/F_{p^2}}(alpha) = alpha^{1 + p^2 + p^4}.
    pub fn norm_to_fp2(self, p: u64, xi: u64) -> Self {
        let f2 = self.frob(p, xi).frob(p, xi);
        let f4 = f2.frob(p, xi).frob(p, xi);
        self.mul(f2, p, xi).mul(f4, p, xi)
    }

    /// Norm N_{F_{p^6}/F_{p^3}}(alpha) = alpha^{1 + p^3}.
    pub fn norm_to_fp3(self, p: u64, xi: u64) -> Self {
        let f3 = self.frob(p, xi).frob(p, xi).frob(p, xi);
        self.mul(f3, p, xi)
    }

    pub fn is_in_fp2(self) -> bool {
        self.c[1] == 0 && self.c[2] == 0 && self.c[4] == 0 && self.c[5] == 0
    }

    pub fn is_in_fp3(self) -> bool {
        self.c[1] == 0 && self.c[3] == 0 && self.c[5] == 0
    }
}

/// Exact F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 (mod 4).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    pub fn from_fp(v: u64) -> Self {
        Self { c0: v, c1: 0 }
    }
    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }
    pub fn add(self, r: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, r.c0, p),
            c1: add_mod(self.c1, r.c1, p),
        }
    }
    pub fn sub(self, r: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, r.c0, p),
            c1: sub_mod(self.c1, r.c1, p),
        }
    }
    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: neg_mod(self.c0, p),
            c1: neg_mod(self.c1, p),
        }
    }
    pub fn mul(self, r: Self, p: u64) -> Self {
        let a = mul_mod(self.c0, r.c0, p);
        let b = mul_mod(self.c1, r.c1, p);
        let c = add_mod(mul_mod(self.c0, r.c1, p), mul_mod(self.c1, r.c0, p), p);
        Self {
            c0: sub_mod(a, b, p),
            c1: c,
        }
    }
    pub fn sq(self, p: u64) -> Self {
        self.mul(self, p)
    }
    pub fn inv(self, p: u64) -> Option<Self> {
        let norm = add_mod(mul_mod(self.c0, self.c0, p), mul_mod(self.c1, self.c1, p), p);
        let inv_n = inv_mod(norm, p)?;
        Some(Self {
            c0: mul_mod(self.c0, inv_n, p),
            c1: mul_mod(neg_mod(self.c1, p), inv_n, p),
        })
    }
    pub fn frob(self, p: u64) -> Self {
        // Since p == 3 (mod 4), i^p = -i
        Self {
            c0: self.c0,
            c1: neg_mod(self.c1, p),
        }
    }
    pub fn pow(mut self, mut exp: u128, p: u64) -> Self {
        let mut res = Self::one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        res
    }
    pub fn sqrt(self, p: u64) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::zero());
        }
        // Check quadratic residuosity: self^{(p^2-1)/2} == 1
        let p2 = (p as u128) * (p as u128);
        if self.pow((p2 - 1) / 2, p) != Self::one() {
            return None;
        }
        // Complex-style algebraic sqrt in F_{p^2} for p == 3 (mod 4):
        // norm = c0^2 + c1^2 is a QR in F_p, delta = sqrt(norm) = norm^{(p+1)/4}
        let norm = add_mod(mul_mod(self.c0, self.c0, p), mul_mod(self.c1, self.c1, p), p);
        let delta = pow_mod(norm, ((p + 1) / 4) as u128, p);
        let inv2 = p.div_ceil(2);
        for d in [delta, neg_mod(delta, p)] {
            let x2 = mul_mod(add_mod(self.c0, d, p), inv2, p);
            if x2 == 0 {
                let y2 = neg_mod(self.c0, p);
                if legendre(y2, p) == 1 {
                    let y = pow_mod(y2, ((p + 1) / 4) as u128, p);
                    let cand = Self { c0: 0, c1: y };
                    if cand.sq(p) == self {
                        return Some(cand);
                    }
                }
            } else if legendre(x2, p) == 1 {
                let x = pow_mod(x2, ((p + 1) / 4) as u128, p);
                let y = mul_mod(self.c1, inv_mod(add_mod(x, x, p), p).unwrap(), p);
                let cand = Self { c0: x, c1: y };
                if cand.sq(p) == self {
                    return Some(cand);
                }
            }
        }
        None
    }
}

/// Exact F_{p^3} = F_p[u] / (u^3 + a1*u + a0) where u^3 + a1*u + a0 is irreducible over F_p.
#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub a1: u64,
    pub a0: u64,
    pub u_p: Fp3,
    pub u2_p: Fp3,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3 {
    pub c: [u64; 3],
}

impl Fp3 {
    pub fn zero() -> Self {
        Self { c: [0, 0, 0] }
    }
    pub fn one() -> Self {
        Self { c: [1, 0, 0] }
    }
    pub fn from_fp(v: u64) -> Self {
        Self { c: [v, 0, 0] }
    }
    pub fn is_zero(self) -> bool {
        self.c == [0, 0, 0]
    }
    pub fn add(self, r: Self, p: u64) -> Self {
        Self {
            c: [
                add_mod(self.c[0], r.c[0], p),
                add_mod(self.c[1], r.c[1], p),
                add_mod(self.c[2], r.c[2], p),
            ],
        }
    }
    pub fn sub(self, r: Self, p: u64) -> Self {
        Self {
            c: [
                sub_mod(self.c[0], r.c[0], p),
                sub_mod(self.c[1], r.c[1], p),
                sub_mod(self.c[2], r.c[2], p),
            ],
        }
    }
    pub fn neg(self, p: u64) -> Self {
        Self {
            c: [
                neg_mod(self.c[0], p),
                neg_mod(self.c[1], p),
                neg_mod(self.c[2], p),
            ],
        }
    }
    pub fn mul(self, r: Self, ctx: &Fp3Ctx) -> Self {
        let p = ctx.p;
        let p128 = p as u128;
        // u^3 = -a1*u - a0
        let n_a1 = neg_mod(ctx.a1, p) as u128;
        let n_a0 = neg_mod(ctx.a0, p) as u128;
        let t0 = (self.c[0] as u128) * (r.c[0] as u128);
        let t1 = (self.c[0] as u128) * (r.c[1] as u128) + (self.c[1] as u128) * (r.c[0] as u128);
        let t2 = (self.c[0] as u128) * (r.c[2] as u128)
            + (self.c[1] as u128) * (r.c[1] as u128)
            + (self.c[2] as u128) * (r.c[0] as u128);
        let t3 = ((self.c[1] as u128) * (r.c[2] as u128) + (self.c[2] as u128) * (r.c[1] as u128))
            % p128;
        let t4 = ((self.c[2] as u128) * (r.c[2] as u128)) % p128;
        // t3 * u^3 = t3*(n_a0 + n_a1*u)
        // t4 * u^4 = t4*(n_a0*u + n_a1*u^2)
        let c0 = (t0 + t3 * n_a0) % p128;
        let c1 = (t1 + t3 * n_a1 + t4 * n_a0) % p128;
        let c2 = (t2 + t4 * n_a1) % p128;
        Self {
            c: [c0 as u64, c1 as u64, c2 as u64],
        }
    }
    pub fn sq(self, ctx: &Fp3Ctx) -> Self {
        self.mul(self, ctx)
    }
    pub fn pow(mut self, mut exp: u128, ctx: &Fp3Ctx) -> Self {
        let mut res = Self::one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(self, ctx);
            }
            self = self.sq(ctx);
            exp >>= 1;
        }
        res
    }
    pub fn inv(self, ctx: &Fp3Ctx) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        let poly = Poly::from_coeffs(self.c.to_vec(), ctx.p);
        let modulus = Poly::from_coeffs(vec![ctx.a0, ctx.a1, 0, 1], ctx.p);
        let inv_p = poly.inv_mod_poly(&modulus, ctx.p)?;
        let mut c = [0u64; 3];
        for (i, &v) in inv_p.c.iter().enumerate() {
            if i < 3 {
                c[i] = v;
            }
        }
        Some(Self { c })
    }
    pub fn frob(self, ctx: &Fp3Ctx) -> Self {
        let p = ctx.p;
        let mut out = Self::from_fp(self.c[0]);
        for i in 0..3 {
            out.c[i] = add_mod(out.c[i], mul_mod(self.c[1], ctx.u_p.c[i], p), p);
            out.c[i] = add_mod(out.c[i], mul_mod(self.c[2], ctx.u2_p.c[i], p), p);
        }
        out
    }
    /// Exact square root in F_{p^3} for p == 3 (mod 4) (note p^3 == 3 mod 4 too!).
    pub fn sqrt(self, ctx: &Fp3Ctx) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::zero());
        }
        assert_eq!(ctx.p % 4, 3);
        let p128 = ctx.p as u128;
        let exp = (p128 * p128 * p128 + 1) / 4;
        let cand = self.pow(exp, ctx);
        if cand.sq(ctx) == self {
            Some(cand)
        } else {
            None
        }
    }
}

impl Fp3Ctx {
    pub fn build(p: u64) -> Self {
        // Find irreducible u^3 + a1*u + a0 over F_p (no roots in F_p -> irreducible for degree 3!)
        for a1 in [0u64, 1, 2, 3, 5] {
            for a0 in 1..p {
                let mut has_root = false;
                for x in 0..p {
                    let x3 = mul_mod(mul_mod(x, x, p), x, p);
                    let val = add_mod(add_mod(x3, mul_mod(a1, x, p), p), a0, p);
                    if val == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    let mut ctx = Self {
                        p,
                        a1,
                        a0,
                        u_p: Fp3::zero(),
                        u2_p: Fp3::zero(),
                    };
                    let u = Fp3 { c: [0, 1, 0] };
                    ctx.u_p = u.pow(p as u128, &ctx);
                    ctx.u2_p = ctx.u_p.sq(&ctx);
                    return ctx;
                }
            }
        }
        panic!("no irreducible cubic found over F_{p}");
    }
}
