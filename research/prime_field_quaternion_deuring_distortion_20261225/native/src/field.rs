//! Exact zero-dep F_p, F_{p^2}, F_{p^3} arithmetic, primality, and PRNG primitives.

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
        if upper <= 1 {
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

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let pm = p as u128;
    (if s >= pm { s - pm } else { s }) as u64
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

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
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
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x as u128) + 1) * ((x as u128) + 1) <= n as u128 {
        x += 1;
    }
    x
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let next = (x + n / x) >> 1;
        if next >= x {
            return x;
        }
        x = next;
    }
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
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
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

/// Legendre symbol (a / p) for odd prime p: returns 0, 1, or -1.
pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(a, (p + 1) >> 2, p);
        return if mul_mod(r, r, p) == a { Some(r) } else { None };
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

/// Find canonical non-residue in F_p: returns p - 1 if p == 3 mod 4, else smallest QNR.
pub fn canonical_qnr(p: u64) -> u64 {
    if p % 4 == 3 {
        return p - 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    z
}

/// Fundamental discriminant decomposition of -abs_d (where -abs_d == 0 or 1 mod 4).
/// Returns (abs_d_k, conductor_f) such that abs_d == f^2 * abs_d_k and -abs_d_k is fundamental.
pub fn fundamental_discriminant(abs_d: u128) -> (u128, u128) {
    let mut rem = abs_d;
    let mut f = 1u128;
    let mut d = 2u128;
    while d * d <= rem {
        while rem.is_multiple_of(d * d) {
            let cand = rem / (d * d);
            // Keep -cand == 0 or 1 mod 4, i.e., cand == 0 or 3 mod 4.
            let m4 = cand % 4;
            if m4 == 0 || m4 == 3 {
                rem = cand;
                f *= d;
            } else {
                break;
            }
        }
        d = if d == 2 { 3 } else { d + 2 };
        if d > 100_000 {
            break;
        }
    }
    // Check if rem itself is a square factor times small residue
    (rem, f)
}

/// Element of F_{p^2} = F_p[w] / (w^2 - qnr), where qnr = p - 1 for p == 3 mod 4 (so w = i_0).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };
    pub const IMAG: Self = Self { c0: 0, c1: 1 };

    #[inline]
    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0 }
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    #[inline]
    pub fn is_one(self) -> bool {
        self.c0 == 1 && self.c1 == 0
    }

    #[inline]
    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, rhs.c0, p),
            c1: add_mod(self.c1, rhs.c1, p),
        }
    }

    #[inline]
    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, rhs.c0, p),
            c1: sub_mod(self.c1, rhs.c1, p),
        }
    }

    #[inline]
    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: neg_mod(self.c0, p),
            c1: neg_mod(self.c1, p),
        }
    }

    #[inline]
    pub fn mul(self, rhs: Self, p: u64, qnr: u64) -> Self {
        let a0b0 = mul_mod(self.c0, rhs.c0, p);
        let a1b1 = mul_mod(self.c1, rhs.c1, p);
        let c0 = add_mod(a0b0, mul_mod(a1b1, qnr, p), p);
        let c1 = add_mod(mul_mod(self.c0, rhs.c1, p), mul_mod(self.c1, rhs.c0, p), p);
        Self { c0, c1 }
    }

    #[inline]
    pub fn sq(self, p: u64, qnr: u64) -> Self {
        self.mul(self, p, qnr)
    }

    /// Frobenius x -> x^p = c0 - c1 * w (exact since w^p = w * (qnr)^{(p-1)/2} = -w).
    #[inline]
    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: neg_mod(self.c1, p),
        }
    }

    #[inline]
    pub fn norm(self, p: u64, qnr: u64) -> u64 {
        sub_mod(
            mul_mod(self.c0, self.c0, p),
            mul_mod(mul_mod(self.c1, self.c1, p), qnr, p),
            p,
        )
    }

    pub fn inv(self, p: u64, qnr: u64) -> Option<Self> {
        let n = self.norm(p, qnr);
        let n_inv = inv_mod(n, p)?;
        Some(Self {
            c0: mul_mod(self.c0, n_inv, p),
            c1: mul_mod(neg_mod(self.c1, p), n_inv, p),
        })
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64, qnr: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p, qnr);
            }
            self = self.sq(p, qnr);
            exp >>= 1;
        }
        res
    }

    /// Square root in F_{p^2} (used to sample points in E(F_{p^2}) \ E(F_p)).
    pub fn sqrt(self, p: u64, qnr: u64) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::ZERO);
        }
        if self.c1 == 0 {
            if let Some(r) = sqrt_mod(self.c0, p) {
                return Some(Self { c0: r, c1: 0 });
            }
            // c0 is QNR, so c0 / qnr is QR
            let qnr_inv = inv_mod(qnr, p)?;
            let r = sqrt_mod(mul_mod(self.c0, qnr_inv, p), p)?;
            return Some(Self { c0: 0, c1: r });
        }
        let n = self.norm(p, qnr);
        let d = sqrt_mod(n, p)?;
        let inv2 = inv_mod(2, p)?;
        let cand1 = mul_mod(add_mod(self.c0, d, p), inv2, p);
        let x0 = if let Some(r) = sqrt_mod(cand1, p) {
            r
        } else {
            let cand2 = mul_mod(sub_mod(self.c0, d, p), inv2, p);
            sqrt_mod(cand2, p)?
        };
        if x0 == 0 {
            return None;
        }
        let x1 = mul_mod(self.c1, inv_mod(add_mod(x0, x0, p), p)?, p);
        let res = Self { c0: x0, c1: x1 };
        if res.sq(p, qnr) == self {
            Some(res)
        } else {
            None
        }
    }
}

/// Element of F_{p^3} = F_p[t] / (t^3 - t - c_irred), used for non-vacuous pi^2(P) == [-p]P != P.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    poly_trim(&mut a);
    if b.is_empty() {
        return a;
    }
    let db = b.len() - 1;
    let inv_lead = inv_mod(b[db], p).unwrap();
    while a.len() >= b.len() {
        let da = a.len() - 1;
        let coeff = mul_mod(a[da], inv_lead, p);
        let shift = da - db;
        for (i, &bi) in b.iter().enumerate() {
            a[shift + i] = sub_mod(a[shift + i], mul_mod(coeff, bi, p), p);
        }
        poly_trim(&mut a);
    }
    a
}

fn poly_gcd_deg(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> usize {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem(a, &b, p);
        a = b;
        b = r;
    }
    a.len().saturating_sub(1)
}

pub fn find_irred_cubic_c(p: u64) -> u64 {
    // t^3 - t - c is irreducible over F_p iff it has no root in F_p,
    // equivalently gcd(t^3 - t - c, t^p - t) has degree 0.
    for c in 1..p {
        let t = Fp3 { c0: 0, c1: 1, c2: 0 };
        let tp = t.pow(p, p, c);
        let tp_minus_t = vec![tp.c0, sub_mod(tp.c1, 1, p), tp.c2];
        let f_poly = vec![neg_mod(c, p), p - 1, 0, 1];
        if poly_gcd_deg(f_poly, tp_minus_t, p) == 0 {
            return c;
        }
    }
    1
}

impl Fp3 {
    pub const ZERO: Self = Self { c0: 0, c1: 0, c2: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0, c2: 0 };

    #[inline]
    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0 && self.c2 == 0
    }

    #[inline]
    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, rhs.c0, p),
            c1: add_mod(self.c1, rhs.c1, p),
            c2: add_mod(self.c2, rhs.c2, p),
        }
    }

    #[inline]
    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, rhs.c0, p),
            c1: sub_mod(self.c1, rhs.c1, p),
            c2: sub_mod(self.c2, rhs.c2, p),
        }
    }

    #[inline]
    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: neg_mod(self.c0, p),
            c1: neg_mod(self.c1, p),
            c2: neg_mod(self.c2, p),
        }
    }

    /// Multiply modulo t^3 - t - c (so t^3 = t + c, t^4 = t^2 + c*t).
    #[inline]
    pub fn mul(self, rhs: Self, p: u64, c: u64) -> Self {
        let d0 = mul_mod(self.c0, rhs.c0, p);
        let d1 = add_mod(mul_mod(self.c0, rhs.c1, p), mul_mod(self.c1, rhs.c0, p), p);
        let d2 = add_mod(
            add_mod(mul_mod(self.c0, rhs.c2, p), mul_mod(self.c1, rhs.c1, p), p),
            mul_mod(self.c2, rhs.c0, p),
            p,
        );
        let d3 = add_mod(mul_mod(self.c1, rhs.c2, p), mul_mod(self.c2, rhs.c1, p), p);
        let d4 = mul_mod(self.c2, rhs.c2, p);
        // Reduce d3*t^3 = d3*t + d3*c, d4*t^4 = d4*t^2 + d4*c*t
        let c0 = add_mod(d0, mul_mod(d3, c, p), p);
        let c1 = add_mod(add_mod(d1, d3, p), mul_mod(d4, c, p), p);
        let c2 = add_mod(d2, d4, p);
        Self { c0, c1, c2 }
    }

    #[inline]
    pub fn sq(self, p: u64, c: u64) -> Self {
        self.mul(self, p, c)
    }

    pub fn pow(mut self, mut exp: u64, p: u64, c: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p, c);
            }
            self = self.sq(p, c);
            exp >>= 1;
        }
        res
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64, c: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p, c);
            }
            self = self.sq(p, c);
            exp >>= 1;
        }
        res
    }

    pub fn inv(self, p: u64, c: u64) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        // Fermat inverse: x^{p^3 - 2} = x^{p^2 + p} / Norm(x)
        let xp = self.pow(p, p, c);
        let xp2 = xp.pow(p, p, c);
        let adj = xp.mul(xp2, p, c);
        let norm = self.mul(adj, p, c);
        let n_inv = inv_mod(norm.c0, p)?;
        Some(Self {
            c0: mul_mod(adj.c0, n_inv, p),
            c1: mul_mod(adj.c1, n_inv, p),
            c2: mul_mod(adj.c2, n_inv, p),
        })
    }

    pub fn sqrt(self, p: u64, c: u64) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::ZERO);
        }
        // For p == 3 mod 4, p^3 == 3 mod 4! So sqrt(a) = a^{(p^3 + 1) / 4}.
        if p % 4 == 3 {
            let p128 = p as u128;
            let exp = (p128 * p128 * p128 + 1) / 4;
            let r = self.pow_u128(exp, p, c);
            if r.sq(p, c) == self {
                return Some(r);
            }
        }
        None
    }
}
