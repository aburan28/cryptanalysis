//! Exact prime-field F_p, quadratic extension F_{p^2} = F_p[i]/(i^2+1), primality, and PRNG.

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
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

    pub fn gen_scalar(&mut self, n: u64) -> u64 {
        1 + self.gen_range(n - 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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

pub fn is_prime(n: u64) -> bool {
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'witness: for &a in &BASES {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

pub fn legendre(a: u64, p: u64) -> i8 {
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

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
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

pub fn factor_u64(mut n: u64) -> Vec<u64> {
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        primes.push(n);
    }
    primes
}

/// Exact element a + b*i in F_{p^2} = F_p[i]/(i^2 + 1) for p == 3 (mod 4).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn new(c0: u64, c1: u64, p: u64) -> Self {
        Self {
            c0: c0 % p,
            c1: c1 % p,
        }
    }

    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, rhs.c0, p),
            c1: add_mod(self.c1, rhs.c1, p),
        }
    }

    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, rhs.c0, p),
            c1: sub_mod(self.c1, rhs.c1, p),
        }
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: neg_mod(self.c1, p),
        }
    }

    /// Karatsuba F_{p^2} multiplication: 3 F_p multiplications.
    pub fn mul(self, rhs: Self, p: u64, fmuls: &mut u64) -> Self {
        let aa = mul_mod(self.c0, rhs.c0, p);
        let bb = mul_mod(self.c1, rhs.c1, p);
        let s1 = add_mod(self.c0, self.c1, p);
        let s2 = add_mod(rhs.c0, rhs.c1, p);
        let cross = mul_mod(s1, s2, p);
        *fmuls += 3;
        Self {
            c0: sub_mod(aa, bb, p),
            c1: sub_mod(sub_mod(cross, aa, p), bb, p),
        }
    }

    /// F_{p^2} squaring: 2 F_p multiplications: (a+b)(a-b) + 2ab*i.
    pub fn square(self, p: u64, fmuls: &mut u64) -> Self {
        let apb = add_mod(self.c0, self.c1, p);
        let amb = sub_mod(self.c0, self.c1, p);
        let re = mul_mod(apb, amb, p);
        let ab = mul_mod(self.c0, self.c1, p);
        *fmuls += 2;
        Self {
            c0: re,
            c1: add_mod(ab, ab, p),
        }
    }

    pub fn inv(self, p: u64, fmuls: &mut u64) -> Option<Self> {
        let n0 = mul_mod(self.c0, self.c0, p);
        let n1 = mul_mod(self.c1, self.c1, p);
        let norm = add_mod(n0, n1, p);
        let inv_n = inv_mod(norm, p)?;
        let c0 = mul_mod(self.c0, inv_n, p);
        let c1 = mul_mod(neg_mod(self.c1, p), inv_n, p);
        *fmuls += 4;
        Some(Self { c0, c1 })
    }

    pub fn pow(mut self, mut exp: u64, p: u64, fmuls: &mut u64) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, p, fmuls);
            }
            self = self.square(p, fmuls);
            exp >>= 1;
        }
        acc
    }
}
