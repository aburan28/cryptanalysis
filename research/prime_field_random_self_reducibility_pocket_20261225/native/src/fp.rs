//! Prime-field arithmetic, deterministic PRNG, primality, and number-theoretic helpers.

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform integer in `[0, bound)`.
    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    /// Uniform integer in `[lo, hi]` inclusive.
    #[inline]
    pub fn gen_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

/// Stateless 64-bit mixer for deterministic walk partitions.
#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Exact prime-field operation counter (`fmul_eq = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounter {
    #[inline]
    pub fn fmul_eq(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: &FieldCounter) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, m: u64, c: &mut FieldCounter) -> u64 {
    c.fmul += 1;
    mod_mul(a, b, m)
}

#[inline]
pub fn mod_sqr_c(a: u64, m: u64, c: &mut FieldCounter) -> u64 {
    c.fmul += 1;
    mod_mul(a, a, m)
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Extended Euclidean modular inverse of `a mod m` (returns `None` if `gcd(a, m) != 1`).
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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
    Some(t as u64)
}

#[inline]
pub fn mod_inv_c(a: u64, m: u64, c: &mut FieldCounter) -> Option<u64> {
    c.finv += 1;
    mod_inv(a, m)
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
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
    'outer: for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Legendre symbol `(a / p)` in `{-1, 0, 1}` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) >> 2, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, (q + 1) >> 1, p);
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

/// Trial factorization of `n` returning distinct prime factors.
pub fn distinct_prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out
}

/// Smallest integer `s` such that `s * s >= n`.
pub fn isqrt_ceil(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let s = (n as f64).sqrt().floor() as u64;
    let mut r = s;
    while (r as u128) * (r as u128) < (n as u128) {
        r += 1;
    }
    while r > 0 && ((r - 1) as u128) * ((r - 1) as u128) >= (n as u128) {
        r -= 1;
    }
    r
}

/// Largest prime factor of `x` (returns `1` for `x <= 1`).
pub fn largest_prime_factor(mut x: u64) -> u64 {
    if x <= 1 {
        return 1;
    }
    let mut lpf = 1u64;
    while (x & 1) == 0 {
        lpf = 2;
        x >>= 1;
    }
    let mut d = 3u64;
    while d * d <= x {
        while x.is_multiple_of(d) {
            lpf = d;
            x /= d;
        }
        d += 2;
    }
    if x > 1 {
        lpf = x;
    }
    lpf
}
