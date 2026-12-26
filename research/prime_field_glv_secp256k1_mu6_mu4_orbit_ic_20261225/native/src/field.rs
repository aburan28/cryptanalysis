//! Exact prime-field arithmetic, deterministic Miller-Rabin primality,
//! Tonelli-Shanks square roots, and SplitMix64 PRNG.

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

    pub fn gen_nonzero(&mut self, bound: u64) -> u64 {
        1 + self.gen_range(bound - 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mul_mod_counted(a: u64, b: u64, m: u64, fmul: &mut u64) -> u64 {
    *fmul += 1;
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (i128::from(m), i128::from(a % m));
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
        t += i128::from(m);
    }
    Some(t as u64)
}

#[inline]
pub fn inv_mod_counted(a: u64, m: u64, fmul: &mut u64) -> Option<u64> {
    // Charge standard constant-factor field-inversion cost (~log2(m) squarings/muls
    // or EEA equivalent ~10 fmuls; we charge exact Fermat inversion bit-cost 12 fmuls
    // uniformly across all curve ops so fmul comparisons stay apples-to-apples).
    *fmul += 12;
    inv_mod(a, m)
}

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
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    // Deterministic witness set valid for all u64.
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450_775, 9_780_504, 1_795_265_022];
    for &a in &BASES {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = pow_mod(a_mod, d, n);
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

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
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
    let mut r = pow_mod(n, q.div_ceil(2), p);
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

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << (n.ilog2() / 2 + 1);
    loop {
        let y = (x + n / x) / 2;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// Cornacchia's algorithm: solve x^2 + d * y^2 = m for prime p (m = p or 4*p).
pub fn cornacchia(d: u64, m: u64) -> Option<(u64, u64)> {
    // For m = p (d = 1, p == 1 mod 4) or m = 4p (d = 3, p == 1 mod 3).
    let p = if d == 3 && m.is_multiple_of(4) {
        m / 4
    } else {
        m
    };
    let neg_d = sub_mod(0, d % p, p);
    let mut r0 = sqrt_mod(neg_d, p)?;
    if d == 3 {
        if r0 % 2 != 1 {
            r0 = p - r0;
        }
        // r0^2 == -3 mod 4p
        let mut a = 2 * p;
        let mut b = r0;
        let limit = isqrt_u128(u128::from(m)) as u64;
        while b > limit {
            let rem = a % b;
            a = b;
            b = rem;
        }
        let rhs = m.checked_sub(b.checked_mul(b)?)?;
        if !rhs.is_multiple_of(d) {
            return None;
        }
        let y2 = rhs / d;
        let y = isqrt_u128(u128::from(y2)) as u64;
        if y * y == y2 {
            return Some((b, y));
        }
        None
    } else {
        if r0 < p / 2 {
            r0 = p - r0;
        }
        let mut a = p;
        let mut b = r0;
        let limit = isqrt_u128(u128::from(p)) as u64;
        while b > limit {
            let rem = a % b;
            a = b;
            b = rem;
        }
        let rhs = p.checked_sub(b.checked_mul(b)?)?;
        if !rhs.is_multiple_of(d) {
            return None;
        }
        let y2 = rhs / d;
        let y = isqrt_u128(u128::from(y2)) as u64;
        if y * y == y2 {
            return Some((b, y));
        }
        None
    }
}
