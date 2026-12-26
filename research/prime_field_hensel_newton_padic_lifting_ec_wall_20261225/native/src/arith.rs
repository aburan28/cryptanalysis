#![forbid(unsafe_code)]

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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

    pub fn gen_range_u64(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        if bound == 1 {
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

    pub fn gen_range_u128(&mut self, bound: u128) -> u128 {
        debug_assert!(bound > 0);
        if bound <= u64::MAX as u128 {
            return self.gen_range_u64(bound as u64) as u128;
        }
        let zone = u128::MAX - (u128::MAX % bound);
        loop {
            let hi = self.next_u64() as u128;
            let lo = self.next_u64() as u128;
            let v = (hi << 64) | lo;
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    let rem = m - a;
    if b >= rem {
        b - rem
    } else {
        a + b
    }
}

#[inline]
pub fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

/// Exact overflow-free `(a * b) % m` for any `m > 0` up to `u128::MAX`.
/// Uses fast direct multiplication when `m <= (1u128 << 64)` and binary double-and-add otherwise.
#[inline]
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let mut x = a % m;
    let mut y = b % m;
    if m <= (1u128 << 64) {
        return (x * y) % m;
    }
    if x < y {
        std::mem::swap(&mut x, &mut y);
    }
    let mut acc: u128 = 0;
    while y > 0 {
        if (y & 1) == 1 {
            acc = add_mod_u128(acc, x, m);
        }
        x = add_mod_u128(x, x, m);
        y >>= 1;
    }
    acc
}

/// Exact `u128` power `base^exp`.
pub fn pow_u128(base: u128, exp: u32) -> u128 {
    let mut res = 1u128;
    for _ in 0..exp {
        res = res.checked_mul(base).expect("u128 power overflow");
    }
    res
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Modular inverse `a^{-1} mod m` using unsigned extended Euclidean algorithm (no i128 overflow).
pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return None;
    }
    let mut r0 = m;
    let mut r1 = a % m;
    if r1 == 0 {
        return None;
    }
    let mut t0: u128 = 0;
    let mut t1: u128 = 1;
    while r1 != 0 {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        r0 = r1;
        r1 = r2;
        let qt1 = mul_mod_u128(q, t1, m);
        let t2 = sub_mod_u128(t0, qt1, m);
        t0 = t1;
        t1 = t2;
    }
    if r0 == 1 {
        Some(t0 % m)
    } else {
        None
    }
}

/// Chinese Remainder Theorem for coprime moduli `m1, m2`.
pub fn crt_u128(r1: u128, m1: u128, r2: u128, m2: u128) -> Option<u128> {
    let inv = inv_mod_u128(m1 % m2, m2)?;
    let diff = sub_mod_u128(r2 % m2, r1 % m2, m2);
    let k = mul_mod_u128(diff, inv, m2);
    Some((r1 % m1) + m1 * k)
}

/// Exact `q`-adic valuation `v_q(val)` capped at `max_cap` when `val == 0`.
pub fn q_adic_valuation(mut val: u128, q: u128, max_cap: u32) -> u32 {
    if val == 0 {
        return max_cap;
    }
    let mut v = 0u32;
    while v < max_cap && val.is_multiple_of(q) {
        val /= q;
        v += 1;
    }
    v
}

/// Exhaustive trial-divisor check returning the count of non-trivial divisors `1 < d < n`.
pub fn count_nontrivial_factors_u64(n: u64) -> u64 {
    if n < 4 {
        return 0;
    }
    let mut count = 0u64;
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            count += 1;
            if d * d != n {
                count += 1;
            }
        }
        d += 1;
    }
    count
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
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

#[inline]
pub fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u128;
    let mut b = (base % m) as u128;
    let mm = m as u128;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = (res * b) % mm;
        }
        b = (b * b) % mm;
        exp >>= 1;
    }
    let _ = &mut base;
    res as u64
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = pow_mod_u64(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Exact Tonelli–Shanks square root modulo odd prime `p`.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(n, q, p);
    let mut r = pow_mod_u64(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = ((t as u128 * t as u128) % p as u128) as u64;
        while t2 != 1 {
            t2 = ((t2 as u128 * t2 as u128) % p as u128) as u64;
            i += 1;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    Some(r)
}
