//! Exact prime-field arithmetic, deterministic Miller-Rabin primality, and SplitMix64 PRNG.

pub const M31: u64 = 2_147_483_647; // 2^31 - 1 (Mersenne prime)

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

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        debug_assert!(bound > 0);
        (self.next_u64() % (bound as u64)) as usize
    }

    #[inline]
    pub fn next_nonzero_mod(&mut self, modulus: u64) -> u64 {
        debug_assert!(modulus > 1);
        1 + (self.next_u64() % (modulus - 1))
    }

    #[inline]
    pub fn next_mod(&mut self, modulus: u64) -> u64 {
        self.next_u64() % modulus
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let m128 = m as u128;
    if s >= m128 {
        (s - m128) as u64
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
    if m == M31 {
        return mul_m31(a, b);
    }
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

/// Exact division-free modular multiplication modulo M31 = 2^31 - 1.
#[inline]
pub fn mul_m31(a: u64, b: u64) -> u64 {
    let prod = a * b;
    let lo = prod & M31;
    let hi = prod >> 31;
    let mut s = lo + hi;
    s = (s & M31) + (s >> 31);
    if s >= M31 {
        s - M31
    } else {
        s
    }
}

/// Exact division-free modular addition modulo M31 = 2^31 - 1.
#[inline]
pub fn add_m31(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= M31 {
        s - M31
    } else {
        s
    }
}

/// Exact division-free modular subtraction modulo M31 = 2^31 - 1.
#[inline]
pub fn sub_m31(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        M31 - (b - a)
    }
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

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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

/// Deterministic Miller-Rabin primality test valid for all u64.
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
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

/// Integer square root floor(sqrt(n)).
pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > (n as u128) {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= (n as u128) {
        x += 1;
    }
    x
}

/// Sieve the first `count` rational primes.
pub fn first_primes(count: usize) -> Vec<u64> {
    let mut primes = Vec::with_capacity(count);
    let mut cand = 2u64;
    while primes.len() < count {
        if is_prime_u64(cand) {
            primes.push(cand);
        }
        cand += if cand == 2 { 1 } else { 2 };
    }
    primes
}
