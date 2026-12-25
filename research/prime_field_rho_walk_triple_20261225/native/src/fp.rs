//! Prime-field arithmetic F_p (p < 2^31) with 32-bit Montgomery multiplication,
//! Montgomery simultaneous batch inversion, deterministic primality, and exact op counters.

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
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

    #[inline]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Fast bijective 64-bit mixer for deterministic walk hashes & best-of-k scoring.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Exact field operation counter.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + self.fsqr + 30 * self.finv
    }
}

/// Standard modular arithmetic helpers over u64 (for prime p < 2^31 or scalar order r < 2^32).
#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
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

/// Extended Euclidean modular inverse; returns None if gcd(a, m) != 1.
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
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    // Deterministic witness set for all n < 2^64.
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// 32-bit Montgomery field context for odd prime p < 2^31 (R = 2^32).
#[derive(Clone, Copy, Debug)]
pub struct MontCtx {
    pub p: u32,
    pub p_inv_neg: u32, // -p^{-1} mod 2^32
    pub r_mod_p: u32,   // 2^32 mod p (Montgomery representation of 1)
    pub r2_mod_p: u32,  // 2^64 mod p (for to_mont)
}

impl MontCtx {
    pub fn new(p: u32) -> Self {
        assert!(p > 2 && (p & 1) == 1 && p < (1u32 << 31));
        // Newton iteration for p^{-1} mod 2^32.
        let mut inv = 1u32;
        for _ in 0..5 {
            inv = inv.wrapping_mul(2u32.wrapping_sub(p.wrapping_mul(inv)));
        }
        let p_inv_neg = inv.wrapping_neg();
        let p64 = p as u64;
        let r_mod_p = ((1u64 << 32) % p64) as u32;
        let r2_mod_p = (((r_mod_p as u64) * (r_mod_p as u64)) % p64) as u32;
        Self {
            p,
            p_inv_neg,
            r_mod_p,
            r2_mod_p,
        }
    }

    #[inline(always)]
    pub fn reduce(&self, t: u64) -> u32 {
        let m = (t as u32).wrapping_mul(self.p_inv_neg);
        let u = ((t + (m as u64) * (self.p as u64)) >> 32) as u32;
        if u >= self.p { u - self.p } else { u }
    }

    #[inline(always)]
    pub fn encode(&self, x: u32) -> u32 {
        let x = x % self.p;
        self.reduce((x as u64) * (self.r2_mod_p as u64))
    }

    #[inline(always)]
    pub fn decode(&self, x: u32) -> u32 {
        self.reduce(x as u64)
    }

    #[inline(always)]
    pub fn one(&self) -> u32 {
        self.r_mod_p
    }

    #[inline(always)]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline(always)]
    pub fn sub(&self, a: u32, b: u32) -> u32 {
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline(always)]
    pub fn neg(&self, a: u32) -> u32 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline(always)]
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        self.reduce((a as u64) * (b as u64))
    }

    #[inline(always)]
    pub fn sqr(&self, a: u32) -> u32 {
        self.reduce((a as u64) * (a as u64))
    }

    /// Invert a Montgomery element (returns 0 if input is 0).
    #[inline]
    pub fn inv(&self, a: u32) -> u32 {
        if a == 0 {
            return 0;
        }
        let std = self.decode(a);
        let inv_std = inv_mod(std as u64, self.p as u64).unwrap_or(0) as u32;
        self.encode(inv_std)
    }

    /// Montgomery simultaneous batch inversion in Montgomery domain.
    /// Zero inputs map to 0 safely without corrupting nonzero entries.
    /// Records exact fmul (3*(n-1) for n>=1) and 1 finv.
    #[inline]
    pub fn batch_inv(&self, inputs: &[u32], scratch: &mut [u32], out: &mut [u32], ops: &mut OpCounter) {
        let n = inputs.len();
        debug_assert_eq!(scratch.len(), n);
        debug_assert_eq!(out.len(), n);
        if n == 0 {
            return;
        }
        if n == 1 {
            out[0] = self.inv(inputs[0]);
            ops.finv += 1;
            return;
        }
        let one = self.one();
        let mut acc = one;
        for i in 0..n {
            scratch[i] = acc;
            let v = if inputs[i] == 0 { one } else { inputs[i] };
            acc = self.mul(acc, v);
        }
        // Prefix products used (n - 1) non-trivial muls (i=0 multiplied by one).
        ops.fmul += (n as u64) - 1;
        let mut inv_acc = self.inv(acc);
        ops.finv += 1;
        for i in (0..n).rev() {
            if inputs[i] == 0 {
                out[i] = 0;
            } else {
                out[i] = self.mul(inv_acc, scratch[i]);
                inv_acc = self.mul(inv_acc, inputs[i]);
            }
        }
        ops.fmul += 2 * ((n as u64) - 1);
    }
}
