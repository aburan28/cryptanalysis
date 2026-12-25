//! Exact 64-bit prime-field arithmetic (`F_p` and `F_r`), Montgomery batch
//! inversion, deterministic 64-bit primality testing, modular square roots,
//! and domain-separated SplitMix64 PRNG.

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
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
        m - (a % m)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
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
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        let next_t = t - q * new_t;
        t = new_t;
        new_t = next_t;
        let next_r = r - q * new_r;
        r = new_r;
        new_r = next_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

/// Simultaneous Montgomery inversion modulo prime `m`.
/// Zero entries remain `0` in the returned vector; returns `(inverses, muls_charged)`.
pub fn batch_inv_mod(vals: &[u64], m: u64) -> (Vec<u64>, u64) {
    let mut prefix = Vec::with_capacity(vals.len());
    let mut out = vec![0u64; vals.len()];
    let mut acc = 1u64;
    let mut muls = 0u64;
    let mut nonzeros = 0usize;
    for &v in vals {
        let vm = v % m;
        prefix.push(acc);
        if vm != 0 {
            if nonzeros > 0 {
                acc = mul_mod(acc, vm, m);
                muls += 1;
            } else {
                acc = vm;
            }
            nonzeros += 1;
        }
    }
    if nonzeros == 0 {
        return (out, 0);
    }
    let mut inv_acc = inv_mod(acc, m).expect("prime modulus batch_inv_mod");
    muls += 1; // charge modular inversion slot
    let mut seen_tail = 0usize;
    for idx in (0..vals.len()).rev() {
        let vm = vals[idx] % m;
        if vm != 0 {
            seen_tail += 1;
            if seen_tail == nonzeros {
                out[idx] = inv_acc;
            } else {
                out[idx] = mul_mod(inv_acc, prefix[idx], m);
                inv_acc = mul_mod(inv_acc, vm, m);
                muls += 2;
            }
        }
    }
    (out, muls)
}

/// Deterministic Miller-Rabin for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    let bases = [
        2u64,
        325,
        9375,
        28178,
        450775,
        9780504,
        1795265022,
    ];
    'witness: for a in bases {
        let a = a % n;
        if a == 0 {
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

/// Tonelli-Shanks square root modulo an odd prime `p`.
pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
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

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn domain_seeded(arm_tag: u64, n_bits: u32, fb_size: usize, arity_m: usize, seed: u64) -> Self {
        let mut s = Self::new(seed ^ 0x4c34_4334_2026_1221);
        let h0 = s.next_u64() ^ arm_tag;
        let h1 = ((n_bits as u64) << 40) ^ ((fb_size as u64) << 16) ^ (arity_m as u64);
        let mut s2 = Self::new(h0.wrapping_add(h1.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        let _ = s2.next_u64();
        s2
    }

    #[inline]
    pub fn hash_u64(mut z: u64) -> u64 {
        z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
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
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}
