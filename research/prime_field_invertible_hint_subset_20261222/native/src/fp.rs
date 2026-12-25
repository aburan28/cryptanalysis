//! Deterministic SplitMix64 PRNG and prime-field `F_p` lookup/arithmetic helpers.

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Unbiased Lemire-style uniform integer in `0..bound` (`bound > 0`).
    pub fn gen_range(&mut self, bound: usize) -> usize {
        assert!(bound > 0);
        let b = bound as u64;
        let threshold = b.wrapping_neg() % b;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return (r % b) as usize;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range(i + 1);
            slice.swap(i, j);
        }
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, modulus: u64) -> u64 {
    if modulus == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= modulus;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * base) % modulus;
        }
        base = (base * base) % modulus;
        exp >>= 1;
    }
    acc
}

pub fn is_prime_u32(n: u32) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u32;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

/// Precomputed `F_p` tables for fast zero-division inner loops (`p <= 2053`).
#[derive(Clone, Debug)]
pub struct FpTables {
    pub p: u16,
    pub p_u32: u32,
    pub barrett_40_ceil: u64,
    pub inv: Vec<u16>,
    /// `inv_diff[a * p + b] = (a - b)^{-1} mod p` (`0` when `a == b`).
    pub inv_diff: Vec<u16>,
    /// `mul_table[a * p + b] = (a * b) mod p`.
    pub mul_table: Vec<u16>,
}

impl FpTables {
    pub fn new(p: u16) -> Self {
        let pu = p as usize;
        let p_u64 = p as u64;
        let barrett_40_ceil = (1u64 << 40).div_ceil(p_u64);
        let mut inv = vec![0u16; pu];
        for (a, slot) in inv.iter_mut().enumerate().skip(1) {
            *slot = mod_pow(a as u64, p_u64 - 2, p_u64) as u16;
        }
        let mut inv_diff = vec![0u16; pu * pu];
        let mut mul_table = vec![0u16; pu * pu];
        for a in 0..pu {
            for b in 0..pu {
                mul_table[a * pu + b] = ((a * b) % pu) as u16;
                if a != b {
                    let diff = if a >= b { a - b } else { a + pu - b };
                    inv_diff[a * pu + b] = inv[diff];
                }
            }
        }
        Self {
            p,
            p_u32: p as u32,
            barrett_40_ceil,
            inv,
            inv_diff,
            mul_table,
        }
    }

    /// Branchless exact 40-bit Barrett reduction for any `prod < 2 * p^2` (`p <= 2053`):
    /// since `2 * p^3 <= 1.73e10 << 2^40 = 1.10e12`, `floor(prod * ceil(2^40 / p) / 2^40) == prod / p` identically!
    #[inline(always)]
    pub fn reduce_prod(&self, prod: u32) -> u16 {
        let q = (((prod as u64) * self.barrett_40_ceil) >> 40) as u32;
        (prod - q * self.p_u32) as u16
    }

    #[inline]
    pub fn add(&self, a: u16, b: u16) -> u16 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub(&self, a: u16, b: u16) -> u16 {
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline(always)]
    pub fn mul(&self, a: u16, b: u16) -> u16 {
        self.reduce_prod((a as u32) * (b as u32))
    }

    #[inline]
    pub fn neg(&self, a: u16) -> u16 {
        if a == 0 { 0 } else { self.p - a }
    }
}
