/// Exact prime-field `F_p` arithmetic (`p < 2^30`), operation counters,
/// batch Montgomery inversion, Tonelli-Shanks square roots, and SplitMix64.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FpOpWeights {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
    pub add: u64,
}

impl FpOpWeights {
    #[cfg(test)]
    pub const DEFAULT: Self = Self {
        mul: 1,
        sqr: 1,
        inv: 12,
        add: 0,
    };
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FpOpCounter {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
    pub add: u64,
}

impl FpOpCounter {
    pub fn charged(&self, w: FpOpWeights) -> u64 {
        self.mul * w.mul + self.sqr * w.sqr + self.inv * w.inv + self.add * w.add
    }

    pub fn add_assign(&mut self, rhs: Self) {
        self.mul += rhs.mul;
        self.sqr += rhs.sqr;
        self.inv += rhs.inv;
        self.add += rhs.add;
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p + a - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    (a * b) % p
}

#[inline]
pub fn fp_sqr(a: u64, p: u64) -> u64 {
    (a * a) % p
}

#[inline]
pub fn fp_add_c(a: u64, b: u64, p: u64, c: &mut FpOpCounter) -> u64 {
    c.add += 1;
    fp_add(a, b, p)
}

#[inline]
pub fn fp_sub_c(a: u64, b: u64, p: u64, c: &mut FpOpCounter) -> u64 {
    c.add += 1;
    fp_sub(a, b, p)
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut FpOpCounter) -> u64 {
    c.mul += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, c: &mut FpOpCounter) -> u64 {
    c.sqr += 1;
    fp_sqr(a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    base %= p;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    Some(fp_pow(a, p - 2, p))
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, c: &mut FpOpCounter) -> Option<u64> {
    let res = fp_inv(a, p)?;
    c.inv += 1;
    Some(res)
}

/// Montgomery simultaneous inversion of non-zero entries (`0` maps to `0`).
/// Costs `3 * (k - 1)` multiplications plus `1` inversion for `k >= 1` non-zero elements.
pub fn fp_batch_inv_c(vals: &[u64], p: u64, c: &mut FpOpCounter) -> Vec<u64> {
    let mut out = vec![0u64; vals.len()];
    let mut nz_idx = Vec::with_capacity(vals.len());
    let mut pref = Vec::with_capacity(vals.len());
    let mut acc = 1u64;
    for (idx, &v) in vals.iter().enumerate() {
        let vm = v % p;
        if vm != 0 {
            if nz_idx.is_empty() {
                acc = vm;
            } else {
                acc = fp_mul_c(acc, vm, p, c);
            }
            nz_idx.push(idx);
            pref.push(acc);
        }
    }
    if nz_idx.is_empty() {
        return out;
    }
    let mut inv_acc = fp_inv_c(acc, p, c).expect("non-zero product is invertible mod prime p");
    for k in (1..nz_idx.len()).rev() {
        let idx = nz_idx[k];
        let vm = vals[idx] % p;
        out[idx] = fp_mul_c(inv_acc, pref[k - 1], p, c);
        inv_acc = fp_mul_c(inv_acc, vm, p, c);
    }
    out[nz_idx[0]] = inv_acc;
    out
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Deterministic Tonelli-Shanks square root returning `min(y, p - y)`.
pub fn fp_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let y = fp_pow(a, (p + 1) / 4, p);
        return Some(y.min(p - y));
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
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(a, q, p);
    let mut r = fp_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = (t * t) % p;
        while tmp != 1 {
            tmp = (tmp * tmp) % p;
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (b * b) % p;
        t = ((t * c) % p) % p;
        r = (r * b) % p;
    }
    Some(r.min(p - r))
}

/// Deterministic SplitMix64 PRNG.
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

    pub fn range(&mut self, lo: u64, hi_exclusive: u64) -> u64 {
        assert!(lo < hi_exclusive);
        let span = hi_exclusive - lo;
        lo + (self.next_u64() % span)
    }
}
