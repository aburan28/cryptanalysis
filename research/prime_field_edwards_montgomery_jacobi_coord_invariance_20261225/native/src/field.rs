#![forbid(unsafe_code)]

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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
        debug_assert!(bound > 0);
        // Rejection sampling for exact uniformity
        let thresh = bound.wrapping_neg() % bound;
        loop {
            let v = self.next_u64();
            if v >= thresh {
                return v % bound;
            }
        }
    }
}

/// Instrumented prime-field multiplication counter (tracks muls + squarings + inversions).
#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl FieldCounter {
    pub fn total_fmul(&self) -> u64 {
        self.muls + self.sqrs
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    let p128 = p as u128;
    if s >= p128 { (s - p128) as u64 } else { s as u64 }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut FieldCounter) -> u64 {
    c.muls += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, c: &mut FieldCounter) -> u64 {
    c.sqrs += 1;
    fp_mul(a, a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_pow_c(mut base: u64, mut exp: u64, p: u64, c: &mut FieldCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul_c(res, base, p, c);
        }
        if exp > 1 {
            base = fp_sqr_c(base, p, c);
        }
        exp >>= 1;
    }
    res
}

/// Fermat inversion mod prime `p` (uncounted, for setup/verification).
pub fn fp_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "fp_inv(0)");
    fp_pow(a, p - 2, p)
}

/// Counted Fermat inversion mod prime `p` (accounts for real modular exponentiation cost).
pub fn fp_inv_c(a: u64, p: u64, c: &mut FieldCounter) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "fp_inv_c(0)");
    c.invs += 1;
    fp_pow_c(a, p - 2, p, c)
}

/// Montgomery simultaneous batch inversion of `vals` (zeros left as 0).
pub fn fp_batch_inv_c(vals: &[u64], p: u64, c: &mut FieldCounter) -> Vec<u64> {
    let n = vals.len();
    let mut out = vec![0u64; n];
    if n == 0 {
        return out;
    }
    let mut prefix = vec![1u64; n];
    let mut acc = 1u64;
    for i in 0..n {
        prefix[i] = acc;
        if vals[i] != 0 {
            acc = fp_mul_c(acc, vals[i], p, c);
        }
    }
    let mut inv_acc = fp_inv_c(acc, p, c);
    for i in (0..n).rev() {
        if vals[i] != 0 {
            out[i] = fp_mul_c(inv_acc, prefix[i], p, c);
            inv_acc = fp_mul_c(inv_acc, vals[i], p, c);
        }
    }
    out
}

/// Legendre symbol `(a / p)` in `{-1, 0, 1}` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = fp_pow(v, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli–Shanks square root mod odd prime `p`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

/// Deterministic Miller–Rabin primality test valid for all `u64`.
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
