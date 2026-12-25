//! Exact operation-counted prime-field `F_p` arithmetic (`p < 2^31`) and SplitMix64 PRNG.

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub add: u64,
    pub mul: u64,
    pub inv: u64,
}

impl OpCounts {
    pub fn add_assign(&mut self, other: OpCounts) {
        self.add += other.add;
        self.mul += other.mul;
        self.inv += other.inv;
    }
}

#[derive(Debug, Clone)]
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

    pub fn range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.add += 1;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.add += 1;
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64, ops: &mut OpCounts) -> u64 {
    if a == 0 {
        0
    } else {
        ops.add += 1;
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.mul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sq(a: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.mul += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounts) -> u64 {
    base %= p;
    let mut acc = 1u64 % p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sq(base, p, ops);
        }
    }
    acc
}

pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounts) -> u64 {
    let a = a % p;
    assert!(a != 0, "division by zero in F_p");
    ops.inv += 1;
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
    assert_eq!(r, 1, "element not invertible mod p");
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

pub fn fp_legendre(a: u64, p: u64, ops: &mut OpCounts) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let e = fp_pow(a, (p - 1) / 2, p, ops);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root in `F_p` (returns smaller root `<= p/2`).
pub fn fp_sqrt(a: u64, p: u64, ops: &mut OpCounts) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_legendre(a, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(a, (p + 1) / 4, p, ops);
        let r_min = r.min(p - r);
        return Some(r_min);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_legendre(z, p, ops) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, ops);
    let mut t = fp_pow(a, q, p, ops);
    let mut r = fp_pow(a, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_sq(t, p, ops);
        while tt != 1 {
            tt = fp_sq(tt, p, ops);
            i += 1;
            assert!(i < m);
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_sq(b, p, ops);
        }
        m = i;
        c = fp_sq(b, p, ops);
        t = fp_mul(t, c, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    Some(r.min(p - r))
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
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
