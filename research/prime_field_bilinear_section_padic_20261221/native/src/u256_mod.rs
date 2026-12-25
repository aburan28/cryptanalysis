#![forbid(unsafe_code)]

//! Exact zero-dependency 128-bit and 256-bit modular arithmetic for `Z / p^8 Z` (`u128`, since
//! `2099^8 < 2^89`) and `Z / p^15 Z` (`U256 = [u64; 4]`, since `2099^15 < 2^166 < 2^256`).

/// Exact `(a * b) % m` for `a, b < m < 2^127` using 256-bit intermediate binary long reduction.
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    debug_assert!(m > 0);
    let a = a % m;
    let b = b % m;
    if a == 0 || b == 0 {
        return 0;
    }
    if let Some(prod) = a.checked_mul(b) {
        return prod % m;
    }
    let prod = U256::mul_u128(a, b);
    prod.rem_u128(m)
}

#[inline]
pub fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    if a >= b { a - b } else { m - (b - a) }
}

#[inline]
pub fn neg_mod_u128(a: u128, m: u128) -> u128 {
    let r = a % m;
    if r == 0 { 0 } else { m - r }
}

pub fn pow_mod_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut acc = 1 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod_u128(acc, base, m);
        }
        base = mul_mod_u128(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod_u128(a: u128, m: u128) -> u128 {
    let m_i = m as i128;
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m_i;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "inv_mod_u128: {a} not invertible mod {m}");
    if t < 0 {
        t += m_i;
    }
    t as u128
}

// ---------------- Fixed-width U256 for Kedlaya Z / p^15 Z Reduction ----------------

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Default)]
pub struct U256(pub [u64; 4]); // little-endian limbs: [lo, l1, l2, hi]

impl U256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);

    pub fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    pub fn from_u128(v: u128) -> Self {
        Self([v as u64, (v >> 64) as u64, 0, 0])
    }

    pub fn to_u128_low(self) -> u128 {
        (self.0[0] as u128) | ((self.0[1] as u128) << 64)
    }

    pub fn is_zero(self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    pub fn ge(self, other: Self) -> bool {
        for i in (0..4).rev() {
            if self.0[i] != other.0[i] {
                return self.0[i] > other.0[i];
            }
        }
        true
    }

    pub fn add_raw(self, other: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, item) in out.iter_mut().enumerate() {
            let s = (self.0[i] as u128) + (other.0[i] as u128) + carry;
            *item = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    pub fn sub_raw(self, other: Self) -> Self {
        let mut out = [0u64; 4];
        let mut borrow = 0i128;
        for (i, item) in out.iter_mut().enumerate() {
            let d = (self.0[i] as i128) - (other.0[i] as i128) - borrow;
            if d < 0 {
                *item = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                *item = d as u64;
                borrow = 0;
            }
        }
        debug_assert_eq!(borrow, 0);
        Self(out)
    }

    pub fn mul_u128(a: u128, b: u128) -> Self {
        let a0 = a as u64 as u128;
        let a1 = (a >> 64) as u64 as u128;
        let b0 = b as u64 as u128;
        let b1 = (b >> 64) as u64 as u128;

        let p00 = a0 * b0;
        let p01 = a0 * b1;
        let p10 = a1 * b0;
        let p11 = a1 * b1;

        let w0 = p00 as u64;
        let mut acc1 = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
        let w1 = acc1 as u64;
        acc1 >>= 64;
        let acc2 = acc1 + (p01 >> 64) + (p10 >> 64) + (p11 as u64 as u128);
        let w2 = acc2 as u64;
        let w3 = ((acc2 >> 64) + (p11 >> 64)) as u64;
        Self([w0, w1, w2, w3])
    }

    pub fn mul_u64(self, rhs: u64) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, item) in out.iter_mut().enumerate() {
            let p = (self.0[i] as u128) * (rhs as u128) + carry;
            *item = p as u64;
            carry = p >> 64;
        }
        debug_assert_eq!(carry, 0);
        Self(out)
    }

    pub fn div_rem_u64(self, d: u64) -> (Self, u64) {
        let mut q = [0u64; 4];
        let mut rem = 0u128;
        for i in (0..4).rev() {
            let cur = (rem << 64) | (self.0[i] as u128);
            q[i] = (cur / (d as u128)) as u64;
            rem = cur % (d as u128);
        }
        (Self(q), rem as u64)
    }

    pub fn rem_u128(self, m: u128) -> u128 {
        let mut rem = 0u128;
        for bit_idx in (0..256).rev() {
            let limb = bit_idx / 64;
            let bit = (self.0[limb] >> (bit_idx % 64)) & 1;
            // rem < m < 2^127, so rem << 1 < 2^128
            rem = (rem << 1) | (bit as u128);
            if rem >= m {
                rem -= m;
            }
        }
        rem
    }

    pub fn pow_u64(p: u64, exp: u32) -> Self {
        let mut acc = Self::ONE;
        for _ in 0..exp {
            acc = acc.mul_u64(p);
        }
        acc
    }

    pub fn add_mod(self, other: Self, m: Self) -> Self {
        let (s, carry) = self.add_raw(other);
        if carry || s.ge(m) {
            s.sub_raw(m)
        } else {
            s
        }
    }

    pub fn sub_mod(self, other: Self, m: Self) -> Self {
        if self.ge(other) {
            self.sub_raw(other)
        } else {
            m.sub_raw(other.sub_raw(self))
        }
    }

    pub fn neg_mod(self, m: Self) -> Self {
        if self.is_zero() { Self::ZERO } else { m.sub_raw(self) }
    }

    pub fn mul_mod(self, other: Self, m: Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::ZERO;
        }
        let mut full = [0u64; 8];
        for i in 0..4 {
            let mut carry = 0u128;
            for j in 0..4 {
                let t = (full[i + j] as u128) + (self.0[i] as u128) * (other.0[j] as u128) + carry;
                full[i + j] = t as u64;
                carry = t >> 64;
            }
            full[i + 4] = carry as u64;
        }
        rem_u512_by_u256(&full, m)
    }

    /// Modular inverse of `a` mod `m = p^k` (`gcd(a, p) = 1`) via Hensel lifting from `a^{-1} mod p`.
    pub fn inv_mod_prime_pow(self, p: u64, exp: u32, m: Self) -> Self {
        let (_, a0) = self.div_rem_u64(p);
        assert!(a0 != 0, "inv_mod_prime_pow: element divisible by p={p}");
        let inv0 = crate::fp::inv_mod(a0, p);
        let mut x = Self::from_u64(inv0);
        let two = Self::from_u64(2);
        let mut prec = 1u32;
        while prec < exp {
            // Newton step: x <- x * (2 - a * x) mod m
            let ax = self.mul_mod(x, m);
            let factor = two.sub_mod(ax, m);
            x = x.mul_mod(factor, m);
            prec *= 2;
        }
        x
    }
}

fn rem_u512_by_u256(num: &[u64; 8], m: U256) -> U256 {
    // Note m <= 2099^15 < 2^166, so m.0[3] == 0 (shl1 of rem < m never overflows 256 bits).
    debug_assert_eq!(m.0[3] >> 63, 0);
    let mut top = 511isize;
    while top >= 0 {
        let limb = (top as usize) / 64;
        if (num[limb] >> ((top as usize) % 64)) & 1 == 1 {
            break;
        }
        top -= 1;
    }
    if top < 0 {
        return U256::ZERO;
    }
    let mut rem = U256::ZERO;
    for bit_idx in (0..=(top as usize)).rev() {
        let bit = (num[bit_idx / 64] >> (bit_idx % 64)) & 1;
        let c0 = rem.0[0] >> 63;
        let c1 = rem.0[1] >> 63;
        let c2 = rem.0[2] >> 63;
        rem.0[0] = (rem.0[0] << 1) | bit;
        rem.0[1] = (rem.0[1] << 1) | c0;
        rem.0[2] = (rem.0[2] << 1) | c1;
        rem.0[3] = (rem.0[3] << 1) | c2;
        if rem.ge(m) {
            rem = rem.sub_raw(m);
        }
    }
    rem
}
