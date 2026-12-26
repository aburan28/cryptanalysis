//! Zero-dependency unsigned/signed multi-precision integers (`u64` limbs),
//! Lucas trace/conductor arithmetic, small-prime factoring, and SHA-256.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    /// Little-endian 64-bit limbs, trimmed so highest limb is non-zero (empty = 0).
    pub limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            Self::zero()
        } else if v <= u64::MAX as u128 {
            Self {
                limbs: vec![v as u64],
            }
        } else {
            Self {
                limbs: vec![v as u64, (v >> 64) as u64],
            }
        }
    }

    pub fn pow2(k: usize) -> Self {
        let w = k / 64;
        let b = k % 64;
        let mut limbs = vec![0u64; w + 1];
        limbs[w] = 1u64 << b;
        Self { limbs }
    }

    pub fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.limbs.len() == 1 && self.limbs[0] == 1
    }

    pub fn is_even(&self) -> bool {
        self.limbs.is_empty() || (self.limbs[0] & 1) == 0
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn bit(&self, idx: usize) -> bool {
        let w = idx / 64;
        let b = idx % 64;
        if w < self.limbs.len() {
            ((self.limbs[w] >> b) & 1) != 0
        } else {
            false
        }
    }

    pub fn to_u64_checked(&self) -> Option<u64> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0]),
            _ => None,
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.limbs.len().max(rhs.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = self.limbs.get(i).copied().unwrap_or(0) as u128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn sub_checked(&self, rhs: &Self) -> Option<Self> {
        if self.cmp_val(rhs) == Ordering::Less {
            return None;
        }
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0u128;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as u128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as u128 + borrow;
            if a >= b {
                out.push((a - b) as u64);
                borrow = 0;
            } else {
                out.push(((1u128 << 64) + a - b) as u64);
                borrow = 1;
            }
        }
        let mut r = Self { limbs: out };
        r.trim();
        Some(r)
    }

    pub fn cmp_val(&self, rhs: &Self) -> Ordering {
        if self.limbs.len() != rhs.limbs.len() {
            return self.limbs.len().cmp(&rhs.limbs.len());
        }
        for i in (0..self.limbs.len()).rev() {
            if self.limbs[i] != rhs.limbs[i] {
                return self.limbs[i].cmp(&rhs.limbs[i]);
            }
        }
        Ordering::Equal
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if k == 0 || self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        for &a in &self.limbs {
            let p = (a as u128) * (k as u128) + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + rhs.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in rhs.limbs.iter().enumerate() {
                let p = (a as u128) * (b as u128) + (out[i + j] as u128) + carry;
                out[i + j] = p as u64;
                carry = p >> 64;
            }
            let mut k = i + rhs.limbs.len();
            while carry != 0 {
                let s = (out[k] as u128) + carry;
                out[k] = s as u64;
                carry = s >> 64;
                k += 1;
            }
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        assert!(d != 0);
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        let d128 = d as u128;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            q[i] = (cur / d128) as u64;
            rem = cur % d128;
        }
        let mut r = Self { limbs: q };
        r.trim();
        (r, rem as u64)
    }

    pub fn rem_u64(&self, d: u64) -> u64 {
        self.div_rem_u64(d).1
    }

    pub fn shr1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len()];
        let mut carry = 0u64;
        for i in (0..self.limbs.len()).rev() {
            out[i] = (self.limbs[i] >> 1) | (carry << 63);
            carry = self.limbs[i] & 1;
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn shl1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &w in &self.limbs {
            out.push((w << 1) | carry);
            carry = w >> 63;
        }
        if carry != 0 {
            out.push(carry);
        }
        Self { limbs: out }
    }

    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero());
        if self.cmp_val(d) == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        if let Some(du) = d.to_u64_checked() {
            let (q, r) = self.div_rem_u64(du);
            return (q, Self::from_u64(r));
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        for i in (0..self.bit_len()).rev() {
            r = r.shl1();
            if self.bit(i) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if r.cmp_val(d) != Ordering::Less {
                r = r.sub_checked(d).unwrap();
                let w = i / 64;
                let b = i % 64;
                if q.limbs.len() <= w {
                    q.limbs.resize(w + 1, 0);
                }
                q.limbs[w] |= 1u64 << b;
            }
        }
        q.trim();
        r.trim();
        (q, r)
    }

    pub fn isqrt(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let bits = self.bit_len();
        let mut x = Self::pow2(bits.div_ceil(2));
        loop {
            let (q, _) = self.div_rem(&x);
            let next = x.add(&q).shr1();
            if next.cmp_val(&x) != Ordering::Less {
                return x;
            }
            x = next;
        }
    }

    pub fn to_dec_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.clone();
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u64(1_000_000_000_000_000_000);
            chunks.push(r);
            cur = q;
        }
        let mut s = format!("{}", chunks.pop().unwrap());
        while let Some(c) = chunks.pop() {
            s.push_str(&format!("{:018}", c));
        }
        s
    }

    pub fn from_dec_str(s: &str) -> Self {
        let mut acc = Self::zero();
        for ch in s.bytes() {
            assert!(ch.is_ascii_digit());
            acc = acc.mul_u64(10).add(&Self::from_u64((ch - b'0') as u64));
        }
        acc
    }

    pub fn mod_pow(&self, exp: &Self, modulus: &Self) -> Self {
        let mut res = Self::from_u64(1);
        let mut base = self.div_rem(modulus).1;
        for i in 0..exp.bit_len() {
            if exp.bit(i) {
                res = res.mul(&base).div_rem(modulus).1;
            }
            base = base.mul(&base).div_rem(modulus).1;
        }
        res
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    /// Modular inverse of `a` mod `m` (returns `Some(x)` with `(a * x) % m == 1`).
    pub fn mod_inv_u64(&self, a: u64) -> Option<Self> {
        let m = self;
        let a_big = Self::from_u64(a).div_rem(m).1;
        if a_big.is_zero() {
            return None;
        }
        // Extended Euclidean algorithm with signed BigInt
        let mut old_r = BigInt::from_uint(m.clone(), false);
        let mut r = BigInt::from_uint(a_big, false);
        let mut old_t = BigInt::zero();
        let mut t = BigInt::from_i64(1);
        while !r.mag.is_zero() {
            let (q_u, rem_u) = old_r.mag.div_rem(&r.mag);
            let q = BigInt::from_uint(q_u, false);
            old_r = r;
            r = BigInt::from_uint(rem_u, false);
            let next_t = old_t.sub(&q.mul(&t));
            old_t = t;
            t = next_t;
        }
        if !old_r.mag.is_one() {
            return None;
        }
        if old_t.neg {
            let m_signed = BigInt::from_uint(m.clone(), false);
            let fixed = old_t.add(&m_signed);
            assert!(!fixed.neg);
            Some(fixed.mag)
        } else {
            Some(old_t.mag)
        }
    }

    /// Deterministic Miller-Rabin primality check (12 small prime bases).
    pub fn is_probable_prime(&self) -> bool {
        if self.is_zero() || self.is_one() {
            return false;
        }
        let small = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
        for &p in &small {
            if self.to_u64_checked() == Some(p) {
                return true;
            }
            if self.rem_u64(p) == 0 {
                return false;
            }
        }
        let one = Self::from_u64(1);
        let n_minus_1 = self.sub_checked(&one).unwrap();
        let mut d = n_minus_1.clone();
        let mut s = 0usize;
        while d.is_even() {
            d = d.shr1();
            s += 1;
        }
        for &a in &small {
            let a_big = Self::from_u64(a);
            if a_big.cmp_val(self) != Ordering::Less {
                continue;
            }
            let mut x = a_big.mod_pow(&d, self);
            if x == one || x == n_minus_1 {
                continue;
            }
            let mut witness = true;
            for _ in 1..s {
                x = x.mul(&x).div_rem(self).1;
                if x == n_minus_1 {
                    witness = false;
                    break;
                }
            }
            if witness {
                return false;
            }
        }
        true
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    pub neg: bool,
    pub mag: BigUint,
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            mag: BigUint::zero(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            Self::zero()
        } else if v < 0 {
            Self {
                neg: true,
                mag: BigUint::from_u64(v.unsigned_abs()),
            }
        } else {
            Self {
                neg: false,
                mag: BigUint::from_u64(v as u64),
            }
        }
    }

    pub fn from_uint(mag: BigUint, neg: bool) -> Self {
        if mag.is_zero() {
            Self::zero()
        } else {
            Self { neg, mag }
        }
    }

    pub fn negate(&self) -> Self {
        if self.mag.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                mag: self.mag.clone(),
            }
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        if self.neg == rhs.neg {
            Self::from_uint(self.mag.add(&rhs.mag), self.neg)
        } else {
            match self.mag.cmp_val(&rhs.mag) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    Self::from_uint(self.mag.sub_checked(&rhs.mag).unwrap(), self.neg)
                }
                Ordering::Less => {
                    Self::from_uint(rhs.mag.sub_checked(&self.mag).unwrap(), rhs.neg)
                }
            }
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.negate())
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        Self::from_uint(self.mag.mul(&rhs.mag), self.neg ^ rhs.neg)
    }

    pub fn mul_i64(&self, k: i64) -> Self {
        Self::from_uint(self.mag.mul_u64(k.unsigned_abs()), self.neg ^ (k < 0))
    }

    pub fn to_dec_string(&self) -> String {
        if self.neg && !self.mag.is_zero() {
            format!("-{}", self.mag.to_dec_string())
        } else {
            self.mag.to_dec_string()
        }
    }
}

/// Exact Koblitz trace `t_m`, conductor `v_m >= 0`, ambient order `N_m = 2^m + 1 - t_m`.
/// Verifies `t_m^2 + 7 * v_m^2 == 4 * 2^m`.
pub fn koblitz_trace_conductor(m: usize, a: u8) -> (BigInt, BigUint, BigUint) {
    let mu: i64 = if a == 0 { -1 } else { 1 };
    let mut t0 = BigInt::from_i64(2);
    let mut t1 = BigInt::from_i64(mu);
    let mut v0 = BigInt::zero();
    let mut v1 = BigInt::from_i64(1);
    for _ in 1..m {
        let nt = t1.mul_i64(mu).sub(&t0.mul_i64(2));
        let nv = v1.mul_i64(mu).sub(&v0.mul_i64(2));
        t0 = t1;
        t1 = nt;
        v0 = v1;
        v1 = nv;
    }
    let lhs = t1.mag.mul(&t1.mag).add(&v1.mag.mul(&v1.mag).mul_u64(7));
    let rhs = BigUint::pow2(m + 2);
    assert_eq!(lhs, rhs, "Koblitz norm identity t^2 + 7 v^2 == 4 * 2^m failed");

    let n_signed = BigInt::from_uint(BigUint::pow2(m), false)
        .add(&BigInt::from_i64(1))
        .sub(&t1);
    assert!(!n_signed.neg);
    (t1, v1.mag, n_signed.mag)
}

/// Trial-division factorization up to `limit`, returning `(small_prime_factors, cofactor)`.
pub fn trial_factor_small(n: &BigUint, limit: u64) -> (Vec<(u64, u32)>, BigUint) {
    let mut rem = n.clone();
    let mut out = Vec::new();
    let mut d = 2u64;
    while d <= limit && !rem.is_one() {
        if let Some(rv) = rem.to_u64_checked() {
            if (d as u128) * (d as u128) > (rv as u128) {
                break;
            }
        }
        if rem.rem_u64(d) == 0 {
            let mut e = 0u32;
            while rem.rem_u64(d) == 0 {
                rem = rem.div_rem_u64(d).0;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if let Some(rv) = rem.to_u64_checked() {
        if rv > 1 && rv <= limit {
            out.push((rv, 1));
            rem = BigUint::from_u64(1);
        }
    }
    (out, rem)
}

/// Exact minimum non-integer endomorphism degree in `O_c = Z + c*O_K` (`D_K = -7`)
/// for odd conductor `c`: `d_min(c) = (1 + 7 * c^2) / 4`.
pub fn min_nonint_endo_deg(c: &BigUint) -> BigUint {
    let num = c.mul(c).mul_u64(7).add(&BigUint::from_u64(1));
    let (q, rem) = num.div_rem_u64(4);
    assert_eq!(rem, 0, "c must be odd");
    q
}

/// Pure-Rust zero-dep SHA-256 (FIPS 180-4).
pub fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (data.len() as u64) * 8;
    let mut msg = data.to_vec();
    msg.push(0x80);
    while (msg.len() % 64) != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    for chunk in msg.as_chunks::<64>().0 {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[4 * i],
                chunk[4 * i + 1],
                chunk[4 * i + 2],
                chunk[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        let delta = [a, b, c, d, e, f, g, hh];
        for i in 0..8 {
            h[i] = h[i].wrapping_add(delta[i]);
        }
    }
    let mut hex = String::with_capacity(64);
    for word in h {
        hex.push_str(&format!("{:08x}", word));
    }
    hex
}
