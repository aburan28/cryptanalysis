//! Zero-dependency arbitrary-precision unsigned integer arithmetic for Panel 2
//! deployed-curve r +- 1 factorization verification and Miller-Rabin / Pocklington certification.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    /// Little-endian base-2^64 limbs, normalized with no trailing zero limbs.
    limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { limbs: vec![1] }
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

    fn normalize(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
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
        self.limbs.first().is_none_or(|&lo| (lo & 1) == 0)
    }

    pub fn bit_len(&self) -> u32 {
        match self.limbs.last() {
            None => 0,
            Some(&top) => ((self.limbs.len() - 1) as u32) * 64 + (64 - top.leading_zeros()),
        }
    }

    pub fn get_bit(&self, bit: u32) -> bool {
        let word = (bit / 64) as usize;
        let offset = bit % 64;
        if word >= self.limbs.len() {
            false
        } else {
            ((self.limbs[word] >> offset) & 1) == 1
        }
    }

    pub fn trailing_zeros(&self) -> u32 {
        for (i, &w) in self.limbs.iter().enumerate() {
            if w != 0 {
                return (i as u32) * 64 + w.trailing_zeros();
            }
        }
        0
    }

    pub fn from_dec(s: &str) -> Result<Self, String> {
        let s = s.trim();
        if s.is_empty() {
            return Err("empty decimal string".to_string());
        }
        let mut acc = Self::zero();
        for ch in s.bytes() {
            if !ch.is_ascii_digit() {
                return Err(format!("invalid decimal digit: {}", ch as char));
            }
            acc = acc.mul_u64(10).add_u64((ch - b'0') as u64);
        }
        Ok(acc)
    }

    pub fn from_hex(s: &str) -> Result<Self, String> {
        let s = s.trim().trim_start_matches("0x").trim_start_matches("0X");
        if s.is_empty() {
            return Err("empty hex string".to_string());
        }
        let mut acc = Self::zero();
        for ch in s.bytes() {
            let d = match ch {
                b'0'..=b'9' => (ch - b'0') as u64,
                b'a'..=b'f' => (ch - b'a' + 10) as u64,
                b'A'..=b'F' => (ch - b'A' + 10) as u64,
                _ => return Err(format!("invalid hex digit: {}", ch as char)),
            };
            acc = acc.mul_u64(16).add_u64(d);
        }
        Ok(acc)
    }

    pub fn to_dec(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.clone();
        let mut chunks: Vec<u64> = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u64(1_000_000_000);
            chunks.push(r);
            cur = q;
        }
        let mut out = String::new();
        if let Some(&top) = chunks.last() {
            out.push_str(&top.to_string());
            for &c in chunks[..chunks.len() - 1].iter().rev() {
                out.push_str(&format!("{c:09}"));
            }
        }
        out
    }

    pub fn to_f64_log2(&self) -> f64 {
        let bl = self.bit_len();
        if bl == 0 {
            return f64::NEG_INFINITY;
        }
        if bl <= 64 {
            return (self.limbs[0] as f64).log2();
        }
        // Extract top 53 bits scaled to [1.0, 2.0)
        let shift = bl - 53;
        let top = self.shr(shift);
        let mant = top.limbs.first().copied().unwrap_or(1) as f64;
        (shift as f64) + mant.log2()
    }

    pub fn pow2(exp: u32) -> Self {
        let word = (exp / 64) as usize;
        let bit = exp % 64;
        let mut limbs = vec![0u64; word + 1];
        limbs[word] = 1u64 << bit;
        Self { limbs }
    }

    pub fn add_u64(&self, rhs: u64) -> Self {
        if rhs == 0 {
            return self.clone();
        }
        let mut out = self.limbs.clone();
        if out.is_empty() {
            return Self::from_u64(rhs);
        }
        let mut carry = rhs as u128;
        for w in &mut out {
            let s = (*w as u128) + carry;
            *w = s as u64;
            carry = s >> 64;
            if carry == 0 {
                break;
            }
        }
        if carry > 0 {
            out.push(carry as u64);
        }
        Self { limbs: out }
    }

    pub fn sub_u64(&self, rhs: u64) -> Self {
        assert!(self >= &Self::from_u64(rhs), "BigUint underflow in sub_u64");
        if rhs == 0 {
            return self.clone();
        }
        let mut out = self.limbs.clone();
        let mut borrow = rhs as u128;
        for w in &mut out {
            let cur = *w as u128;
            if cur >= borrow {
                *w = (cur - borrow) as u64;
                break;
            } else {
                *w = ((1u128 << 64) + cur - borrow) as u64;
                borrow = 1;
            }
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.limbs.len().max(rhs.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u128 = 0;
        for i in 0..n {
            let a = self.limbs.get(i).copied().unwrap_or(0) as u128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry > 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        assert!(self >= rhs, "BigUint underflow in sub");
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow: u128 = 0;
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
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn mul_u64(&self, rhs: u64) -> Self {
        if self.is_zero() || rhs == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry: u128 = 0;
        for &a in &self.limbs {
            let p = (a as u128) * (rhs as u128) + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry > 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + rhs.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry: u128 = 0;
            for (j, &b) in rhs.limbs.iter().enumerate() {
                let acc = (out[i + j] as u128) + (a as u128) * (b as u128) + carry;
                out[i + j] = acc as u64;
                carry = acc >> 64;
            }
            out[i + rhs.limbs.len()] = carry as u64;
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn shr(&self, shift: u32) -> Self {
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;
        if word_shift >= self.limbs.len() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() - word_shift);
        for i in word_shift..self.limbs.len() {
            let lo = self.limbs[i] >> bit_shift;
            let hi = if bit_shift > 0 && i + 1 < self.limbs.len() {
                self.limbs[i + 1] << (64 - bit_shift)
            } else {
                0
            };
            out.push(lo | hi);
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn shl(&self, shift: u32) -> Self {
        if self.is_zero() || shift == 0 {
            return self.clone();
        }
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;
        let mut out = vec![0u64; word_shift + self.limbs.len() + 1];
        for (i, &w) in self.limbs.iter().enumerate() {
            out[word_shift + i] |= w << bit_shift;
            if bit_shift > 0 {
                out[word_shift + i + 1] |= w >> (64 - bit_shift);
            }
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        assert!(d > 0, "division by zero");
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem: u128 = 0;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            q[i] = (cur / (d as u128)) as u64;
            rem = cur % (d as u128);
        }
        let mut q_big = Self { limbs: q };
        q_big.normalize();
        (q_big, rem as u64)
    }

    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero(), "division by zero");
        match self.cmp(d) {
            Ordering::Less => return (Self::zero(), self.clone()),
            Ordering::Equal => return (Self::one(), Self::zero()),
            Ordering::Greater => {}
        }
        if d.limbs.len() == 1 {
            let (q, r) = self.div_rem_u64(d.limbs[0]);
            return (q, Self::from_u64(r));
        }
        // Binary long division: simple, exact, zero unsafe, fast for <= 1024-bit numbers.
        let mut q = Self::zero();
        let mut rem = Self::zero();
        let nbits = self.bit_len();
        for bit in (0..nbits).rev() {
            rem = rem.shl(1);
            if self.get_bit(bit) {
                if rem.limbs.is_empty() {
                    rem.limbs.push(1);
                } else {
                    rem.limbs[0] |= 1;
                }
            }
            if &rem >= d {
                rem = rem.sub(d);
                let w = (bit / 64) as usize;
                if q.limbs.len() <= w {
                    q.limbs.resize(w + 1, 0);
                }
                q.limbs[w] |= 1u64 << (bit % 64);
            }
        }
        q.normalize();
        rem.normalize();
        (q, rem)
    }

    pub fn rem(&self, d: &Self) -> Self {
        self.div_rem(d).1
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut res = Self::one();
        let mut base = self.clone();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        res
    }

    fn mont_n0_inv(n0: u64) -> u64 {
        let mut x = 1u64;
        for _ in 0..6 {
            x = x.wrapping_mul(2u64.wrapping_sub(n0.wrapping_mul(x)));
        }
        0u64.wrapping_sub(x)
    }

    fn mont_mul_limbs(a: &[u64], b: &[u64], n: &[u64], n0_inv: u64, out: &mut [u64]) {
        let k = n.len();
        let mut t = vec![0u64; k + 2];
        for &ai_u64 in a.iter().take(k) {
            let mut carry: u128 = 0;
            let ai = ai_u64 as u128;
            for j in 0..k {
                let s = (t[j] as u128) + ai * (b[j] as u128) + carry;
                t[j] = s as u64;
                carry = s >> 64;
            }
            let s1 = (t[k] as u128) + carry;
            t[k] = s1 as u64;
            t[k + 1] = (s1 >> 64) as u64;

            let m = t[0].wrapping_mul(n0_inv) as u128;
            let s0 = (t[0] as u128) + m * (n[0] as u128);
            let mut c2 = s0 >> 64;
            for j in 1..k {
                let sj = (t[j] as u128) + m * (n[j] as u128) + c2;
                t[j - 1] = sj as u64;
                c2 = sj >> 64;
            }
            let sk = (t[k] as u128) + c2;
            t[k - 1] = sk as u64;
            t[k] = t[k + 1] + (sk >> 64) as u64;
            t[k + 1] = 0;
        }
        // Conditional subtraction if t >= n
        let ge = if t[k] != 0 {
            true
        } else {
            let mut res = true;
            for i in (0..k).rev() {
                if t[i] != n[i] {
                    res = t[i] > n[i];
                    break;
                }
            }
            res
        };
        if ge {
            let mut borrow: u128 = 0;
            for i in 0..k {
                let ti = t[i] as u128;
                let ni = (n[i] as u128) + borrow;
                if ti >= ni {
                    out[i] = (ti - ni) as u64;
                    borrow = 0;
                } else {
                    out[i] = ((1u128 << 64) + ti - ni) as u64;
                    borrow = 1;
                }
            }
        } else {
            out.copy_from_slice(&t[..k]);
        }
    }

    pub fn mod_pow(&self, exp: &Self, modulus: &Self) -> Self {
        assert!(!modulus.is_zero());
        if modulus.is_one() {
            return Self::zero();
        }
        if !modulus.is_even() {
            let k = modulus.limbs.len();
            let n0_inv = Self::mont_n0_inv(modulus.limbs[0]);
            let r2 = Self::pow2((2 * 64 * k) as u32).rem(modulus);
            let mut r2_l = vec![0u64; k];
            r2_l[..r2.limbs.len()].copy_from_slice(&r2.limbs);
            let base_red = self.rem(modulus);
            let mut base_l = vec![0u64; k];
            base_l[..base_red.limbs.len()].copy_from_slice(&base_red.limbs);
            let mut one_l = vec![0u64; k];
            one_l[0] = 1;

            let mut base_m = vec![0u64; k];
            let mut res_m = vec![0u64; k];
            let mut tmp = vec![0u64; k];
            Self::mont_mul_limbs(&base_l, &r2_l, &modulus.limbs, n0_inv, &mut base_m);
            Self::mont_mul_limbs(&one_l, &r2_l, &modulus.limbs, n0_inv, &mut res_m);

            let nbits = exp.bit_len();
            for bit in 0..nbits {
                if exp.get_bit(bit) {
                    Self::mont_mul_limbs(&res_m, &base_m, &modulus.limbs, n0_inv, &mut tmp);
                    res_m.copy_from_slice(&tmp);
                }
                if bit + 1 < nbits {
                    Self::mont_mul_limbs(&base_m, &base_m, &modulus.limbs, n0_inv, &mut tmp);
                    base_m.copy_from_slice(&tmp);
                }
            }
            let mut out_l = vec![0u64; k];
            Self::mont_mul_limbs(&res_m, &one_l, &modulus.limbs, n0_inv, &mut out_l);
            let mut res = Self { limbs: out_l };
            res.normalize();
            return res;
        }
        let mut res = Self::one();
        let mut base = self.rem(modulus);
        let nbits = exp.bit_len();
        for bit in 0..nbits {
            if exp.get_bit(bit) {
                res = res.mul(&base).rem(modulus);
            }
            if bit + 1 < nbits {
                base = base.mul(&base).rem(modulus);
            }
        }
        res
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        let mut guard = 0usize;
        while !b.is_zero() && guard < 10_000 {
            let r = a.rem(&b);
            a = b;
            b = r;
            guard += 1;
        }
        a
    }

    /// 40-base Miller-Rabin primality test (primes 2..=173; deterministic for < 2^64,
    /// false-positive rate < 4^-40 < 2^-80 for larger composites).
    pub fn is_probable_prime_mr40(&self) -> bool {
        const BASES: [u64; 40] = [
            2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79,
            83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173,
        ];
        if self.limbs.is_empty() || self.is_one() {
            return false;
        }
        for &p in &BASES {
            let bp = Self::from_u64(p);
            if self == &bp {
                return true;
            }
            if self.div_rem_u64(p).1 == 0 {
                return false;
            }
        }
        let n_minus_1 = self.sub_u64(1);
        let s = n_minus_1.trailing_zeros();
        let d = n_minus_1.shr(s);

        for &a in &BASES {
            let a_big = Self::from_u64(a);
            if &a_big >= self {
                continue;
            }
            let mut x = a_big.mod_pow(&d, self);
            if x.is_one() || x == n_minus_1 {
                continue;
            }
            let mut witness = true;
            for _ in 1..s {
                x = x.mul(&x).rem(self);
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

    /// Pocklington primality check given prime factors of a divisor F | (self - 1) with F^2 > self.
    pub fn pocklington_verify(&self, prime_factors_of_f: &[(BigUint, u32)]) -> Option<u64> {
        if self <= &Self::from_u64(2) {
            return None;
        }
        let nm1 = self.sub_u64(1);
        let mut f_prod = Self::one();
        for (q, e) in prime_factors_of_f {
            if !q.is_probable_prime_mr40() {
                return None;
            }
            f_prod = f_prod.mul(&q.pow_u32(*e));
        }
        if !nm1.rem(&f_prod).is_zero() {
            return None;
        }
        if f_prod.mul(&f_prod) <= *self {
            return None;
        }
        for a in 2u64..=64 {
            let ab = Self::from_u64(a);
            if ab.mod_pow(&nm1, self) != Self::one() {
                continue;
            }
            let mut all_coprime = true;
            for (q, _) in prime_factors_of_f {
                let exp = nm1.div_rem(q).0;
                let g = ab.mod_pow(&exp, self);
                let diff = if g.is_zero() {
                    self.sub_u64(1)
                } else {
                    g.sub_u64(1)
                };
                if !diff.gcd(self).is_one() {
                    all_coprime = false;
                    break;
                }
            }
            if all_coprime {
                return Some(a);
            }
        }
        None
    }
}

impl Ord for BigUint {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }
}

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
