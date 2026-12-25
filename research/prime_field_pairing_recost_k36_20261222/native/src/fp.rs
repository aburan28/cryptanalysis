#![forbid(unsafe_code)]

//! Deterministic exact prime-field arithmetic over F_p (p < 2^62) with op counting.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fp_muls: u64,
    pub fp_sqrs: u64,
    pub fp_invs: u64,
    pub fp_adds: u64,
}

impl OpCounter {
    pub fn total_mul_eq(&self) -> u64 {
        // Charge each mul and sqr as 1 F_p mul; charge inversion as 32 F_p muls
        // (conservative estimate for p ~ 14..30 bits via extended Euclid / Fermat).
        self.fp_muls + self.fp_sqrs + self.fp_invs * 32
    }

    pub fn add_assign(&mut self, other: &OpCounter) {
        self.fp_muls += other.fp_muls;
        self.fp_sqrs += other.fp_sqrs;
        self.fp_invs += other.fp_invs;
        self.fp_adds += other.fp_adds;
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_adds += 1;
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_adds += 1;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_muls += 1;
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_sqrs += 1;
    (((a as u128) * (a as u128)) % (p as u128)) as u64
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = (((res as u128) * (base as u128)) % (p as u128)) as u64;
        }
        base = (((base as u128) * (base as u128)) % (p as u128)) as u64;
        exp >>= 1;
    }
    res
}

pub fn fp_inv_raw(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, (a % p) as i128);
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
        t += p as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_invs += 1;
    fp_inv_raw(a, p).expect("attempted inversion of 0 mod p")
}

#[allow(dead_code)]
pub fn fp_sqrt_raw(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow_raw(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(n, q, p);
    let mut r = fp_pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = (((t as u128) * (t as u128)) % (p as u128)) as u64;
        while tmp != 1 {
            tmp = (((tmp as u128) * (tmp as u128)) % (p as u128)) as u64;
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (((b as u128) * (b as u128)) % (p as u128)) as u64;
        t = (((t as u128) * (c as u128)) % (p as u128)) as u64;
        r = (((r as u128) * (b as u128)) % (p as u128)) as u64;
    }
    Some(r)
}

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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
    Some(t as u128)
}

#[allow(dead_code)]
pub fn pow_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut res = 1u128;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_u128(res, base, m);
        }
        base = mul_mod_u128(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mul_mod_u128(mut a: u128, mut b: u128, m: u128) -> u128 {
    let mut res = 0u128;
    a %= m;
    b %= m;
    while b > 0 {
        if (b & 1) == 1 {
            let s = res.wrapping_add(a);
            res = if s >= m || s < res { s.wrapping_sub(m) } else { s };
        }
        let d = a.wrapping_add(a);
        a = if d >= m || d < a { d.wrapping_sub(m) } else { d };
        b >>= 1;
    }
    res
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = fp_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 0..(s - 1) {
            x = (((x as u128) * (x as u128)) % (n as u128)) as u64;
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
