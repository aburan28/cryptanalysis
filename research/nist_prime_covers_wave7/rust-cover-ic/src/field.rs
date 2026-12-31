//! Exact prime-field arithmetic mod p (< 2^62) with complete operation accounting.

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub m: u64,
    pub s: u64,
    pub a: u64,
    pub i: u64,
    pub l: u64,
    pub r: u64,
}

impl OpCounter {
    pub fn meq(&self) -> f64 {
        self.m as f64 * 1.0
            + self.s as f64 * 0.8
            + self.a as f64 * 0.05
            + self.i as f64 * 30.0
            + self.l as f64 * 15.0
            + self.r as f64 * 30.0
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64, oc: &mut OpCounter) -> u64 {
    oc.a += 1;
    let s = a as u128 + b as u128;
    if s >= p as u128 { (s - p as u128) as u64 } else { s as u64 }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64, oc: &mut OpCounter) -> u64 {
    oc.a += 1;
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64, oc: &mut OpCounter) -> u64 {
    oc.m += 1;
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn sqr_mod(a: u64, p: u64, oc: &mut OpCounter) -> u64 {
    oc.s += 1;
    ((a as u128 * a as u128) % p as u128) as u64
}

#[inline]
pub fn pow_mod_raw(base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res: u128 = 1;
    let mut b = (base % p) as u128;
    let m = p as u128;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (res * b) % m;
        }
        b = (b * b) % m;
        exp >>= 1;
    }
    res as u64
}

#[inline]
pub fn inv_mod(a: u64, p: u64, oc: &mut OpCounter) -> u64 {
    oc.i += 1;
    inv_mod_raw(a, p)
}

pub fn inv_mod_raw(a: u64, p: u64) -> u64 {
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (p as i128, (a % p) as i128);
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    debug_assert_eq!(r, 1, "non-invertible element mod p");
    if t < 0 { t += p as i128; }
    t as u64
}

pub fn legendre(a: u64, p: u64, oc: &mut OpCounter) -> i8 {
    oc.l += 1;
    let x = a % p;
    if x == 0 { return 0; }
    let r = pow_mod_raw(x, (p - 1) >> 1, p);
    if r == 1 { 1 } else { -1 }
}

pub fn mod_sqrt(a: u64, p: u64, oc: &mut OpCounter) -> Option<u64> {
    let x = a % p;
    if x == 0 { return Some(0); }
    oc.r += 1;
    if p & 3 == 3 {
        let r = pow_mod_raw(x, (p + 1) >> 2, p);
        return if ((r as u128 * r as u128) % p as u128) as u64 == x { Some(r) } else { None };
    }
    if pow_mod_raw(x, (p - 1) >> 1, p) != 1 {
        return None;
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_raw(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_raw(z, q, p);
    let mut t = pow_mod_raw(x, q, p);
    let mut r = pow_mod_raw(x, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = ((t as u128 * t as u128) % p as u128) as u64;
        while tmp != 1 {
            tmp = ((tmp as u128 * tmp as u128) % p as u128) as u64;
            i += 1;
        }
        let b = pow_mod_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    Some(r)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 { return false; }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p { return true; }
        if n % p == 0 { return false; }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 { d >>= 1; s += 1; }
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23] {
        if a >= n { continue; }
        let mut x = pow_mod_raw(a, d, n);
        if x == 1 || x == n - 1 { continue; }
        let mut ok = false;
        for _ in 0..(s - 1) {
            x = ((x as u128 * x as u128) % n as u128) as u64;
            if x == n - 1 { ok = true; break; }
        }
        if !ok { return false; }
    }
    true
}
