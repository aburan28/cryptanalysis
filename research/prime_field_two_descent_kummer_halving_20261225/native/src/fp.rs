//! Exact prime-field arithmetic `F_p` with deterministic operation counters.

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounters {
    pub group_ops: u64,
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounters {
    #[must_use]
    pub fn fmul_eq(&self) -> u64 {
        self.fmul + 10 * self.finv
    }
}

#[inline]
#[must_use]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
#[must_use]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
#[must_use]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
#[must_use]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.fmul += 1;
    mul_mod(a, b, p)
}

#[must_use]
pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
        }
    }
    res
}

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, c: &mut OpCounters) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_c(res, base, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_c(base, base, p, c);
        }
    }
    res
}

/// Extended Euclidean modular inverse modulo `m` (works for prime or composite `m` with `gcd(a,m)=1`).
#[must_use]
pub fn inv_mod_opt(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

#[inline]
#[must_use]
pub fn inv_mod(a: u64, p: u64) -> u64 {
    inv_mod_opt(a, p).expect("modular inverse does not exist")
}

#[inline]
pub fn inv_mod_c(a: u64, p: u64, c: &mut OpCounters) -> u64 {
    c.finv += 1;
    inv_mod(a, p)
}

#[must_use]
pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Legendre symbol `(a | p)` in `{-1, 0, +1}` for odd prime `p`.
#[must_use]
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 { 1 } else { -1 }
}

pub fn legendre_c(a: u64, p: u64, c: &mut OpCounters) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod_c(a, (p - 1) >> 1, p, c);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli--Shanks square root modulo odd prime `p`.
pub fn sqrt_mod_c(n: u64, p: u64, c: &mut OpCounters) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_c(n, p, c) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_c(n, (p + 1) >> 2, p, c));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_c(z, p, c) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut cv = pow_mod_c(z, q, p, c);
    let mut t = pow_mod_c(n, q, p, c);
    let mut r = pow_mod_c(n, (q + 1) >> 1, p, c);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod_c(t, t, p, c);
        while tmp != 1 {
            tmp = mul_mod_c(tmp, tmp, p, c);
            i += 1;
        }
        let b = pow_mod_c(cv, 1u64 << (m - i - 1), p, c);
        m = i;
        cv = mul_mod_c(b, b, p, c);
        t = mul_mod_c(t, cv, p, c);
        r = mul_mod_c(r, b, p, c);
    }
    Some(r)
}

#[must_use]
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let mut c = OpCounters::default();
    sqrt_mod_c(n, p, &mut c)
}

/// Deterministic Miller--Rabin primality test valid for all `u64`.
#[must_use]
pub fn is_prime(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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
