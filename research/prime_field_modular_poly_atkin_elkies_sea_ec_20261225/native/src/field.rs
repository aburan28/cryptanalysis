//! Exact zero-dependency prime-field arithmetic, deterministic Miller-Rabin,
//! Legendre/Kronecker symbols, SplitMix64 PRNG, and weighted `ops30` accounting.

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let limit = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < limit {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.muls += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr(a: u64, p: u64) -> u64 {
    (((a as u128) * (a as u128)) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.sqrs += 1;
    fp_sqr(a, p)
}

#[inline]
pub fn fp_from_i128(v: i128, p: u64) -> u64 {
    v.rem_euclid(p as i128) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fp_mul(res, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p);
        }
    }
    res
}

pub fn fp_pow_c(mut base: u64, mut exp: u64, p: u64, c: &mut OpCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fp_mul_c(res, base, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr_c(base, p, c);
        }
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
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
    Some(t.rem_euclid(p as i128) as u64)
}

pub fn fp_inv_c(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    c.invs += 1;
    fp_inv(a, p)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn legendre_u64(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Kronecker symbol (a / ell) for any prime ell (including ell = 2).
pub fn kronecker_prime(a: i128, ell: u64) -> i32 {
    if ell == 2 {
        let m = a.rem_euclid(8);
        if m % 2 == 0 {
            0
        } else if m == 1 || m == 7 {
            1
        } else {
            -1
        }
    } else {
        let m = a.rem_euclid(ell as i128) as u64;
        legendre_u64(m, ell)
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_u64(n, p) != 1 {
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
    while legendre_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_sqr(t, p);
        while t2 != 1 {
            t2 = fp_sqr(t2, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_sqr(b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

/// Deterministic Miller-Rabin primality test valid for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_sqr(x, n);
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

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Multiplicative order ord_N(p) for prime N with gcd(p, N) = 1.
pub fn embedding_degree(p: u64, n: u64) -> u64 {
    if n <= 2 || p.is_multiple_of(n) {
        return 0;
    }
    let mut ord = n - 1;
    let base = p % n;
    for (q, _) in factor_u64(n - 1) {
        while ord.is_multiple_of(q) && fp_pow(base, ord / q, n) == 1 {
            ord /= q;
        }
    }
    ord
}

pub fn first_odd_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = 3u64;
    while out.len() < count {
        if is_prime_u64(cand) {
            out.push(cand);
        }
        cand += 2;
    }
    out
}
