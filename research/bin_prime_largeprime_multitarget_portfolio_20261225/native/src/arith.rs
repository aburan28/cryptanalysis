//! Exact 64-bit modular arithmetic, primality/factoring, and GF(2^n) polynomial-basis arithmetic.

use crate::rng::SplitMix64;

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Modular inverse of a mod m (requires gcd(a, m) == 1).
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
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

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// Generate the first `count` primes.
pub fn first_primes(count: usize) -> Vec<u64> {
    let mut res = Vec::with_capacity(count);
    let mut cand = 2u64;
    while res.len() < count {
        if is_prime_u64(cand) {
            res.push(cand);
        }
        cand += if cand == 2 { 1 } else { 2 };
    }
    res
}

/// Fast Pollard-Brent integer factoring for splitting 2LP cofactors <= 2^{40}.
pub fn split_semiprime_2lp(n: u64, b_lp: u64) -> Option<(u64, u64)> {
    if n < 4 || is_prime_u64(n) {
        return None;
    }
    // Quick square check
    let s = (n as f64).sqrt().round() as u64;
    if s > 1 && (s as u128) * (s as u128) == n as u128 && s <= b_lp && is_prime_u64(s) {
        return Some((s, s));
    }
    // Pollard-Brent with deterministic c = 1..9
    for c in 1u64..10 {
        let mut y = 2u64;
        let mut r = 1u64;
        let mut q = 1u64;
        let mut g = 1u64;
        let mut x = 2u64;
        let mut ys = 2u64;
        let m = 32u64;
        let f = |v: u64| add_mod(mul_mod(v, v, n), c, n);
        while g == 1 {
            x = y;
            for _ in 0..r {
                y = f(y);
            }
            let mut k = 0u64;
            while k < r && g == 1 {
                ys = y;
                let lim = m.min(r - k);
                for _ in 0..lim {
                    y = f(y);
                    let diff = x.abs_diff(y);
                    q = mul_mod(q, diff, n);
                }
                g = gcd_u64(q, n);
                k += m;
            }
            r <<= 1;
            if r > 4096 {
                break;
            }
        }
        if g == n {
            loop {
                ys = f(ys);
                g = gcd_u64(x.abs_diff(ys), n);
                if g > 1 {
                    break;
                }
            }
        }
        if g > 1 && g < n {
            let other = n / g;
            if g <= b_lp && other <= b_lp && is_prime_u64(g) && is_prime_u64(other) {
                return Some(if g <= other { (g, other) } else { (other, g) });
            }
            return None;
        }
    }
    None
}

/// Generate a safe prime p = 2q + 1 with exact bit-length `bits`.
pub fn generate_safe_prime(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let q_lo = 1u64 << (bits - 2);
    let q_hi = (1u64 << (bits - 1)) - 1;
    loop {
        let mut q = rng.gen_range_inclusive(q_lo, q_hi) | 1;
        if q % 3 == 1 {
            q += 2;
        }
        if q > q_hi {
            continue;
        }
        if is_prime_u64(q) {
            let p = 2 * q + 1;
            if is_prime_u64(p) && (64 - p.leading_zeros()) == bits {
                return (p, q);
            }
        }
    }
}

/// GF(2^n) polynomial-basis arithmetic for n <= 31.
#[derive(Clone, Copy, Debug)]
pub struct Gf2n {
    pub n: u32,
    pub poly: u64,
    pub mask: u64,
}

impl Gf2n {
    pub fn new(n: u32, poly: u64) -> Self {
        assert!((2..=31).contains(&n));
        let mask = (1u64 << n) - 1;
        Self { n, poly, mask }
    }

    #[inline]
    pub fn add(self, a: u64, b: u64) -> u64 {
        a ^ b
    }

    #[inline]
    pub fn mul(self, mut a: u64, mut b: u64) -> u64 {
        let mut res = 0u64;
        let top = 1u64 << self.n;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            b >>= 1;
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.poly;
            }
        }
        res & self.mask
    }

    #[inline]
    pub fn sq(self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn pow(self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if (exp & 1) != 0 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn inv(self, a: u64) -> u64 {
        assert_ne!(a, 0, "GF(2^n) inverse of 0");
        self.pow(a, (1u64 << self.n) - 2)
    }

    pub fn trace(self, a: u64) -> u64 {
        let mut t = a;
        let mut cur = a;
        for _ in 1..self.n {
            cur = self.sq(cur);
            t ^= cur;
        }
        t & 1
    }

    /// Half-trace solving z^2 + z = c for odd n (requires trace(c) == 0).
    pub fn solve_quadratic(self, c: u64) -> Option<u64> {
        assert_eq!(self.n % 2, 1, "half-trace requires odd n");
        if self.trace(c) != 0 {
            return None;
        }
        let mut ht = c;
        let mut cur = c;
        for _ in 0..((self.n - 1) / 2) {
            cur = self.sq(self.sq(cur));
            ht ^= cur;
        }
        debug_assert_eq!(self.sq(ht) ^ ht, c);
        Some(ht)
    }
}
