#![forbid(unsafe_code)]

use crate::prng::SplitMix64;

/// Exact prime-field arithmetic over F_p for odd primes p < 2^62.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmuls: u64,
    pub finvs: u64,
}

impl OpCounter {
    pub fn add_mul(&mut self, n: u64) {
        self.fmuls += n;
    }
    pub fn add_inv(&mut self, n: u64) {
        self.finvs += n;
    }
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p >= 3 && is_prime_u64(p), "Fp modulus must be an odd prime");
        Self { p }
    }

    #[inline]
    pub fn norm(&self, a: u64) -> u64 {
        a % self.p
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = (a as u128) + (b as u128);
        let pm = self.p as u128;
        if s >= pm { (s - pm) as u64 } else { s as u64 }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p - (b - a) }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn mul_c(&self, a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
        ctr.add_mul(1);
        self.mul(a, b)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        // Extended Euclidean algorithm in i128
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = self.p as i128;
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
        if r != 1 {
            return None;
        }
        if t < 0 {
            t += self.p as i128;
        }
        Some(t as u64)
    }

    pub fn inv_c(&self, a: u64, ctr: &mut OpCounter) -> Option<u64> {
        ctr.add_inv(1);
        self.inv(a)
    }

    /// Legendre symbol (a / p) in {-1, 0, 1}.
    pub fn legendre(&self, a: u64) -> i8 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let v = self.pow(a, (self.p - 1) >> 1);
        if v == 1 { 1 } else { -1 }
    }

    /// Tonelli-Shanks square root mod p.
    pub fn sqrt(&self, n: u64) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if (self.p & 3) == 3 {
            return Some(self.pow(n, (self.p + 1) >> 2));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(n, q);
        let mut r = self.pow(n, (q + 1) >> 1);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.mul(t, t);
            while tmp != 1 {
                tmp = self.mul(tmp, tmp);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let mul_mod = |a: u64, b: u64| -> u64 { (((a as u128) * (b as u128)) % (n as u128)) as u64 };
    let pow_mod = |mut a: u64, mut e: u64| -> u64 {
        let mut r = 1u64;
        a %= n;
        while e > 0 {
            if (e & 1) == 1 {
                r = mul_mod(r, a);
            }
            a = mul_mod(a, a);
            e >>= 1;
        }
        r
    };
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &BASES {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Sample a deterministic distinct prime in [2^(bits-1) + 1, 2^bits - 1].
pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32, existing: &[u64]) -> u64 {
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if cand > 3 && is_prime_u64(cand) && !existing.contains(&cand) {
            return cand;
        }
    }
}
