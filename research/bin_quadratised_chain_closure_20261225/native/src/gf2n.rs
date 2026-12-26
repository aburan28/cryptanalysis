//! Binary extension fields GF(2^n) for odd n in {7, 9, 11, 13, 15, 17, 19}
//! and deterministic SplitMix64 PRNG.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gf {
    pub n: u32,
    /// Exponents e < n with t^n = sum t^e.
    pub low: &'static [u32],
}

pub fn field(n: u32) -> Gf {
    let low: &'static [u32] = match n {
        7 => &[1, 0],
        9 => &[4, 0],
        11 => &[2, 0],
        13 => &[4, 3, 1, 0],
        15 => &[1, 0],
        17 => &[3, 0],
        19 => &[5, 2, 1, 0],
        _ => panic!("unsupported binary extension degree n = {n}"),
    };
    Gf { n, low }
}

impl Gf {
    pub fn mask(&self) -> u64 {
        (1u64 << self.n) - 1
    }

    pub fn modulus(&self) -> u64 {
        self.low.iter().fold(1u64 << self.n, |m, &e| m | (1u64 << e))
    }

    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let mut r: u128 = 0;
        for i in 0..self.n {
            if (b >> i) & 1 == 1 {
                r ^= (a as u128) << i;
            }
        }
        let m = self.modulus() as u128;
        for k in (self.n..2 * self.n).rev() {
            if (r >> k) & 1 == 1 {
                r ^= m << (k - self.n);
            }
        }
        r as u64
    }

    pub fn sq(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut a: u64, mut e: u128) -> u64 {
        let mut r = 1u64;
        for _ in 0..128 {
            if e == 0 {
                break;
            }
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.sq(a);
            e >>= 1;
        }
        r
    }

    pub fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "multiplicative inverse of zero in GF(2^{})", self.n);
        self.pow(a, (1u128 << self.n) - 2)
    }

    pub fn trace(&self, a: u64) -> u64 {
        let mut t = 0u64;
        let mut s = a;
        for _ in 0..self.n {
            t ^= s;
            s = self.sq(s);
        }
        t
    }

    /// Solution z of z^2 + z = c when Tr(c) = 0 (valid for every odd n).
    pub fn half_trace(&self, c: u64) -> u64 {
        debug_assert!(self.n % 2 == 1, "half_trace requires odd n");
        let mut h = 0u64;
        let mut s = c;
        for i in 0..self.n {
            if i % 2 == 0 {
                h ^= s;
            }
            s = self.sq(s);
        }
        h
    }

    /// Exact Rabin irreducibility test over GF(2) (handles both prime and composite odd n).
    pub fn is_irreducible(&self) -> bool {
        let mut s = 2u64; // t
        for _ in 0..self.n {
            s = self.sq(s);
        }
        if s != 2 {
            return false;
        }
        // Check gcd(t^(2^(n/q)) + t, modulus) == 1 for every prime divisor q of n.
        let mut rem = self.n;
        let mut q = 2u32;
        while q * q <= rem {
            if rem.is_multiple_of(q) {
                if !self.check_rabin_factor(self.n / q) {
                    return false;
                }
                while rem.is_multiple_of(q) {
                    rem /= q;
                }
            }
            q += 1;
        }
        if rem > 1 && rem < self.n && !self.check_rabin_factor(self.n / rem) {
            return false;
        }
        true
    }

    fn check_rabin_factor(&self, k: u32) -> bool {
        let mut s = 2u64;
        for _ in 0..k {
            s = self.sq(s);
        }
        let h = s ^ 2;
        poly_gcd_f2(self.modulus(), h) == 1
    }
}

fn poly_deg_f2(a: u64) -> i32 {
    if a == 0 {
        -1
    } else {
        63 - a.leading_zeros() as i32
    }
}

fn poly_gcd_f2(mut a: u64, mut b: u64) -> u64 {
    for _ in 0..256 {
        if b == 0 {
            return a;
        }
        let db = poly_deg_f2(b);
        for _ in 0..64 {
            let da = poly_deg_f2(a);
            if da < db {
                break;
            }
            a ^= b << (da - db);
        }
        std::mem::swap(&mut a, &mut b);
    }
    a
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng(pub u64);

impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn elem(&mut self, f: &Gf) -> u64 {
        self.next_u64() & f.mask()
    }

    pub fn nonzero(&mut self, f: &Gf) -> u64 {
        for _ in 0..1024 {
            let v = self.elem(f);
            if v != 0 {
                return v;
            }
        }
        1
    }

    pub fn nonzero_not_one(&mut self, f: &Gf) -> u64 {
        for _ in 0..1024 {
            let v = self.elem(f);
            if v > 1 {
                return v;
            }
        }
        2
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_frozen_fields_are_irreducible_and_invertible() {
        for &n in &[7u32, 9, 11, 13, 15, 17, 19] {
            let f = field(n);
            assert!(f.is_irreducible(), "GF(2^{n}) modulus not irreducible");
            let mut rng = Rng(0x1234_5678 ^ n as u64);
            for _ in 0..64 {
                let x = rng.nonzero(&f);
                let inv = f.inv(x);
                assert_eq!(f.mul(x, inv), 1);
                let as_val = f.sq(x) ^ x;
                assert_eq!(f.trace(as_val), 0);
                let h = f.half_trace(as_val);
                assert_eq!(f.sq(h) ^ h, as_val);
            }
        }
    }
}
