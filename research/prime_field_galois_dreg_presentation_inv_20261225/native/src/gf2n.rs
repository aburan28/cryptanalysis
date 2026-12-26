//! Exact arithmetic in GF(2^n) for odd n in {13, 15, 17} and deterministic SplitMix64 RNG.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gf2n {
    pub n: usize,
    pub poly_mask: u32,
}

impl Gf2n {
    pub fn for_degree(n: usize) -> Self {
        let poly_mask = match n {
            7 => (1 << 7) | (1 << 1) | 1,
            9 => (1 << 9) | (1 << 4) | 1,
            11 => (1 << 11) | (1 << 2) | 1,
            13 => (1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1,
            15 => (1 << 15) | (1 << 1) | 1,
            17 => (1 << 17) | (1 << 3) | 1,
            _ => panic!("unsupported GF(2^n) degree {n}"),
        };
        Self { n, poly_mask }
    }

    #[inline]
    pub fn size(&self) -> u32 {
        1u32 << self.n
    }

    #[inline]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32) -> u32 {
        let mut r = 0u32;
        let top = 1u32 << self.n;
        for _ in 0..self.n {
            if (b & 1) != 0 {
                r ^= a;
            }
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.poly_mask;
            }
            b >>= 1;
        }
        r
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u32, mut exp: u32) -> u32 {
        let mut acc = 1u32;
        for _ in 0..32 {
            if exp == 0 {
                break;
            }
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    pub fn inv(&self, a: u32) -> u32 {
        assert!(a != 0, "inversion of zero in GF(2^n)");
        self.pow(a, (1u32 << self.n) - 2)
    }

    pub fn sqrt(&self, a: u32) -> u32 {
        // In GF(2^n), sqrt(a) = a^(2^(n-1))
        let mut cur = a;
        for _ in 0..(self.n - 1) {
            cur = self.sq(cur);
        }
        cur
    }

    pub fn trace(&self, a: u32) -> u32 {
        let mut sum = 0u32;
        let mut cur = a;
        for _ in 0..self.n {
            sum ^= cur;
            cur = self.sq(cur);
        }
        sum & 1
    }

    pub fn half_trace(&self, a: u32) -> u32 {
        debug_assert!(self.n % 2 == 1);
        let mut sum = 0u32;
        let mut cur = a;
        for _ in 0..=self.n / 2 {
            sum ^= cur;
            cur = self.sq(self.sq(cur));
        }
        sum
    }

    pub fn in_frob_orbit(&self, a: u32, b: u32) -> bool {
        let mut cur = a;
        for _ in 0..self.n {
            if cur == b {
                return true;
            }
            cur = self.sq(cur);
        }
        false
    }

    /// Frobenius matrix F in GL(n, F_2): column j is (t^j)^2 in standard polynomial basis.
    pub fn frob_basis(&self, basis: &[u32]) -> Vec<u32> {
        basis.iter().map(|&v| self.sq(v)).collect()
    }
}

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: usize) -> usize {
        debug_assert!(bound > 0);
        (self.next_u64() as usize) % bound
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gf2n_field_axioms() {
        for n in [13usize, 15, 17] {
            let f = Gf2n::for_degree(n);
            for x in [1u32, 2, 3, 7, 19, 123, (1 << n) - 1] {
                let inv = f.inv(x);
                assert_eq!(f.mul(x, inv), 1);
                let sq = f.sq(x);
                assert_eq!(f.sqrt(sq), x);
                let tr = f.trace(x);
                assert!(tr <= 1);
                if tr == 0 {
                    let h = f.half_trace(x);
                    assert_eq!(f.sq(h) ^ h, x);
                }
            }
        }
    }
}
