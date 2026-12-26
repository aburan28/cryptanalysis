//! Exact zero-dependency arithmetic in GF(2^n) for prime degrees n in {13, 17, 19, 23}.

#[derive(Clone, Copy, Debug)]
pub struct Gf2n {
    pub deg: u32,
    pub poly: u32,
    pub mask: u32,
}

impl Gf2n {
    pub const fn new(deg: u32, poly: u32) -> Self {
        Self {
            deg,
            poly,
            mask: (1u32 << deg) - 1,
        }
    }

    #[inline]
    pub const fn add(self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline]
    pub fn mul(self, mut a: u32, mut b: u32) -> u32 {
        let mut res = 0u32;
        let top = 1u32 << self.deg;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.poly;
            }
            b >>= 1;
        }
        res & self.mask
    }

    #[inline]
    pub fn sq(self, a: u32) -> u32 {
        self.mul(a, a)
    }

    /// Extended Euclidean algorithm in F_2[x] for exact multiplicative inverse.
    pub fn inv(self, a: u32) -> u32 {
        debug_assert!(a != 0 && a <= self.mask);
        let mut u = a;
        let mut v = self.poly;
        let mut g1 = 1u32;
        let mut g2 = 0u32;
        while u != 1 {
            let du = 31 - u.leading_zeros();
            let dv = 31 - v.leading_zeros();
            if du < dv {
                core::mem::swap(&mut u, &mut v);
                core::mem::swap(&mut g1, &mut g2);
            } else {
                let shift = du - dv;
                u ^= v << shift;
                g1 ^= g2 << shift;
            }
        }
        g1 & self.mask
    }

    pub fn trace(self, z: u32) -> u32 {
        let mut t = 0u32;
        let mut cur = z & self.mask;
        for _ in 0..self.deg {
            t ^= cur;
            cur = self.sq(cur);
        }
        t
    }

    /// Half-trace for odd n: satisfies h^2 + h = z whenever Tr(z) = 0.
    pub fn half_trace(self, z: u32) -> u32 {
        debug_assert!(self.deg % 2 == 1);
        let mut h = 0u32;
        let mut cur = z & self.mask;
        for _ in 0..=(self.deg / 2) {
            h ^= cur;
            cur = self.sq(self.sq(cur));
        }
        h & self.mask
    }
}
