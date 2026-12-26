//! `F_p` with exact operation counters.
//!
//! Every arm of the study performs its arithmetic through this one type, in the same binary and
//! the same process, so the multiplication / inversion / addition counts reported for the
//! candidate and for each reference arm are measured on the same instrument
//! (`PROTOCOL.md` section 8).

/// Exact operation counters. `unknown` is never represented as zero: a counter that was not
/// measured is absent from the record, not set to 0.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counters {
    pub mul: u64,
    pub inv: u64,
    pub add: u64,
}

impl Counters {
    pub fn minus(self, base: Counters) -> Counters {
        Counters {
            mul: self.mul - base.mul,
            inv: self.inv - base.inv,
            add: self.add - base.add,
        }
    }
}

/// A prime field with counters. `p` must be an odd prime below `2^31`.
#[derive(Clone, Debug)]
pub struct Fp {
    pub p: u64,
    pub c: Counters,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && p % 2 == 1, "p must be an odd prime");
        assert!(p < (1u64 << 31), "p must fit in 31 bits for u64 products");
        Self {
            p,
            c: Counters::default(),
        }
    }

    pub fn reset(&mut self) {
        self.c = Counters::default();
    }

    pub fn snapshot(&self) -> Counters {
        self.c
    }

    /// Counted multiplication.
    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.c.mul += 1;
        (a * b) % self.p
    }

    /// Counted addition.
    #[inline]
    pub fn add(&mut self, a: u64, b: u64) -> u64 {
        self.c.add += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    /// Counted subtraction (charged to the addition counter: same cost class).
    #[inline]
    pub fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.c.add += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    /// Counted negation (charged to the addition counter).
    #[inline]
    pub fn neg(&mut self, a: u64) -> u64 {
        self.c.add += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    /// Counted exponentiation by square-and-multiply. Every squaring and every multiply is
    /// charged to the multiplication counter.
    pub fn pow(&mut self, base: u64, mut e: u64) -> u64 {
        let mut acc = 1u64;
        let mut b = base % self.p;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.mul(acc, b);
            }
            e >>= 1;
            if e > 0 {
                b = self.mul(b, b);
            }
        }
        acc
    }

    /// Counted inversion via Fermat. Charged as one inversion **and** the multiplications it
    /// actually performs, so an arm cannot hide work behind the inversion counter.
    pub fn inv(&mut self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "inversion of zero");
        self.c.inv += 1;
        self.pow(a, self.p - 2)
    }

    /// Uncounted helpers, for fixture construction and bookkeeping outside the measured call.
    #[inline]
    pub fn raw_mul(&self, a: u64, b: u64) -> u64 {
        (a * b) % self.p
    }

    #[inline]
    pub fn raw_add(&self, a: u64, b: u64) -> u64 {
        (a + b) % self.p
    }

    #[inline]
    pub fn raw_sub(&self, a: u64, b: u64) -> u64 {
        (a + self.p - b % self.p) % self.p
    }

    pub fn raw_pow(&self, base: u64, mut e: u64) -> u64 {
        let mut acc = 1u64;
        let mut b = base % self.p;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.raw_mul(acc, b);
            }
            e >>= 1;
            if e > 0 {
                b = self.raw_mul(b, b);
            }
        }
        acc
    }

    pub fn raw_inv(&self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "inversion of zero");
        self.raw_pow(a, self.p - 2)
    }

    /// Legendre symbol as `1` (nonzero square), `p-1` (non-square) or `0`.
    pub fn raw_legendre(&self, a: u64) -> u64 {
        self.raw_pow(a % self.p, (self.p - 1) / 2)
    }

    pub fn is_square(&self, a: u64) -> bool {
        let a = a % self.p;
        a == 0 || self.raw_legendre(a) == 1
    }

    /// Tonelli-Shanks square root; `None` when `a` is a non-residue.
    pub fn raw_sqrt(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.raw_legendre(a) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.raw_pow(a, (self.p + 1) / 4));
        }
        // p - 1 = q * 2^s with q odd.
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        // Least non-residue.
        let mut z = 2u64;
        while self.raw_legendre(z) == 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.raw_pow(z, q);
        let mut t = self.raw_pow(a, q);
        let mut r = self.raw_pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 0u32;
            let mut t2 = t;
            while t2 != 1 {
                t2 = self.raw_mul(t2, t2);
                i += 1;
                assert!(i < m, "Tonelli-Shanks did not converge");
            }
            let b = self.raw_pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.raw_mul(b, b);
            t = self.raw_mul(t, c);
            r = self.raw_mul(r, b);
        }
        Some(r)
    }
}

/// Deterministic primality test by trial division (inputs here are below `2^31`).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counters_track_every_operation() {
        let mut f = Fp::new(12289);
        f.reset();
        let a = f.mul(3, 4);
        assert_eq!(a, 12);
        assert_eq!(f.c.mul, 1);
        let b = f.add(12288, 5);
        assert_eq!(b, 4);
        assert_eq!(f.c.add, 1);
        let c = f.sub(3, 10);
        assert_eq!(c, 12282);
        assert_eq!(f.c.add, 2);
    }

    #[test]
    fn inversion_is_charged_as_inv_and_its_muls() {
        let mut f = Fp::new(12289);
        f.reset();
        let x = f.inv(7);
        assert_eq!(f.raw_mul(x, 7), 1);
        assert_eq!(f.c.inv, 1);
        assert!(f.c.mul > 10, "Fermat inversion must charge its multiplications");
    }

    #[test]
    fn sqrt_matches_square_on_both_prime_shapes() {
        for p in [8191u64, 12289, 40961] {
            let f = Fp::new(p);
            let mut found = 0;
            for a in 1..200u64 {
                if let Some(r) = f.raw_sqrt(a) {
                    assert_eq!(f.raw_mul(r, r), a % p, "p={p} a={a}");
                    found += 1;
                } else {
                    assert_ne!(f.raw_legendre(a), 1);
                }
            }
            assert!(found > 50, "p={p} produced too few residues to be a real check");
        }
    }

    #[test]
    fn primality_matches_known_values() {
        assert!(is_prime(8191) && is_prime(12289) && is_prime(40961) && is_prime(12143));
        assert!(!is_prime(1) && !is_prime(8192) && !is_prime(12288));
    }
}
