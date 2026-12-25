//! Prime field `F_p` for `p < 2^62`, with explicit charged-operation counters.
//!
//! Counting convention (frozen in PROTOCOL.md, section "Cost accounting"):
//! * `add` counts every modular addition, subtraction and negation.
//! * `mul` counts every modular multiplication, including the multiplications
//!   performed inside `pow`, `inv` and `sqrt`.
//! * `inv` counts the number of inversion *calls*; the multiplications that the
//!   Fermat exponentiation performs are also counted in `mul`, so `mul` is a
//!   superset and the two are reported separately, never summed.
use std::cell::Cell;

#[derive(Debug, Default, Clone)]
pub struct Counters {
    pub add: Cell<u64>,
    pub mul: Cell<u64>,
    pub inv: Cell<u64>,
}

impl Counters {
    pub fn snapshot(&self) -> (u64, u64, u64) {
        (self.add.get(), self.mul.get(), self.inv.get())
    }
    pub fn reset(&self) {
        self.add.set(0);
        self.mul.set(0);
        self.inv.set(0);
    }
}

/// A prime field. `p` must be an odd prime below `2^62`.
#[derive(Debug)]
pub struct Field {
    pub p: u64,
    pub c: Counters,
}

impl Field {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && p % 2 == 1, "p must be an odd prime");
        assert!(p < (1u64 << 62), "p must be below 2^62");
        Field { p, c: Counters::default() }
    }

    #[inline]
    pub fn red(&self, a: u64) -> u64 {
        a % self.p
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        self.c.add.set(self.c.add.get() + 1);
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        self.c.add.set(self.c.add.get() + 1);
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        self.c.add.set(self.c.add.get() + 1);
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.c.mul.set(self.c.mul.get() + 1);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    pub fn pow(&self, a: u64, mut e: u64) -> u64 {
        let mut base = a % self.p;
        let mut acc = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            e >>= 1;
        }
        acc
    }

    /// Fermat inverse. Panics on zero: a zero inverse is always a protocol bug,
    /// never a censored cell.
    pub fn inv(&self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "inverse of zero in F_p");
        self.c.inv.set(self.c.inv.get() + 1);
        self.pow(a, self.p - 2)
    }

    pub fn is_square(&self, a: u64) -> bool {
        let a = a % self.p;
        a == 0 || self.pow(a, (self.p - 1) / 2) == 1
    }

    /// Tonelli-Shanks square root; `None` when `a` is a non-residue.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if !self.is_square(a) {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(a, (self.p + 1) / 4));
        }
        // p - 1 = q * 2^s with q odd.
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        // Smallest non-residue, deterministic.
        let mut z = 2u64;
        while self.is_square(z) {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 0u32;
            let mut t2 = t;
            while t2 != 1 {
                t2 = self.mul(t2, t2);
                i += 1;
                assert!(i < m, "Tonelli-Shanks failed; p not prime?");
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    /// A deterministic multiplicative generator of `F_p^*`, given the distinct
    /// prime factors of `p - 1`.
    pub fn generator(&self, pm1_factors: &[u64]) -> u64 {
        let mut g = 2u64;
        loop {
            if pm1_factors.iter().all(|&q| self.pow(g, (self.p - 1) / q) != 1) {
                return g;
            }
            g += 1;
            assert!(g < self.p, "no generator found; p not prime?");
        }
    }
}

/// Deterministic Miller-Rabin for 64-bit inputs (fixed witness set; exact below
/// 3.3e24, so exact for every `u64`).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(p) {
            return n == p;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let mulmod = |a: u64, b: u64| ((a as u128 * b as u128) % n as u128) as u64;
    let powmod = |mut b: u64, mut e: u64| {
        let mut acc = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                acc = mulmod(acc, b);
            }
            b = mulmod(b, b);
            e >>= 1;
        }
        acc
    };
    'witness: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Trial-division factorisation; the inputs here are below `2^24`.
pub fn factor(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// splitmix64, the PRNG frozen in SEEDS.json (`prng.name = "splitmix64"`,
/// `prng.version = "1"`).
#[derive(Debug, Clone)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        SplitMix64 { state: seed }
    }
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Unbiased reduction into `0..n` by rejection.
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        let limit = u64::MAX - (u64::MAX % n);
        loop {
            let r = self.next_u64();
            if r < limit {
                return r % n;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const P: u64 = 786433;

    #[test]
    fn arithmetic_and_counters() {
        let f = Field::new(P);
        assert_eq!(f.add(P - 1, 2), 1);
        assert_eq!(f.sub(1, 2), P - 1);
        assert_eq!(f.mul(P - 1, P - 1), 1);
        let (a, m, i) = f.c.snapshot();
        assert_eq!((a, i), (2, 0));
        assert!(m >= 1);
        let x = 12345u64;
        assert_eq!(f.mul(x, f.inv(x)), 1);
        assert_eq!(f.c.inv.get(), 1);
    }

    #[test]
    fn sqrt_round_trip() {
        let f = Field::new(P);
        let mut rng = SplitMix64::new(42);
        let mut found = 0;
        for _ in 0..200 {
            let a = rng.below(P);
            if let Some(r) = f.sqrt(a) {
                assert_eq!(f.mul(r, r), a % P);
                found += 1;
            } else {
                assert!(!f.is_square(a));
            }
        }
        assert!(found > 50, "expected roughly half residues, got {found}");
    }

    #[test]
    fn generator_has_full_order() {
        let f = Field::new(P);
        // p - 1 = 786432 = 2^18 * 3
        let g = f.generator(&[2, 3]);
        assert_eq!(f.pow(g, P - 1), 1);
        assert_ne!(f.pow(g, (P - 1) / 2), 1);
        assert_ne!(f.pow(g, (P - 1) / 3), 1);
    }

    #[test]
    fn primality_and_factoring() {
        assert!(is_prime(786433));
        assert!(is_prime(2));
        assert!(!is_prime(786435));
        assert_eq!(factor(786432), vec![(2, 18), (3, 1)]);
    }

    #[test]
    fn splitmix_is_deterministic() {
        let mut a = SplitMix64::new(7);
        let mut b = SplitMix64::new(7);
        for _ in 0..16 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }
}
