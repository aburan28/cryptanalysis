//! Exact counted prime-field arithmetic and deterministic SplitMix64 PRNG.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counters {
    pub mul: u64,
    pub add: u64,
    pub inv: u64,
}

impl Counters {
    pub fn minus(self, base: Counters) -> Counters {
        Counters {
            mul: self.mul - base.mul,
            add: self.add - base.add,
            inv: self.inv - base.inv,
        }
    }
}

/// Prime field `F_p` (`2 < p < 2^31`) with exact operation counters.
#[derive(Clone, Debug)]
pub struct Fp {
    pub p: u64,
    pub c: Counters,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && p % 2 == 1, "p must be an odd prime");
        assert!(p < (1u64 << 31), "p must fit in 31 bits");
        Self {
            p,
            c: Counters::default(),
        }
    }

    pub fn snapshot(&self) -> Counters {
        self.c
    }

    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.c.mul += 1;
        (a * b) % self.p
    }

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

    #[inline]
    pub fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.c.add += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&mut self, a: u64) -> u64 {
        self.c.add += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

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

    /// Inversion via Fermat: charges `inv += 1` AND all internal multiplications.
    pub fn inv(&mut self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "inversion of zero");
        self.c.inv += 1;
        self.pow(a, self.p - 2)
    }

    #[inline]
    pub fn raw_mul(&self, a: u64, b: u64) -> u64 {
        (a * b) % self.p
    }

    #[inline]
    pub fn raw_add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn raw_sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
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

    pub fn is_square(&self, a: u64) -> bool {
        let a = a % self.p;
        if a == 0 {
            return true;
        }
        self.raw_pow(a, (self.p - 1) / 2) == 1
    }
}

/// Deterministic 64-bit SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn from_seed(seed: u64) -> Self {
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

    /// Uniform integer in `0..bound` via unbiased rejection sampling.
    pub fn below(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Sample `k` distinct elements without replacement from `pool` via partial Fisher-Yates.
    pub fn sample_without_replacement(&mut self, pool: &[u64], k: usize) -> Vec<u64> {
        assert!(k <= pool.len());
        let mut buf = pool.to_vec();
        for i in 0..k {
            let j = i + (self.below((buf.len() - i) as u64) as usize);
            buf.swap(i, j);
        }
        buf.truncate(k);
        buf
    }

    /// Deterministic Fisher-Yates shuffle.
    pub fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() {
            let j = self.below((i + 1) as u64) as usize;
            items.swap(i, j);
        }
    }
}
