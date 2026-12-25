#![forbid(unsafe_code)]

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
    pub add: u64,
}

impl OpCounts {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.mul + self.sqr + 30 * self.inv
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    #[inline]
    pub const fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ops: &mut OpCounts) -> u64 {
        ops.add += 1;
        let s = (a as u128) + (b as u128);
        if s >= self.p as u128 {
            (s - self.p as u128) as u64
        } else {
            s as u64
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, ops: &mut OpCounts) -> u64 {
        ops.add += 1;
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, ops: &mut OpCounts) -> u64 {
        ops.mul += 1;
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, ops: &mut OpCounts) -> u64 {
        ops.sqr += 1;
        (((a as u128) * (a as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn add_raw(&self, a: u64, b: u64) -> u64 {
        let s = (a as u128) + (b as u128);
        if s >= self.p as u128 {
            (s - self.p as u128) as u64
        } else {
            s as u64
        }
    }

    #[inline]
    pub fn sub_raw(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn mul_raw(&self, a: u64, b: u64) -> u64 {
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn pow_raw(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul_raw(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul_raw(base, base);
            }
        }
        res
    }

    #[inline]
    pub fn pow(&self, mut base: u64, mut exp: u64, ops: &mut OpCounts) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        res
    }

    /// Extended Euclidean inverse in F_p. Returns None iff a == 0.
    pub fn inv(&self, a: u64, ops: &mut OpCounts) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        ops.inv += 1;
        Some(self.inv_raw(a))
    }

    #[inline]
    pub fn inv_raw(&self, a: u64) -> u64 {
        let mut t: i128 = 0;
        let mut newt: i128 = 1;
        let mut r: i128 = self.p as i128;
        let mut newr: i128 = (a % self.p) as i128;
        while newr != 0 {
            let q = r / newr;
            let tmp_t = t - q * newt;
            t = newt;
            newt = tmp_t;
            let tmp_r = r - q * newr;
            r = newr;
            newr = tmp_r;
        }
        if t < 0 {
            t += self.p as i128;
        }
        t as u64
    }

    /// Legendre symbol: 0 if a == 0, 1 if QR, -1 if QNR.
    pub fn legendre_raw(&self, a: u64) -> i8 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let v = self.pow_raw(a, (self.p - 1) / 2);
        if v == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli-Shanks square root in F_p with op counting.
    pub fn sqrt(&self, n: u64, ops: &mut OpCounts) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.p == 2 {
            return Some(n);
        }
        let leg = self.pow(n, (self.p - 1) / 2, ops);
        if leg != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow(n, (self.p + 1) / 4, ops);
            return Some(r);
        }
        // Factor p - 1 = q * 2^s
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        // Deterministic non-residue
        let mut z = 2u64;
        while self.legendre_raw(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q, ops);
        let mut t = self.pow(n, q, ops);
        let mut r = self.pow(n, q.div_ceil(2), ops);
        while t != 1 {
            let mut i = 1u32;
            let mut t2i = self.sqr(t, ops);
            while t2i != 1 {
                t2i = self.sqr(t2i, ops);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, ops);
            }
            m = i;
            c = self.sqr(b, ops);
            t = self.mul(t, c, ops);
            r = self.mul(r, b, ops);
        }
        Some(r)
    }
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub const fn new(seed: u64) -> Self {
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
    pub fn next_range(&mut self, upper: u64) -> u64 {
        self.next_u64() % upper
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &d in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == d {
            return true;
        }
        if n.is_multiple_of(d) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &a in &witnesses {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = (((x as u128) * (x as u128)) % (n as u128)) as u64;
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

#[inline]
pub fn mod_pow(mut base: u64, mut exp: u64, modu: u64) -> u64 {
    let mut res = 1u64;
    base %= modu;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (((res as u128) * (base as u128)) % (modu as u128)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            base = (((base as u128) * (base as u128)) % (modu as u128)) as u64;
        }
    }
    res
}
