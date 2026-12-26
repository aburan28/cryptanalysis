#![forbid(unsafe_code)]

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOps {
    pub muls: u64,
    pub adds: u64,
    pub invs: u64,
}

impl FieldOps {
    pub fn total(&self) -> u64 {
        self.muls + self.adds + self.invs
    }

    pub fn weighted_inv10(&self) -> u64 {
        self.muls + self.adds + 10 * self.invs
    }

    pub fn delta_since(&self, before: FieldOps) -> FieldOps {
        FieldOps {
            muls: self.muls - before.muls,
            adds: self.adds - before.adds,
            invs: self.invs - before.invs,
        }
    }

    pub fn add_assign(&mut self, other: FieldOps) {
        self.muls += other.muls;
        self.adds += other.adds;
        self.invs += other.invs;
    }
}

#[derive(Clone, Debug)]
pub struct FieldCtx {
    pub p: u64,
    pub ops: FieldOps,
}

impl FieldCtx {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            ops: FieldOps::default(),
        }
    }

    #[inline]
    pub fn snapshot(&self) -> FieldOps {
        self.ops
    }

    #[inline]
    pub fn add(&mut self, a: u64, b: u64) -> u64 {
        self.ops.adds += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.ops.adds += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&mut self, a: u64) -> u64 {
        self.ops.adds += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.ops.muls += 1;
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sq(&mut self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn inv(&mut self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        self.ops.invs += 1;
        mod_inv_raw(a, self.p)
    }

    pub fn pow(&mut self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq(base);
            }
        }
        res
    }

    pub fn sqrt(&mut self, n: u64) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.p % 4 == 3 {
            let r = self.pow(n, (self.p + 1) / 4);
            if self.sq(r) == n {
                return Some(r);
            } else {
                return None;
            }
        }
        // Euler criterion
        if self.pow(n, (self.p - 1) / 2) != 1 {
            return None;
        }
        // Tonelli-Shanks
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(n, q);
        let mut r = self.pow(n, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sq(t);
            while tmp != 1 {
                tmp = self.sq(tmp);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

pub fn mod_inv_raw(a: u64, m: u64) -> Option<u64> {
    if m == 0 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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

pub fn pow_mod_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u128;
    let mut b = (base % m) as u128;
    let m128 = m as u128;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (res * b) % m128;
        }
        exp >>= 1;
        if exp > 0 {
            b = (b * b) % m128;
        }
    }
    base = res as u64;
    base
}

/// Deterministic Miller-Rabin for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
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
    'outer: for &a in &witnesses {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = ((x as u128 * x as u128) % (n as u128)) as u64;
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}
