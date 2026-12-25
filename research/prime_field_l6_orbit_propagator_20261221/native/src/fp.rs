#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FpCounter {
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

impl FpCounter {
    pub fn total_ops(&self) -> u64 {
        self.adds + self.muls + self.invs * 18
    }

    pub fn add_assign(&mut self, other: FpCounter) {
        self.adds += other.adds;
        self.muls += other.muls;
        self.invs += other.invs;
    }
}

#[inline]
pub fn fp_norm(x: i128, p: u64) -> u64 {
    let pm = i128::from(p);
    let r = x % pm;
    if r < 0 {
        (r + pm) as u64
    } else {
        r as u64
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64, ctr: &mut FpCounter) -> u64 {
    ctr.adds += 1;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64, ctr: &mut FpCounter) -> u64 {
    ctr.adds += 1;
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64, ctr: &mut FpCounter) -> u64 {
    ctr.adds += 1;
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ctr: &mut FpCounter) -> u64 {
    ctr.muls += 1;
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((u128::from(acc) * u128::from(base)) % u128::from(p)) as u64;
        }
        base = ((u128::from(base) * u128::from(base)) % u128::from(p)) as u64;
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64, ctr: &mut FpCounter) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    ctr.invs += 1;
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a);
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
    Some(fp_norm(t, p))
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let e = fp_pow(a, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic domain-separated SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn from_domain(root_seed: u64, tags: &[u64]) -> Self {
        let mut sm = Self { state: root_seed };
        for &t in tags {
            sm.state = sm.state.wrapping_add(t.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let _ = sm.next_u64();
        }
        sm
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, upper_exclusive: u64) -> u64 {
        assert!(upper_exclusive > 0);
        let zone = u64::MAX - (u64::MAX % upper_exclusive);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper_exclusive;
            }
        }
    }
}
