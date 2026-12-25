//! Exact prime-field arithmetic (`F_p`, `F_r`), short-Weierstrass EC group law,
//! deterministic SplitMix64 PRNG, and charged operation counters.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounters {
    pub fp_ops: u64,
    pub fr_ops: u64,
    pub table_ops: u64,
}

impl OpCounters {
    pub fn total(&self) -> u64 {
        self.fp_ops + self.fr_ops + self.table_ops
    }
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        self.next_u64() % upper
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub id: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Point,
    pub factor_base_b: usize,
    pub dp_mask_bits: u32,
}

#[inline]
pub fn mod_add(x: u64, y: u64, m: u64) -> u64 {
    let s = (x as u128) + (y as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(x: u64, y: u64, m: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        ((x as u128) + (m as u128) - (y as u128)) as u64
    }
}

#[inline]
pub fn mod_mul(x: u64, y: u64, m: u64) -> u64 {
    (((x as u128) * (y as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_neg(x: u64, m: u64) -> u64 {
    if x == 0 {
        0
    } else {
        m - x
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut c = mod_pow(z, q, p);
    let mut x = mod_pow(a, q.div_ceil(2), p);
    let mut t = mod_pow(a, q, p);
    let mut m = s;
    while t != 1 {
        let mut i = 0u32;
        let mut tt = t;
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mod_mul(b, b, p);
        }
        x = mod_mul(x, b, p);
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        m = i;
    }
    Some(x)
}

impl Curve {
    #[cfg(test)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: mod_neg(y, self.p),
            },
        }
    }

    /// Affine point addition charging exact `F_p` operations:
    /// doubling: 1 inv + 4 mul + 5 add/sub = 10 ops
    /// addition: 1 inv + 3 mul + 5 add/sub = 9 ops
    pub fn add_counted(&self, p1: Point, p2: Point, fp_ops: &mut u64) -> Point {
        let (x1, y1) = match p1 {
            Point::Infinity => return p2,
            Point::Affine { x, y } => (x, y),
        };
        let (x2, y2) = match p2 {
            Point::Infinity => return p1,
            Point::Affine { x, y } => (x, y),
        };
        let lambda = if x1 == x2 {
            if mod_add(y1, y2, self.p) == 0 {
                *fp_ops += 1;
                return Point::Infinity;
            }
            let x1_sq = mod_mul(x1, x1, self.p);
            let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
            let den = mod_add(y1, y1, self.p);
            let inv = match mod_inv(den, self.p) {
                Some(v) => v,
                None => return Point::Infinity,
            };
            *fp_ops += 7;
            mod_mul(num, inv, self.p)
        } else {
            let num = mod_sub(y2, y1, self.p);
            let den = mod_sub(x2, x1, self.p);
            let inv = match mod_inv(den, self.p) {
                Some(v) => v,
                None => return Point::Infinity,
            };
            *fp_ops += 4;
            mod_mul(num, inv, self.p)
        };
        let lam_sq = mod_mul(lambda, lambda, self.p);
        let x3 = mod_sub(mod_sub(lam_sq, x1, self.p), x2, self.p);
        let y3 = mod_sub(mod_mul(lambda, mod_sub(x1, x3, self.p), self.p), y1, self.p);
        *fp_ops += 6;
        Point::Affine { x: x3, y: y3 }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn sub_counted(&self, p1: Point, p2: Point, fp_ops: &mut u64) -> Point {
        self.add_counted(p1, self.neg(p2), fp_ops)
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Canonical y-coordinate `min(y, p - y)` and sign in `{+1, r - 1}` mod `r`
    /// such that `(x, y) = sign * (x, y_can)`.
    pub fn canonical_sign(&self, y: u64) -> (u64, u64) {
        let ny = mod_neg(y, self.p);
        if y <= ny {
            (y, 1)
        } else {
            (ny, self.r - 1)
        }
    }

    /// Build canonical factor base `F` of size `B` and large-prime pool `L_1` of size `lp_mult * B`.
    pub fn build_pools(&self, lp_mult: usize) -> (Vec<Point>, Vec<Point>) {
        let total = self.factor_base_b + self.factor_base_b * lp_mult;
        let mut pts = Vec::with_capacity(total);
        let mut x = 1u64;
        while pts.len() < total && x < self.p {
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let (y_can, _) = self.canonical_sign(y);
                    pts.push(Point::Affine { x, y: y_can });
                }
            }
            x += 1;
        }
        assert_eq!(pts.len(), total, "could not populate F + L_1 for {}", self.id);
        let l1 = pts.split_off(self.factor_base_b);
        (pts, l1)
    }
}
