//! Exact prime-field elliptic curve E(F_p): y^2 = x^3 + A*x + B (n = 1, trivial Frobenius).

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FpPoint {
    Inf,
    Aff { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: FpPoint,
}

#[inline]
pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp != 0 {
        if (exp & 1) != 0 {
            res = (res * base) % m;
        }
        base = (base * base) % m;
        exp >>= 1;
    }
    res
}

#[inline]
pub fn mod_inv(a: u64, m: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(m));
    // Extended Euclidean algorithm in i64
    let mut t = 0i64;
    let mut new_t = 1i64;
    let mut r = m as i64;
    let mut new_r = (a % m) as i64;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + m as i64) as u64
    } else {
        t as u64
    }
}

impl FpCurve {
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Aff { x, y } => {
                let p = self.p;
                let lhs = (y * y) % p;
                let x2 = (x * x) % p;
                let rhs = ((x2 * x) % p + (self.a * x) % p + self.b) % p;
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff { x, y } => FpPoint::Aff {
                x,
                y: if y == 0 { 0 } else { self.p - y },
            },
        }
    }

    /// Explicit F_p Frobenius map (x, y) -> (x^p mod p, y^p mod p), always equal to identity!
    pub fn frob(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff { x, y } => FpPoint::Aff {
                x: mod_pow(x, self.p, self.p),
                y: mod_pow(y, self.p, self.p),
            },
        }
    }

    pub fn add(&self, pt1: FpPoint, pt2: FpPoint, ops: &mut u64) -> FpPoint {
        *ops += 1;
        let p = self.p;
        match (pt1, pt2) {
            (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
            (FpPoint::Aff { x: x1, y: y1 }, FpPoint::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return FpPoint::Inf;
                    }
                    let num = (3 * ((x1 * x1) % p) + self.a) % p;
                    let den = (2 * y1) % p;
                    let lam = (num * mod_inv(den, p)) % p;
                    let x3 = ((lam * lam) % p + 2 * p - x1 - x2) % p;
                    let y3 = ((lam * ((x1 + p - x3) % p)) % p + p - y1) % p;
                    FpPoint::Aff { x: x3, y: y3 }
                } else {
                    let num = (y2 + p - y1) % p;
                    let den = (x2 + p - x1) % p;
                    let lam = (num * mod_inv(den, p)) % p;
                    let x3 = ((lam * lam) % p + 2 * p - x1 - x2) % p;
                    let y3 = ((lam * ((x1 + p - x3) % p)) % p + p - y1) % p;
                    FpPoint::Aff { x: x3, y: y3 }
                }
            }
        }
    }

    #[inline]
    pub fn sub(&self, pt1: FpPoint, pt2: FpPoint, ops: &mut u64) -> FpPoint {
        self.add(pt1, self.neg(pt2), ops)
    }

    pub fn mul(&self, mut k: u64, mut base: FpPoint, ops: &mut u64) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k != 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    /// Negation-only canonicalization (order 2, zero Frobenius compression).
    /// Returns (P_canon, sign) such that P_canon = sign * P, sign in {+1, -1}.
    #[inline]
    pub fn canon_neg(&self, pt: FpPoint) -> (FpPoint, i8) {
        match pt {
            FpPoint::Inf => (FpPoint::Inf, 1),
            FpPoint::Aff { x, y } => {
                let ny = if y == 0 { 0 } else { self.p - y };
                if y <= ny {
                    (FpPoint::Aff { x, y }, 1)
                } else {
                    (FpPoint::Aff { x, y: ny }, -1)
                }
            }
        }
    }

    /// Tonelli-Shanks square root mod p to lift sequential x without knowing log_G(P).
    pub fn lift_x(&self, x: u64) -> Option<FpPoint> {
        if x >= self.p {
            return None;
        }
        let p = self.p;
        let rhs = ((((x * x) % p) * x) % p + (self.a * x) % p + self.b) % p;
        let y = tonelli_shanks(rhs, p)?;
        if y == 0 {
            return None;
        }
        let pt = FpPoint::Aff { x, y };
        debug_assert!(self.is_on_curve(pt));
        Some(pt)
    }
}

fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = (t * t) % p;
        while tmp != 1 {
            tmp = (tmp * tmp) % p;
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (b * b) % p;
        t = (t * c) % p;
        r = (r * b) % p;
    }
    Some(r)
}
