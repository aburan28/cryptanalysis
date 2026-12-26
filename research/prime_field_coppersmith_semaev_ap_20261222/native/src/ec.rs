//! Short Weierstrass curve arithmetic over F_p (p < 2^31) and Semaev S_3 polynomial.

#![forbid(unsafe_code)]

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl OpCounter {
    /// Repository standard `ops30` cost: 1 per mul/sqr, 30 per field inversion.
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl Curve {
    pub fn norm(&self, x: i128) -> u64 {
        let m = self.p as i128;
        let mut r = x % m;
        if r < 0 {
            r += m;
        }
        r as u64
    }

    pub fn add_mod(&self, x: u64, y: u64) -> u64 {
        let s = x + y;
        if s >= self.p { s - self.p } else { s }
    }

    pub fn sub_mod(&self, x: u64, y: u64) -> u64 {
        if x >= y { x - y } else { x + self.p - y }
    }

    pub fn mul_mod(&self, x: u64, y: u64, ops: &mut OpCounter) -> u64 {
        ops.muls += 1;
        ((x as u128 * y as u128) % (self.p as u128)) as u64
    }

    pub fn sqr_mod(&self, x: u64, ops: &mut OpCounter) -> u64 {
        ops.sqrs += 1;
        ((x as u128 * x as u128) % (self.p as u128)) as u64
    }

    pub fn pow_mod(&self, mut base: u64, mut exp: u64, ops: &mut OpCounter) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul_mod(acc, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr_mod(base, ops);
            }
        }
        acc
    }

    pub fn inv_mod(&self, x: u64, ops: &mut OpCounter) -> Option<u64> {
        if x.is_multiple_of(self.p) {
            return None;
        }
        ops.invs += 1;
        let mut t = 0i128;
        let mut new_t = 1i128;
        let mut r = self.p as i128;
        let mut new_r = (x % self.p) as i128;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        if r > 1 {
            return None;
        }
        if t < 0 {
            t += self.p as i128;
        }
        Some(t as u64)
    }

    pub fn inv_mod_scalar(m: u64, x: u64) -> Option<u64> {
        if x.is_multiple_of(m) {
            return None;
        }
        let mut t = 0i128;
        let mut new_t = 1i128;
        let mut r = m as i128;
        let mut new_r = (x % m) as i128;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        if r > 1 {
            return None;
        }
        if t < 0 {
            t += m as i128;
        }
        Some(t as u64)
    }

    /// Tonelli-Shanks modular square root over F_p.
    pub fn sqrt_mod(&self, n: u64, ops: &mut OpCounter) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.p == 2 {
            return Some(n);
        }
        if self.pow_mod(n, (self.p - 1) / 2, ops) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow_mod(n, (self.p + 1) / 4, ops));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow_mod(z, (self.p - 1) / 2, ops) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow_mod(z, q, ops);
        let mut t = self.pow_mod(n, q, ops);
        let mut r = self.pow_mod(n, q.div_ceil(2), ops);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sqr_mod(t, ops);
            while tt != 1 {
                tt = self.sqr_mod(tt, ops);
                i += 1;
            }
            let b_exp = 1u64 << (m - i - 1);
            let b = self.pow_mod(c, b_exp, ops);
            m = i;
            c = self.sqr_mod(b, ops);
            t = self.mul_mod(t, c, ops);
            r = self.mul_mod(r, b, ops);
        }
        Some(r)
    }

    pub fn rhs(&self, x: u64, ops: &mut OpCounter) -> u64 {
        let x2 = self.sqr_mod(x, ops);
        let x3 = self.mul_mod(x2, x, ops);
        let ax = self.mul_mod(self.a, x, ops);
        self.add_mod(self.add_mod(x3, ax), self.b)
    }

    #[allow(dead_code)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        let mut ops = OpCounter::default();
        match pt {
            Point::Inf => true,
            Point::Affine { x, y } => {
                x < self.p && y < self.p && self.sqr_mod(y, &mut ops) == self.rhs(x, &mut ops)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine { x, y } => {
                if y == 0 {
                    Point::Affine { x, y: 0 }
                } else {
                    Point::Affine { x, y: self.p - y }
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if self.add_mod(y1, y2) == 0 {
                        return Point::Inf;
                    }
                    let num = self.add_mod(self.mul_mod(3, self.sqr_mod(x1, ops), ops), self.a);
                    let den = self.add_mod(y1, y1);
                    let lam = match self.inv_mod(den, ops) {
                        Some(inv) => self.mul_mod(num, inv, ops),
                        None => return Point::Inf,
                    };
                    let x3 = self.sub_mod(self.sqr_mod(lam, ops), self.add_mod(x1, x1));
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3), ops), y1);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = self.sub_mod(y2, y1);
                    let den = self.sub_mod(x2, x1);
                    let lam = self
                        .inv_mod(den, ops)
                        .expect("distinct x1, x2 must be invertible mod prime p");
                    let lam = self.mul_mod(num, lam, ops);
                    let x3 = self.sub_mod(self.sub_mod(self.sqr_mod(lam, ops), x1), x2);
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3), ops), y1);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        self.add(p1, self.neg(p2), ops)
    }

    pub fn scalar_mul(&self, mut pt: Point, mut k: u64, ops: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, ops);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt, ops);
            }
        }
        acc
    }

    /// Deterministic generator point on a prime-order curve.
    pub fn find_generator(&self) -> Point {
        let mut ops = OpCounter::default();
        for x in 1..self.p {
            let rhs = self.rhs(x, &mut ops);
            if let Some(y) = self.sqrt_mod(rhs, &mut ops) {
                let g = Point::Affine { x, y };
                if self.scalar_mul(g, self.order, &mut ops) == Point::Inf {
                    return g;
                }
            }
        }
        panic!("no generator found");
    }

    /// Coefficients `(c2, c1, c0)` of `S_3(x1, x2, x3) = c2*x3^2 + c1*x3 + c0 mod p`.
    pub fn s3_coeffs_x3(&self, x1: u64, x2: u64, ops: &mut OpCounter) -> (u64, u64, u64) {
        let diff = self.sub_mod(x1, x2);
        let c2 = self.sqr_mod(diff, ops);

        let sum = self.add_mod(x1, x2);
        let prod = self.mul_mod(x1, x2, ops);
        let t1 = self.mul_mod(sum, self.add_mod(prod, self.a), ops);
        let two_b = self.add_mod(self.b, self.b);
        let c1_pos = self.add_mod(t1, two_b);
        let c1 = self.sub_mod(0, self.add_mod(c1_pos, c1_pos));

        let pma = self.sub_mod(prod, self.a);
        let term1 = self.sqr_mod(pma, ops);
        let four_b = self.add_mod(two_b, two_b);
        let term2 = self.mul_mod(four_b, sum, ops);
        let c0 = self.sub_mod(term1, term2);
        (c2, c1, c0)
    }

    /// Evaluate `S_3(x1, x2, x3) mod p`.
    #[cfg(test)]
    pub fn eval_s3(&self, x1: u64, x2: u64, x3: u64, ops: &mut OpCounter) -> u64 {
        let (c2, c1, c0) = self.s3_coeffs_x3(x1, x2, ops);
        let t = self.add_mod(self.mul_mod(c2, x3, ops), c1);
        self.add_mod(self.mul_mod(t, x3, ops), c0)
    }

    /// Substitute `x3 = x0 + t * d mod p` into `S_3(x1, x2, x3)` and return monic
    /// `(a1, a0)` for `f_mon(t) = t^2 + a1*t + a0 ≡ 0 mod p`.
    /// Returns `None` if `x1 == x2` or `d == 0`.
    pub fn s3_ap_monic(
        &self,
        x1: u64,
        x2: u64,
        x0: u64,
        d: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        if x1 == x2 || d == 0 {
            return None;
        }
        let (c2, c1, c0) = self.s3_coeffs_x3(x1, x2, ops);
        // c2*(x0 + d*t)^2 + c1*(x0 + d*t) + c0
        // = (c2*d^2)*t^2 + (2*c2*x0*d + c1*d)*t + (c2*x0^2 + c1*x0 + c0)
        let d2 = self.sqr_mod(d, ops);
        let lead = self.mul_mod(c2, d2, ops);
        let inv_lead = self.inv_mod(lead, ops)?;

        let c2_x0 = self.mul_mod(c2, x0, ops);
        let two_c2_x0 = self.add_mod(c2_x0, c2_x0);
        let b_coeff = self.mul_mod(self.add_mod(two_c2_x0, c1), d, ops);
        let c_coeff = self.add_mod(
            self.mul_mod(self.add_mod(c2_x0, c1), x0, ops),
            c0,
        );
        let a1 = self.mul_mod(b_coeff, inv_lead, ops);
        let a0 = self.mul_mod(c_coeff, inv_lead, ops);
        Some((a1, a0))
    }

    pub fn eval_monic_quad(&self, a1: u64, a0: u64, t: i64) -> u64 {
        let tm = self.norm(t as i128);
        let mut ops = OpCounter::default();
        let t2 = self.sqr_mod(tm, &mut ops);
        let a1t = self.mul_mod(a1, tm, &mut ops);
        self.add_mod(self.add_mod(t2, a1t), a0)
    }

    /// Solve monic quadratic `t^2 + a1*t + a0 = 0 mod p` directly via Tonelli-Shanks.
    #[allow(dead_code)]
    pub fn solve_monic_quad_direct(&self, a1: u64, a0: u64, ops: &mut OpCounter) -> Vec<u64> {
        let inv2 = self.inv_mod(2, ops).expect("odd prime");
        let half = self.mul_mod(a1, inv2, ops);
        let disc = self.sub_mod(self.sqr_mod(half, ops), a0);
        match self.sqrt_mod(disc, ops) {
            None => Vec::new(),
            Some(s) => {
                let r1 = self.sub_mod(s, half);
                let r2 = self.sub_mod(self.sub_mod(0, s), half);
                if r1 == r2 { vec![r1] } else { vec![r1, r2] }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_and_ap_monic() {
        let c = Curve {
            p: 65521,
            a: 1,
            b: 35,
            order: 65761,
        };
        let g = c.find_generator();
        let mut ops = OpCounter::default();
        let p1 = c.scalar_mul(g, 123, &mut ops);
        let p2 = c.scalar_mul(g, 456, &mut ops);
        let p3 = c.sub(p2, p1, &mut ops);
        if let (
            Point::Affine { x: x1, .. },
            Point::Affine { x: x2, .. },
            Point::Affine { x: x3, .. },
        ) = (p1, p2, p3)
        {
            assert_eq!(c.eval_s3(x1, x2, x3, &mut ops), 0);
            let d = 17u64;
            let t0 = -13i64;
            let x0 = c.norm(x3 as i128 - (t0 as i128) * (d as i128));
            let (a1, a0) = c.s3_ap_monic(x1, x2, x0, d, &mut ops).unwrap();
            assert_eq!(c.eval_monic_quad(a1, a0, t0), 0);
        } else {
            panic!("unexpected infinity");
        }
    }
}
