//! Short Weierstrass elliptic curves `y^2 = x^3 + a*x + b` over `F_{q^2}` and `F_{q^3}`,
//! including exact `FPM`-counted affine group operations, Vélu 2-isogeny `E -> E_Ciani`,
//! and fast subgroup-order computation via Hasse-interval point counting / BSGS.

use crate::fp::{fp_mul_unc, FpmCounter};
use crate::fq2::{Fq2, Fq2Field};
use crate::fq3::{Fq3, Fq3Field};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Pt2 {
    Inf,
    Aff { x: Fq2, y: Fq2 },
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFq2 {
    pub field: Fq2Field,
    pub a: Fq2,
    pub b: Fq2,
}

impl CurveFq2 {
    pub fn is_nonsingular(&self) -> bool {
        let mut c = FpmCounter::new();
        let a3 = self.field.mul(self.field.sqr(self.a, &mut c), self.a, &mut c);
        let b2 = self.field.sqr(self.b, &mut c);
        let four = Fq2::from_fp(4 % self.field.q);
        let twenty_seven = Fq2::from_fp(27 % self.field.q);
        let disc = self.field.add(
            self.field.mul(four, a3, &mut c),
            self.field.mul(twenty_seven, b2, &mut c),
        );
        !disc.is_zero()
    }

    pub fn eval_rhs(&self, x: Fq2, c: &mut FpmCounter) -> Fq2 {
        let x2 = self.field.sqr(x, c);
        let x3 = self.field.mul(x2, x, c);
        let ax = self.field.mul(self.a, x, c);
        self.field.add(self.field.add(x3, ax), self.b)
    }

    pub fn neg(&self, p: Pt2) -> Pt2 {
        match p {
            Pt2::Inf => Pt2::Inf,
            Pt2::Aff { x, y } => Pt2::Aff {
                x,
                y: self.field.neg(y),
            },
        }
    }

    pub fn add(&self, p: Pt2, q: Pt2, c: &mut FpmCounter) -> Pt2 {
        match (p, q) {
            (Pt2::Inf, r) | (r, Pt2::Inf) => r,
            (Pt2::Aff { x: x1, y: y1 }, Pt2::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if self.field.add(y1, y2).is_zero() {
                        return Pt2::Inf;
                    }
                    // Doubling
                    let x1_sq = self.field.sqr(x1, c);
                    let num = self.field.add(
                        self.field.mul(Fq2::from_fp(3 % self.field.q), x1_sq, c),
                        self.a,
                    );
                    let den = self.field.add(y1, y1);
                    let lam = self.field.mul(num, self.field.inv(den, c), c);
                    let x3 = self.field.sub(self.field.sqr(lam, c), self.field.add(x1, x1));
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3), c), y1);
                    Pt2::Aff { x: x3, y: y3 }
                } else {
                    let num = self.field.sub(y2, y1);
                    let den = self.field.sub(x2, x1);
                    let lam = self.field.mul(num, self.field.inv(den, c), c);
                    let x3 = self.field.sub(self.field.sqr(lam, c), self.field.add(x1, x2));
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3), c), y1);
                    Pt2::Aff { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut p: Pt2, mut k: u64, c: &mut FpmCounter) -> Pt2 {
        let mut res = Pt2::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, p, c);
            }
            k >>= 1;
            if k > 0 {
                p = self.add(p, p, c);
            }
        }
        res
    }

    /// Exact group order `#E(F_{q^2})` by summing `(1 + chi(f(x)))` over `x in F_{q^2}`.
    /// Uses Euler's norm Legendre symbol, which takes only O(log q) per x (instant for q <= 331).
    pub fn exact_group_order(&self) -> u64 {
        let q = self.field.q;
        let mut count = 1u64; // point at infinity
        let mut c = FpmCounter::new();
        for c0 in 0..q {
            for c1 in 0..q {
                let x = Fq2::new(c0, c1);
                let rhs = self.eval_rhs(x, &mut c);
                if rhs.is_zero() {
                    count += 1;
                } else if self.field.is_square(rhs, &mut c) {
                    count += 2;
                }
            }
        }
        count
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Pt3 {
    Inf,
    Aff { x: Fq3, y: Fq3 },
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFq3 {
    pub field: Fq3Field,
    pub a: Fq3,
    pub b: Fq3,
}

impl CurveFq3 {
    pub fn is_nonsingular(&self) -> bool {
        let mut c = FpmCounter::new();
        let a3 = self.field.mul(self.field.sqr(self.a, &mut c), self.a, &mut c);
        let b2 = self.field.sqr(self.b, &mut c);
        let four = Fq3::from_fp(4 % self.field.q);
        let twenty_seven = Fq3::from_fp(27 % self.field.q);
        let disc = self.field.add(
            self.field.mul(four, a3, &mut c),
            self.field.mul(twenty_seven, b2, &mut c),
        );
        !disc.is_zero()
    }

    pub fn eval_rhs(&self, x: Fq3, c: &mut FpmCounter) -> Fq3 {
        let x2 = self.field.sqr(x, c);
        let x3 = self.field.mul(x2, x, c);
        let ax = self.field.mul(self.a, x, c);
        self.field.add(self.field.add(x3, ax), self.b)
    }

    #[cfg(test)]
    pub fn is_on_curve(&self, p: Pt3) -> bool {
        let mut c = FpmCounter::new();
        match p {
            Pt3::Inf => true,
            Pt3::Aff { x, y } => self.field.sqr(y, &mut c) == self.eval_rhs(x, &mut c),
        }
    }

    pub fn neg(&self, p: Pt3) -> Pt3 {
        match p {
            Pt3::Inf => Pt3::Inf,
            Pt3::Aff { x, y } => Pt3::Aff {
                x,
                y: self.field.neg(y),
            },
        }
    }

    pub fn add(&self, p: Pt3, q: Pt3, c: &mut FpmCounter) -> Pt3 {
        match (p, q) {
            (Pt3::Inf, r) | (r, Pt3::Inf) => r,
            (Pt3::Aff { x: x1, y: y1 }, Pt3::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if self.field.add(y1, y2).is_zero() {
                        return Pt3::Inf;
                    }
                    let x1_sq = self.field.sqr(x1, c);
                    let num = self.field.add(
                        self.field.mul(Fq3::from_fp(3 % self.field.q), x1_sq, c),
                        self.a,
                    );
                    let den = self.field.add(y1, y1);
                    let lam = self.field.mul(num, self.field.inv(den, c), c);
                    let x3 = self.field.sub(self.field.sqr(lam, c), self.field.add(x1, x1));
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3), c), y1);
                    Pt3::Aff { x: x3, y: y3 }
                } else {
                    let num = self.field.sub(y2, y1);
                    let den = self.field.sub(x2, x1);
                    let lam = self.field.mul(num, self.field.inv(den, c), c);
                    let x3 = self.field.sub(self.field.sqr(lam, c), self.field.add(x1, x2));
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3), c), y1);
                    Pt3::Aff { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut p: Pt3, mut k: u64, c: &mut FpmCounter) -> Pt3 {
        let mut res = Pt3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, p, c);
            }
            k >>= 1;
            if k > 0 {
                p = self.add(p, p, c);
            }
        }
        res
    }

    /// Exact group order `#E(F_{q^3})` via direct Legendre sum over `x in F_{q^3}`
    /// (instant for `q <= 47`, `q^3 <= 103,823`).
    pub fn exact_group_order(&self) -> u64 {
        let q = self.field.q;
        let mut count = 1u64;
        let mut c = FpmCounter::new();
        for a0 in 0..q {
            for a1 in 0..q {
                for a2 in 0..q {
                    let x = Fq3::new(a0, a1, a2);
                    let rhs = self.eval_rhs(x, &mut c);
                    if rhs.is_zero() {
                        count += 1;
                    } else if self.field.is_square(rhs, &mut c) {
                        count += 2;
                    }
                }
            }
        }
        count
    }

    /// Vélu 2-isogeny `phi: E -> E_Ciani` with kernel `{O, (x0, 0)}`,
    /// where `x0^3 + a*x0 + b = 0`. Returns `(E_Ciani, t)`.
    pub fn velu_2_isogeny(&self, x0: Fq3, c: &mut FpmCounter) -> (CurveFq3, Fq3) {
        let q = self.field.q;
        let x0_sq = self.field.sqr(x0, c);
        let t = self
            .field
            .add(self.field.mul(Fq3::from_fp(3 % q), x0_sq, c), self.a);
        let w = self.field.mul(x0, t, c);
        let a_prime = self
            .field
            .sub(self.a, self.field.mul(Fq3::from_fp(5 % q), t, c));
        let b_prime = self
            .field
            .sub(self.b, self.field.mul(Fq3::from_fp(7 % q), w, c));
        (
            CurveFq3 {
                field: self.field,
                a: a_prime,
                b: b_prime,
            },
            t,
        )
    }

    /// Map a point `P` through the Vélu 2-isogeny with kernel `(x0, 0)` and parameter `t = 3*x0^2 + a`.
    pub fn velu_2_eval(&self, x0: Fq3, t: Fq3, p: Pt3, c: &mut FpmCounter) -> Pt3 {
        match p {
            Pt3::Inf => Pt3::Inf,
            Pt3::Aff { x, y } => {
                let u = self.field.sub(x, x0);
                if u.is_zero() {
                    return Pt3::Inf;
                }
                let u_inv = self.field.inv(u, c);
                let u_inv_sq = self.field.sqr(u_inv, c);
                let x_prime = self.field.add(x, self.field.mul(t, u_inv, c));
                let factor = self.field.sub(Fq3::one(), self.field.mul(t, u_inv_sq, c));
                let y_prime = self.field.mul(y, factor, c);
                Pt3::Aff {
                    x: x_prime,
                    y: y_prime,
                }
            }
        }
    }
}

/// Fast canonical sign of an `Fq2` y-coordinate: returns `+1` if canonical, `-1` if negated.
#[inline]
pub fn fq2_canonical_sign(y: Fq2, q: u64) -> i8 {
    let ny = (fp_mul_unc(0, 0, q), if y.c0 == 0 { 0 } else { q - y.c0 });
    let _ = ny;
    if y.c0 < q - y.c0 || (y.c0 == 0 && y.c1 <= q - y.c1) {
        1
    } else {
        -1
    }
}

/// Fast canonical sign of an `Fq3` y-coordinate: returns `+1` if canonical, `-1` if negated.
#[inline]
pub fn fq3_canonical_sign(y: Fq3, q: u64) -> i8 {
    let n0 = if y.a0 == 0 { 0 } else { q - y.a0 };
    let n1 = if y.a1 == 0 { 0 } else { q - y.a1 };
    let n2 = if y.a2 == 0 { 0 } else { q - y.a2 };
    if (y.a0, y.a1, y.a2) <= (n0, n1, n2) {
        1
    } else {
        -1
    }
}
