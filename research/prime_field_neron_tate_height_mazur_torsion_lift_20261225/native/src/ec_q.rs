use crate::bigint::{BigInt, BigRat};
use crate::ec_fp::{CurveFpGen, PointFp};

/// Exact general Weierstrass elliptic curve over Q:
///   y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6
#[derive(Clone, Debug)]
pub struct CurveQ {
    pub a1: BigInt,
    pub a2: BigInt,
    pub a3: BigInt,
    pub a4: BigInt,
    pub a6: BigInt,
}

#[derive(Clone, Eq, PartialEq, Debug)]
pub enum PointQ {
    Inf,
    Affine(BigRat, BigRat),
}

impl PointQ {
    pub fn from_i64(x: i64, y: i64) -> Self {
        Self::Affine(BigRat::from_i64(x), BigRat::from_i64(y))
    }

    pub fn from_ints(x: BigInt, y: BigInt) -> Self {
        Self::Affine(BigRat::from_int(x), BigRat::from_int(y))
    }

    pub fn h2_x(&self) -> f64 {
        match self {
            Self::Inf => 0.0,
            Self::Affine(x, _) => x.h2(),
        }
    }

    pub fn h_nat_x(&self) -> f64 {
        match self {
            Self::Inf => 0.0,
            Self::Affine(x, _) => x.h_nat(),
        }
    }

    pub fn x_bit_len(&self) -> usize {
        match self {
            Self::Inf => 0,
            Self::Affine(x, _) => x.max_bit_len(),
        }
    }
}

impl CurveQ {
    pub fn new(a1: BigInt, a2: BigInt, a3: BigInt, a4: BigInt, a6: BigInt) -> Self {
        Self { a1, a2, a3, a4, a6 }
    }

    pub fn from_i64(a1: i64, a2: i64, a3: i64, a4: i64, a6: i64) -> Self {
        Self {
            a1: BigInt::from_i64(a1),
            a2: BigInt::from_i64(a2),
            a3: BigInt::from_i64(a3),
            a4: BigInt::from_i64(a4),
            a6: BigInt::from_i64(a6),
        }
    }

    pub fn short_weierstrass(a: BigInt, b: BigInt) -> Self {
        Self {
            a1: BigInt::zero(),
            a2: BigInt::zero(),
            a3: BigInt::zero(),
            a4: a,
            a6: b,
        }
    }

    /// Standard Weierstrass discriminant Delta_E (Silverman AEC III.1).
    pub fn discriminant(&self) -> BigInt {
        let b2 = self.a1.mul(&self.a1).add(&self.a2.mul_u64(4));
        let b4 = self.a4.mul_u64(2).add(&self.a1.mul(&self.a3));
        let b6 = self.a3.mul(&self.a3).add(&self.a6.mul_u64(4));
        let b8 = self
            .a1
            .mul(&self.a1)
            .mul(&self.a6)
            .add(&self.a2.mul(&self.a6).mul_u64(4))
            .sub(&self.a1.mul(&self.a3).mul(&self.a4))
            .add(&self.a2.mul(&self.a3).mul(&self.a3))
            .sub(&self.a4.mul(&self.a4));
        let t1 = b2.mul(&b2).mul(&b8).neg();
        let t2 = b4.mul(&b4).mul(&b4).mul_u64(8).neg();
        let t3 = b6.mul(&b6).mul_u64(27).neg();
        let t4 = b2.mul(&b4).mul(&b6).mul_u64(9);
        t1.add(&t2).add(&t3).add(&t4)
    }

    /// For short Weierstrass y^2 = x^3 + A x + B, returns 4 A^3 + 27 B^2.
    pub fn short_disc_core(&self) -> BigInt {
        let a3 = self.a4.mul(&self.a4).mul(&self.a4).mul_u64(4);
        let b2 = self.a6.mul(&self.a6).mul_u64(27);
        a3.add(&b2)
    }

    pub fn is_on_curve(&self, p: &PointQ) -> bool {
        let PointQ::Affine(x, y) = p else {
            return true;
        };
        let a1 = BigRat::from_int(self.a1.clone());
        let a2 = BigRat::from_int(self.a2.clone());
        let a3 = BigRat::from_int(self.a3.clone());
        let a4 = BigRat::from_int(self.a4.clone());
        let a6 = BigRat::from_int(self.a6.clone());
        let lhs = y.mul(y).add(&a1.mul(x).mul(y)).add(&a3.mul(y));
        let x2 = x.mul(x);
        let rhs = x2.mul(x).add(&a2.mul(&x2)).add(&a4.mul(x)).add(&a6);
        lhs == rhs
    }

    pub fn neg(&self, p: &PointQ) -> PointQ {
        match p {
            PointQ::Inf => PointQ::Inf,
            PointQ::Affine(x, y) => {
                let a1 = BigRat::from_int(self.a1.clone());
                let a3 = BigRat::from_int(self.a3.clone());
                let ny = y.neg().sub(&a1.mul(x)).sub(&a3);
                PointQ::Affine(x.clone(), ny)
            }
        }
    }

    pub fn add(&self, p: &PointQ, q: &PointQ) -> PointQ {
        let (x1, y1) = match p {
            PointQ::Inf => return q.clone(),
            PointQ::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match q {
            PointQ::Inf => return p.clone(),
            PointQ::Affine(x, y) => (x, y),
        };
        let a1 = BigRat::from_int(self.a1.clone());
        let a2 = BigRat::from_int(self.a2.clone());
        let a3 = BigRat::from_int(self.a3.clone());
        let a4 = BigRat::from_int(self.a4.clone());

        let lam = if x1 == x2 {
            let denom = y1.add(y2).add(&a1.mul(x1)).add(&a3);
            if denom.is_zero() {
                return PointQ::Inf;
            }
            let three = BigRat::from_i64(3);
            let two = BigRat::from_i64(2);
            let num = three
                .mul(&x1.mul(x1))
                .add(&two.mul(&a2).mul(x1))
                .add(&a4)
                .sub(&a1.mul(y1));
            num.div(&denom)
        } else {
            y2.sub(y1).div(&x2.sub(x1))
        };

        let x3 = lam.mul(&lam).add(&a1.mul(&lam)).sub(&a2).sub(x1).sub(x2);
        let y3 = lam
            .mul(&x1.sub(&x3))
            .sub(y1)
            .sub(&a1.mul(&x3))
            .sub(&a3);
        PointQ::Affine(x3, y3)
    }

    pub fn double(&self, p: &PointQ) -> PointQ {
        self.add(p, p)
    }

    pub fn mul(&self, k: i64, p: &PointQ) -> PointQ {
        if k == 0 || *p == PointQ::Inf {
            return PointQ::Inf;
        }
        let mut base = if k < 0 { self.neg(p) } else { p.clone() };
        let mut e = k.unsigned_abs();
        let mut acc = PointQ::Inf;
        while e > 0 {
            if (e & 1) == 1 {
                acc = self.add(&acc, &base);
            }
            e >>= 1;
            if e > 0 {
                base = self.double(&base);
            }
        }
        acc
    }

    /// Tate doubling approximation to Silverman canonical height:
    ///   hat{h}_m(P) = h(x([2^m]P)) / (2 * 4^m)
    /// Returns `(hat_h_nat, max_bit_len_x)`.
    pub fn tate_canonical_height(&self, p: &PointQ, doublings: u32) -> (f64, usize) {
        let mut cur = p.clone();
        let mut max_bits = cur.x_bit_len();
        for _ in 0..doublings {
            cur = self.double(&cur);
            max_bits = max_bits.max(cur.x_bit_len());
            if cur == PointQ::Inf {
                return (0.0, max_bits);
            }
        }
        let scale = 2.0 * (4.0f64).powi(doublings as i32);
        (cur.h_nat_x() / scale, max_bits)
    }

    /// Reduce curve modulo prime `p`; returns `None` iff `p | Delta_E`.
    pub fn reduce_mod_prime(&self, p: u64, disc: &BigInt) -> Option<CurveFpGen> {
        if disc.rem_euclid_u64(p) == 0 {
            return None;
        }
        Some(CurveFpGen {
            p,
            a1: self.a1.rem_euclid_u64(p),
            a2: self.a2.rem_euclid_u64(p),
            a3: self.a3.rem_euclid_u64(p),
            a4: self.a4.rem_euclid_u64(p),
            a6: self.a6.rem_euclid_u64(p),
        })
    }

    /// Reduce rational point modulo prime `p`; returns `None` if `p | den(x)` or `p | den(y)`.
    pub fn reduce_point_mod_prime(pt: &PointQ, p: u64) -> Option<PointFp> {
        match pt {
            PointQ::Inf => Some(PointFp::Inf),
            PointQ::Affine(x, y) => {
                let xm = x.mod_prime_u64(p)?;
                let ym = y.mod_prime_u64(p)?;
                Some(PointFp::Affine(xm, ym))
            }
        }
    }
}
