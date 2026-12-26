//! Bounded prime-field arithmetic for the public toy fixtures.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    p: u64,
}

impl Fp {
    pub fn new(p: u64) -> Result<Self, &'static str> {
        if !(3..=257).contains(&p) || (2..).take_while(|d| d * d <= p).any(|d| p % d == 0) {
            return Err("toy field must have odd prime characteristic at most 257");
        }
        Ok(Self { p })
    }

    pub fn order(self) -> u64 {
        self.p
    }

    pub fn reduce(self, x: i128) -> u64 {
        x.rem_euclid(i128::from(self.p)) as u64
    }

    pub fn add(self, a: u64, b: u64) -> u64 {
        (a + b) % self.p
    }

    pub fn sub(self, a: u64, b: u64) -> u64 {
        self.reduce(i128::from(a) - i128::from(b))
    }

    pub fn mul(self, a: u64, b: u64) -> u64 {
        ((u128::from(a) * u128::from(b)) % u128::from(self.p)) as u64
    }

    pub fn pow(self, mut a: u64, mut n: usize) -> u64 {
        let mut r = 1;
        while n > 0 {
            if n & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            n >>= 1;
        }
        r
    }

    pub fn inv(self, a: u64) -> Option<u64> {
        (a % self.p != 0).then(|| self.pow(a, (self.p - 2) as usize))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuadraticElement {
    pub a: u64,
    pub b: u64,
    pub nonresidue: u64,
    pub field: Fp,
}

impl QuadraticElement {
    pub fn new(field: Fp, nonresidue: u64, a: u64, b: u64) -> Result<Self, &'static str> {
        let d = nonresidue % field.order();
        if d == 0 || field.pow(d, ((field.order() - 1) / 2) as usize) != field.order() - 1 {
            return Err("quadratic extension parameter must be a nonresidue");
        }
        Ok(Self {
            a: a % field.order(),
            b: b % field.order(),
            nonresidue: d,
            field,
        })
    }

    pub fn mul(self, rhs: Self) -> Result<Self, &'static str> {
        if self.field != rhs.field || self.nonresidue != rhs.nonresidue {
            return Err("incompatible quadratic fields");
        }
        let f = self.field;
        Self::new(
            f,
            self.nonresidue,
            f.add(
                f.mul(self.a, rhs.a),
                f.mul(self.nonresidue, f.mul(self.b, rhs.b)),
            ),
            f.add(f.mul(self.a, rhs.b), f.mul(self.b, rhs.a)),
        )
    }

    pub fn pow(self, mut n: usize) -> Self {
        let mut base = self;
        let mut out = Self::new(self.field, self.nonresidue, 1, 0).unwrap();
        while n > 0 {
            if n & 1 == 1 {
                out = out.mul(base).unwrap();
            }
            base = base.mul(base).unwrap();
            n >>= 1;
        }
        out
    }

    pub fn frobenius(self) -> Self {
        self.pow(self.field.order() as usize)
    }
}

#[cfg(test)]
mod tests {
    use super::{Fp, QuadraticElement};

    #[test]
    fn arithmetic_and_rejection() {
        assert!(Fp::new(9).is_err());
        let f = Fp::new(13).unwrap();
        for a in 1..13 {
            assert_eq!(f.mul(a, f.inv(a).unwrap()), 1);
        }
        assert_eq!(f.sub(1, 4), 10);
    }

    #[test]
    fn quadratic_frobenius_is_order_two() {
        let f = Fp::new(7).unwrap();
        assert!(QuadraticElement::new(f, 1, 2, 3).is_err());
        let z = QuadraticElement::new(f, 3, 2, 1).unwrap();
        assert_eq!(z.frobenius(), QuadraticElement::new(f, 3, 2, 6).unwrap());
        assert_eq!(z.frobenius().frobenius(), z);
    }
}
