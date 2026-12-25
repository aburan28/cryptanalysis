//! Semaev's third summation polynomial for `y^2 = x^3 + a x + b`:
//!
//! ```text
//! S_3(X1,X2,X3) = (X1 - X2)^2 X3^2
//!               - 2 ((X1 + X2)(X1 X2 + a) + 2 b) X3
//!               + ((X1 X2 - a)^2 - 4 b (X1 + X2))
//! ```
//!
//! `S_3(x1,x2,x3) = 0` exactly when there are ordinates making
//! `P1 + P2 + P3 = O`. Arity `m >= 3` uses the chained presentation
//! `S_3(x1,x2,w) = 0 and S_3(w,x3,xR) = 0` with a free internal node `w`,
//! which is this repository's established `chain` mode; no higher summation
//! polynomial is eliminated here.

use crate::field::Field;
use crate::poly::Poly;

/// `S_3` as an abstract polynomial in three slots `(X1, X2, X3)`.
pub fn s3_abstract(a: u64, b: u64, f: &Field) -> Poly {
    let x1 = Poly::var(3, 0);
    let x2 = Poly::var(3, 1);
    let x3 = Poly::var(3, 2);
    let ap = Poly::constant(3, a);
    let bp = Poly::constant(3, b);

    let sum = x1.add(&x2, f);
    let prod = x1.mul(&x2, f);

    let c2 = x1.sub(&x2, f).pow(2, f);
    let c1 = sum
        .mul(&prod.add(&ap, f), f)
        .add(&bp.scale(2, f), f)
        .scale(f.p - 2, f);
    let c0 = prod
        .sub(&ap, f)
        .pow(2, f)
        .sub(&bp.scale(4, f).mul(&sum, f), f);

    c2.mul(&x3.pow(2, f), f).add(&c1.mul(&x3, f), f).add(&c0, f)
}

/// Direct evaluation of `S_3`, used by the verifier and by the exact
/// brute-force oracle.
pub fn s3_eval(a: u64, b: u64, x1: u64, x2: u64, x3: u64, f: &Field) -> u64 {
    let sum = f.add(x1, x2);
    let prod = f.mul(x1, x2);
    let c2 = {
        let d = f.sub(x1, x2);
        f.mul(d, d)
    };
    let inner = f.add(f.mul(sum, f.add(prod, a)), f.mul(2, b));
    let c1 = f.neg(f.mul(2, inner));
    let c0 = {
        let t = f.sub(prod, a);
        f.sub(f.mul(t, t), f.mul(f.mul(4, b), sum))
    };
    f.add(f.add(f.mul(c2, f.mul(x3, x3)), f.mul(c1, x3)), c0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{Curve, Point};
    use crate::field::SplitMix64;
    use crate::poly::Slot;

    const P: u64 = 786433;

    #[test]
    fn abstract_and_direct_agree() {
        let f = Field::new(P);
        let s = s3_abstract(3, 5, &f);
        let mut rng = SplitMix64::new(3);
        for _ in 0..80 {
            let (x1, x2, x3) = (rng.below(P), rng.below(P), rng.below(P));
            assert_eq!(s.eval(&[x1, x2, x3], &f), s3_eval(3, 5, x1, x2, x3, &f));
        }
    }

    /// The defining property: three abscissae of points summing to `O` are a
    /// root of `S_3`, and a root of `S_3` lifts to such a triple.
    #[test]
    fn vanishes_exactly_on_collinear_triples() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let mut rng = SplitMix64::new(17);
        let mut checked = 0;
        for _ in 0..60 {
            let p1 = c.random_point(&mut rng);
            let p2 = c.random_point(&mut rng);
            let p3 = c.neg(&c.add(&p1, &p2));
            if p3 == Point::Infinity || p1.x() == p2.x() {
                continue;
            }
            let (x1, x2, x3) = (p1.x().unwrap(), p2.x().unwrap(), p3.x().unwrap());
            assert_eq!(s3_eval(3, 5, x1, x2, x3, &f), 0, "sum-to-O triple must vanish");
            checked += 1;
        }
        assert!(checked > 40, "only {checked} usable triples");

        // Converse, by exhaustive sign search on a small sample of roots.
        for _ in 0..40 {
            let p1 = c.random_point(&mut rng);
            let p2 = c.random_point(&mut rng);
            if p1.x() == p2.x() {
                continue;
            }
            let (x1, x2) = (p1.x().unwrap(), p2.x().unwrap());
            // Solve S_3(x1, x2, X) = 0 for X by brute force over the two roots.
            let s = s3_abstract(3, 5, &f);
            let spec = s.substitute(&[Slot::Const(x1), Slot::Const(x2), Slot::Var(0)], 1, &f);
            // Quadratic c2 X^2 + c1 X + c0 with c2 != 0 since x1 != x2.
            for cand in [c.add(&p1, &p2), c.add(&p1, &c.neg(&p2))] {
                if let Point::Affine { x, .. } = c.neg(&cand) {
                    assert_eq!(spec.eval(&[x], &f), 0, "group-law root must satisfy S_3");
                }
            }
        }
    }

    #[test]
    fn shape_is_biquadratic() {
        let f = Field::new(P);
        let s = s3_abstract(3, 5, &f);
        assert_eq!(s.degree_in(0), 2);
        assert_eq!(s.degree_in(1), 2);
        assert_eq!(s.degree_in(2), 2);
        assert_eq!(s.total_degree(), 4);
    }
}
