//! Single-word twisted μ4 arithmetic for public binary-curve computations.
//!
//! Inputs are validated at conversion; internal points are kept projective
//! and are not revalidated on every operation. This is variable-time.

use super::koblitz_fast::{FastCurve, FastPoint};

/// A point constructed by this module on the associated curve.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FastMu4Point([u64; 4]);

pub(crate) struct FastMu4<'a> {
    curve: &'a FastCurve,
}

impl<'a> FastMu4<'a> {
    pub fn new(curve: &'a FastCurve) -> Option<Self> {
        (curve.n >= 2
            && curve.n <= FastCurve::MAX_DEGREE
            && curve.field.n == curve.n
            && curve.field.irr >> curve.n == 1
            && curve.field.irr & 1 == 1
            && curve.a >> curve.n == 0
            && curve.b != 0
            && curve.b >> curve.n == 0)
            .then_some(Self { curve })
    }

    pub fn identity(&self) -> FastMu4Point {
        FastMu4Point([1, 1, 0, 1])
    }

    pub fn from_affine(&self, point: FastPoint) -> Option<FastMu4Point> {
        if point.infinity {
            return Some(self.identity());
        }
        if point.x >> self.curve.n != 0
            || point.y >> self.curve.n != 0
            || !self.curve.is_on_curve(point)
        {
            return None;
        }
        let x2 = self.curve.field.sqr(point.x);
        let x2y = x2 ^ point.y;
        Some(FastMu4Point([x2, x2y, 1, x2y ^ point.x]))
    }

    pub fn to_affine(&self, point: FastMu4Point) -> FastPoint {
        let [x0, x1, x2, x3] = point.0;
        if x2 == 0 {
            return FastPoint::INFINITY;
        }
        let f = &self.curve.field;
        let inv = f.inv(x2);
        FastPoint::affine(f.mul(x1 ^ x3, inv), f.mul(x0 ^ x1, inv))
    }

    pub fn is_identity(&self, point: FastMu4Point) -> bool {
        point.0[2] == 0
    }

    pub fn negate(&self, point: FastMu4Point) -> FastMu4Point {
        let [x0, x1, x2, x3] = point.0;
        FastMu4Point([x0, x3, x2, x1])
    }

    fn constant_mul(&self, a: u64, value: u64) -> u64 {
        match a {
            0 => 0,
            1 => value,
            _ => self.curve.field.mul(a, value),
        }
    }

    /// Complete addition using the two complementary projective laws.
    pub fn add(&self, p: FastMu4Point, q: FastMu4Point) -> FastMu4Point {
        if self.is_identity(p) {
            return q;
        }
        if self.is_identity(q) {
            return p;
        }
        let [x0, x1, x2, x3] = p.0;
        let [y0, y1, y2, y3] = q.0;
        let f = &self.curve.field;
        let v = if self.curve.a == 0 {
            0
        } else {
            f.mul(x1 ^ x3, y1 ^ y3)
        };
        let u13 = f.mul(x1, y3);
        let u31 = f.mul(x3, y1);
        let u02 = f.mul(x0, y2);
        let u20 = f.mul(x2, y0);
        let t = if self.curve.a == 0 {
            0
        } else {
            self.constant_mul(self.curve.a, f.mul(v, u02 ^ u20))
        };
        let z1 = f.mul(u02, u31) ^ f.mul(u20, u13);
        let z3 = f.mul(u02 ^ u20, u31 ^ u13) ^ z1;
        let s0 = [f.sqr(u13 ^ u31), z1 ^ t, f.sqr(u02 ^ u20), z3 ^ t];
        if s0.iter().any(|&x| x != 0) {
            return FastMu4Point(s0);
        }
        let u00 = f.mul(x0, y0);
        let u22 = self.constant_mul(self.curve.b, f.mul(x2, y2));
        let u11 = f.mul(x1, y1);
        let u33 = f.mul(x3, y3);
        let t = if self.curve.a == 0 {
            0
        } else {
            self.constant_mul(self.curve.a, f.mul(v, u00 ^ u22))
        };
        let z1 = f.mul(u00, u11) ^ f.mul(u22, u33);
        let z3 = f.mul(u00 ^ u22, u11 ^ u33) ^ z1;
        let s2 = [f.sqr(u00 ^ u22), z1 ^ t, f.sqr(u11 ^ u33), z3 ^ t];
        debug_assert!(s2.iter().any(|&x| x != 0));
        FastMu4Point(s2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_boundary::{koblitz_instance, random_binary_instance};

    #[test]
    fn fast_mu4_matches_affine_addition_and_projective_scaling() {
        for inst in [
            koblitz_instance(0, 7).unwrap(),
            koblitz_instance(1, 7).unwrap(),
            random_binary_instance(7, 42, 64).unwrap(),
        ] {
            let curve = &inst.fast;
            let model = FastMu4::new(curve).unwrap();
            let mut points = vec![FastPoint::INFINITY];
            for x in 0..128 {
                for y in 0..128 {
                    let p = FastPoint::affine(x, y);
                    if curve.is_on_curve(p) {
                        points.push(p);
                    }
                }
            }
            assert!(points.iter().any(|p| !p.infinity && p.x == 0));
            for &p in &points {
                let mp = model.from_affine(p).unwrap();
                assert_eq!(model.to_affine(mp), p);
                assert_eq!(model.to_affine(model.negate(mp)), curve.neg(p));
                for &q in &points {
                    let mq = model.from_affine(q).unwrap();
                    assert_eq!(
                        model.to_affine(model.add(mp, mq)),
                        curve.add(p, q),
                        "curve={}, p={p:?}, q={q:?}",
                        inst.name
                    );
                    let scaled = FastMu4Point(mq.0.map(|x| curve.field.mul(x, 3)));
                    assert_eq!(model.to_affine(model.add(mp, scaled)), curve.add(p, q));
                }
            }
        }
    }
}
