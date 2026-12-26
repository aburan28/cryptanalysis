//! Short Weierstrass curves `y^2 = x^3 + a x + b` over `F_p`, with counted field operations,
//! and the deterministic curve rule frozen in `PROTOCOL.md` section 3.

use crate::field::{is_prime, Fp};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self { p, a, b }
    }

    pub fn rhs(&self, f: &Fp, x: u64) -> u64 {
        let x2 = f.raw_mul(x, x);
        let x3 = f.raw_mul(x2, x);
        f.raw_add(f.raw_add(x3, f.raw_mul(self.a, x)), self.b)
    }

    pub fn is_on_curve(&self, f: &Fp, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => f.raw_mul(y, y) == self.rhs(f, x),
        }
    }

    /// `j != 0, 1728` test via the discriminant / `j`-invariant numerator.
    /// `j = 1728 * 4a^3 / (4a^3 + 27b^2)`: `j = 0` iff `a = 0`, `j = 1728` iff `b = 0`.
    pub fn is_ordinary_shape(&self) -> bool {
        !self.a.is_multiple_of(self.p) && !self.b.is_multiple_of(self.p)
    }

    pub fn nonsingular(&self, f: &Fp) -> bool {
        let a3 = f.raw_mul(f.raw_mul(self.a, self.a), self.a);
        let disc = f.raw_add(f.raw_mul(4, a3), f.raw_mul(27, f.raw_mul(self.b, self.b)));
        !disc.is_multiple_of(self.p)
    }

    /// Counted point addition (affine, with the counted inversion).
    pub fn add(&self, f: &mut Fp, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    let s = f.add(y1, y2);
                    if s == 0 {
                        return Point::Infinity;
                    }
                    // doubling
                    let x1sq = f.mul(x1, x1);
                    let three_x1sq = {
                        let two = f.add(x1sq, x1sq);
                        f.add(two, x1sq)
                    };
                    let num = f.add(three_x1sq, self.a);
                    let den = f.add(y1, y1);
                    let lam = {
                        let iv = f.inv(den);
                        f.mul(num, iv)
                    };
                    let lam2 = f.mul(lam, lam);
                    let x3 = {
                        let t = f.sub(lam2, x1);
                        f.sub(t, x1)
                    };
                    let y3 = {
                        let t = f.sub(x1, x3);
                        let t = f.mul(lam, t);
                        f.sub(t, y1)
                    };
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = f.sub(y2, y1);
                    let den = f.sub(x2, x1);
                    let lam = {
                        let iv = f.inv(den);
                        f.mul(num, iv)
                    };
                    let lam2 = f.mul(lam, lam);
                    let x3 = {
                        let t = f.sub(lam2, x1);
                        f.sub(t, x2)
                    };
                    let y3 = {
                        let t = f.sub(x1, x3);
                        let t = f.mul(lam, t);
                        f.sub(t, y1)
                    };
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn neg(&self, f: &mut Fp, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: f.neg(y),
            },
        }
    }

    /// Counted scalar multiplication (double-and-add).
    pub fn mul(&self, f: &mut Fp, mut k: u64, pt: Point) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(f, acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(f, base, base);
            }
        }
        acc
    }

    /// `#E(F_p)` by the Legendre-symbol sum, using a precomputed quadratic-residue table.
    pub fn order_with_qr_table(&self, f: &Fp, qr: &[bool]) -> u64 {
        let mut n = self.p + 1;
        let mut delta: i64 = 0;
        for x in 0..self.p {
            let fx = self.rhs(f, x);
            if fx == 0 {
                // one point with y = 0
            } else if qr[fx as usize] {
                delta += 1;
            } else {
                delta -= 1;
            }
        }
        n = (n as i64 + delta) as u64;
        n
    }

    /// Smallest `x` whose RHS is a nonzero square, giving a generator of a prime-order group.
    pub fn first_point(&self, f: &Fp) -> Option<Point> {
        for x in 0..self.p {
            let fx = self.rhs(f, x);
            if fx == 0 {
                continue;
            }
            if let Some(y) = f.raw_sqrt(fx) {
                return Some(Point::Affine { x, y });
            }
        }
        None
    }
}

/// Precompute `qr[v] = v is a nonzero square in F_p`.
pub fn qr_table(f: &Fp) -> Vec<bool> {
    let mut qr = vec![false; f.p as usize];
    for x in 1..f.p {
        qr[f.raw_mul(x, x) as usize] = true;
    }
    qr
}

/// The frozen curve rule: `a = 3`, smallest `b` in `1..=499` with `j != 0, 1728`, nonsingular,
/// group order prime and different from `p`.
pub fn derive_curve(f: &Fp, a: u64) -> Option<(u64, u64, Point)> {
    let qr = qr_table(f);
    for b in 1..=499u64 {
        if b >= f.p {
            break;
        }
        let c = Curve::new(f.p, a, b);
        if !c.is_ordinary_shape() || !c.nonsingular(f) {
            continue;
        }
        let n = c.order_with_qr_table(f, &qr);
        if n == f.p || !is_prime(n) {
            continue;
        }
        let g = c.first_point(f)?;
        return Some((b, n, g));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_curve_rule_reproduces_k1_and_d1() {
        // PROTOCOL.md section 3: the binary must reproduce b = 9 for K1 and b = 2 for D1.
        let f = Fp::new(12289);
        let (b, n, _g) = derive_curve(&f, 3).expect("K1 must exist");
        assert_eq!((b, n), (9, 12143), "K1");

        let f = Fp::new(8191);
        let (b, n, _g) = derive_curve(&f, 3).expect("D1 must exist");
        assert_eq!((b, n), (2, 8219), "D1");
    }

    #[test]
    fn frozen_generators_match_seeds_json() {
        let f = Fp::new(12289);
        let c = Curve::new(12289, 3, 9);
        assert!(c.is_on_curve(&f, Point::Affine { x: 0, y: 12286 }));
        let f = Fp::new(8191);
        let c = Curve::new(8191, 3, 2);
        assert!(c.is_on_curve(&f, Point::Affine { x: 0, y: 128 }));
    }

    #[test]
    fn generator_has_the_full_prime_order() {
        for (p, a, b, n) in [(12289u64, 3u64, 9u64, 12143u64), (8191, 3, 2, 8219)] {
            let mut f = Fp::new(p);
            let c = Curve::new(p, a, b);
            let g = c.first_point(&f).unwrap();
            assert!(c.is_on_curve(&f, g));
            assert_eq!(c.mul(&mut f, n, g), Point::Infinity, "p={p}");
            assert_ne!(c.mul(&mut f, 1, g), Point::Infinity);
        }
    }

    #[test]
    fn group_law_is_consistent() {
        let mut f = Fp::new(12289);
        let c = Curve::new(12289, 3, 9);
        let g = c.first_point(&f).unwrap();
        let g2 = c.add(&mut f, g, g);
        let g3 = c.add(&mut f, g2, g);
        let g4 = c.add(&mut f, g3, g);
        assert_eq!(g4, c.mul(&mut f, 4, g));
        let gneg = c.neg(&mut f, g);
        assert_eq!(c.add(&mut f, g, gneg), Point::Infinity);
        assert!(c.is_on_curve(&f, g4));
    }
}
