//! Affine short-Weierstrass curves `y^2 = x^3 + a x + b` over `F_p`.
//!
//! Affine coordinates are used deliberately: the index-calculus arm and the
//! Pollard-rho reference arm then charge the *same* field operations through
//! the same counters, so group operations and field operations are comparable
//! between the arms (AGENTS.md, "Measurement rows and accounting").

use crate::field::{factor, Field, SplitMix64};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

impl Point {
    pub fn x(&self) -> Option<u64> {
        match self {
            Point::Infinity => None,
            Point::Affine { x, .. } => Some(*x),
        }
    }
}

#[derive(Debug)]
pub struct Curve<'f> {
    pub f: &'f Field,
    pub a: u64,
    pub b: u64,
    /// Charged group additions (doublings included).
    pub group_ops: std::cell::Cell<u64>,
}

impl<'f> Curve<'f> {
    pub fn new(f: &'f Field, a: u64, b: u64) -> Self {
        Curve { f, a, b, group_ops: std::cell::Cell::new(0) }
    }

    /// `4a^3 + 27b^2`, zero exactly on a singular curve.
    pub fn discriminant_core(&self) -> u64 {
        let f = self.f;
        let a3 = f.mul(f.mul(self.a, self.a), self.a);
        f.add(f.mul(4, a3), f.mul(27, f.mul(self.b, self.b)))
    }

    pub fn is_smooth(&self) -> bool {
        self.discriminant_core() != 0
    }

    /// `j = 1728 * 4a^3 / (4a^3 + 27b^2)`.
    pub fn j_invariant(&self) -> u64 {
        let f = self.f;
        let a3 = f.mul(f.mul(self.a, self.a), self.a);
        let num = f.mul(f.red(1728), f.mul(4, a3));
        f.mul(num, f.inv(self.discriminant_core()))
    }

    /// `j != 0` and `j != 1728`: the ordinary, non-CM-by-small-discriminant
    /// shape the scope rules require unless a CM control is intended.
    pub fn is_ordinary_shape(&self) -> bool {
        let j = self.j_invariant();
        j != 0 && j != self.f.red(1728)
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let f = self.f;
        f.add(f.add(f.mul(f.mul(x, x), x), f.mul(self.a, x)), self.b)
    }

    pub fn is_on_curve(&self, p: &Point) -> bool {
        match p {
            Point::Infinity => true,
            Point::Affine { x, y } => self.f.mul(*y, *y) == self.rhs(*x),
        }
    }

    /// The point with the given abscissa and the canonical (smaller) ordinate,
    /// or `None` when `x` is not an abscissa of a rational point.
    pub fn lift_x(&self, x: u64) -> Option<Point> {
        let y = self.f.sqrt(self.rhs(x))?;
        let y = y.min(self.f.p - y);
        Some(Point::Affine { x, y })
    }

    pub fn neg(&self, p: &Point) -> Point {
        match p {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine { x: *x, y: self.f.neg(*y) },
        }
    }

    pub fn add(&self, p: &Point, q: &Point) -> Point {
        self.group_ops.set(self.group_ops.get() + 1);
        let f = self.f;
        match (p, q) {
            (Point::Infinity, _) => *q,
            (_, Point::Infinity) => *p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if *y1 != *y2 || *y1 == 0 {
                        return Point::Infinity;
                    }
                    // Doubling.
                    let num = f.add(f.mul(3, f.mul(*x1, *x1)), self.a);
                    let lam = f.mul(num, f.inv(f.mul(2, *y1)));
                    let x3 = f.sub(f.mul(lam, lam), f.mul(2, *x1));
                    let y3 = f.sub(f.mul(lam, f.sub(*x1, x3)), *y1);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let lam = f.mul(f.sub(*y2, *y1), f.inv(f.sub(*x2, *x1)));
                    let x3 = f.sub(f.sub(f.mul(lam, lam), *x1), *x2);
                    let y3 = f.sub(f.mul(lam, f.sub(*x1, x3)), *y1);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn mul(&self, k: u64, p: &Point) -> Point {
        let mut acc = Point::Infinity;
        let mut base = *p;
        let mut e = k;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.add(&acc, &base);
            }
            base = self.add(&base, &base);
            e >>= 1;
        }
        acc
    }

    /// A deterministic rational point from a seeded stream.
    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.below(self.f.p);
            if let Some(p) = self.lift_x(x) {
                if p != Point::Infinity {
                    return p;
                }
            }
        }
    }

    /// Exact order of `P`, via baby-step/giant-step inside the Hasse interval
    /// followed by prime-by-prime reduction.
    pub fn point_order(&self, p: &Point) -> u64 {
        if *p == Point::Infinity {
            return 1;
        }
        let pp = self.f.p;
        // 2*ceil(p^(1/4)) baby steps cover the width-4*sqrt(p) interval.
        let quartic = (pp as f64).powf(0.25).ceil() as u64 + 1;
        let bstep = 2 * quartic + 1;
        // Baby steps: [i]P for i in 0..=bstep, keyed by the full point.
        let mut baby = std::collections::HashMap::new();
        let mut acc = Point::Infinity;
        for i in 0..=bstep {
            baby.entry(acc).or_insert(i as i64);
            acc = self.add(&acc, p);
        }
        let bp = acc; // [bstep+1]P
        let root = (pp as f64).sqrt().floor() as u64 + 1;
        let lo = pp + 1 - 2 * root;
        // The Hasse interval has width 4*sqrt(p) + 2; each giant step advances
        // by bstep + 1 and each baby step covers bstep + 1 consecutive values,
        // so this many giant steps cover it.
        let jmax = (4 * root + 2) / (bstep + 1) + 2;
        let mut cand = None;
        let mut r = self.mul(lo, p);
        'outer: for j in 0..=jmax {
            // [lo + j*(bstep+1)]P = [-i]P  =>  (lo + j*(bstep+1) + i)P = O
            if let Some(&i) = baby.get(&self.neg(&r)) {
                cand = Some(lo + j * (bstep + 1) + i as u64);
                break 'outer;
            }
            r = self.add(&r, &bp);
        }
        let mut m = cand.expect("no multiple of ord(P) found in the Hasse interval");
        assert_eq!(self.mul(m, p), Point::Infinity, "BSGS returned a non-multiple");
        for (q, e) in factor(m) {
            for _ in 0..e {
                if m % q == 0 && self.mul(m / q, p) == Point::Infinity {
                    m /= q;
                } else {
                    break;
                }
            }
        }
        assert_eq!(self.mul(m, p), Point::Infinity);
        m
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const P: u64 = 786433;

    fn curve(f: &Field) -> Curve<'_> {
        // a = 3, b = 5: smooth, j not in {0, 1728}.
        Curve::new(f, 3, 5)
    }

    #[test]
    fn group_law_axioms() {
        let f = Field::new(P);
        let c = curve(&f);
        assert!(c.is_smooth());
        assert!(c.is_ordinary_shape());
        let mut rng = SplitMix64::new(1);
        for _ in 0..40 {
            let p = c.random_point(&mut rng);
            let q = c.random_point(&mut rng);
            assert!(c.is_on_curve(&p) && c.is_on_curve(&q));
            // commutativity
            assert_eq!(c.add(&p, &q), c.add(&q, &p));
            // inverse
            assert_eq!(c.add(&p, &c.neg(&p)), Point::Infinity);
            // associativity
            let r = c.random_point(&mut rng);
            assert_eq!(c.add(&c.add(&p, &q), &r), c.add(&p, &c.add(&q, &r)));
            // scalar consistency
            assert_eq!(c.mul(3, &p), c.add(&c.add(&p, &p), &p));
        }
    }

    #[test]
    fn point_order_annihilates() {
        let f = Field::new(P);
        let c = curve(&f);
        let mut rng = SplitMix64::new(9);
        for _ in 0..6 {
            let p = c.random_point(&mut rng);
            let n = c.point_order(&p);
            assert!(n > 1);
            assert_eq!(c.mul(n, &p), Point::Infinity);
            for (q, _) in factor(n) {
                assert_ne!(c.mul(n / q, &p), Point::Infinity, "order {n} not minimal at {q}");
            }
        }
    }

    #[test]
    fn lift_x_is_on_curve() {
        let f = Field::new(P);
        let c = curve(&f);
        let mut hits = 0;
        for x in 0..400u64 {
            if let Some(p) = c.lift_x(x) {
                assert!(c.is_on_curve(&p));
                assert_eq!(p.x(), Some(x));
                hits += 1;
            }
        }
        assert!(hits > 120, "expected about half of abscissae to lift, got {hits}");
    }
}
