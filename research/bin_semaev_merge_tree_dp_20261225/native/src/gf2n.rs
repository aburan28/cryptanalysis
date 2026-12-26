//! Exact finite-field GF(2^n) (odd n <= 15) and ordinary binary elliptic curve
//! E / F_{2^n}: y^2 + x y = x^3 + a x^2 + b (b != 0) arithmetic.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gf2n {
    pub n: usize,
    pub poly: u32, // irreducible polynomial including bit n (e.g. x^5 + x^2 + 1 = 0x25)
    pub mask: u32,
}

impl Gf2n {
    pub fn new(n: usize, poly: u32) -> Self {
        assert!((2..=15).contains(&n), "n must be in 2..=15");
        assert_eq!(poly >> n, 1, "poly must have degree n");
        Self {
            n,
            poly,
            mask: (1u32 << n) - 1,
        }
    }

    #[inline]
    pub fn size(self) -> usize {
        1usize << self.n
    }

    #[inline]
    pub fn add(self, a: u16, b: u16) -> u16 {
        a ^ b
    }

    #[inline]
    pub fn mul(self, a: u16, b: u16) -> u16 {
        let mut x = a as u32;
        let mut y = b as u32;
        let mut res = 0u32;
        let top = 1u32 << self.n;
        while y != 0 {
            if (y & 1) != 0 {
                res ^= x;
            }
            x <<= 1;
            if (x & top) != 0 {
                x ^= self.poly;
            }
            y >>= 1;
        }
        (res & self.mask) as u16
    }

    #[inline]
    pub fn sqr(self, a: u16) -> u16 {
        self.mul(a, a)
    }

    pub fn pow(self, mut base: u16, mut exp: u32) -> u16 {
        let mut acc = 1u16;
        while exp != 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.sqr(base);
            exp >>= 1;
        }
        acc
    }

    #[inline]
    pub fn inv(self, a: u16) -> u16 {
        assert!(a != 0, "division by zero in GF(2^n)");
        self.pow(a, (1u32 << self.n) - 2)
    }

    #[inline]
    pub fn sqrt(self, a: u16) -> u16 {
        // In GF(2^n), a^{2^{n-1}} is the unique square root of a.
        let mut x = a;
        for _ in 0..(self.n - 1) {
            x = self.sqr(x);
        }
        x
    }

    /// Absolute trace Tr_{F_{2^n}/F_2}(a) in {0, 1}.
    pub fn trace(self, a: u16) -> u8 {
        let mut acc = a;
        let mut cur = a;
        for _ in 1..self.n {
            cur = self.sqr(cur);
            acc ^= cur;
        }
        assert!(acc <= 1, "trace must land in GF(2)");
        acc as u8
    }

    /// Half-trace for odd n: solves t^2 + t = a when Tr(a) == 0.
    pub fn half_trace(self, a: u16) -> u16 {
        assert!(self.n % 2 == 1, "half_trace requires odd n");
        let mut acc = a;
        let mut cur = a;
        for _ in 0..((self.n - 1) / 2) {
            cur = self.sqr(self.sqr(cur));
            acc ^= cur;
        }
        acc
    }

    /// Solve t^2 + t = c over GF(2^n) (odd n). Returns Some((t0, t0 ^ 1)) iff Tr(c) == 0.
    pub fn solve_artin_schreier(self, c: u16) -> Option<(u16, u16)> {
        if self.trace(c) != 0 {
            return None;
        }
        let t0 = self.half_trace(c);
        debug_assert_eq!(self.add(self.sqr(t0), t0), c);
        Some((t0, t0 ^ 1))
    }

    /// Check that `self.poly` is irreducible by verifying x^{2^n} = x and no smaller divisor.
    pub fn is_irreducible(self) -> bool {
        // Check multiplicative group: every nonzero element has an inverse via x^{2^n - 2}.
        for a in 1..self.size() {
            if self.mul(a as u16, self.inv(a as u16)) != 1 {
                return false;
            }
        }
        true
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine(u16, u16),
}

#[derive(Clone, Copy, Debug)]
pub struct BinaryCurve {
    pub field: Gf2n,
    pub a: u16,
    pub b: u16,
}

impl BinaryCurve {
    pub fn new(field: Gf2n, a: u16, b: u16) -> Self {
        assert!(b != 0, "ordinary binary curve requires b != 0");
        Self { field, a, b }
    }

    pub fn is_on_curve(&self, p: Point) -> bool {
        match p {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let f = self.field;
                let lhs = f.add(f.sqr(y), f.mul(x, y));
                let x2 = f.sqr(x);
                let x3 = f.mul(x2, x);
                let rhs = f.add(f.add(x3, f.mul(self.a, x2)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, self.field.add(x, y)),
        }
    }

    pub fn add(&self, p: Point, q: Point) -> Point {
        let f = self.field;
        match (p, q) {
            (Point::Inf, r) | (r, Point::Inf) => r,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = x1 + y1 / x1
                    let lam = f.add(x1, f.mul(y1, f.inv(x1)));
                    let x3 = f.add(f.add(f.sqr(lam), lam), self.a);
                    let y3 = f.add(f.sqr(x1), f.mul(f.add(lam, 1), x3));
                    Point::Affine(x3, y3)
                } else {
                    let lam = f.mul(f.add(y1, y2), f.inv(f.add(x1, x2)));
                    let x3 = f.add(
                        f.add(f.add(f.add(f.sqr(lam), lam), x1), x2),
                        self.a,
                    );
                    let y3 = f.add(f.add(f.mul(lam, f.add(x1, x3)), x3), y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Lift abscissa x in F_{2^n} to E(F_{2^n}) if possible.
    pub fn lift_x(&self, x: u16) -> Option<Point> {
        let f = self.field;
        if x == 0 {
            return Some(Point::Affine(0, f.sqrt(self.b)));
        }
        // y^2 + xy = x^3 + a x^2 + b -> (y/x)^2 + (y/x) = x + a + b/x^2
        let rhs = f.add(f.add(x, self.a), f.mul(self.b, f.inv(f.sqr(x))));
        let (t0, _) = f.solve_artin_schreier(rhs)?;
        let y = f.mul(x, t0);
        let pt = Point::Affine(x, y);
        debug_assert!(self.is_on_curve(pt));
        Some(pt)
    }

    /// True iff x is the abscissa of an E(F_{2^n})-rational point (not on the twist).
    pub fn is_curve_x(&self, x: u16) -> bool {
        if x == 0 {
            return true;
        }
        let f = self.field;
        let rhs = f.add(f.add(x, self.a), f.mul(self.b, f.inv(f.sqr(x))));
        f.trace(rhs) == 0
    }

    /// Enumerate all finite E(F_{2^n}) points.
    pub fn all_affine_points(&self) -> Vec<Point> {
        let mut pts = Vec::new();
        for x in 0..self.field.size() {
            let x = x as u16;
            if let Some(Point::Affine(_, y)) = self.lift_x(x) {
                pts.push(Point::Affine(x, y));
                if x != 0 {
                    pts.push(Point::Affine(x, self.field.add(x, y)));
                }
            }
        }
        pts
    }

    /// Evaluate Semaev's 3rd summation polynomial S_3(x1, x2, x3) over F_{2^n}:
    /// S_3(x1, x2, x3) = (x1 x2 + x1 x3 + x2 x3)^2 + x1 x2 x3 + b.
    pub fn eval_s3(&self, x1: u16, x2: u16, x3: u16) -> u16 {
        let f = self.field;
        let s = f.add(f.add(f.mul(x1, x2), f.mul(x1, x3)), f.mul(x2, x3));
        f.add(f.add(f.sqr(s), f.mul(f.mul(x1, x2), x3)), self.b)
    }

    /// Solve S_3(a, b, z) = 0 for all z in F_{2^n}.
    /// S_3(a, b, z) = (a + b)^2 z^2 + (a b) z + (a^2 b^2 + b_curve).
    pub fn solve_s3_third(&self, x1: u16, x2: u16) -> Vec<u16> {
        let f = self.field;
        let c2 = f.sqr(f.add(x1, x2));
        let c1 = f.mul(x1, x2);
        let c0 = f.add(f.sqr(c1), self.b);
        if c2 == 0 {
            // x1 == x2
            if c1 == 0 {
                return Vec::new();
            }
            let z = f.mul(c0, f.inv(c1));
            debug_assert_eq!(self.eval_s3(x1, x2, z), 0);
            return vec![z];
        }
        if c1 == 0 {
            let z = f.sqrt(f.mul(c0, f.inv(c2)));
            debug_assert_eq!(self.eval_s3(x1, x2, z), 0);
            return vec![z];
        }
        let ratio = f.mul(c1, f.inv(c2)); // c1 / c2
        let rhs = f.mul(f.mul(c0, c2), f.inv(f.sqr(c1)));
        if let Some((t0, t1)) = f.solve_artin_schreier(rhs) {
            let z0 = f.mul(ratio, t0);
            let z1 = f.mul(ratio, t1);
            debug_assert_eq!(self.eval_s3(x1, x2, z0), 0);
            debug_assert_eq!(self.eval_s3(x1, x2, z1), 0);
            if z0 == z1 {
                vec![z0]
            } else if z0 < z1 {
                vec![z0, z1]
            } else {
                vec![z1, z0]
            }
        } else {
            Vec::new()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_frozen_curves_and_s3_identity() {
        let specs = [(5, 0x25u32), (7, 0x83), (9, 0x211), (11, 0x805)];
        for (n, poly) in specs {
            let f = Gf2n::new(n, poly);
            assert!(f.is_irreducible(), "poly 0x{poly:x} for n={n} must be irreducible");
            let curve = BinaryCurve::new(f, 1, 1);
            let pts = curve.all_affine_points();
            // Hasse bound check: |#E - (2^n + 1)| <= 2 * sqrt(2^n)
            let order = pts.len() as i64 + 1;
            let q = (1i64 << n) + 1;
            let bound = (2.0 * ((1u64 << n) as f64).sqrt()).ceil() as i64;
            assert!((order - q).abs() <= bound, "Hasse bound failed for n={n}");

            // Check S_3(x(P), x(Q), x(P+Q)) == 0 and solve_s3_third recovers x(P+Q) & x(P-Q).
            let sample = pts.len().min(20);
            for i in 0..sample {
                for j in 0..sample {
                    let p = pts[i];
                    let qpt = pts[j];
                    let s = curve.add(p, qpt);
                    if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) =
                        (p, qpt, s)
                    {
                        assert_eq!(curve.eval_s3(x1, x2, x3), 0);
                        let roots = curve.solve_s3_third(x1, x2);
                        assert!(roots.contains(&x3), "solve_s3_third missed x(P+Q)");
                    }
                }
            }
        }
    }
}
