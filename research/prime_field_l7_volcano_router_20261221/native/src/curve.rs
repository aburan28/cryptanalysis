/// Short Weierstrass elliptic curves `E : y^2 = x^3 + a x + b` over `F_p`,
/// point arithmetic (counted and uncounted), exact exhaustive `#E(F_p)` point counter,
/// BSGS discrete logarithm setup for small factor bases, and `F_p`-isomorphism canonicalization.
use std::collections::HashMap;

use crate::fp::{
    FpOpCounter, fp_add, fp_add_c, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqr, fp_sqr_c,
    fp_sqrt, fp_sub, fp_sub_c,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = fp_sqr(x, p);
        let x3 = fp_mul(x2, x, p);
        let ax = fp_mul(self.a, x, p);
        fp_add(fp_add(x3, ax, p), self.b, p)
    }

    pub fn discriminant_nonzero(&self) -> bool {
        let p = self.p;
        let a3 = fp_mul(fp_sqr(self.a, p), self.a, p);
        let b2 = fp_sqr(self.b, p);
        let term1 = fp_mul(4 % p, a3, p);
        let term2 = fp_mul(27 % p, b2, p);
        fp_add(term1, term2, p) != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = fp_mul(fp_sqr(self.a, p), self.a, p);
        let b2 = fp_sqr(self.b, p);
        let four_a3 = fp_mul(4 % p, a3, p);
        let denom = fp_add(four_a3, fp_mul(27 % p, b2, p), p);
        let inv_den = fp_inv(denom, p).expect("smooth curve has non-zero discriminant");
        let num = fp_mul(1728 % p, four_a3, p);
        fp_mul(num, inv_den, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => x < self.p && y < self.p && fp_sqr(y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = fp_add(fp_mul(3, fp_sqr(x1, p), p), self.a, p);
                    let den = fp_inv(fp_add(y1, y1, p), p).expect("2*y1 != 0");
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_sqr(lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_inv(fp_sub(x2, x1, p), p).expect("x2 != x1");
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_sqr(lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_c(&self, p1: Point, p2: Point, c: &mut FpOpCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add_c(y1, y2, p, c) == 0 {
                        return Point::Infinity;
                    }
                    let x1_2 = fp_sqr_c(x1, p, c);
                    let three_x1_2 = fp_add_c(fp_add_c(x1_2, x1_2, p, c), x1_2, p, c);
                    let num = fp_add_c(three_x1_2, self.a, p, c);
                    let two_y1 = fp_add_c(y1, y1, p, c);
                    let den = fp_inv_c(two_y1, p, c).expect("2*y1 != 0");
                    let lam = fp_mul_c(num, den, p, c);
                    let lam2 = fp_sqr_c(lam, p, c);
                    let x3 = fp_sub_c(fp_sub_c(lam2, x1, p, c), x2, p, c);
                    let dx = fp_sub_c(x1, x3, p, c);
                    let y3 = fp_sub_c(fp_mul_c(lam, dx, p, c), y1, p, c);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub_c(y2, y1, p, c);
                    let den_raw = fp_sub_c(x2, x1, p, c);
                    let den = fp_inv_c(den_raw, p, c).expect("x2 != x1");
                    let lam = fp_mul_c(num, den, p, c);
                    let lam2 = fp_sqr_c(lam, p, c);
                    let x3 = fp_sub_c(fp_sub_c(lam2, x1, p, c), x2, p, c);
                    let dx = fp_sub_c(x1, x3, p, c);
                    let y3 = fp_sub_c(fp_mul_c(lam, dx, p, c), y1, p, c);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_c(&self, mut k: u64, mut base: Point, c: &mut FpOpCounter) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_c(acc, base, c);
            }
            base = self.add_c(base, base, c);
            k >>= 1;
        }
        acc
    }

    /// Deterministic prime-order generator `G` of order `r` (`#E = cofactor * r`):
    /// picks the smallest `x >= 1` whose canonical lift `(x, y_min)` has `[cofactor](x, y)` non-zero
    /// (or directly `(x, y_min)` of order `r`).
    pub fn canonical_prime_order_generator(&self, r: u64, cofactor: u64) -> Point {
        for x in 1..self.p {
            let rhs = self.rhs(x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = fp_sqrt(rhs, self.p) {
                let pt = Point::Affine(x, y);
                let g = self.scalar_mul(cofactor, pt);
                if g != Point::Infinity {
                    assert_eq!(self.scalar_mul(r, g), Point::Infinity);
                    return g;
                }
            }
        }
        panic!("no prime-order generator found");
    }

    /// Signed magnitude `min(a, p - a)` for reporting small-coefficient short Weierstrass models.
    pub fn signed_a(&self) -> i64 {
        if self.a <= self.p / 2 {
            self.a as i64
        } else {
            (self.a as i64) - (self.p as i64)
        }
    }
}

/// Precomputed Legendre table `chi[v] in {0, 1, 2}` (= number of `y in F_p` with `y^2 == v mod p`)
/// for exact exhaustive `#E(F_p)` counting across an entire `F_p`-isogeny class.
pub struct QuadraticCharacterTable {
    pub p: u64,
    y_solutions: Vec<u8>,
}

impl QuadraticCharacterTable {
    pub fn new(p: u64) -> Self {
        let mut y_solutions = vec![0u8; p as usize];
        y_solutions[0] = 1;
        for y in 1..=(p - 1) / 2 {
            let sq = ((y * y) % p) as usize;
            y_solutions[sq] = 2;
        }
        Self { p, y_solutions }
    }

    pub fn exact_group_order(&self, curve: &CurveFp) -> u64 {
        assert_eq!(self.p, curve.p);
        let mut total = 1u64; // Point::Infinity
        for x in 0..self.p {
            let rhs = curve.rhs(x) as usize;
            total += u64::from(self.y_solutions[rhs]);
        }
        total
    }
}

/// Canonicalizes `curve` across its `F_p`-isomorphism class `{(u^4 a, u^6 b) : u in F_p^*}`
/// by minimizing `(min(a', p - a'), a', min(b', p - b'), b')`.
/// Returns `(canonical_curve, u)` such that `(x, y) |-> (u^2 x, u^3 y)` is an exact
/// `F_p`-rational group isomorphism `curve -> canonical_curve`.
pub fn canonicalize_fp_isomorphism(curve: &CurveFp) -> (CurveFp, u64) {
    let p = curve.p;
    let score = |a: u64, b: u64| -> (u64, u64, u64, u64) {
        (a.min(p - a), a, b.min(p - b), b)
    };
    let mut best_a = curve.a;
    let mut best_b = curve.b;
    let mut best_u = 1u64;
    let mut best_key = score(best_a, best_b);

    for u in 1..=(p - 1) / 2 {
        let u2 = (u * u) % p;
        let u4 = (u2 * u2) % p;
        let u6 = (u4 * u2) % p;
        let au = (u4 * curve.a) % p;
        let bu = (u6 * curve.b) % p;
        let key = score(au, bu);
        if key < best_key {
            best_key = key;
            best_a = au;
            best_b = bu;
            best_u = u;
        }
    }
    (CurveFp::new(p, best_a, best_b), best_u)
}

/// Offline Baby-Step Giant-Step discrete-log table on `langle G rangle` of prime order `r`,
/// used ONLY during factor-base offline setup `z_i = log_{G_v}(P_i)` for `P_i in F(E_v)`.
pub struct BsgsTable {
    curve: CurveFp,
    r: u64,
    m: u64,
    baby: HashMap<Point, u64>,
    giant_stride: Point,
}

impl BsgsTable {
    pub fn build(curve: CurveFp, g: Point, r: u64) -> Self {
        let m = (r as f64).sqrt().ceil() as u64 + 1;
        let mut baby = HashMap::with_capacity(m as usize + 2);
        let mut cur = Point::Infinity;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = curve.add(cur, g);
        }
        // giant_stride = [-m] G
        let gm = curve.scalar_mul(m, g);
        let giant_stride = curve.neg(gm);
        Self {
            curve,
            r,
            m,
            baby,
            giant_stride,
        }
    }

    pub fn dlog(&self, target: Point) -> u64 {
        let mut gamma = target;
        for i in 0..=self.m {
            if let Some(&j) = self.baby.get(&gamma) {
                let k = (i * self.m + j) % self.r;
                return k;
            }
            gamma = self.curve.add(gamma, self.giant_stride);
        }
        panic!("target point not in <G> of prime order r={}", self.r);
    }
}
