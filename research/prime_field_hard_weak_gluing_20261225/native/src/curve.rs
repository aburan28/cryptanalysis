use crate::field::{Fp, Fp2, Fp2Elem, SplitMix64, ZModP2, is_prime};

/// Monic cubic elliptic curve E: y^2 = x^3 + c2*x^2 + c1*x + c0 over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EllipticCurve {
    pub fp: Fp,
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp2 {
    Infinity,
    Affine(Fp2Elem, Fp2Elem),
}

impl EllipticCurve {
    pub const fn new(p: u64, c2: u64, c1: u64, c0: u64) -> Self {
        Self {
            fp: Fp::new(p),
            c0,
            c1,
            c2,
        }
    }

    pub const fn short_weierstrass(p: u64, a: u64, b: u64) -> Self {
        Self::new(p, 0, a, b)
    }

    /// Construct E: y^2 = (x - r0)(x - r1)(x - r2).
    pub fn from_roots(p: u64, r: [u64; 3]) -> Self {
        let fp = Fp::new(p);
        let s1 = fp.add(fp.add(r[0], r[1]), r[2]);
        let s2 = fp.add(
            fp.add(fp.mul(r[0], r[1]), fp.mul(r[0], r[2])),
            fp.mul(r[1], r[2]),
        );
        let s3 = fp.mul(fp.mul(r[0], r[1]), r[2]);
        Self::new(p, fp.neg(s1), s2, fp.neg(s3))
    }

    pub fn eval_rhs(&self, x: u64) -> u64 {
        let fp = self.fp;
        // ((x + c2)*x + c1)*x + c0
        let t = fp.add(x, self.c2);
        let t = fp.add(fp.mul(t, x), self.c1);
        fp.add(fp.mul(t, x), self.c0)
    }

    pub fn eval_rhs_deriv(&self, x: u64) -> u64 {
        let fp = self.fp;
        // 3*x^2 + 2*c2*x + c1
        let x2 = fp.sq(x);
        let t3 = fp.mul(3 % fp.p, x2);
        let t2 = fp.mul(fp.add(self.c2, self.c2), x);
        fp.add(fp.add(t3, t2), self.c1)
    }

    /// Discriminant of monic cubic x^3 + c2*x^2 + c1*x + c0:
    /// c2^2 c1^2 - 4 c1^3 - 4 c2^3 c0 - 27 c0^2 + 18 c2 c1 c0.
    pub fn discriminant(&self) -> u64 {
        let fp = self.fp;
        let c0 = self.c0;
        let c1 = self.c1;
        let c2 = self.c2;
        let c1_2 = fp.sq(c1);
        let c2_2 = fp.sq(c2);
        let t1 = fp.mul(c2_2, c1_2);
        let t2 = fp.mul(4 % fp.p, fp.mul(c1_2, c1));
        let t3 = fp.mul(4 % fp.p, fp.mul(fp.mul(c2_2, c2), c0));
        let t4 = fp.mul(27 % fp.p, fp.sq(c0));
        let t5 = fp.mul(18 % fp.p, fp.mul(fp.mul(c2, c1), c0));
        fp.add(fp.sub(fp.sub(fp.sub(t1, t2), t3), t4), t5)
    }

    pub fn is_smooth(&self) -> bool {
        self.discriminant() != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => self.fp.sq(y) == self.eval_rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, self.fp.neg(y)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let fp = self.fp;
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let lam = if x1 == x2 {
                    if fp.add(y1, y2) == 0 {
                        return Point::Infinity;
                    }
                    let num = self.eval_rhs_deriv(x1);
                    let den = fp.add(y1, y1);
                    fp.div(num, den).expect("nonsingular doubling")
                } else {
                    let num = fp.sub(y2, y1);
                    let den = fp.sub(x2, x1);
                    fp.div(num, den).expect("distinct x")
                };
                // x3 = lam^2 - c2 - x1 - x2
                let x3 = fp.sub(fp.sub(fp.sub(fp.sq(lam), self.c2), x1), x2);
                let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3)), y1);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        self.add(pt, pt)
    }

    pub fn mul(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    /// Exact point count #E(F_p) via Legendre sum (fast for p <= 2^19).
    pub fn order(&self) -> u64 {
        let p = self.fp.p;
        let mut total = p + 1;
        let mut leg_sum: i64 = 0;
        for x in 0..p {
            let rhs = self.eval_rhs(x);
            leg_sum += i64::from(self.fp.legendre(rhs));
        }
        total = (total as i64 + leg_sum) as u64;
        total
    }

    /// Count F_p-rational roots of the 2-torsion cubic f(x) = 0.
    pub fn rational_two_torsion_roots(&self) -> Vec<u64> {
        let mut roots = Vec::new();
        for x in 0..self.fp.p {
            if self.eval_rhs(x) == 0 {
                roots.push(x);
            }
        }
        roots
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.fp.p);
            let rhs = self.eval_rhs(x);
            if let Some(y) = self.fp.sqrt(rhs) {
                let y = if rng.next_u64() & 1 == 1 {
                    self.fp.neg(y)
                } else {
                    y
                };
                return Point::Affine(x, y);
            }
        }
    }

    /// Find a point of exact prime order `ord` given full group order `group_order = cofactor * ord`.
    pub fn generator_of_order(
        &self,
        group_order: u64,
        ord: u64,
        rng: &mut SplitMix64,
    ) -> Point {
        let cofactor = group_order / ord;
        loop {
            let p = self.random_point(rng);
            let g = self.mul(p, cofactor);
            if g != Point::Infinity && self.mul(g, ord) == Point::Infinity {
                return g;
            }
        }
    }

    // --- F_{p^2} arithmetic on E ---

    pub fn eval_rhs_fp2(&self, f2: Fp2, x: Fp2Elem) -> Fp2Elem {
        let c2 = f2.from_fp(self.c2);
        let c1 = f2.from_fp(self.c1);
        let c0 = f2.from_fp(self.c0);
        let t = f2.add(x, c2);
        let t = f2.add(f2.mul(t, x), c1);
        f2.add(f2.mul(t, x), c0)
    }

    pub fn eval_rhs_deriv_fp2(&self, f2: Fp2, x: Fp2Elem) -> Fp2Elem {
        let x2 = f2.sq(x);
        let t3 = f2.mul(f2.from_fp(3 % self.fp.p), x2);
        let t2 = f2.mul(f2.from_fp(self.fp.add(self.c2, self.c2)), x);
        f2.add(f2.add(t3, t2), f2.from_fp(self.c1))
    }

    pub fn is_on_curve_fp2(&self, f2: Fp2, pt: PointFp2) -> bool {
        match pt {
            PointFp2::Infinity => true,
            PointFp2::Affine(x, y) => f2.sq(y) == self.eval_rhs_fp2(f2, x),
        }
    }

    pub fn add_fp2(&self, f2: Fp2, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        match (p1, p2) {
            (PointFp2::Infinity, q) | (q, PointFp2::Infinity) => q,
            (PointFp2::Affine(x1, y1), PointFp2::Affine(x2, y2)) => {
                let lam = if x1 == x2 {
                    if f2.add(y1, y2) == f2.zero() {
                        return PointFp2::Infinity;
                    }
                    let num = self.eval_rhs_deriv_fp2(f2, x1);
                    let den = f2.add(y1, y1);
                    f2.div(num, den).expect("nonsingular fp2 doubling")
                } else {
                    let num = f2.sub(y2, y1);
                    let den = f2.sub(x2, x1);
                    f2.div(num, den).expect("distinct x fp2")
                };
                let c2 = f2.from_fp(self.c2);
                let x3 = f2.sub(f2.sub(f2.sub(f2.sq(lam), c2), x1), x2);
                let y3 = f2.sub(f2.mul(lam, f2.sub(x1, x3)), y1);
                PointFp2::Affine(x3, y3)
            }
        }
    }

    pub fn random_point_fp2(&self, f2: Fp2, rng: &mut SplitMix64) -> PointFp2 {
        loop {
            let x = Fp2Elem {
                c0: rng.gen_range(self.fp.p),
                c1: 1 + rng.gen_range(self.fp.p - 1),
            };
            let rhs = self.eval_rhs_fp2(f2, x);
            if let Some(y) = f2.sqrt(rhs) {
                let y = if rng.next_u64() & 1 == 1 {
                    f2.neg(y)
                } else {
                    y
                };
                return PointFp2::Affine(x, y);
            }
        }
    }
}

/// Elliptic curve lifted to Z / p^2 Z: y^2 = x^3 + c2*x^2 + c1*x + c0.
#[derive(Clone, Copy, Debug)]
pub struct EllipticCurveP2 {
    pub ring: ZModP2,
    pub c0: u128,
    pub c1: u128,
    pub c2: u128,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointP2 {
    Infinity,
    Affine(u128, u128),
}

impl EllipticCurveP2 {
    pub const fn new(p: u64, c2: u128, c1: u128, c0: u128) -> Self {
        Self {
            ring: ZModP2::new(p),
            c0,
            c1,
            c2,
        }
    }

    pub fn eval_rhs(&self, x: u128) -> u128 {
        let r = self.ring;
        let t = r.add(x, self.c2);
        let t = r.add(r.mul(t, x), self.c1);
        r.add(r.mul(t, x), self.c0)
    }

    pub fn eval_rhs_deriv(&self, x: u128) -> u128 {
        let r = self.ring;
        let x2 = r.mul(x, x);
        let t3 = r.mul(3, x2);
        let t2 = r.mul(r.add(self.c2, self.c2), x);
        r.add(r.add(t3, t2), self.c1)
    }

    pub fn lift_point(&self, pt: Point, x_shift_mul_p: u64) -> Option<PointP2> {
        match pt {
            Point::Infinity => Some(PointP2::Infinity),
            Point::Affine(x0, y0) => {
                let x = self
                    .ring
                    .add(u128::from(x0), u128::from(x_shift_mul_p) * u128::from(self.ring.p));
                let rhs = self.eval_rhs(x);
                let y = self.ring.lift_sqrt(rhs, y0)?;
                Some(PointP2::Affine(x, y))
            }
        }
    }

    pub fn add(&self, p1: PointP2, p2: PointP2) -> Option<PointP2> {
        let r = self.ring;
        let p_u = u128::from(r.p);
        match (p1, p2) {
            (PointP2::Infinity, q) | (q, PointP2::Infinity) => Some(q),
            (PointP2::Affine(x1, y1), PointP2::Affine(x2, y2)) => {
                let dx = r.sub(x2, x1);
                let lam = if dx.is_multiple_of(p_u) {
                    if r.add(y1, y2).is_multiple_of(p_u) {
                        // Points reduce to negatives mod p; not affine sum.
                        return None;
                    }
                    if x1 != x2 {
                        return None;
                    }
                    let num = self.eval_rhs_deriv(x1);
                    let den = r.add(y1, y1);
                    r.div(num, den)?
                } else {
                    let num = r.sub(y2, y1);
                    r.div(num, dx)?
                };
                let x3 = r.sub(r.sub(r.sub(r.mul(lam, lam), self.c2), x1), x2);
                let y3 = r.sub(r.mul(lam, r.sub(x1, x3)), y1);
                Some(PointP2::Affine(x3, y3))
            }
        }
    }

    pub fn mul(&self, pt: PointP2, mut k: u64) -> Option<PointP2> {
        let mut acc = PointP2::Infinity;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base)?;
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base)?;
            }
        }
        Some(acc)
    }

    /// Formal-group logarithm of [m]P in E_1(Z/p^2Z) (assuming m*P = O mod p, P != O mod p)
    /// computed via P_prev = [m-1]P which reduces to -P = (x0, -y0) mod p:
    /// log_{dx/2y}([m]P) = ((x(P_prev) - x(P)) / p) / (2 * (-y0)) = -(dx_p)/(2*y0) mod p.
    pub fn formal_group_log_of_multiple(&self, pt: PointP2, m: u64) -> Option<u64> {
        let PointP2::Affine(x1, y1) = pt else {
            return None;
        };
        let prev = self.mul(pt, m - 1)?;
        let PointP2::Affine(x2, y2) = prev else {
            return None;
        };
        let p_u = u128::from(self.ring.p);
        let fp = Fp::new(self.ring.p);
        let dx = self.ring.sub(x2, x1);
        debug_assert_eq!(dx % p_u, 0);
        debug_assert_eq!(self.ring.add(y1, y2) % p_u, 0);
        let dx_p = (dx / p_u) as u64;
        let y0 = (y1 % p_u) as u64;
        // Integral of dx/(2y) from -P = (x1, -y1) to P_prev = (x1 + p*dx_p, -y1 + ...)
        // is p * dx_p / (2 * (-y0)) = -dx_p / (2*y0) mod p.
        let denom = fp.add(y0, y0);
        Some(fp.neg(fp.div(dx_p, denom)?))
    }
}

/// Generate a prime p = 3 mod 4 in [2^(bits-1), 2^bits) with a large odd prime factor of (p+1)/4.
pub fn find_ss_prime(bits: u32, index: usize) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut found = 0usize;
    let mut p = lo | 3;
    while p < hi {
        if is_prime(p) {
            let lpf = crate::field::largest_prime_factor((p + 1) / 4);
            // Require a sizeable odd prime factor ell_aux >= 29 with ell_aux^2 not dividing (p+1),
            // so E_aux[ell_aux] is a direct summand and the ell_aux-Tate pairing is non-degenerate!
            if lpf >= 29 && lpf < p / 4 && !((p + 1) / 4).is_multiple_of(lpf * lpf) {
                if found == index {
                    return p;
                }
                found += 1;
            }
        }
        p += 4;
    }
    panic!("no supersingular prime found for bits={bits} index={index}");
}

/// Generate an anomalous curve E_aux / F_p (#E_aux(F_p) = p) with p in [2^(bits-1), 2^bits)
/// using CM discriminant D in {-7, -11, -19, -43, -67, -163} (4p = 1 + |D|*v^2).
pub fn find_anomalous_curve(bits: u32, index: usize) -> (u64, EllipticCurve) {
    // (|D|, j-invariant) for class-number-1 imaginary quadratic fields with |D| = 3 mod 4
    const CM_FAMILIES: &[(u64, i128)] = &[
        (7, -3_375),
        (11, -32_768),
        (19, -884_736),
        (43, -884_736_000),
        (67, -147_197_952_000),
        (163, -262_537_412_640_768_000),
    ];
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut candidates: Vec<(u64, EllipticCurve)> = Vec::new();
    for &(d, j_val) in CM_FAMILIES {
        // 4*p = 1 + d*v^2 => v odd, v^2 in ((4*lo - 1)/d, (4*hi - 1)/d)
        let mut v = (((4 * lo) / d) as f64).sqrt() as u64;
        if v.is_multiple_of(2) {
            v = v.saturating_sub(1).max(1);
        }
        loop {
            let num = 1u128 + u128::from(d) * u128::from(v) * u128::from(v);
            if num >= 4 * u128::from(hi) {
                break;
            }
            if num > 4 * u128::from(lo) && num.is_multiple_of(4) {
                let p = (num / 4) as u64;
                if is_prime(p) && !candidates.iter().any(|(cp, _)| *cp == p) {
                    let fp = Fp::new(p);
                    let j = fp.norm(j_val);
                    if j != 0 && j != 1728 % p {
                        // j(y^2 = x^3 + 3c*x + 2c) = 1728 * c / (c + 1) => c = j / (1728 - j)
                        let denom = fp.sub(1728 % p, j);
                        let c = fp.div(j, denom).unwrap();
                        let a = fp.mul(3 % p, c);
                        let b = fp.mul(2 % p, c);
                        let e1 = EllipticCurve::short_weierstrass(p, a, b);
                        if e1.order() == p {
                            candidates.push((p, e1));
                        } else {
                            let ns = fp.first_non_square();
                            let ns2 = fp.sq(ns);
                            let ns3 = fp.mul(ns2, ns);
                            let e2 = EllipticCurve::short_weierstrass(
                                p,
                                fp.mul(a, ns2),
                                fp.mul(b, ns3),
                            );
                            if e2.order() == p {
                                candidates.push((p, e2));
                            }
                        }
                    }
                }
            }
            v += 2;
        }
    }
    candidates.sort_by_key(|(p, _)| *p);
    assert!(
        index < candidates.len(),
        "not enough anomalous curves at bits={bits} (wanted {index}, found {})",
        candidates.len()
    );
    candidates[index]
}
