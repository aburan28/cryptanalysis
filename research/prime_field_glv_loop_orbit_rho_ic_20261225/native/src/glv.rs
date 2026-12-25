//! Live GLV-2 Half-GCD balanced lattice decomposition, Solinas JSF simultaneous scalar mult,
//! plain binary double-and-add, 4-NAF, and 4D GLV-2 Shamir dual-scalar mult.

use crate::ec::{Curve, JacPoint, OpCount, Point};
use crate::fp::{isqrt_u64, mul_mod};

#[derive(Clone, Copy, Debug)]
pub enum GlvEndo {
    /// j = 0: omega(x, y) = (beta * x, y)
    J0 { beta: u64, lambda: u64 },
    /// j = 1728: i(x, y) = (-x, i_p * y)
    J1728 { i_p: u64, lambda: u64 },
}

impl GlvEndo {
    pub fn lambda(&self) -> u64 {
        match *self {
            GlvEndo::J0 { lambda, .. } | GlvEndo::J1728 { lambda, .. } => lambda,
        }
    }

    pub fn eval(&self, e: Curve, pt: Point, ops: &mut OpCount) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => match *self {
                GlvEndo::J0 { beta, .. } => {
                    ops.fmul += 1;
                    Point::Affine(mul_mod(beta, x, e.p), y)
                }
                GlvEndo::J1728 { i_p, .. } => {
                    ops.fmul += 1;
                    let nx = if x == 0 { 0 } else { e.p - x };
                    Point::Affine(nx, mul_mod(i_p, y, e.p))
                }
            },
        }
    }
}

/// Short 2D GLV lattice basis {(a1, b1), (a2, b2)} with a_i + b_i * lambda ≡ 0 (mod n).
#[derive(Clone, Copy, Debug)]
pub struct GlvBasis {
    pub n: i64,
    pub lambda: i64,
    pub a1: i64,
    pub b1: i64,
    pub a2: i64,
    pub b2: i64,
    pub det: i64,
}

impl GlvBasis {
    /// Extended Euclidean Half-GCD algorithm (Gallant-Lambert-Vanstone 2001).
    pub fn compute(n: u64, lambda: u64) -> Self {
        let bound = isqrt_u64(n) as i64;
        let mut r_prev = n as i64;
        let mut r_cur = (lambda % n) as i64;
        let mut t_prev: i64 = 0;
        let mut t_cur: i64 = 1;

        while r_cur > bound {
            let q = r_prev / r_cur;
            let r_next = r_prev - q * r_cur;
            let t_next = t_prev - q * t_cur;
            r_prev = r_cur;
            r_cur = r_next;
            t_prev = t_cur;
            t_cur = t_next;
        }
        let a1 = r_cur;
        let b1 = -t_cur;

        let c1_a = r_prev;
        let c1_b = -t_prev;
        let q = if r_cur != 0 { r_prev / r_cur } else { 0 };
        let c2_a = r_prev - q * r_cur;
        let c2_b = -(t_prev - q * t_cur);

        let n1 = (c1_a as i128) * (c1_a as i128) + (c1_b as i128) * (c1_b as i128);
        let n2 = (c2_a as i128) * (c2_a as i128) + (c2_b as i128) * (c2_b as i128);
        let (a2, b2) = if n1 <= n2 || (c2_a == 0 && c2_b == 0) {
            (c1_a, c1_b)
        } else {
            (c2_a, c2_b)
        };

        let n64 = n as i64;
        let lam64 = (lambda % n) as i64;
        assert_eq!(
            ((a1 as i128) + (b1 as i128) * (lam64 as i128)).rem_euclid(n64 as i128),
            0
        );
        assert_eq!(
            ((a2 as i128) + (b2 as i128) * (lam64 as i128)).rem_euclid(n64 as i128),
            0
        );
        let det = a1 * b2 - a2 * b1;
        assert_ne!(det, 0);

        Self {
            n: n64,
            lambda: lam64,
            a1,
            b1,
            a2,
            b2,
            det,
        }
    }

    /// Balanced Babai nearest-plane decomposition in native 64-bit arithmetic:
    /// returns `(k1, k2)` with `k1 + k2 * lambda ≡ k (mod n)` and `|k1|, |k2| = O(sqrt(n))`.
    #[inline]
    pub fn decompose(&self, k: u64) -> (i64, i64) {
        let k64 = (k % (self.n as u64)) as i64;
        let round_div = |num: i64, den: i64| -> i64 {
            let (num, den) = if den < 0 { (-num, -den) } else { (num, den) };
            if num >= 0 {
                (num + (den >> 1)) / den
            } else {
                -((-num + (den >> 1)) / den)
            }
        };
        let c1 = round_div(self.b2 * k64, self.det);
        let c2 = round_div(-self.b1 * k64, self.det);
        let k1 = k64 - c1 * self.a1 - c2 * self.a2;
        let k2 = -c1 * self.b1 - c2 * self.b2;
        debug_assert_eq!(
            ((k1 as i128) + (k2 as i128) * (self.lambda as i128)).rem_euclid(self.n as i128),
            k64 as i128
        );
        (k1, k2)
    }
}

/// Plain binary double-and-add scalar multiplication in Jacobian coordinates.
pub fn scalar_mul_binary_da(e: Curve, k: u64, pt: Point) -> (Point, OpCount) {
    let mut ops = OpCount::default();
    if k == 0 || pt == Point::Infinity {
        return (Point::Infinity, ops);
    }
    let bits = 64 - k.leading_zeros();
    let mut acc = JacPoint::from_affine(pt);
    for i in (0..(bits - 1)).rev() {
        acc = e.jac_dbl(acc, &mut ops);
        if ((k >> i) & 1) == 1 {
            acc = e.jac_madd(acc, pt, &mut ops);
        }
    }
    let out = e.jac_to_affine(acc, &mut ops);
    (out, ops)
}

/// 4-NAF (w = 4) scalar multiplication in pure Jacobian coordinates with {P, 3P, 5P, 7P}
/// (only 1 final field inversion, matching standard variable-base Jacobian scalar mult).
pub fn scalar_mul_wnaf4(e: Curve, k: u64, pt: Point) -> (Point, OpCount) {
    let mut ops = OpCount::default();
    if k == 0 || pt == Point::Infinity {
        return (Point::Infinity, ops);
    }
    let p1 = JacPoint::from_affine(pt);
    let p2 = e.jac_dbl(p1, &mut ops);
    let p3 = e.jac_add(p2, p1, &mut ops);
    let p5 = e.jac_add(p3, p2, &mut ops);
    let p7 = e.jac_add(p5, p2, &mut ops);
    let table_pos = [p1, p3, p5, p7];
    let table_neg = [e.jac_neg(p1), e.jac_neg(p3), e.jac_neg(p5), e.jac_neg(p7)];

    // Compute 4-NAF digits
    let mut naf = [0i8; 66];
    let mut len = 0usize;
    let mut rem = k as i64;
    while rem > 0 {
        if (rem & 1) == 1 {
            let mut d = (rem & 15) as i8;
            if d >= 8 {
                d -= 16;
            }
            naf[len] = d;
            rem -= d as i64;
        }
        rem >>= 1;
        len += 1;
    }

    let mut acc = JacPoint::infinity();
    for &d in naf[..len].iter().rev() {
        if !acc.is_infinity() {
            acc = e.jac_dbl(acc, &mut ops);
        }
        if d > 0 {
            let idx = ((d - 1) / 2) as usize;
            if idx == 0 {
                acc = e.jac_madd(acc, pt, &mut ops);
            } else {
                acc = e.jac_add(acc, table_pos[idx], &mut ops);
            }
        } else if d < 0 {
            let idx = ((-d - 1) / 2) as usize;
            if idx == 0 {
                acc = e.jac_madd(acc, e.neg(pt), &mut ops);
            } else {
                acc = e.jac_add(acc, table_neg[idx], &mut ops);
            }
        }
    }
    let out = e.jac_to_affine(acc, &mut ops);
    (out, ops)
}

/// Solinas Joint Sparse Form (JSF) of two non-negative integers (k0, k1).
/// Returns `(u0, u1, len)` where `u0[i], u1[i] in {-1, 0, 1}` and `sum u_j[i] 2^i = k_j`.
fn solinas_jsf(k0: u64, k1: u64) -> ([i8; 40], [i8; 40], usize) {
    let mut u0 = [0i8; 40];
    let mut u1 = [0i8; 40];
    let mut l0 = k0 as i64;
    let mut l1 = k1 as i64;
    let mut d0: i64 = 0;
    let mut d1: i64 = 0;
    let mut j = 0usize;
    while l0 + d0 > 0 || l1 + d1 > 0 {
        let a0 = (l0 + d0) & 7;
        let a1 = (l1 + d1) & 7;
        let mut w0 = 0i8;
        let mut w1 = 0i8;
        if (a0 & 1) == 1 {
            let mut r = (a0 & 3) as i8;
            if r == 3 {
                r = -1;
            }
            if (a0 == 3 || a0 == 5) && (a1 & 3) == 2 {
                r = -r;
            }
            w0 = r;
        }
        if (a1 & 1) == 1 {
            let mut r = (a1 & 3) as i8;
            if r == 3 {
                r = -1;
            }
            if (a1 == 3 || a1 == 5) && (a0 & 3) == 2 {
                r = -r;
            }
            w1 = r;
        }
        u0[j] = w0;
        u1[j] = w1;
        if 2 * d0 == 1 + (w0 as i64) {
            d0 = 1 - d0;
        }
        if 2 * d1 == 1 + (w1 as i64) {
            d1 = 1 - d1;
        }
        l0 >>= 1;
        l1 >>= 1;
        j += 1;
    }
    (u0, u1, j)
}

/// Live 2D GLV-2 scalar multiplication via Half-GCD decomposition + Solinas JSF Shamir trick
/// in pure Jacobian coordinates (only 1 final field inversion, zero intermediate inversions!).
pub fn scalar_mul_glv2_shamir(
    e: Curve,
    k: u64,
    pt: Point,
    endo: GlvEndo,
    basis: &GlvBasis,
) -> (Point, OpCount) {
    let mut ops = OpCount::default();
    if k == 0 || pt == Point::Infinity {
        return (Point::Infinity, ops);
    }
    let (k1_s, k2_s) = basis.decompose(k);
    let p1 = if k1_s < 0 { e.neg(pt) } else { pt };
    let phi_p = endo.eval(e, pt, &mut ops);
    let p2 = if k2_s < 0 { e.neg(phi_p) } else { phi_p };
    let u1 = k1_s.unsigned_abs();
    let u2 = k2_s.unsigned_abs();

    // Pure Jacobian P1+P2 and P1-P2 (zero intermediate field inversions!)
    let p1_plus_p2 = e.jac_madd(JacPoint::from_affine(p1), p2, &mut ops);
    let p1_minus_p2 = e.jac_madd(JacPoint::from_affine(p1), e.neg(p2), &mut ops);
    let neg_p1 = e.neg(p1);
    let neg_p2 = e.neg(p2);
    let neg_sum = e.jac_neg(p1_plus_p2);
    let neg_diff = e.jac_neg(p1_minus_p2);

    let (d0, d1, len) = solinas_jsf(u1, u2);
    let mut acc = JacPoint::infinity();
    for i in (0..len).rev() {
        if !acc.is_infinity() {
            acc = e.jac_dbl(acc, &mut ops);
        }
        match (d0[i], d1[i]) {
            (0, 0) => {}
            (1, 0) => acc = e.jac_madd(acc, p1, &mut ops),
            (-1, 0) => acc = e.jac_madd(acc, neg_p1, &mut ops),
            (0, 1) => acc = e.jac_madd(acc, p2, &mut ops),
            (0, -1) => acc = e.jac_madd(acc, neg_p2, &mut ops),
            (1, 1) => acc = e.jac_add(acc, p1_plus_p2, &mut ops),
            (-1, -1) => acc = e.jac_add(acc, neg_sum, &mut ops),
            (1, -1) => acc = e.jac_add(acc, p1_minus_p2, &mut ops),
            (-1, 1) => acc = e.jac_add(acc, neg_diff, &mut ops),
            _ => unreachable!(),
        }
    }
    let out = e.jac_to_affine(acc, &mut ops);
    (out, ops)
}

/// Plain 2D Shamir binary simultaneous scalar mult `a*P + b*Q` from scratch.
/// Uses precomputed `[O, P, Q, P+Q]` (1-time setup per target `(P, Q)`).
pub struct PlainDualComb {
    pub tbl: [Point; 4],
}

impl PlainDualComb {
    pub fn new(e: Curve, p_pt: Point, q_pt: Point) -> Self {
        Self {
            tbl: [Point::Infinity, p_pt, q_pt, e.add_affine(p_pt, q_pt)],
        }
    }

    pub fn eval(&self, e: Curve, a: u64, b: u64) -> (Point, OpCount) {
        let mut ops = OpCount::default();
        let max_v = a | b;
        if max_v == 0 {
            return (Point::Infinity, ops);
        }
        let bits = 64 - max_v.leading_zeros();
        let mut acc = JacPoint::infinity();
        for i in (0..bits).rev() {
            if !acc.is_infinity() {
                acc = e.jac_dbl(acc, &mut ops);
            }
            let idx = (((a >> i) & 1) as usize) | ((((b >> i) & 1) as usize) << 1);
            if idx != 0 {
                acc = e.jac_madd(acc, self.tbl[idx], &mut ops);
            }
        }
        let out = e.jac_to_affine(acc, &mut ops);
        (out, ops)
    }
}

/// Optimal 4D GLV-2 Shamir evaluator for `a*P + b*Q` from scratch:
/// Decomposes `a = a1 + a2*lam`, `b = b1 + b2*lam` (each ~b/2 bits!) and evaluates
/// `a1*P + a2*phi(P) + b1*Q + b2*phi(Q)` with precomputed signed 4D comb `{0, ±1}^4` (all 81 combinations
/// precomputed once per `(P, Q)` -> best possible case for fresh GLV-2 IC sampling!).
pub struct Glv2DualComb4D {
    pub basis: GlvBasis,
    /// Table indexed by (s0+1) + 3*(s1+1) + 9*(s2+1) + 27*(s3+1) for s_j in {-1, 0, 1}.
    pub tbl: [Point; 81],
}

impl Glv2DualComb4D {
    pub fn new(e: Curve, p_pt: Point, q_pt: Point, endo: GlvEndo, basis: GlvBasis) -> Self {
        let mut dummy = OpCount::default();
        let phi_p = endo.eval(e, p_pt, &mut dummy);
        let phi_q = endo.eval(e, q_pt, &mut dummy);
        let bases = [p_pt, phi_p, q_pt, phi_q];
        let mut tbl = [Point::Infinity; 81];
        for s0 in -1i8..=1 {
            for s1 in -1i8..=1 {
                for s2 in -1i8..=1 {
                    for s3 in -1i8..=1 {
                        let idx = ((s0 + 1) as usize)
                            + 3 * ((s1 + 1) as usize)
                            + 9 * ((s2 + 1) as usize)
                            + 27 * ((s3 + 1) as usize);
                        let mut acc = Point::Infinity;
                        for (j, &s) in [s0, s1, s2, s3].iter().enumerate() {
                            if s == 1 {
                                acc = e.add_affine(acc, bases[j]);
                            } else if s == -1 {
                                acc = e.sub_affine(acc, bases[j]);
                            }
                        }
                        tbl[idx] = acc;
                    }
                }
            }
        }
        Self { basis, tbl }
    }

    pub fn eval(&self, e: Curve, a: u64, b: u64) -> (Point, OpCount) {
        let mut ops = OpCount::default();
        let (a1, a2) = self.basis.decompose(a);
        let (b1, b2) = self.basis.decompose(b);
        let sgn = [
            if a1 < 0 { -1i8 } else { 1i8 },
            if a2 < 0 { -1i8 } else { 1i8 },
            if b1 < 0 { -1i8 } else { 1i8 },
            if b2 < 0 { -1i8 } else { 1i8 },
        ];
        let mag = [
            a1.unsigned_abs(),
            a2.unsigned_abs(),
            b1.unsigned_abs(),
            b2.unsigned_abs(),
        ];
        let max_v = mag[0] | mag[1] | mag[2] | mag[3];
        if max_v == 0 {
            return (Point::Infinity, ops);
        }
        let bits = 64 - max_v.leading_zeros();
        let mut acc = JacPoint::infinity();
        for i in (0..bits).rev() {
            if !acc.is_infinity() {
                acc = e.jac_dbl(acc, &mut ops);
            }
            let d0 = if ((mag[0] >> i) & 1) == 1 { sgn[0] } else { 0 };
            let d1 = if ((mag[1] >> i) & 1) == 1 { sgn[1] } else { 0 };
            let d2 = if ((mag[2] >> i) & 1) == 1 { sgn[2] } else { 0 };
            let d3 = if ((mag[3] >> i) & 1) == 1 { sgn[3] } else { 0 };
            let idx = ((d0 + 1) as usize)
                + 3 * ((d1 + 1) as usize)
                + 9 * ((d2 + 1) as usize)
                + 27 * ((d3 + 1) as usize);
            if idx != 40 {
                // 40 = (0,0,0,0)
                acc = e.jac_madd(acc, self.tbl[idx], &mut ops);
            }
        }
        let out = e.jac_to_affine(acc, &mut ops);
        (out, ops)
    }
}
