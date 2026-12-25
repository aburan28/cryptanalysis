#![forbid(unsafe_code)]

use crate::fp::{Fp, OpCounts};

/// Quadratic coefficients A u^2 + B u + C for S_3^{sym}(e_1, e_2, u).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuadCoeffs {
    pub c2: u64, // coefficient of u^2
    pub c1: u64, // coefficient of u
    pub c0: u64, // constant term
}

/// Direct S_3(x1, x2, x3) = (x1 - x2)^2 x3^2 - 2((x1+x2)(x1 x2 + a) + 2b) x3 + (x1 x2 - a)^2 - 4b(x1+x2).
pub fn s3_direct(fp: Fp, a: u64, b: u64, x1: u64, x2: u64, x3: u64, ops: &mut OpCounts) -> u64 {
    let diff = fp.sub(x1, x2, ops);
    let c2 = fp.sqr(diff, ops);
    let s = fp.add(x1, x2, ops);
    let p = fp.mul(x1, x2, ops);
    let p_plus_a = fp.add(p, a, ops);
    let inner = fp.add(fp.mul(s, p_plus_a, ops), fp.add(b, b, ops), ops);
    let two_inner = fp.add(inner, inner, ops);
    let c1 = fp.neg(two_inner);
    let p_minus_a = fp.sub(p, a, ops);
    let p_minus_a_sq = fp.sqr(p_minus_a, ops);
    let two_b = fp.add(b, b, ops);
    let four_b = fp.add(two_b, two_b, ops);
    let c0 = fp.sub(p_minus_a_sq, fp.mul(four_b, s, ops), ops);

    // Horner eval: (c2 * x3 + c1) * x3 + c0
    let t = fp.add(fp.mul(c2, x3, ops), c1, ops);
    fp.add(fp.mul(t, x3, ops), c0, ops)
}

/// Pair-symmetric quadratic coefficients of S_3^{sym}(e1, e2, u) where e1 = x1+x2, e2 = x1*x2.
#[inline]
pub fn s3_pair_sym_coeffs(fp: Fp, a: u64, b: u64, e1: u64, e2: u64, ops: &mut OpCounts) -> QuadCoeffs {
    // c2 = e1^2 - 4 e2
    let e1_sq = fp.sqr(e1, ops);
    let two_e2 = fp.add(e2, e2, ops);
    let four_e2 = fp.add(two_e2, two_e2, ops);
    let c2 = fp.sub(e1_sq, four_e2, ops);

    // c1 = -2 * (e1 * (e2 + a) + 2b)
    let e2_plus_a = fp.add(e2, a, ops);
    let two_b = fp.add(b, b, ops);
    let inner = fp.add(fp.mul(e1, e2_plus_a, ops), two_b, ops);
    let c1 = fp.neg(fp.add(inner, inner, ops));

    // c0 = (e2 - a)^2 - 4 b e1
    let e2_minus_a = fp.sub(e2, a, ops);
    let e2_minus_a_sq = fp.sqr(e2_minus_a, ops);
    let four_b = fp.add(two_b, two_b, ops);
    let c0 = fp.sub(e2_minus_a_sq, fp.mul(four_b, e1, ops), ops);

    QuadCoeffs { c2, c1, c0 }
}

/// Evaluate S_3^{sym}(e1, e2, x3).
pub fn s3_pair_sym_eval(fp: Fp, a: u64, b: u64, e1: u64, e2: u64, x3: u64, ops: &mut OpCounts) -> u64 {
    let q = s3_pair_sym_coeffs(fp, a, b, e1, e2, ops);
    let t = fp.add(fp.mul(q.c2, x3, ops), q.c1, ops);
    fp.add(fp.mul(t, x3, ops), q.c0, ops)
}

/// Full-symmetric S_3^{full}(e1', e2', e3') = (e2' - a)^2 - 4 e1' (e3' + b).
pub fn s3_full_sym_eval(fp: Fp, a: u64, b: u64, x1: u64, x2: u64, x3: u64, ops: &mut OpCounts) -> u64 {
    let e1 = fp.add(fp.add(x1, x2, ops), x3, ops);
    let x12 = fp.mul(x1, x2, ops);
    let x13 = fp.mul(x1, x3, ops);
    let x23 = fp.mul(x2, x3, ops);
    let e2 = fp.add(fp.add(x12, x13, ops), x23, ops);
    let e3 = fp.mul(x12, x3, ops);

    let e2_minus_a = fp.sub(e2, a, ops);
    let lhs = fp.sqr(e2_minus_a, ops);
    let e3_plus_b = fp.add(e3, b, ops);
    let prod = fp.mul(e1, e3_plus_b, ops);
    let two_prod = fp.add(prod, prod, ops);
    let four_prod = fp.add(two_prod, two_prod, ops);
    fp.sub(lhs, four_prod, ops)
}

/// Solve c2 u^2 + c1 u + c0 = 0 over F_p. Returns up to 2 roots.
pub fn solve_quadratic(fp: Fp, q: QuadCoeffs, ops: &mut OpCounts) -> [Option<u64>; 2] {
    if q.c2 == 0 {
        if q.c1 == 0 {
            return [None, None];
        }
        let inv = fp.inv(q.c1, ops).expect("c1 != 0");
        let root = fp.mul(fp.neg(q.c0), inv, ops);
        return [Some(root), None];
    }
    // disc = c1^2 - 4 * c2 * c0
    let c1_sq = fp.sqr(q.c1, ops);
    let c2c0 = fp.mul(q.c2, q.c0, ops);
    let two_c2c0 = fp.add(c2c0, c2c0, ops);
    let four_c2c0 = fp.add(two_c2c0, two_c2c0, ops);
    let disc = fp.sub(c1_sq, four_c2c0, ops);
    let Some(s) = fp.sqrt(disc, ops) else {
        return [None, None];
    };
    let two_c2 = fp.add(q.c2, q.c2, ops);
    let inv_2c2 = fp.inv(two_c2, ops).expect("2*c2 != 0");
    let neg_c1 = fp.neg(q.c1);
    let r1 = fp.mul(fp.add(neg_c1, s, ops), inv_2c2, ops);
    if s == 0 {
        [Some(r1), None]
    } else {
        let r2 = fp.mul(fp.sub(neg_c1, s, ops), inv_2c2, ops);
        [Some(r1), Some(r2)]
    }
}

/// Exact Sylvester resultant of two quadratics f(u) = f.c2 u^2 + f.c1 u + f.c0
/// and g(u) = g.c2 u^2 + g.c1 u + g.c0 via the Bezout 2x2 determinant formula:
///   Res(f, g) = (a1 c2 - a2 c1)^2 - (a1 b2 - a2 b1)(b1 c2 - b2 c1)
#[inline]
pub fn sylvester_res_quad(fp: Fp, f: QuadCoeffs, g: QuadCoeffs, ops: &mut OpCounts) -> u64 {
    let m0 = fp.sub(fp.mul(f.c2, g.c0, ops), fp.mul(g.c2, f.c0, ops), ops);
    let m1 = fp.sub(fp.mul(f.c2, g.c1, ops), fp.mul(g.c2, f.c1, ops), ops);
    let m2 = fp.sub(fp.mul(f.c1, g.c0, ops), fp.mul(g.c1, f.c0, ops), ops);
    fp.sub(fp.sqr(m0, ops), fp.mul(m1, m2, ops), ops)
}

/// Exact 4x4 Sylvester matrix determinant over F_p computed by Gaussian elimination.
pub fn sylvester_det4x4(fp: Fp, f: QuadCoeffs, g: QuadCoeffs) -> u64 {
    let mut m = [
        [f.c2, f.c1, f.c0, 0],
        [0, f.c2, f.c1, f.c0],
        [g.c2, g.c1, g.c0, 0],
        [0, g.c2, g.c1, g.c0],
    ];
    let mut det = 1u64;
    for col in 0..4 {
        let mut pivot = col;
        while pivot < 4 && m[pivot][col] == 0 {
            pivot += 1;
        }
        if pivot == 4 {
            return 0;
        }
        if pivot != col {
            m.swap(pivot, col);
            det = fp.neg(det);
        }
        let piv = m[col][col];
        det = fp.mul_raw(det, piv);
        let inv_piv = fp.inv_raw(piv);
        for row in (col + 1)..4 {
            let factor = fp.mul_raw(m[row][col], inv_piv);
            if factor == 0 {
                continue;
            }
            #[allow(clippy::needless_range_loop)]
            for c in col..4 {
                let sub_val = fp.mul_raw(factor, m[col][c]);
                m[row][c] = fp.sub_raw(m[row][c], sub_val);
            }
        }
    }
    det
}
