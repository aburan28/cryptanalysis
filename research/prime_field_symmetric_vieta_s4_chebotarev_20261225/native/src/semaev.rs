#![forbid(unsafe_code)]

use crate::ec::Curve;
use crate::fp::{fp_add, fp_from_i64, fp_mul, fp_sub};

/// Exact 51-term S_4(E_1, E_2, E_3, E_4) polynomial derived symbolically from
/// Res_u(S_3(x_1, x_2, u), S_3(x_3, x_4, u)).
/// Total degree 4 in (E_1, E_2, E_3, E_4) vs total degree 12 (540 monomials) in (x_1,x_2,x_3,x_4).
/// Tuple layout: (coeff, pow_A, pow_B, pow_E1, pow_E2, pow_E3, pow_E4).
pub const S4_E_TERMS: [(i64, u8, u8, u8, u8, u8, u8); 51] = [
    (-64, 0, 0, 0, 0, 0, 3),
    (1, 0, 0, 0, 0, 4, 0),
    (-8, 0, 0, 0, 1, 2, 1),
    (16, 0, 0, 0, 2, 0, 2),
    (-24, 0, 1, 0, 0, 3, 0),
    (32, 0, 1, 0, 1, 1, 1),
    (-192, 0, 1, 1, 0, 0, 2),
    (-8, 0, 1, 1, 1, 2, 0),
    (32, 0, 1, 1, 2, 0, 1),
    (192, 0, 2, 0, 0, 2, 0),
    (256, 0, 2, 0, 1, 0, 1),
    (-64, 0, 2, 0, 3, 0, 0),
    (32, 0, 2, 1, 1, 1, 0),
    (-192, 0, 2, 2, 0, 0, 1),
    (16, 0, 2, 2, 2, 0, 0),
    (-512, 0, 3, 0, 0, 1, 0),
    (256, 0, 3, 1, 1, 0, 0),
    (-64, 0, 3, 3, 0, 0, 0),
    (-32, 1, 0, 0, 0, 2, 1),
    (-4, 1, 0, 1, 0, 3, 0),
    (16, 1, 0, 1, 1, 1, 1),
    (320, 1, 1, 0, 0, 1, 1),
    (-64, 1, 1, 0, 2, 1, 0),
    (40, 1, 1, 1, 0, 2, 0),
    (-32, 1, 1, 1, 1, 0, 1),
    (16, 1, 1, 2, 1, 1, 0),
    (-512, 1, 2, 0, 0, 0, 1),
    (128, 1, 2, 0, 2, 0, 0),
    (-64, 1, 2, 1, 0, 1, 0),
    (-32, 1, 2, 2, 1, 0, 0),
    (128, 2, 0, 0, 0, 0, 2),
    (-8, 2, 0, 0, 1, 2, 0),
    (-32, 2, 0, 0, 2, 0, 1),
    (64, 2, 0, 1, 0, 1, 1),
    (6, 2, 0, 2, 0, 2, 0),
    (-8, 2, 0, 2, 1, 0, 1),
    (-32, 2, 1, 0, 1, 1, 0),
    (-64, 2, 1, 1, 0, 0, 1),
    (32, 2, 1, 1, 2, 0, 0),
    (-8, 2, 1, 2, 0, 1, 0),
    (-8, 2, 1, 3, 1, 0, 0),
    (16, 3, 0, 1, 1, 1, 0),
    (-32, 3, 0, 2, 0, 0, 1),
    (-4, 3, 0, 3, 0, 1, 0),
    (-64, 3, 1, 0, 0, 1, 0),
    (32, 3, 1, 1, 1, 0, 0),
    (-8, 3, 1, 3, 0, 0, 0),
    (-64, 4, 0, 0, 0, 0, 1),
    (16, 4, 0, 0, 2, 0, 0),
    (-8, 4, 0, 2, 1, 0, 0),
    (1, 4, 0, 4, 0, 0, 0),
];

/// Elementary symmetric polynomials (e1, e2, e3) of (x1, x2, x3) mod p.
pub fn elem_sym3(x1: u64, x2: u64, x3: u64, p: u64, fmul: &mut u64) -> (u64, u64, u64) {
    let e1 = fp_add(fp_add(x1, x2, p), x3, p);
    let x1x2 = fp_mul(x1, x2, p);
    let e2 = fp_add(x1x2, fp_mul(fp_add(x1, x2, p), x3, p), p);
    let e3 = fp_mul(x1x2, x3, p);
    *fmul += 3;
    (e1, e2, e3)
}

/// Elementary symmetric S_3(e1, e2, e3) = (e2 - A)^2 - 4 * e1 * (e3 + B) mod p.
pub fn s3_sym(curve: &Curve, e1: u64, e2: u64, e3: u64, fmul: &mut u64) -> u64 {
    let p = curve.p;
    let d = fp_sub(e2, curve.a, p);
    let d2 = fp_mul(d, d, p);
    let rhs = fp_mul(fp_mul(4 % p, e1, p), fp_add(e3, curve.b, p), p);
    *fmul += 3;
    fp_sub(d2, rhs, p)
}

/// Coefficients [c0, c1, c2] of S_3(x1, x2, u) = c2*u^2 + c1*u + c0 in u.
pub fn s3_in_u(curve: &Curve, x1: u64, x2: u64, fmul: &mut u64) -> [u64; 3] {
    let p = curve.p;
    let s1 = fp_add(x1, x2, p);
    let s2 = fp_mul(x1, x2, p);
    let diff = fp_sub(x1, x2, p);
    let c2 = fp_mul(diff, diff, p);
    let inner = fp_add(fp_mul(s1, fp_add(s2, curve.a, p), p), fp_add(curve.b, curve.b, p), p);
    let c1 = fp_sub(0, fp_add(inner, inner, p), p);
    let d0 = fp_sub(s2, curve.a, p);
    let c0 = fp_sub(fp_mul(d0, d0, p), fp_mul(4 % p, fp_mul(curve.b, s1, p), p), p);
    *fmul += 6;
    [c0, c1, c2]
}

/// Exact 4x4 determinant mod p (used for direct Sylvester resultant Res_u(S_3(x1,x2,u), S_3(x3,x4,u))).
fn det4_mod(m: [[u64; 4]; 4], p: u64, fmul: &mut u64) -> u64 {
    let det3 = |a: [[u64; 3]; 3], fm: &mut u64| -> u64 {
        let t0 = fp_mul(
            a[0][0],
            fp_sub(fp_mul(a[1][1], a[2][2], p), fp_mul(a[1][2], a[2][1], p), p),
            p,
        );
        let t1 = fp_mul(
            a[0][1],
            fp_sub(fp_mul(a[1][0], a[2][2], p), fp_mul(a[1][2], a[2][0], p), p),
            p,
        );
        let t2 = fp_mul(
            a[0][2],
            fp_sub(fp_mul(a[1][0], a[2][1], p), fp_mul(a[1][1], a[2][0], p), p),
            p,
        );
        *fm += 9;
        fp_add(fp_sub(t0, t1, p), t2, p)
    };
    let mut acc = 0u64;
    for col in 0..4 {
        let mut sub = [[0u64; 3]; 3];
        for r in 1..4 {
            let mut cc = 0;
            for (c, &val) in m[r].iter().enumerate() {
                if c == col {
                    continue;
                }
                sub[r - 1][cc] = val;
                cc += 1;
            }
        }
        let term = fp_mul(m[0][col], det3(sub, fmul), p);
        *fmul += 1;
        if col % 2 == 0 {
            acc = fp_add(acc, term, p);
        } else {
            acc = fp_sub(acc, term, p);
        }
    }
    acc
}

/// Direct Sylvester 4x4 resultant Res_u(S_3(x1, x2, u), S_3(x3, x4, u)) mod p.
pub fn s4_sylvester_resultant(
    curve: &Curve,
    x1: u64,
    x2: u64,
    x3: u64,
    x4: u64,
    fmul: &mut u64,
) -> u64 {
    let f = s3_in_u(curve, x1, x2, fmul);
    let g = s3_in_u(curve, x3, x4, fmul);
    // Sylvester matrix of two quadratics f[2]u^2 + f[1]u + f[0] and g[2]u^2 + g[1]u + g[0]
    let mat = [
        [f[2], f[1], f[0], 0],
        [0, f[2], f[1], f[0]],
        [g[2], g[1], g[0], 0],
        [0, g[2], g[1], g[0]],
    ];
    det4_mod(mat, curve.p, fmul)
}

/// Evaluate exact 51-term S_4(E_1, E_2, E_3, E_4) mod p.
pub fn s4_from_big_elem_sym(
    curve: &Curve,
    big_e1: u64,
    big_e2: u64,
    big_e3: u64,
    big_e4: u64,
    fmul: &mut u64,
) -> u64 {
    let p = curve.p;
    let mut ap = [1u64; 5];
    let mut bp = [1u64; 4];
    let mut e1p = [1u64; 5];
    let mut e2p = [1u64; 4];
    let mut e3p = [1u64; 5];
    let mut e4p = [1u64; 4];
    for i in 1..5 {
        ap[i] = fp_mul(ap[i - 1], curve.a, p);
        e1p[i] = fp_mul(e1p[i - 1], big_e1, p);
        e3p[i] = fp_mul(e3p[i - 1], big_e3, p);
        *fmul += 3;
    }
    for i in 1..4 {
        bp[i] = fp_mul(bp[i - 1], curve.b, p);
        e2p[i] = fp_mul(e2p[i - 1], big_e2, p);
        e4p[i] = fp_mul(e4p[i - 1], big_e4, p);
        *fmul += 3;
    }
    let mut acc = 0u64;
    for &(coeff, ia, ib, i1, i2, i3, i4) in &S4_E_TERMS {
        let mut t = fp_from_i64(coeff, p);
        if ia > 0 {
            t = fp_mul(t, ap[ia as usize], p);
            *fmul += 1;
        }
        if ib > 0 {
            t = fp_mul(t, bp[ib as usize], p);
            *fmul += 1;
        }
        if i1 > 0 {
            t = fp_mul(t, e1p[i1 as usize], p);
            *fmul += 1;
        }
        if i2 > 0 {
            t = fp_mul(t, e2p[i2 as usize], p);
            *fmul += 1;
        }
        if i3 > 0 {
            t = fp_mul(t, e3p[i3 as usize], p);
            *fmul += 1;
        }
        if i4 > 0 {
            t = fp_mul(t, e4p[i4 as usize], p);
            *fmul += 1;
        }
        acc = fp_add(acc, t, p);
    }
    acc
}

/// Evaluate S_4^{sym}(e_1, e_2, e_3, x_Q) via E_1=e_1+x_Q, E_2=e_2+e_1*x_Q, E_3=e_3+e_2*x_Q, E_4=e_3*x_Q.
pub fn s4_sym_eval(
    curve: &Curve,
    e1: u64,
    e2: u64,
    e3: u64,
    xq: u64,
    fmul: &mut u64,
) -> u64 {
    let p = curve.p;
    let big_e1 = fp_add(e1, xq, p);
    let big_e2 = fp_add(e2, fp_mul(e1, xq, p), p);
    let big_e3 = fp_add(e3, fp_mul(e2, xq, p), p);
    let big_e4 = fp_mul(e3, xq, p);
    *fmul += 3;
    s4_from_big_elem_sym(curve, big_e1, big_e2, big_e3, big_e4, fmul)
}

/// Build the exact monic quartic polynomial in e_3:
///   S_4^{sym}(e_1, e_2, e_3, x_Q) = c[0] + c[1]*e_3 + c[2]*e_3^2 + c[3]*e_3^3 + c[4]*e_3^4
/// with c[4] == 1 mod p.
pub fn s4_sym_quartic_in_e3(
    curve: &Curve,
    e1: u64,
    e2: u64,
    xq: u64,
    fmul: &mut u64,
) -> [u64; 5] {
    let p = curve.p;
    let big_e1 = fp_add(e1, xq, p);
    let big_e2 = fp_add(e2, fp_mul(e1, xq, p), p);
    let d3 = fp_mul(e2, xq, p); // E_3 = e_3 + d3
    *fmul += 2;

    let mut ap = [1u64; 5];
    let mut bp = [1u64; 4];
    let mut e1p = [1u64; 5];
    let mut e2p = [1u64; 4];
    let mut xqp = [1u64; 4];
    for i in 1..5 {
        ap[i] = fp_mul(ap[i - 1], curve.a, p);
        e1p[i] = fp_mul(e1p[i - 1], big_e1, p);
        *fmul += 2;
    }
    for i in 1..4 {
        bp[i] = fp_mul(bp[i - 1], curve.b, p);
        e2p[i] = fp_mul(e2p[i - 1], big_e2, p);
        xqp[i] = fp_mul(xqp[i - 1], xq, p);
        *fmul += 3;
    }

    // Powers of (e_3 + d3)^k for k = 0..=4 in ascending degree of e_3
    let d3_2 = fp_mul(d3, d3, p);
    let d3_3 = fp_mul(d3_2, d3, p);
    let d3_4 = fp_mul(d3_3, d3, p);
    *fmul += 3;
    let e3_basis: [[u64; 5]; 5] = [
        [1, 0, 0, 0, 0],
        [d3, 1, 0, 0, 0],
        [d3_2, fp_add(d3, d3, p), 1, 0, 0],
        [
            d3_3,
            fp_mul(3 % p, d3_2, p),
            fp_mul(3 % p, d3, p),
            1,
            0,
        ],
        [
            d3_4,
            fp_mul(4 % p, d3_3, p),
            fp_mul(6 % p, d3_2, p),
            fp_mul(4 % p, d3, p),
            1,
        ],
    ];
    *fmul += 5;

    let mut poly = [0u64; 5];
    for &(coeff, ia, ib, i1, i2, i3, i4) in &S4_E_TERMS {
        let mut s = fp_from_i64(coeff, p);
        if ia > 0 {
            s = fp_mul(s, ap[ia as usize], p);
            *fmul += 1;
        }
        if ib > 0 {
            s = fp_mul(s, bp[ib as usize], p);
            *fmul += 1;
        }
        if i1 > 0 {
            s = fp_mul(s, e1p[i1 as usize], p);
            *fmul += 1;
        }
        if i2 > 0 {
            s = fp_mul(s, e2p[i2 as usize], p);
            *fmul += 1;
        }
        if i4 > 0 {
            s = fp_mul(s, xqp[i4 as usize], p);
            *fmul += 1;
        }
        let shift = i4 as usize;
        let row = &e3_basis[i3 as usize];
        for (k, &bk) in row.iter().enumerate() {
            if bk != 0 && k + shift < 5 {
                let prod = fp_mul(s, bk, p);
                *fmul += 1;
                poly[k + shift] = fp_add(poly[k + shift], prod, p);
            }
        }
    }
    poly
}
