//! Exact Semaev summation polynomials S_3 and S_4 over F_p, 3x3 matrix M_3(x_R),
//! 5x5x5 symmetric Sylvester-resultant 3-tensor T_4(x_R), mode-1 flattening rank,
//! and 35-monomial elementary-symmetric basis conversion & apolarity rank.

use crate::fp::{CounterField, det3x3, fp_add, fp_inv, fp_mul, fp_neg, fp_sub, rref_rank};

pub type Mat3 = [[u64; 3]; 3];
pub type BivPoly5 = [[u64; 5]; 5];
pub type Tensor5 = [[[u64; 5]; 5]; 5];

/// Uncharged exact evaluation of `S_3(x_1, x_2, x_3)` over `F_p`.
pub fn eval_s3_uncharged(a: u64, b: u64, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let dx = fp_sub(x1, x2, p);
    let dx2 = fp_mul(dx, dx, p);
    let x3_2 = fp_mul(x3, x3, p);
    let term2 = fp_mul(dx2, x3_2, p);

    let s = fp_add(x1, x2, p);
    let prod = fp_mul(x1, x2, p);
    let inner = fp_add(fp_mul(s, fp_add(prod, a, p), p), fp_mul(2, b, p), p);
    let term1 = fp_mul(fp_mul(2, inner, p), x3, p);

    let pm = fp_sub(prod, a, p);
    let term0 = fp_sub(fp_mul(pm, pm, p), fp_mul(fp_mul(4 % p, b, p), s, p), p);

    fp_add(fp_sub(term2, term1, p), term0, p)
}

/// Counted exact evaluation of `S_3(x_1, x_2, x_3)` charging `CounterField`.
pub fn eval_s3_counted(cf: &mut CounterField, a: u64, b: u64, x1: u64, x2: u64, x3: u64) -> u64 {
    let dx = cf.sub(x1, x2);
    let dx2 = cf.mul(dx, dx);
    let x3_2 = cf.mul(x3, x3);
    let term2 = cf.mul(dx2, x3_2);

    let s = cf.add(x1, x2);
    let prod = cf.mul(x1, x2);
    let prod_plus_a = cf.add(prod, a);
    let sp = cf.mul(s, prod_plus_a);
    let two_b = cf.add(b, b);
    let inner = cf.add(sp, two_b);
    let two_inner = cf.add(inner, inner);
    let term1 = cf.mul(two_inner, x3);

    let pm = cf.sub(prod, a);
    let pm2 = cf.mul(pm, pm);
    let four_b = cf.add(two_b, two_b);
    let four_b_s = cf.mul(four_b, s);
    let term0 = cf.sub(pm2, four_b_s);

    let diff = cf.sub(term2, term1);
    cf.add(diff, term0)
}

/// Construct the `3 x 3` symmetric bilinear coefficient matrix `M_3(x_R)` such that
/// `S_3(x_1, x_2, x_R) = sum_{i,j=0}^2 M_3(x_R)[i][j] x_1^i x_2^j`.
pub fn build_m3_uncharged(a: u64, b: u64, xr: u64, p: u64) -> Mat3 {
    let xr2 = fp_mul(xr, xr, p);
    let a2 = fp_mul(a, a, p);
    let four_b = fp_mul(4 % p, b, p);
    let m00 = fp_sub(a2, fp_mul(four_b, xr, p), p);
    let m01 = fp_neg(fp_add(fp_mul(fp_mul(2, a, p), xr, p), four_b, p), p);
    let m02 = xr2;
    let m11 = fp_neg(fp_add(fp_mul(2, xr2, p), fp_mul(2, a, p), p), p);
    let m12 = fp_neg(fp_mul(2, xr, p), p);
    [
        [m00, m01, m02],
        [m01, m11, m12],
        [m02, m12, 1],
    ]
}

/// Closed-form primitive 4-division polynomial:
/// `det M_3(x_R) = 2(x_R^6 + 5 A x_R^4 + 20 B x_R^3 - 5 A^2 x_R^2 - 4 A B x_R - A^3 - 8 B^2)`.
pub fn primitive_psi4(a: u64, b: u64, xr: u64, p: u64) -> u64 {
    let x2 = fp_mul(xr, xr, p);
    let x3 = fp_mul(x2, xr, p);
    let x4 = fp_mul(x2, x2, p);
    let x6 = fp_mul(x3, x3, p);
    let a2 = fp_mul(a, a, p);
    let a3 = fp_mul(a2, a, p);
    let b2 = fp_mul(b, b, p);

    let mut acc = x6;
    acc = fp_add(acc, fp_mul(fp_mul(5 % p, a, p), x4, p), p);
    acc = fp_add(acc, fp_mul(fp_mul(20 % p, b, p), x3, p), p);
    acc = fp_sub(acc, fp_mul(fp_mul(5 % p, a2, p), x2, p), p);
    acc = fp_sub(acc, fp_mul(fp_mul(fp_mul(4 % p, a, p), b, p), xr, p), p);
    acc = fp_sub(acc, a3, p);
    acc = fp_sub(acc, fp_mul(8 % p, b2, p), p);
    fp_mul(2, acc, p)
}

pub fn m3_rank(m: &Mat3, p: u64) -> usize {
    let rows: Vec<Vec<u64>> = m.iter().map(|r| r.to_vec()).collect();
    rref_rank(&rows, 3, p)
}

pub fn m3_det(m: &Mat3, p: u64) -> u64 {
    det3x3(m, p)
}

// --- Bivariate polynomial helpers (degree <= 4 in x1, x2) for Sylvester resultant ---

fn biv_zero() -> BivPoly5 {
    [[0u64; 5]; 5]
}

fn biv_sub(u: &BivPoly5, v: &BivPoly5, p: u64) -> BivPoly5 {
    let mut out = biv_zero();
    for i in 0..5 {
        for j in 0..5 {
            out[i][j] = fp_sub(u[i][j], v[i][j], p);
        }
    }
    out
}

fn biv_add(u: &BivPoly5, v: &BivPoly5, p: u64) -> BivPoly5 {
    let mut out = biv_zero();
    for i in 0..5 {
        for j in 0..5 {
            out[i][j] = fp_add(u[i][j], v[i][j], p);
        }
    }
    out
}

fn biv_mul_trunc5(u: &BivPoly5, deg_u: usize, v: &BivPoly5, deg_v: usize, p: u64) -> BivPoly5 {
    debug_assert!(deg_u + deg_v <= 4);
    let mut out = biv_zero();
    for i1 in 0..=deg_u {
        for j1 in 0..=deg_u {
            let c1 = u[i1][j1];
            if c1 == 0 {
                continue;
            }
            for i2 in 0..=deg_v {
                for j2 in 0..=deg_v {
                    let c2 = v[i2][j2];
                    if c2 != 0 {
                        out[i1 + i2][j1 + j2] =
                            fp_add(out[i1 + i2][j1 + j2], fp_mul(c1, c2, p), p);
                    }
                }
            }
        }
    }
    out
}

fn s3_z_coeffs_biv(a: u64, b: u64, p: u64) -> [BivPoly5; 3] {
    // S_3(x_1, x_2, z) = A_2(x_1, x_2) z^2 + A_1(x_1, x_2) z + A_0(x_1, x_2), each bidegree <= (2, 2).
    let mut a2 = biv_zero();
    // (x1 - x2)^2 = x1^2 - 2 x1 x2 + x2^2
    a2[2][0] = 1;
    a2[1][1] = fp_neg(2, p);
    a2[0][2] = 1;

    let mut a1 = biv_zero();
    // -2((x1 + x2)(x1 x2 + A) + 2 B) = -2 x1^2 x2 - 2 x1 x2^2 - 2 A x1 - 2 A x2 - 4 B
    let neg2 = fp_neg(2, p);
    let neg2a = fp_neg(fp_mul(2, a, p), p);
    let neg4b = fp_neg(fp_mul(4 % p, b, p), p);
    a1[2][1] = neg2;
    a1[1][2] = neg2;
    a1[1][0] = neg2a;
    a1[0][1] = neg2a;
    a1[0][0] = neg4b;

    let mut a0 = biv_zero();
    // (x1 x2 - A)^2 - 4 B (x1 + x2) = x1^2 x2^2 - 2 A x1 x2 + A^2 - 4 B x1 - 4 B x2
    a0[2][2] = 1;
    a0[1][1] = neg2a;
    a0[0][0] = fp_mul(a, a, p);
    a0[1][0] = neg4b;
    a0[0][1] = neg4b;

    [a0, a1, a2]
}

fn s3_z_coeffs_uni_x3(a: u64, b: u64, xr: u64, p: u64) -> [[u64; 3]; 3] {
    // S_3(x_3, x_R, z) = B_2(x_3) z^2 + B_1(x_3) z + B_0(x_3), each degree <= 2 in x_3.
    // By symmetry S_3(x_3, x_R, z) = sum_{k=0}^2 (sum_{r=0}^2 M_3(x_R)[k][r] z^r) x_3^k!
    let m3 = build_m3_uncharged(a, b, xr, p);
    // b_z[r][k] = coefficient of z^r * x_3^k = m3[k][r]
    let mut bz = [[0u64; 3]; 3];
    for r in 0..3 {
        for k in 0..3 {
            bz[r][k] = m3[k][r];
        }
    }
    bz
}

fn uni_mul_deg2(u: &[u64; 3], v: &[u64; 3], p: u64) -> [u64; 5] {
    let mut out = [0u64; 5];
    for (i, &ui) in u.iter().enumerate() {
        if ui == 0 {
            continue;
        }
        for (j, &vj) in v.iter().enumerate() {
            if vj != 0 {
                out[i + j] = fp_add(out[i + j], fp_mul(ui, vj, p), p);
            }
        }
    }
    out
}

/// Exact construction of the `5 x 5 x 5` symmetric 3-tensor `T_4(x_R)` representing
/// `S_4(x_1, x_2, x_3, x_R) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_R, z))`.
/// Uses the exact `4 x 4` Sylvester-Bezout identity
/// `Res_z(A, B) = (A_2 B_0 - A_0 B_2)^2 - (A_2 B_1 - A_1 B_2)(A_1 B_0 - A_0 B_1)`.
pub fn build_t4_uncharged(a: u64, b: u64, xr: u64, p: u64) -> Tensor5 {
    let [a0, a1, a2] = s3_z_coeffs_biv(a, b, p);
    let [b0, b1, b2] = s3_z_coeffs_uni_x3(a, b, xr, p);

    // Pairwise products in (x_1, x_2), each bidegree <= (4, 4):
    let a2_a2 = biv_mul_trunc5(&a2, 2, &a2, 2, p);
    let a2_a0 = biv_mul_trunc5(&a2, 2, &a0, 2, p);
    let a0_a0 = biv_mul_trunc5(&a0, 2, &a0, 2, p);
    let a2_a1 = biv_mul_trunc5(&a2, 2, &a1, 2, p);
    let a1_a1 = biv_mul_trunc5(&a1, 2, &a1, 2, p);
    let a1_a0 = biv_mul_trunc5(&a1, 2, &a0, 2, p);

    // Pairwise products in x_3, each degree <= 4:
    let b0_b0 = uni_mul_deg2(&b0, &b0, p);
    let b0_b2 = uni_mul_deg2(&b0, &b2, p);
    let b2_b2 = uni_mul_deg2(&b2, &b2, p);
    let b1_b0 = uni_mul_deg2(&b1, &b0, p);
    let b1_b1 = uni_mul_deg2(&b1, &b1, p);
    let b1_b2 = uni_mul_deg2(&b1, &b2, p);

    // Expand (A2 B0 - A0 B2)^2 - (A2 B1 - A1 B2)(A1 B0 - A0 B1):
    // = A2^2 B0^2 - 2 A2 A0 B0 B2 + A0^2 B2^2
    //   - A2 A1 B1 B0 + A2 A0 B1^2 + A1^2 B2 B0 - A1 A0 B2 B1
    // = A2^2 * B0^2 + A2 A0 * (B1^2 - 2 B0 B2) + A0^2 * B2^2
    //   - A2 A1 * (B1 B0) + A1^2 * (B2 B0) - A1 A0 * (B2 B1).
    let mut c_a2a0 = [0u64; 5];
    for k in 0..5 {
        c_a2a0[k] = fp_sub(b1_b1[k], fp_mul(2, b0_b2[k], p), p);
    }

    let mut t4 = [[[0u64; 5]; 5]; 5];
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                let mut v = fp_mul(a2_a2[i][j], b0_b0[k], p);
                v = fp_add(v, fp_mul(a2_a0[i][j], c_a2a0[k], p), p);
                v = fp_add(v, fp_mul(a0_a0[i][j], b2_b2[k], p), p);
                v = fp_sub(v, fp_mul(a2_a1[i][j], b1_b0[k], p), p);
                v = fp_add(v, fp_mul(a1_a1[i][j], b0_b2[k], p), p);
                v = fp_sub(v, fp_mul(a1_a0[i][j], b1_b2[k], p), p);
                t4[i][j][k] = v;
            }
        }
    }
    t4
}

/// Independent `4 x 4` Sylvester determinant via all `24` Leibniz permutations
/// `[A2, A1, A0, 0; 0, A2, A1, A0; B2, B1, B0, 0; 0, B2, B1, B0]` for unit-test cross-checking.
pub fn build_t4_sylvester_leibniz(a: u64, b: u64, xr: u64, p: u64) -> Tensor5 {
    let [a0, a1, a2] = s3_z_coeffs_biv(a, b, p);
    let [b0, b1, b2] = s3_z_coeffs_uni_x3(a, b, xr, p);
    let zero_biv = biv_zero();
    let row0 = [&a2, &a1, &a0, &zero_biv];
    let row1 = [&zero_biv, &a2, &a1, &a0];
    let zero_uni = [0u64; 3];
    let row2 = [b2, b1, b0, zero_uni];
    let row3 = [zero_uni, b2, b1, b0];

    const PERMS: [([usize; 4], bool); 24] = [
        ([0, 1, 2, 3], false),
        ([0, 1, 3, 2], true),
        ([0, 2, 1, 3], true),
        ([0, 2, 3, 1], false),
        ([0, 3, 1, 2], false),
        ([0, 3, 2, 1], true),
        ([1, 0, 2, 3], true),
        ([1, 0, 3, 2], false),
        ([1, 2, 0, 3], false),
        ([1, 2, 3, 0], true),
        ([1, 3, 0, 2], true),
        ([1, 3, 2, 0], false),
        ([2, 0, 1, 3], false),
        ([2, 0, 3, 1], true),
        ([2, 1, 0, 3], true),
        ([2, 1, 3, 0], false),
        ([2, 3, 0, 1], false),
        ([2, 3, 1, 0], true),
        ([3, 0, 1, 2], true),
        ([3, 0, 2, 1], false),
        ([3, 1, 0, 2], false),
        ([3, 1, 2, 0], true),
        ([3, 2, 0, 1], true),
        ([3, 2, 1, 0], false),
    ];

    let mut t4 = [[[0u64; 5]; 5]; 5];
    for &(perm, odd) in &PERMS {
        let biv_prod = biv_mul_trunc5(row0[perm[0]], 2, row1[perm[1]], 2, p);
        let uni_prod = uni_mul_deg2(&row2[perm[2]], &row3[perm[3]], p);
        for i in 0..5 {
            for j in 0..5 {
                let bp = biv_prod[i][j];
                if bp == 0 {
                    continue;
                }
                for (k, &up) in uni_prod.iter().enumerate() {
                    if up == 0 {
                        continue;
                    }
                    let term = fp_mul(bp, up, p);
                    t4[i][j][k] = if odd {
                        fp_sub(t4[i][j][k], term, p)
                    } else {
                        fp_add(t4[i][j][k], term, p)
                    };
                }
            }
        }
    }
    let _ = (biv_add, biv_sub);
    t4
}

pub fn eval_t4_uncharged(t4: &Tensor5, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let mut p1 = [1u64; 5];
    let mut p2 = [1u64; 5];
    let mut p3 = [1u64; 5];
    for d in 1..5 {
        p1[d] = fp_mul(p1[d - 1], x1, p);
        p2[d] = fp_mul(p2[d - 1], x2, p);
        p3[d] = fp_mul(p3[d - 1], x3, p);
    }
    let mut acc = 0u64;
    for (i, plane) in t4.iter().enumerate() {
        for (j, row) in plane.iter().enumerate() {
            let p12 = fp_mul(p1[i], p2[j], p);
            for (k, &c) in row.iter().enumerate() {
                if c != 0 {
                    acc = fp_add(acc, fp_mul(c, fp_mul(p12, p3[k], p), p), p);
                }
            }
        }
    }
    acc
}

/// Counted evaluation of `S_4(x_1, x_2, x_3, x_R) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_R, z))`
/// via the Bezout resultant of the two quadratic polynomials in `z`.
pub fn eval_s4_bezout_counted(
    cf: &mut CounterField,
    a: u64,
    b: u64,
    x1: u64,
    x2: u64,
    x3: u64,
    xr: u64,
) -> u64 {
    let [a0, a1, a2] = s3_quad_coeffs_counted(cf, a, b, x1, x2);
    let [b0, b1, b2] = s3_quad_coeffs_counted(cf, a, b, x3, xr);
    bezout_res2_counted(cf, a0, a1, a2, b0, b1, b2)
}

#[inline]
pub fn s3_quad_coeffs_counted(
    cf: &mut CounterField,
    a: u64,
    b: u64,
    u: u64,
    v: u64,
) -> [u64; 3] {
    let du = cf.sub(u, v);
    let c2 = cf.mul(du, du);

    let s = cf.add(u, v);
    let prod = cf.mul(u, v);
    let prod_plus_a = cf.add(prod, a);
    let sp = cf.mul(s, prod_plus_a);
    let two_b = cf.add(b, b);
    let inner = cf.add(sp, two_b);
    let two_inner = cf.add(inner, inner);
    let c1 = cf.neg(two_inner);

    let pm = cf.sub(prod, a);
    let pm2 = cf.mul(pm, pm);
    let four_b = cf.add(two_b, two_b);
    let four_b_s = cf.mul(four_b, s);
    let c0 = cf.sub(pm2, four_b_s);
    [c0, c1, c2]
}

#[inline]
pub fn bezout_res2_counted(
    cf: &mut CounterField,
    a0: u64,
    a1: u64,
    a2: u64,
    b0: u64,
    b1: u64,
    b2: u64,
) -> u64 {
    let t1 = cf.mul(a2, b0);
    let t2 = cf.mul(a0, b2);
    let d20 = cf.sub(t1, t2);
    let d20_sq = cf.mul(d20, d20);

    let u1 = cf.mul(a2, b1);
    let u2 = cf.mul(a1, b2);
    let d21 = cf.sub(u1, u2);

    let v1 = cf.mul(a1, b0);
    let v2 = cf.mul(a0, b1);
    let d10 = cf.sub(v1, v2);

    let cross = cf.mul(d21, d10);
    cf.sub(d20_sq, cross)
}

/// Check `100%` `S_3`-permutation symmetry of `T_4(x_R)` across all `125` entries.
#[allow(clippy::needless_range_loop)]
pub fn is_t4_fully_symmetric(t4: &Tensor5) -> bool {
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                let v = t4[i][j][k];
                if t4[j][i][k] != v
                    || t4[i][k][j] != v
                    || t4[k][j][i] != v
                    || t4[j][k][i] != v
                    || t4[k][i][j] != v
                {
                    return false;
                }
            }
        }
    }
    true
}

/// Mode-1 flattening `F_1(T_4)` (`5 x 25` matrix over `F_p`) and its exact RREF rank.
pub fn t4_mode1_flattening(t4: &Tensor5) -> Vec<Vec<u64>> {
    let mut rows = Vec::with_capacity(5);
    for row_tensor in t4 {
        let mut r = Vec::with_capacity(25);
        for col_slice in row_tensor {
            r.extend_from_slice(col_slice);
        }
        rows.push(r);
    }
    rows
}

pub fn t4_mode1_rank(t4: &Tensor5, p: u64) -> usize {
    let rows = t4_mode1_flattening(t4);
    rref_rank(&rows, 25, p)
}

// --- 35-element elementary-symmetric basis {e1^a e2^b e3^c : a + b + c <= 4} ---

#[derive(Clone, Debug)]
pub struct EsymBasis35 {
    pub exps: Vec<(usize, usize, usize)>,
    pub tensors: Vec<Tensor5>,
}

impl EsymBasis35 {
    pub fn build(p: u64) -> Self {
        let mut e1 = [[[0u64; 5]; 5]; 5];
        e1[1][0][0] = 1;
        e1[0][1][0] = 1;
        e1[0][0][1] = 1;

        let mut e2 = [[[0u64; 5]; 5]; 5];
        e2[1][1][0] = 1;
        e2[1][0][1] = 1;
        e2[0][1][1] = 1;

        let mut e3 = [[[0u64; 5]; 5]; 5];
        e3[1][1][1] = 1;

        let mut one = [[[0u64; 5]; 5]; 5];
        one[0][0][0] = 1;

        let mut p1 = vec![one; 5];
        let mut p2 = p1.clone();
        let mut p3 = p1.clone();
        for d in 1..=4 {
            p1[d] = tensor_mul_trunc5(&p1[d - 1], &e1, p);
            p2[d] = tensor_mul_trunc5(&p2[d - 1], &e2, p);
            p3[d] = tensor_mul_trunc5(&p3[d - 1], &e3, p);
        }

        // Ordered by decreasing leading monomial (i >= j >= k) where (a, b, c) = (i - j, j - k, k).
        let mut lead_triples = Vec::with_capacity(35);
        for i in (0..=4).rev() {
            for j in (0..=i).rev() {
                for k in (0..=j).rev() {
                    lead_triples.push((i, j, k));
                }
            }
        }
        debug_assert_eq!(lead_triples.len(), 35);

        let mut exps = Vec::with_capacity(35);
        let mut tensors = Vec::with_capacity(35);
        for (i, j, k) in lead_triples {
            let (a, b, c) = (i - j, j - k, k);
            let t12 = tensor_mul_trunc5(&p1[a], &p2[b], p);
            let t123 = tensor_mul_trunc5(&t12, &p3[c], p);
            debug_assert_eq!(t123[i][j][k], 1);
            exps.push((a, b, c));
            tensors.push(t123);
        }
        Self { exps, tensors }
    }

    /// Exact Gauss peeling decomposition of a symmetric `5 x 5 x 5` tensor into
    /// `sum_{m=0}^{34} coeffs[m] * e_1^{a_m} e_2^{b_m} e_3^{c_m}`, asserting zero remainder.
    pub fn decompose(&self, t4: &Tensor5, p: u64) -> [u64; 35] {
        let mut rem = *t4;
        let mut coeffs = [0u64; 35];
        for (idx, &(a, b, c)) in self.exps.iter().enumerate() {
            let (i, j, k) = (a + b + c, b + c, c);
            let gamma = rem[i][j][k];
            coeffs[idx] = gamma;
            if gamma != 0 {
                let bt = &self.tensors[idx];
                for x in 0..5 {
                    for y in 0..5 {
                        for z in 0..5 {
                            if bt[x][y][z] != 0 {
                                rem[x][y][z] =
                                    fp_sub(rem[x][y][z], fp_mul(gamma, bt[x][y][z], p), p);
                            }
                        }
                    }
                }
            }
        }
        for plane in &rem {
            for row in plane {
                for &v in row {
                    assert_eq!(v, 0, "non-symmetric remainder in EsymBasis35::decompose");
                }
            }
        }
        coeffs
    }

    /// First-order apolarity / essential-variable rank (`/ 4`) of `S_4_tilde(e_1, e_2, e_3)`
    /// across the 4 homogeneous differential rows `(d/de_1, d/de_2, d/de_3, 4*I - sum e_r d/de_r)`
    /// in the 20-element degree-<=3 basis `{e_1^a e_2^b e_3^c : a + b + c <= 3}`.
    pub fn essential_esym_rank(&self, coeffs: &[u64; 35], p: u64) -> usize {
        let mut deg3_exps = Vec::with_capacity(20);
        for a in 0..=3 {
            for b in 0..=(3 - a) {
                for c in 0..=(3 - a - b) {
                    deg3_exps.push((a, b, c));
                }
            }
        }
        debug_assert_eq!(deg3_exps.len(), 20);
        let idx_of = |ea: usize, eb: usize, ec: usize| -> usize {
            deg3_exps
                .iter()
                .position(|&t| t == (ea, eb, ec))
                .expect("degree <= 3 exponent must exist")
        };

        let mut rows = vec![vec![0u64; 20]; 4];
        for (m, &(a, b, c)) in self.exps.iter().enumerate() {
            let coeff = coeffs[m];
            if coeff == 0 {
                continue;
            }
            if a >= 1 {
                let col = idx_of(a - 1, b, c);
                rows[0][col] = fp_add(rows[0][col], fp_mul(a as u64, coeff, p), p);
            }
            if b >= 1 {
                let col = idx_of(a, b - 1, c);
                rows[1][col] = fp_add(rows[1][col], fp_mul(b as u64, coeff, p), p);
            }
            if c >= 1 {
                let col = idx_of(a, b, c - 1);
                rows[2][col] = fp_add(rows[2][col], fp_mul(c as u64, coeff, p), p);
            }
            let deg = a + b + c;
            if deg <= 3 {
                let col = idx_of(a, b, c);
                let w = (4 - deg) as u64;
                rows[3][col] = fp_add(rows[3][col], fp_mul(w, coeff, p), p);
            }
        }
        rref_rank(&rows, 20, p)
    }
}

fn tensor_mul_trunc5(u: &Tensor5, v: &Tensor5, p: u64) -> Tensor5 {
    let mut out = [[[0u64; 5]; 5]; 5];
    for i1 in 0..5 {
        for j1 in 0..5 {
            for k1 in 0..5 {
                let c1 = u[i1][j1][k1];
                if c1 == 0 {
                    continue;
                }
                for i2 in 0..(5 - i1) {
                    for j2 in 0..(5 - j1) {
                        for k2 in 0..(5 - k1) {
                            let c2 = v[i2][j2][k2];
                            if c2 != 0 {
                                out[i1 + i2][j1 + j2][k1 + k2] = fp_add(
                                    out[i1 + i2][j1 + j2][k1 + k2],
                                    fp_mul(c1, c2, p),
                                    p,
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// Precomputed curve-universal elementary-symmetric polynomial coefficients
/// `S_4_tilde(e_1, e_2, e_3; x_R) = sum_{m=0}^{34} (sum_{u=0}^4 poly_xr[m][u] x_R^u) e_1^{a_m} e_2^{b_m} e_3^{c_m}`,
/// built once per curve `(A, B_E)` via exact 5-point Lagrange interpolation in `x_R`.
#[derive(Clone, Debug)]
pub struct UniversalEsymS4 {
    pub exps: Vec<(usize, usize, usize)>,
    pub poly_xr: [[u64; 5]; 35],
}

impl UniversalEsymS4 {
    pub fn build(a: u64, b: u64, p: u64, basis: &EsymBasis35) -> Self {
        // Sample x_R at 0, 1, 2, 3, 4 in F_p and invert the 5x5 Vandermonde matrix.
        let mut samples = [[0u64; 35]; 5];
        for (u, row) in samples.iter_mut().enumerate() {
            let t4 = build_t4_uncharged(a, b, u as u64, p);
            *row = basis.decompose(&t4, p);
        }
        // Solve 5x5 Vandermonde V * c = y for each of the 35 basis elements.
        let inv_v = invert_vandermonde5(p);
        let mut poly_xr = [[0u64; 5]; 35];
        for (m, coeffs_xr) in poly_xr.iter_mut().enumerate() {
            for (deg, slot) in coeffs_xr.iter_mut().enumerate() {
                let mut acc = 0u64;
                for (pt, sample_row) in samples.iter().enumerate() {
                    acc = fp_add(acc, fp_mul(inv_v[deg][pt], sample_row[m], p), p);
                }
                *slot = acc;
            }
        }
        Self {
            exps: basis.exps.clone(),
            poly_xr,
        }
    }

    /// Counted specialization of the 35 elementary-symmetric coefficients at target `x_R`.
    pub fn eval_at_xr_counted(&self, cf: &mut CounterField, xr: u64) -> [u64; 35] {
        let mut xr_pows = [1u64; 5];
        xr_pows[1] = xr;
        xr_pows[2] = cf.mul(xr, xr);
        xr_pows[3] = cf.mul(xr_pows[2], xr);
        xr_pows[4] = cf.mul(xr_pows[2], xr_pows[2]);

        let mut out = [0u64; 35];
        for (m, row) in self.poly_xr.iter().enumerate() {
            let mut acc = row[0];
            for u in 1..5 {
                let c = row[u];
                if c != 0 {
                    let prod = if c == 1 {
                        xr_pows[u]
                    } else {
                        cf.mul(c, xr_pows[u])
                    };
                    acc = if acc == 0 { prod } else { cf.add(acc, prod) };
                }
            }
            out[m] = acc;
        }
        out
    }

    /// Counted univariate specialization `g(x_3) = S_4_tilde(s + x_3, p_12 + s x_3, p_12 x_3; x_R)`
    /// of degree <= 4 in `x_3` for fixed `s = v_1 + v_2`, `p_12 = v_1 * v_2`.
    pub fn specialize_pair_counted(
        &self,
        cf: &mut CounterField,
        esym_coeffs: &[u64; 35],
        s: u64,
        p12: u64,
    ) -> Vec<u64> {
        // Powers of linear polynomials:
        // E1(x) = s + x (deg 1), E2(x) = p12 + s*x (deg 1), E3(x) = p12*x (monomial deg 1).
        let mut e1_pow: [Vec<u64>; 5] = [
            vec![1],
            vec![s, 1],
            Vec::new(),
            Vec::new(),
            Vec::new(),
        ];
        let mut e2_pow: [Vec<u64>; 5] = [
            vec![1],
            vec![p12, s],
            Vec::new(),
            Vec::new(),
            Vec::new(),
        ];
        for d in 2..=4 {
            e1_pow[d] = cf.poly_mul_schoolbook(&e1_pow[d - 1], &e1_pow[1]);
            e2_pow[d] = cf.poly_mul_schoolbook(&e2_pow[d - 1], &e2_pow[1]);
        }
        let mut p12_pow = [1u64; 5];
        p12_pow[1] = p12;
        for d in 2..=4 {
            p12_pow[d] = cf.mul(p12_pow[d - 1], p12);
        }

        // Group the 35 terms by (b, c) first or accumulate directly into degree <= 4 polynomial:
        // First collapse over `c` and `b`? Direct accumulation over nonzero terms takes <= 35 tiny loops:
        // Even cleaner: pre-group by `(a, b)`! Since `a + b + c <= 4`, `e1^a * e2^b` only has 15 pairs!
        let mut ab_weight = [[0u64; 5]; 15];
        let mut ab_has = [false; 15];
        let ab_index = |a: usize, b: usize| -> usize {
            // (a, b) with a + b <= 4
            match a {
                0 => b,          // 0..=4 (5)
                1 => 5 + b,      // 5..=8 (4)
                2 => 9 + b,      // 9..=11 (3)
                3 => 12 + b,     // 12..=13 (2)
                4 => 14,         // 14 (1)
                _ => unreachable!(),
            }
        };

        for (m, &(a, b, c)) in self.exps.iter().enumerate() {
            let cm = esym_coeffs[m];
            if cm == 0 {
                continue;
            }
            // Multiply cm by p12^c * x^c:
            let scaled = if c == 0 || p12_pow[c] == 1 {
                cm
            } else if p12_pow[c] == 0 {
                0
            } else {
                cf.mul(cm, p12_pow[c])
            };
            if scaled != 0 {
                let idx = ab_index(a, b);
                ab_weight[idx][c] = if ab_weight[idx][c] == 0 {
                    scaled
                } else {
                    cf.add(ab_weight[idx][c], scaled)
                };
                ab_has[idx] = true;
            }
        }

        let mut g = vec![0u64; 5];
        for (a, e1_a) in e1_pow.iter().enumerate() {
            for (b, e2_b) in e2_pow.iter().enumerate().take(5 - a) {
                let idx = ab_index(a, b);
                if !ab_has[idx] {
                    continue;
                }
                let e12 = if a == 0 {
                    e2_b.clone()
                } else if b == 0 {
                    e1_a.clone()
                } else {
                    cf.poly_mul_schoolbook(e1_a, e2_b)
                };
                // Multiply e12 (deg <= a+b) by sum_{c=0}^{4-a-b} ab_weight[idx][c] x^c:
                for (c, &wc) in ab_weight[idx].iter().enumerate().take(4 - a - b + 1) {
                    if wc == 0 {
                        continue;
                    }
                    for (deg, &ec) in e12.iter().enumerate() {
                        if ec == 0 {
                            continue;
                        }
                        let prod = if wc == 1 {
                            ec
                        } else if ec == 1 {
                            wc
                        } else {
                            cf.mul(wc, ec)
                        };
                        g[deg + c] = if g[deg + c] == 0 {
                            prod
                        } else {
                            cf.add(g[deg + c], prod)
                        };
                    }
                }
            }
        }
        crate::fp::trim_poly(&mut g);
        g
    }
}

fn invert_vandermonde5(p: u64) -> [[u64; 5]; 5] {
    // Augment 5x5 Vandermonde at nodes 0, 1, 2, 3, 4 with I_5 and run Gauss-Jordan over F_p.
    let mut aug = [[0u64; 10]; 5];
    for (r, row) in aug.iter_mut().enumerate() {
        let x = r as u64;
        let mut xp = 1u64;
        for slot in row.iter_mut().take(5) {
            *slot = xp;
            xp = fp_mul(xp, x, p);
        }
        row[5 + r] = 1;
    }
    for col in 0..5 {
        let piv = (col..5).find(|&r| aug[r][col] != 0).expect("Vandermonde invertible");
        aug.swap(col, piv);
        let inv_p = fp_inv(aug[col][col], p);
        for cell in aug[col].iter_mut().skip(col) {
            *cell = fp_mul(*cell, inv_p, p);
        }
        let piv_row = aug[col];
        for (r, row) in aug.iter_mut().enumerate() {
            if r != col && row[col] != 0 {
                let f = row[col];
                for (c, &pv) in piv_row.iter().enumerate().skip(col) {
                    row[c] = fp_sub(row[c], fp_mul(f, pv, p), p);
                }
            }
        }
    }
    let mut inv = [[0u64; 5]; 5];
    for r in 0..5 {
        for c in 0..5 {
            inv[r][c] = aug[r][5 + c];
        }
    }
    inv
}
