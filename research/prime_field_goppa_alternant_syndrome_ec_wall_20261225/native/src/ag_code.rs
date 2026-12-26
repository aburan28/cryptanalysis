//! Panel 2: Genus-1 Elliptic Algebraic-Geometry (AG) Code Construction
//! and Exact Skorobogatov-Vladut Bounded-Distance Syndrome Decoding on E(F_p).

use crate::ec::{Curve, Point};
use crate::field::{
    add_mod, matrix_rank_mod_p, matrix_right_nullvec, mul_mod, pow_mod, solve_linear_unique_mod_p,
    OpCounter,
};

/// Return (x_exp, y_exp) for the idx-th basis function of L(m(O)) on E: y^2 = x^3 + a x + b.
/// Pole orders: idx 0 -> pole 0 (1); idx k >= 1 -> pole r = k + 1:
///   even r = 2u -> x^u; odd r = 2u + 3 -> x^u * y.
#[inline]
pub fn basis_monomial(idx: usize) -> (usize, usize) {
    if idx == 0 {
        (0, 0)
    } else {
        let pole = idx + 1;
        if pole.is_multiple_of(2) {
            (pole / 2, 0)
        } else {
            ((pole - 3) / 2, 1)
        }
    }
}

/// Map a monomial x^u * y^yp (yp in {0, 1}) back to its basis index in L(m(O)).
#[inline]
fn monomial_to_idx(u: usize, yp: usize) -> usize {
    let pole = 2 * u + 3 * yp;
    if pole == 0 {
        0
    } else {
        pole - 1
    }
}

/// Evaluate the idx-th Riemann-Roch basis function of L(m(O)) at an affine point P = (x, y).
pub fn eval_basis(idx: usize, pt: Point, p: u64, ops: &mut OpCounter) -> u64 {
    let Point::Aff(x, y) = pt else {
        panic!("AG evaluation points must be affine");
    };
    let (u, yp) = basis_monomial(idx);
    let xu = if u == 0 {
        1
    } else {
        ops.muls += u as u64;
        pow_mod(x, u as u64, p)
    };
    if yp == 1 {
        ops.muls += 1;
        mul_mod(xu, y, p)
    } else {
        xu
    }
}

/// Construct the m x n parity-check matrix H_{AG} of the dual elliptic AG code C_Omega(D, m(O))
/// by evaluating L(m(O)) at n distinct affine points P_0, ..., P_{n-1} in E(F_p).
pub fn build_ag_parity_check(
    curve: &Curve,
    points: &[Point],
    m: usize,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let mut h = vec![vec![0u64; points.len()]; m];
    for (u, row) in h.iter_mut().enumerate() {
        for (i, &pt) in points.iter().enumerate() {
            row[i] = eval_basis(u, pt, curve.p, ops);
        }
    }
    h
}

/// Compute syndrome s = H_{AG} * e mod p.
pub fn ag_syndrome(h: &[Vec<u64>], e: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut s = vec![0u64; h.len()];
    for (u, row) in h.iter().enumerate() {
        let mut acc = 0u64;
        for (i, &val) in row.iter().enumerate() {
            if e[i] != 0 {
                acc = add_mod(acc, mul_mod(val, e[i], p), p);
                ops.muls += 1;
                ops.adds += 1;
            }
        }
        s[u] = acc;
    }
    s
}

/// Exact Skorobogatov-Vladut genus-1 AG-code syndrome decoder for t <= floor((m - 2) / 2) errors.
/// Uses ONLY the syndrome s = H_{AG} * y, curve equation y^2 = x^3 + a x + b, and evaluation points.
pub fn decode_elliptic_ag_syndrome(
    curve: &Curve,
    points: &[Point],
    h: &[Vec<u64>],
    syndrome: &[u64],
    m: usize,
    t: usize,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let p = curve.p;
    assert!(2 * t + 2 <= m, "t must satisfy t <= floor((m - 2)/2)");
    let dim_f = t + 1; // dim L((t+1)(O)) = t + 1 (since t >= 1 -> t + 1 >= 2)
    let dim_gf = m - t - 1; // dim L((m - t - 1)(O)) = m - t - 1

    // Step 1: Build the dim_gf x dim_f syndrome multiplication matrix S_{b, a} = <e, f_a * f_b>
    // purely from the syndrome vector s via coordinate-ring reduction y^2 = x^3 + a x + b.
    let mut smat = vec![vec![0u64; dim_f]; dim_gf];
    for (b_idx, row) in smat.iter_mut().enumerate() {
        let (ub, ypb) = basis_monomial(b_idx);
        for (a_idx, cell) in row.iter_mut().enumerate() {
            let (ua, ypa) = basis_monomial(a_idx);
            let u_sum = ua + ub;
            let val = if ypa + ypb < 2 {
                let idx = monomial_to_idx(u_sum, ypa + ypb);
                debug_assert!(idx < m);
                syndrome[idx]
            } else {
                // x^{u_sum} * y^2 = x^{u_sum + 3} + a * x^{u_sum + 1} + b * x^{u_sum}.
                let idx3 = monomial_to_idx(u_sum + 3, 0);
                let idx1 = monomial_to_idx(u_sum + 1, 0);
                let idx0 = monomial_to_idx(u_sum, 0);
                debug_assert!(idx3 < m && idx1 < m && idx0 < m);
                let t3 = syndrome[idx3];
                let t1 = mul_mod(curve.a, syndrome[idx1], p);
                let t0 = mul_mod(curve.b, syndrome[idx0], p);
                ops.muls += 2;
                ops.adds += 2;
                add_mod(add_mod(t3, t1, p), t0, p)
            };
            *cell = val;
        }
    }

    // Step 2: Solve S * c = 0 for a nonzero error-locating function h = sum c_a f_a in L((t+1)(O)).
    let c = matrix_right_nullvec(&smat, p, ops)?;

    // Step 3: Evaluate h(P_i) across all n points and collect its zero set Z (|Z| <= t + 1 < m).
    let mut zeros = Vec::new();
    for i in 0..points.len() {
        let mut acc = 0u64;
        for (&ca, h_row) in c.iter().zip(h.iter()) {
            if ca != 0 {
                acc = add_mod(acc, mul_mod(ca, h_row[i], p), p);
                ops.muls += 1;
                ops.adds += 1;
            }
        }
        if acc == 0 {
            zeros.push(i);
        }
    }
    if zeros.is_empty() || zeros.len() >= m {
        return None;
    }

    // Step 4: Solve H_{AG}|_Z * e_Z = s via exact F_p Gaussian elimination.
    let sub_h: Vec<Vec<u64>> = (0..m)
        .map(|u| zeros.iter().map(|&i| h[u][i]).collect())
        .collect();
    let e_z = solve_linear_unique_mod_p(&sub_h, syndrome, p, ops)?;

    let mut e_rec = vec![0u64; points.len()];
    for (&pos, &mag) in zeros.iter().zip(e_z.iter()) {
        e_rec[pos] = mag;
    }
    Some(e_rec)
}

/// Verify full rank of H_{AG}.
pub fn verify_ag_full_rank(h: &[Vec<u64>], p: u64, ops: &mut OpCounter) -> usize {
    matrix_rank_mod_p(h, p, ops)
}
