/// Exact constructive Riemann-Roch L(m(O)) spaces, higher-multiplicity tangency jets
/// (ord_P(f) >= 2, 3), Q-shifted pole divisors L((Q)+(m-1)(O)), norm polynomial division,
/// and s=2 free-zero quadratic pencil splitting on E(F_p).
use crate::ec::{EcCurve, EcPoint};
use crate::fp::{
    add_mod, inv_mod, legendre, mul_mod, neg_mod, poly_add, poly_deg, poly_div_rem, poly_eval,
    poly_from_roots, poly_mul, poly_scale, poly_sub, poly_trim, sqrt_mod, sub_mod,
};

/// Monomial basis of L(m(O)) for m <= 8:
/// idx:  0    1   2   3    4    5     6     7
/// mon:  1    x   y  x^2  x*y  x^3  x^2*y  x^4
/// ord:  0   -2  -3  -4   -5   -6    -7    -8
const BASIS_SPEC: [(usize, bool); 8] = [
    (0, false),
    (1, false),
    (0, true),
    (2, false),
    (1, true),
    (3, false),
    (2, true),
    (4, false),
];

/// Compute exact Taylor jet rows [t^0], ..., [t^{mult-1}] (mult in 1..=3)
/// at affine point P = (x0, y0) with y0 != 0 in local uniformizer t = x - x0.
pub fn jet_rows_for_point(
    curve: &EcCurve,
    x0: u64,
    y0: u64,
    mult: usize,
    m: usize,
    ops: &mut u64,
) -> Vec<Vec<u64>> {
    assert!((1..=3).contains(&mult));
    assert!((1..=8).contains(&m));
    let p = curve.p;

    let mut x_pows = [1u64; 5];
    for i in 1..5 {
        x_pows[i] = mul_mod(x_pows[i - 1], x0, p);
        *ops += 1;
    }

    let inv_2y0 = if mult >= 2 {
        *ops += 12;
        inv_mod(add_mod(y0, y0, p), p).expect("y0 != 0 on prime-order curve")
    } else {
        0
    };
    let y1 = if mult >= 2 {
        let num = add_mod(mul_mod(3, x_pows[2], p), curve.a, p);
        *ops += 3;
        mul_mod(num, inv_2y0, p)
    } else {
        0
    };
    let y2 = if mult >= 3 {
        let num = sub_mod(mul_mod(3, x0, p), mul_mod(y1, y1, p), p);
        *ops += 4;
        mul_mod(num, inv_2y0, p)
    } else {
        0
    };

    let mut rows = Vec::with_capacity(mult);

    // Order 0: [t^0]
    let mut r0 = vec![0u64; m];
    for j in 0..m {
        let (r, has_y) = BASIS_SPEC[j];
        r0[j] = if has_y {
            *ops += 1;
            mul_mod(x_pows[r], y0, p)
        } else {
            x_pows[r]
        };
    }
    rows.push(r0);

    // Order 1: [t^1] (df/dt = 0)
    if mult >= 2 {
        let mut r1 = vec![0u64; m];
        for j in 0..m {
            let (r, has_y) = BASIS_SPEC[j];
            let dx_r = if r == 0 {
                0
            } else {
                *ops += 1;
                mul_mod(r as u64, x_pows[r - 1], p)
            };
            r1[j] = if has_y {
                let term1 = mul_mod(dx_r, y0, p);
                let term2 = mul_mod(x_pows[r], y1, p);
                *ops += 3;
                add_mod(term1, term2, p)
            } else {
                dx_r
            };
        }
        rows.push(r1);
    }

    // Order 2: [t^2] ((1/2) d^2f/dt^2 = 0)
    if mult >= 3 {
        let mut r2 = vec![0u64; m];
        for j in 0..m {
            let (r, has_y) = BASIS_SPEC[j];
            let c_r2 = if r < 2 {
                0
            } else {
                let binom = (r * (r - 1) / 2) as u64;
                *ops += 1;
                mul_mod(binom, x_pows[r - 2], p)
            };
            let dx_r = if r == 0 {
                0
            } else {
                *ops += 1;
                mul_mod(r as u64, x_pows[r - 1], p)
            };
            r2[j] = if has_y {
                let t1 = mul_mod(c_r2, y0, p);
                let t2 = mul_mod(dx_r, y1, p);
                let t3 = mul_mod(x_pows[r], y2, p);
                *ops += 5;
                add_mod(add_mod(t1, t2, p), t3, p)
            } else {
                c_r2
            };
        }
        rows.push(r2);
    }

    rows
}

/// Exact right nullspace over F_p via Gauss-Jordan RREF.
pub fn nullspace_fp(matrix: &[Vec<u64>], ncols: usize, p: u64, ops: &mut u64) -> Vec<Vec<u64>> {
    let nrows = matrix.len();
    let mut a = matrix.to_vec();
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;

    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut piv = None;
        for (r, row_vec) in a.iter().enumerate().skip(row) {
            if row_vec[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        if pr != row {
            a.swap(row, pr);
        }
        let inv_pv = inv_mod(a[row][col], p).unwrap();
        *ops += 10;
        for val in a[row].iter_mut().take(ncols).skip(col) {
            *val = mul_mod(*val, inv_pv, p);
            *ops += 1;
        }
        let piv_row = a[row].clone();
        for (r, cur_row) in a.iter_mut().enumerate().take(nrows) {
            if r == row {
                continue;
            }
            let factor = cur_row[col];
            if factor == 0 {
                continue;
            }
            cur_row[col] = 0;
            for (dst, &src) in cur_row
                .iter_mut()
                .zip(piv_row.iter())
                .take(ncols)
                .skip(col + 1)
            {
                let prod = mul_mod(factor, src, p);
                *dst = sub_mod(*dst, prod, p);
                *ops += 2;
            }
        }
        pivot_cols.push((row, col));
        row += 1;
    }

    let mut is_pivot = vec![false; ncols];
    for &(_, c) in &pivot_cols {
        is_pivot[c] = true;
    }

    let mut basis = Vec::new();
    for free_col in 0..ncols {
        if is_pivot[free_col] {
            continue;
        }
        let mut v = vec![0u64; ncols];
        v[free_col] = 1;
        for &(r, pc) in &pivot_cols {
            v[pc] = neg_mod(a[r][free_col], p);
        }
        basis.push(v);
    }
    basis
}

/// Split coefficient vector of f in L(m(O)) into (A(x), B(x)) with f(x,y) = A(x) + y B(x).
pub fn split_ab(coeffs: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let mut a = vec![0u64; 5];
    let mut b = vec![0u64; 3];
    for (j, &c) in coeffs.iter().enumerate() {
        let (r, has_y) = BASIS_SPEC[j];
        if has_y {
            b[r] = c;
        } else {
            a[r] = c;
        }
    }
    poly_trim(&mut a);
    poly_trim(&mut b);
    (a, b)
}

#[derive(Clone, Debug)]
pub struct RrResidualResult {
    pub p_m: EcPoint,
    pub coeffs: Vec<u64>,
    pub norm_rem_zero: bool,
    pub abel_jacobi_ok: bool,
    pub field_ops: u64,
}

/// Constructive L(m(O)) 1-residual extraction with arbitrary multiplicity constraints sum(c_i) = m - 1.
pub fn rr_extract_residual_s1(
    curve: &EcCurve,
    m: usize,
    constraints: &[(EcPoint, usize)],
    expected_sum: EcPoint,
) -> Option<RrResidualResult> {
    let p = curve.p;
    let mut ops = 0u64;
    let mut rows = Vec::with_capacity(m - 1);
    let mut root_mults = Vec::with_capacity(constraints.len());
    let mut pts_affine = Vec::with_capacity(constraints.len());

    for &(pt, mult) in constraints {
        let EcPoint::Affine(x0, y0) = pt else {
            return None;
        };
        pts_affine.push((x0, y0));
        root_mults.push((x0, mult));
        let mut jrows = jet_rows_for_point(curve, x0, y0, mult, m, &mut ops);
        rows.append(&mut jrows);
    }

    let ns = nullspace_fp(&rows, m, p, &mut ops);
    if ns.is_empty() {
        return None;
    }
    // Prefer a basis vector with largest leading index (highest pole order)
    let coeffs = ns.last().unwrap().clone();
    let (a_poly, b_poly) = split_ab(&coeffs);
    let fe = [curve.b, curve.a, 0u64, 1u64];
    let a2 = poly_mul(&a_poly, &a_poly, p, &mut ops);
    let b2 = poly_mul(&b_poly, &b_poly, p, &mut ops);
    let b2f = poly_mul(&b2, &fe, p, &mut ops);
    let norm = poly_sub(&a2, &b2f, p, &mut ops);
    let div_poly = poly_from_roots(&root_mults, p, &mut ops);
    let (quot, rem) = poly_div_rem(&norm, &div_poly, p, &mut ops);
    let norm_rem_zero = rem.is_empty();

    let p_m = match poly_deg(&quot) {
        d if d <= 0 => EcPoint::Inf,
        1 => {
            let inv_q1 = inv_mod(quot[1], p)?;
            ops += 10;
            let xm = mul_mod(neg_mod(quot[0], p), inv_q1, p);
            let bv = poly_eval(&b_poly, xm, p, &mut ops);
            if bv != 0 {
                let av = poly_eval(&a_poly, xm, p, &mut ops);
                let inv_bv = inv_mod(bv, p)?;
                ops += 11;
                let ym = mul_mod(neg_mod(av, p), inv_bv, p);
                EcPoint::Affine(xm, ym)
            } else {
                // B(xm) == 0 and A(xm) == 0 => xm matches a prescribed x_i and residual is -P_i
                let mut found = None;
                for &(xi, yi) in &pts_affine {
                    if xi == xm {
                        found = Some(EcPoint::Affine(xi, neg_mod(yi, p)));
                        break;
                    }
                }
                found?
            }
        }
        _ => return None,
    };

    let mut chk_ops = 0u64;
    let mut sum = EcPoint::Inf;
    for &(pt, mult) in constraints {
        for _ in 0..mult {
            sum = curve.add(sum, pt, &mut chk_ops);
        }
    }
    sum = curve.add(sum, p_m, &mut chk_ops);
    let abel_jacobi_ok = norm_rem_zero && curve.is_on_curve(p_m) && sum == expected_sum;

    Some(RrResidualResult {
        p_m,
        coeffs,
        norm_rem_zero,
        abel_jacobi_ok,
        field_ops: ops,
    })
}

/// Constructive Q-shifted L((Q) + (m-1)(O)) via {g / (x - x_Q) : g in L((m+1)(O)), g(-Q) = 0}.
/// Satisfies sum_{i=1}^{m-1} P_i + P_m == Q.
pub fn rr_extract_qshifted(
    curve: &EcCurve,
    m: usize,
    q_pt: EcPoint,
    pts: &[EcPoint],
) -> Option<RrResidualResult> {
    assert_eq!(pts.len(), m - 1);
    assert!(m < 8);
    let neg_q = curve.neg(q_pt);
    let mut constraints = Vec::with_capacity(m);
    constraints.push((neg_q, 1usize));
    for &pt in pts {
        constraints.push((pt, 1usize));
    }
    let res = rr_extract_residual_s1(curve, m + 1, &constraints, EcPoint::Inf)?;
    // Verify explicitly that sum(P_i) + P_m == Q
    let mut chk = 0u64;
    let mut lhs = EcPoint::Inf;
    for &pt in pts {
        lhs = curve.add(lhs, pt, &mut chk);
    }
    lhs = curve.add(lhs, res.p_m, &mut chk);
    let ok = res.norm_rem_zero && curve.is_on_curve(res.p_m) && lhs == q_pt;
    Some(RrResidualResult {
        abel_jacobi_ok: ok,
        ..res
    })
}

/// Precomputed 2D subspace pencil for s=2 free zeros in L(m(O)) (m in {4, 6}):
/// q_2(x; lambda) = Q_0(x) + lambda * Q_1(x) + lambda^2 * Q_2(x), each deg <= 2.
#[derive(Clone, Debug)]
pub struct S2Pencil {
    pub a0: Vec<u64>,
    pub b0: Vec<u64>,
    pub a1: Vec<u64>,
    pub b1: Vec<u64>,
    pub q0: [u64; 3],
    pub q1: [u64; 3],
    pub q2: [u64; 3],
    pub setup_ops: u64,
    pub prescribed_sum: EcPoint,
}

fn to_quad(v: &[u64]) -> Option<[u64; 3]> {
    if v.len() > 3 {
        return None;
    }
    let mut out = [0u64; 3];
    for (i, &c) in v.iter().enumerate() {
        out[i] = c;
    }
    Some(out)
}

pub fn build_s2_pencil(curve: &EcCurve, m: usize, pts: &[EcPoint]) -> Option<S2Pencil> {
    assert_eq!(pts.len(), m - 2);
    let p = curve.p;
    let mut ops = 0u64;
    let mut rows = Vec::with_capacity(m - 2);
    let mut root_mults = Vec::with_capacity(m - 2);
    let mut prescribed_sum = EcPoint::Inf;
    let mut chk = 0u64;
    for &pt in pts {
        let EcPoint::Affine(x0, y0) = pt else {
            return None;
        };
        prescribed_sum = curve.add(prescribed_sum, pt, &mut chk);
        root_mults.push((x0, 1usize));
        let mut jr = jet_rows_for_point(curve, x0, y0, 1, m, &mut ops);
        rows.append(&mut jr);
    }
    let ns = nullspace_fp(&rows, m, p, &mut ops);
    if ns.len() < 2 {
        return None;
    }
    let (a0, b0) = split_ab(&ns[0]);
    let (a1, b1) = split_ab(&ns[1]);
    let fe = [curve.b, curve.a, 0u64, 1u64];
    let d_poly = poly_from_roots(&root_mults, p, &mut ops);

    let n0 = poly_sub(
        &poly_mul(&a0, &a0, p, &mut ops),
        &poly_mul(&poly_mul(&b0, &b0, p, &mut ops), &fe, p, &mut ops),
        p,
        &mut ops,
    );
    let n1_a = poly_scale(&poly_mul(&a0, &a1, p, &mut ops), 2 % p, p, &mut ops);
    let n1_b = poly_scale(
        &poly_mul(&poly_mul(&b0, &b1, p, &mut ops), &fe, p, &mut ops),
        2 % p,
        p,
        &mut ops,
    );
    let n1 = poly_sub(&n1_a, &n1_b, p, &mut ops);
    let n2 = poly_sub(
        &poly_mul(&a1, &a1, p, &mut ops),
        &poly_mul(&poly_mul(&b1, &b1, p, &mut ops), &fe, p, &mut ops),
        p,
        &mut ops,
    );

    let (q0v, r0) = poly_div_rem(&n0, &d_poly, p, &mut ops);
    let (q1v, r1) = poly_div_rem(&n1, &d_poly, p, &mut ops);
    let (q2v, r2) = poly_div_rem(&n2, &d_poly, p, &mut ops);
    if !r0.is_empty() || !r1.is_empty() || !r2.is_empty() {
        return None;
    }

    Some(S2Pencil {
        a0,
        b0,
        a1,
        b1,
        q0: to_quad(&q0v)?,
        q1: to_quad(&q1v)?,
        q2: to_quad(&q2v)?,
        setup_ops: ops,
        prescribed_sum,
    })
}

#[derive(Clone, Copy, Debug)]
pub enum S2EvalOutcome {
    Irreducible,
    Degenerate,
    Split(EcPoint, EcPoint),
}

impl S2Pencil {
    /// Evaluate q_2(x; lambda) and factor over F_p if discriminant is a square.
    pub fn eval_lambda(&self, curve: &EcCurve, lam: u64, ops: &mut u64) -> S2EvalOutcome {
        let p = curve.p;
        let lam2 = mul_mod(lam, lam, p);
        let c0 = add_mod(
            add_mod(self.q0[0], mul_mod(lam, self.q1[0], p), p),
            mul_mod(lam2, self.q2[0], p),
            p,
        );
        let c1 = add_mod(
            add_mod(self.q0[1], mul_mod(lam, self.q1[1], p), p),
            mul_mod(lam2, self.q2[1], p),
            p,
        );
        let c2 = add_mod(
            add_mod(self.q0[2], mul_mod(lam, self.q1[2], p), p),
            mul_mod(lam2, self.q2[2], p),
            p,
        );
        *ops += 13;
        if c2 == 0 {
            return S2EvalOutcome::Degenerate;
        }
        let disc = sub_mod(
            mul_mod(c1, c1, p),
            mul_mod(4 % p, mul_mod(c2, c0, p), p),
            p,
        );
        *ops += 4;
        let leg = legendre(disc, p);
        *ops += 18;
        if leg == -1 {
            return S2EvalOutcome::Irreducible;
        }
        let Some(sq) = sqrt_mod(disc, p) else {
            return S2EvalOutcome::Irreducible;
        };
        let Some(inv_2c2) = inv_mod(add_mod(c2, c2, p), p) else {
            return S2EvalOutcome::Degenerate;
        };
        let neg_c1 = neg_mod(c1, p);
        let x1 = mul_mod(add_mod(neg_c1, sq, p), inv_2c2, p);
        let x2 = mul_mod(sub_mod(neg_c1, sq, p), inv_2c2, p);
        *ops += 28;

        let recover_y = |x: u64, f_ops: &mut u64| -> Option<u64> {
            let av = add_mod(
                poly_eval(&self.a0, x, p, f_ops),
                mul_mod(lam, poly_eval(&self.a1, x, p, f_ops), p),
                p,
            );
            let bv = add_mod(
                poly_eval(&self.b0, x, p, f_ops),
                mul_mod(lam, poly_eval(&self.b1, x, p, f_ops), p),
                p,
            );
            *f_ops += 4;
            if bv != 0 {
                let inv_bv = inv_mod(bv, p)?;
                *f_ops += 11;
                Some(mul_mod(neg_mod(av, p), inv_bv, p))
            } else {
                None
            }
        };

        let (Some(y1), Some(y2)) = (recover_y(x1, ops), recover_y(x2, ops)) else {
            return S2EvalOutcome::Degenerate;
        };
        S2EvalOutcome::Split(EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2))
    }

    /// Fast discriminant-and-x filter for s=2 benchmarking: checks if both x roots lie in B before recovering y.
    pub fn eval_lambda_fast_check(
        &self,
        curve: &EcCurve,
        lam: u64,
        fb: &crate::ec::EcFactorBase,
        ops: &mut u64,
    ) -> Option<(EcPoint, EcPoint)> {
        let p = curve.p;
        let lam2 = mul_mod(lam, lam, p);
        let c0 = add_mod(
            add_mod(self.q0[0], mul_mod(lam, self.q1[0], p), p),
            mul_mod(lam2, self.q2[0], p),
            p,
        );
        let c1 = add_mod(
            add_mod(self.q0[1], mul_mod(lam, self.q1[1], p), p),
            mul_mod(lam2, self.q2[1], p),
            p,
        );
        let c2 = add_mod(
            add_mod(self.q0[2], mul_mod(lam, self.q1[2], p), p),
            mul_mod(lam2, self.q2[2], p),
            p,
        );
        *ops += 13;
        if c2 == 0 {
            return None;
        }
        let disc = sub_mod(
            mul_mod(c1, c1, p),
            mul_mod(4 % p, mul_mod(c2, c0, p), p),
            p,
        );
        *ops += 4;
        if legendre(disc, p) == -1 {
            *ops += 18;
            return None;
        }
        let sq = sqrt_mod(disc, p)?;
        let inv_2c2 = inv_mod(add_mod(c2, c2, p), p)?;
        let neg_c1 = neg_mod(c1, p);
        let x1 = mul_mod(add_mod(neg_c1, sq, p), inv_2c2, p);
        let x2 = mul_mod(sub_mod(neg_c1, sq, p), inv_2c2, p);
        *ops += 46;
        // Quick y recovery only when x1 and x2 could be in B
        let a_lam = poly_add(&self.a0, &poly_scale(&self.a1, lam, p, ops), p, ops);
        let b_lam = poly_add(&self.b0, &poly_scale(&self.b1, lam, p, ops), p, ops);
        let bv1 = poly_eval(&b_lam, x1, p, ops);
        let bv2 = poly_eval(&b_lam, x2, p, ops);
        if bv1 == 0 || bv2 == 0 {
            return None;
        }
        let y1 = mul_mod(neg_mod(poly_eval(&a_lam, x1, p, ops), p), inv_mod(bv1, p)?, p);
        let y2 = mul_mod(neg_mod(poly_eval(&a_lam, x2, p, ops), p), inv_mod(bv2, p)?, p);
        *ops += 22;
        let p1 = EcPoint::Affine(x1, y1);
        let p2 = EcPoint::Affine(x2, y2);
        if fb.contains(p1) && fb.contains(p2) {
            Some((p1, p2))
        } else {
            None
        }
    }
}
