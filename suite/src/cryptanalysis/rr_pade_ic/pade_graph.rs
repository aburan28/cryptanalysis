//! Deterministic Zero-Rejection Half-Degree Principal-Divisor Padé Ordinate-Graph
//! Factor-Base Builder (`build_rr_pade_factor_base`).
//!
//! Given a certified strictly ordinary curve `E/F_p` and factor-base size `B >= 4`
//! (`B < 0.48 * sqrt(n)`), deterministically selects `B` non-2-torsion curve points
//! `P_1, ..., P_B` with distinct abscissae `D = {x_1, ..., x_B}` satisfying
//! `sum_{i=1}^B P_i = O`, and solves the `(B - 1) x B` Riemann-Roch kernel in `L(B * O)`
//! for `f_B(x, y) = A_0(x) - y * B_0(x)` (`deg A_0 <= floor(B/2)`,
//! `deg B_0 <= floor((B - 3)/2)`, `gcd(A_0, B_0) = 1`) with **0% rejection**.

use std::collections::{BTreeMap, BTreeSet};

use super::curve_gate::{sqrt_mod_u64, EcPoint, OrdinaryCurveFp};
use super::poly_arith::{
    poly_add, poly_divrem, poly_eval_uncounted, poly_gcd, poly_mul, poly_scale, poly_sub,
    poly_trim, CountedFp, FieldOpLedger,
};

/// Certified `0`-rejection Riemann-Roch Padé ordinate-graph factor base `B = {P_1, ..., P_B}`.
#[derive(Clone, Debug)]
pub struct RrPadeFactorBase {
    pub points: Vec<EcPoint>,
    pub index_by_x: BTreeMap<u64, usize>,
    pub a0: Vec<u64>,
    pub b0: Vec<u64>,
    pub deg_a0_cap: usize,
    pub deg_b0_cap: usize,
    pub setup_ledger: FieldOpLedger,
}

/// Deterministic `0`-rejection construction of `B = {P_1, ..., P_B}` (`sum P_i = O`)
/// and its half-degree Riemann-Roch Padé pair `(A_0(x), B_0(x))`.
pub fn build_rr_pade_factor_base(
    curve: &OrdinaryCurveFp,
    b_size: usize,
) -> Result<RrPadeFactorBase, String> {
    if b_size < 4 {
        return Err(format!(
            "build_rr_pade_factor_base requires B >= 4, got {b_size}"
        ));
    }
    let max_b = 0.48 * (curve.order as f64).sqrt();
    if (b_size as f64) >= max_b {
        return Err(format!(
            "factor base |B| = {b_size} violates Pure-IC sub-sqrt gate (< 0.48*sqrt({}) = {max_b:.2})",
            curve.order
        ));
    }

    let p = curve.p;
    let mut f = CountedFp::new(p);
    let mut pts: Vec<EcPoint> = Vec::with_capacity(b_size);
    let mut used_x: BTreeSet<u64> = BTreeSet::new();
    let mut running_sum: Option<EcPoint> = None;
    let mut x_cursor = 1u64;

    while pts.len() < b_size - 2 && x_cursor < p {
        let rhs = curve.rhs(x_cursor);
        if let Some(y) = sqrt_mod_u64(rhs, p) {
            if y != 0 {
                let pt = [x_cursor, y];
                pts.push(pt);
                used_x.insert(x_cursor);
                running_sum = curve.add_counted(running_sum, Some(pt), &mut f);
            }
        }
        x_cursor += 1;
    }
    if pts.len() < b_size - 2 {
        return Err(format!(
            "insufficient points on E/F_{p} to select B - 2 = {} points",
            b_size - 2
        ));
    }

    // Close principal divisor deterministically: pick `P_{B-1}` so `P_B = -(running_sum + P_{B-1})`
    // is finite, non-2-torsion, and has distinct abscissa outside `used_x U {x(P_{B-1})}`.
    while x_cursor < p {
        if !used_x.contains(&x_cursor) {
            let rhs = curve.rhs(x_cursor);
            if let Some(y) = sqrt_mod_u64(rhs, p) {
                if y != 0 {
                    for cand_y in [y, p - y] {
                        let p_bm1 = [x_cursor, cand_y];
                        if let Some(s_all) = curve.add_counted(running_sum, Some(p_bm1), &mut f) {
                            let p_b = curve.neg(Some(s_all)).unwrap();
                            if p_b[1] != 0 && !used_x.contains(&p_b[0]) && p_b[0] != x_cursor {
                                pts.push(p_bm1);
                                pts.push(p_b);
                                break;
                            }
                        }
                    }
                    if pts.len() == b_size {
                        break;
                    }
                }
            }
        }
        x_cursor += 1;
    }

    if pts.len() != b_size {
        return Err(format!(
            "could not close principal divisor of size B = {b_size} on E/F_{p}"
        ));
    }

    // Basis of L(B * O): 1, x, ..., x^{d_a} (d_a = B / 2) and -y, -x*y, ..., -x^{d_b}*y (d_b = (B - 3) / 2).
    let d_a = b_size / 2;
    let d_b = (b_size - 3) / 2;
    debug_assert_eq!((d_a + 1) + (d_b + 1), b_size);

    let rows = b_size - 1;
    let cols = b_size;
    let mut mat = vec![vec![0u64; cols]; rows];
    for (row_idx, &[xi, yi]) in pts[..rows].iter().enumerate() {
        let mut xp = 1u64;
        for c in 0..=d_a {
            mat[row_idx][c] = xp;
            if c < d_a {
                xp = f.mul(xp, xi);
            }
        }
        let neg_yi = f.neg(yi);
        let mut xpy = neg_yi;
        for c in 0..=d_b {
            mat[row_idx][d_a + 1 + c] = xpy;
            if c < d_b {
                xpy = f.mul(xpy, xi);
            }
        }
    }

    // Counted RREF on `(B - 1) x B` evaluation matrix over F_p
    let mut piv_cols = Vec::with_capacity(rows);
    let mut r = 0usize;
    for c in 0..cols {
        let Some(piv) = (r..rows).find(|&i| mat[i][c] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        let lead = mat[r][c];
        if lead != 1 {
            let inv_p = f.inv(lead);
            for j in c..cols {
                if mat[r][j] != 0 {
                    mat[r][j] = f.mul(mat[r][j], inv_p);
                }
            }
        }
        for i in 0..rows {
            if i != r && mat[i][c] != 0 {
                let fac = mat[i][c];
                mat[i][c] = 0;
                for j in (c + 1)..cols {
                    let mrj = mat[r][j];
                    if mrj != 0 {
                        let prod = f.mul(fac, mrj);
                        mat[i][j] = if mat[i][j] == 0 {
                            f.neg(prod)
                        } else {
                            f.sub(mat[i][j], prod)
                        };
                    }
                }
            }
        }
        piv_cols.push(c);
        r += 1;
    }

    if r != rows {
        return Err(format!(
            "unexpected Riemann-Roch evaluation rank {r} != B - 1 = {rows}"
        ));
    }
    let free_col = (0..cols)
        .find(|c| !piv_cols.contains(c))
        .ok_or_else(|| "missing free column in (B - 1) x B RREF".to_string())?;

    let mut vec_ker = vec![0u64; cols];
    vec_ker[free_col] = 1;
    for (i, &pc) in piv_cols.iter().enumerate() {
        vec_ker[pc] = f.neg(mat[i][free_col]);
    }

    let a0 = poly_trim(vec_ker[..=d_a].to_vec());
    let b0 = poly_trim(vec_ker[(d_a + 1)..].to_vec());
    if a0.is_empty() || b0.is_empty() {
        return Err("degenerate A_0 or B_0 in RR-Pade kernel".into());
    }

    // Verify coprimality `gcd(A_0, B_0) == 1` and exact vanishing on all `B` points (including `P_B`!).
    let mut f_chk = CountedFp::new(p);
    if poly_gcd(&a0, &b0, &mut f_chk) != vec![1] {
        return Err("RR-Pade pair failed gcd(A_0, B_0) == 1".into());
    }
    let mut check_sum = None;
    let mut index_by_x = BTreeMap::new();
    for (idx, &pt) in pts.iter().enumerate() {
        check_sum = curve.add(check_sum, Some(pt));
        let av = poly_eval_uncounted(&a0, pt[0], p);
        let bv = poly_eval_uncounted(&b0, pt[0], p);
        if bv == 0 || av != ((pt[1] as u128 * bv as u128) % p as u128) as u64 {
            return Err(format!(
                "f_B(P_{idx}) failed to vanish on factor-base point {pt:?}"
            ));
        }
        index_by_x.insert(pt[0], idx);
    }
    if check_sum.is_some() {
        return Err("factor-base principal divisor sum_{i=1}^B P_i != O".into());
    }

    Ok(RrPadeFactorBase {
        points: pts,
        index_by_x,
        a0,
        b0,
        deg_a0_cap: d_a,
        deg_b0_cap: d_b,
        setup_ledger: f.ledger,
    })
}

/// Build the `B_0(x) = 1` Lagrange polynomial interpolant `y = h(x)` (`deg h <= B - 1`)
/// and monic membership polynomial `F_B(x) = prod_{i=1}^B (x - x_i)` on an existing
/// `B`-point factor base (for same-base `qq-horner` control comparison).
pub fn build_b0_one_lagrange_interpolant(
    points: &[EcPoint],
    _p: u64,
    f: &mut CountedFp,
) -> (Vec<u64>, Vec<u64>) {
    let mut member = vec![1u64];
    for &[xi, _] in points {
        let neg_x = f.neg(xi);
        member = poly_mul(&member, &[neg_x, 1], f);
    }
    let mut h = vec![];
    for &[xi, yi] in points {
        if yi == 0 {
            continue;
        }
        let neg_x = f.neg(xi);
        let (li, _) = poly_divrem(&member, &[neg_x, 1], f);
        let mut denom = 0u64;
        for &c in li.iter().rev() {
            let dm = f.mul(denom, xi);
            denom = f.add(dm, c);
        }
        let inv_denom = f.inv(denom);
        let weight = f.mul(yi, inv_denom);
        let term = poly_scale(&li, weight, f);
        h = poly_add(&h, &term, f);
    }
    (h, member)
}

/// Attempt to build a `B_0(x) = 1` split polynomial graph `y = h(x)` of degree `d`
/// (`B = 2*d` curve points where `h(x)^2 - (x^3 + a*x + b)` splits completely into `2*d`
/// distinct `F_p`-roots, e.g. `B = 6 => d = B - 3 = 3`, `B = 8 => d = 4`), recording
/// the number of rejected candidate polynomials before finding a split graph.
pub fn try_build_b0_one_split_graph(
    curve: &OrdinaryCurveFp,
    degree_d: usize,
    max_attempts: usize,
) -> Option<(Vec<EcPoint>, Vec<u64>, usize, FieldOpLedger)> {
    assert!(
        degree_d >= 2,
        "split polynomial graph requires degree d >= 2"
    );
    let p = curve.p;
    let mut f = CountedFp::new(p);
    // Collect `d + 1 + max_attempts` curve points to form deterministic `(d + 1)`-tuples.
    let mut pool = Vec::new();
    for x in 1..p {
        let rhs = curve.rhs(x);
        if let Some(y) = sqrt_mod_u64(rhs, p) {
            if y != 0 {
                pool.push([x, y]);
                if pool.len() >= degree_d + 16 {
                    break;
                }
            }
        }
    }
    if pool.len() < degree_d + 1 {
        return None;
    }

    let target_b = 2 * degree_d;
    let f_curve = vec![curve.b, curve.a, 0, 1];
    let mut rejections = 0usize;
    for attempt in 0..max_attempts {
        // Choose `d + 1` distinct-x points with deterministic sign pattern & window shift
        let shift = (attempt >> (degree_d + 1)) % (pool.len() - degree_d);
        let sign_mask = attempt & ((1usize << (degree_d + 1)) - 1);
        let mut interp_pts = Vec::with_capacity(degree_d + 1);
        for j in 0..=degree_d {
            let base = pool[shift + j];
            let y = if (sign_mask >> j) & 1 == 1 {
                p - base[1]
            } else {
                base[1]
            };
            interp_pts.push([base[0], y]);
        }
        let (h, _) = build_b0_one_lagrange_interpolant(&interp_pts, p, &mut f);
        if h.len() != degree_d + 1 {
            rejections += 1;
            continue;
        }
        let h2 = poly_mul(&h, &h, &mut f);
        let norm = poly_sub(&h2, &f_curve, &mut f);
        let Ok(roots) = super::poly_arith::cz_rational_roots(&norm, &mut f) else {
            rejections += 1;
            continue;
        };
        if roots.len() == target_b {
            let mut split_pts = Vec::with_capacity(target_b);
            let mut all_non_2torsion = true;
            for rx in roots {
                let ry = poly_eval_uncounted(&h, rx, p);
                if ry == 0 || !curve.on_curve(Some([rx, ry])) {
                    all_non_2torsion = false;
                    break;
                }
                split_pts.push([rx, ry]);
            }
            if all_non_2torsion {
                return Some((split_pts, h, rejections, f.ledger));
            }
        }
        rejections += 1;
    }
    None
}
