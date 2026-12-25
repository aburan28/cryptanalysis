//! `RR-Padé-S4` (`m = 3`, `(2, 1)`-weighted 2-variable `(s, u)` resultant eliminant
//! with fast subproduct-tree multipoint evaluation & polynomial interpolation in `F_p[u]`)
//! and coordinate-only cold Pure-IC ECDLP solver `solve_ecdlp_rr_pade_m3_pure_ic`.

use std::collections::BTreeSet;

use super::curve_gate::{assert_ordinary_nonspecial_curve, EcPoint, OrdinaryCurveFp};
use super::m2_four_branch::PureIcEcdlpReport;
use super::pade_graph::{build_rr_pade_factor_base, RrPadeFactorBase};
use super::poly_arith::{
    batch_invert_allow_zero, cz_rational_roots, poly_add, poly_eval, poly_eval_uncounted, poly_gcd,
    poly_scale, poly_shift, poly_sub, poly_trim, pseudo_resultant_unscaled, CountedFp,
    FieldOpLedger, SubproductTree,
};
use super::sparse_la_mod_n::{solve_sparse_system_mod_n, SparseModRow};

/// Bivariate polynomial in `(s, u)` stored as `coeffs_by_s[i] = C_i(u) in F_p[u]`,
/// representing `sum_i C_i(u) * s^i`.
pub type BivPolySu = Vec<Vec<u64>>;

fn biv_trim(mut p: BivPolySu) -> BivPolySu {
    for row in &mut p {
        *row = poly_trim(std::mem::take(row));
    }
    while p.last().is_some_and(|r| r.is_empty()) {
        p.pop();
    }
    p
}

pub fn biv_weighted_deg_2_1(p: &[Vec<u64>]) -> usize {
    let mut best = 0usize;
    for (i, row) in p.iter().enumerate() {
        if !row.is_empty() {
            best = best.max(2 * i + (row.len() - 1));
        }
    }
    best
}

pub fn biv_deg_s(p: &[Vec<u64>]) -> usize {
    p.len().saturating_sub(1)
}

pub fn biv_num_monomials(p: &[Vec<u64>]) -> usize {
    p.iter()
        .map(|row| row.iter().filter(|&&c| c != 0).count())
        .sum()
}

fn biv_sub_in_place(dst: &mut BivPolySu, src: &[Vec<u64>], f: &mut CountedFp) {
    if dst.len() < src.len() {
        dst.resize(src.len(), vec![]);
    }
    for (i, s_row) in src.iter().enumerate() {
        if !s_row.is_empty() {
            dst[i] = poly_sub(&dst[i], s_row, f);
        }
    }
    while dst.last().is_some_and(|r| r.is_empty()) {
        dst.pop();
    }
}

/// Shift `P(s, u)` by `s^ds * u^du` and scale by `scalar in F_p`.
fn biv_shift_scale(
    p_in: &[Vec<u64>],
    ds: usize,
    du: usize,
    scalar: u64,
    f: &mut CountedFp,
) -> BivPolySu {
    let sc = scalar % f.p;
    if sc == 0 || p_in.is_empty() {
        return vec![];
    }
    let mut out: BivPolySu = vec![vec![]; p_in.len() + ds];
    for (i, row) in p_in.iter().enumerate() {
        if row.is_empty() {
            continue;
        }
        let scaled = poly_scale(row, sc, f);
        if scaled.is_empty() {
            continue;
        }
        if du == 0 {
            out[i + ds] = scaled;
        } else {
            let mut shifted = vec![0u64; scaled.len() + du];
            shifted[du..].copy_from_slice(&scaled);
            out[i + ds] = shifted;
        }
    }
    biv_trim(out)
}

pub fn eval_biv_at_u(p_in: &[Vec<u64>], u_val: u64, f: &mut CountedFp) -> Vec<u64> {
    if p_in.is_empty() {
        return vec![];
    }
    let mut out = vec![0u64; p_in.len()];
    for (i, row) in p_in.iter().enumerate() {
        if !row.is_empty() {
            out[i] = poly_eval(row, u_val, f);
        }
    }
    poly_trim(out)
}

/// Build the `(2, 1)`-weighted bivariate remainder system `(R_2(s, u), R_1(s, u), R_0(s, u))`
/// of `P_{s, u}(z) = u*A_0(z + x_R) - B_0(z + x_R)*(-y_R*u + s*z + z^2)` modulo
/// `N_{s, u}(z) = z^3 + (2*s - u^2)*z^2 + (s^2 - 2*y_R*u - 3*x_R*u^2)*z - (2*y_R*s*u + (3*x_R^2 + a)*u^2)`.
///
/// Satisfies `wt_{(2, 1)}(R_2) <= B - 3`, `wt_{(2, 1)}(R_1) <= B - 1`, `wt_{(2, 1)}(R_0) <= B - 2`,
/// and `deg_s(R_j) <= floor((B - 1) / 2)`.
pub fn rr_pade_m3_build_bivariate_system(
    curve: &OrdinaryCurveFp,
    a0: &[u64],
    b0: &[u64],
    r_target: EcPoint,
    f: &mut CountedFp,
) -> (BivPolySu, BivPolySu, BivPolySu) {
    let p = curve.p;
    let [xr, yr] = r_target;
    let a_sh = poly_shift(a0, xr, f);
    let b_sh = poly_shift(b0, xr, f);

    let max_dz = a_sh.len().max(b_sh.len() + 2).max(3);
    let mut pz: Vec<BivPolySu> = vec![vec![]; max_dz];

    // u * A_sh(z)
    for (k, &c) in a_sh.iter().enumerate() {
        if c != 0 {
            if pz[k].is_empty() {
                pz[k].push(vec![0, c]);
            } else {
                pz[k][0] = poly_add(&pz[k][0], &[0, c], f);
            }
        }
    }

    // -B_sh(z) * (-y_R*u + s*z + z^2) = (y_R*u)*B_sh(z) - s*z*B_sh(z) - z^2*B_sh(z)
    for (k, &c) in b_sh.iter().enumerate() {
        if c == 0 {
            continue;
        }
        let cy = f.mul(c, yr);
        if cy != 0 {
            if pz[k].is_empty() {
                pz[k].push(vec![0, cy]);
            } else {
                pz[k][0] = poly_add(&pz[k][0], &[0, cy], f);
            }
        }
        let neg_c = f.neg(c);
        // -c * s * z^{k + 1}
        if pz[k + 1].len() < 2 {
            pz[k + 1].resize(2, vec![]);
        }
        pz[k + 1][1] = poly_add(&pz[k + 1][1], &[neg_c], f);
        // -c * z^{k + 2}
        if pz[k + 2].is_empty() {
            pz[k + 2].push(vec![neg_c]);
        } else {
            pz[k + 2][0] = poly_add(&pz[k + 2][0], &[neg_c], f);
        }
    }

    for item in &mut pz {
        *item = biv_trim(std::mem::take(item));
    }

    let two_mod = 2 % p;
    let neg_one = p - 1;
    let two_yr = f.add(yr, yr);
    let neg_2yr = f.neg(two_yr);
    let three_xr = f.mul(3 % p, xr);
    let neg_3xr = f.neg(three_xr);
    let three_xr2 = f.mul(three_xr, xr);
    let three_xr2_a = f.add(three_xr2, curve.a);
    let neg_3xr2_a = f.neg(three_xr2_a);

    // Sparse weighted reduction modulo N_{s, u}(z)
    for deg in (3..pz.len()).rev() {
        let lead = std::mem::take(&mut pz[deg]);
        if lead.is_empty() {
            continue;
        }
        // P[deg - 1] -= lead * (2*s - u^2)
        let c2_t1 = biv_shift_scale(&lead, 1, 0, two_mod, f);
        let c2_t2 = biv_shift_scale(&lead, 0, 2, neg_one, f);
        biv_sub_in_place(&mut pz[deg - 1], &c2_t1, f);
        biv_sub_in_place(&mut pz[deg - 1], &c2_t2, f);

        // P[deg - 2] -= lead * (s^2 - 2*y_R*u - 3*x_R*u^2)
        let c1_t1 = biv_shift_scale(&lead, 2, 0, 1, f);
        let c1_t2 = biv_shift_scale(&lead, 0, 1, neg_2yr, f);
        let c1_t3 = biv_shift_scale(&lead, 0, 2, neg_3xr, f);
        biv_sub_in_place(&mut pz[deg - 2], &c1_t1, f);
        biv_sub_in_place(&mut pz[deg - 2], &c1_t2, f);
        biv_sub_in_place(&mut pz[deg - 2], &c1_t3, f);

        // P[deg - 3] -= lead * (-2*y_R*s*u - (3*x_R^2 + a)*u^2)
        let c0_t1 = biv_shift_scale(&lead, 1, 1, neg_2yr, f);
        let c0_t2 = biv_shift_scale(&lead, 0, 2, neg_3xr2_a, f);
        biv_sub_in_place(&mut pz[deg - 3], &c0_t1, f);
        biv_sub_in_place(&mut pz[deg - 3], &c0_t2, f);
    }

    let r2 = biv_trim(std::mem::take(&mut pz[2]));
    let r1 = biv_trim(std::mem::take(&mut pz[1]));
    let r0 = biv_trim(std::mem::take(&mut pz[0]));
    (r2, r1, r0)
}

/// Non-enumerative `(2, 1)`-weighted bivariate resultant solver for `m = 3` (`S_4`)
/// returning all sorted distinct 3-summand factor-base triples `(i_1, i_2, i_3)`
/// such that `P_{i_1} + P_{i_2} + P_{i_3} == R`.
///
/// Uses `SubproductTree` fast multipoint evaluation + shared-barycentric fast polynomial
/// interpolation in `F_p[u]` + batch-inverted PRS scalar resultants for true `O~(B^3)` scaling.
pub fn rr_pade_m3_resultant_solve(
    curve: &OrdinaryCurveFp,
    fb: &RrPadeFactorBase,
    r_target: EcPoint,
    f: &mut CountedFp,
) -> Result<Vec<[usize; 3]>, String> {
    let p = curve.p;
    let [xr, yr] = r_target;
    let (r2, r1, r0) = rr_pade_m3_build_bivariate_system(curve, &fb.a0, &fb.b0, r_target, f);
    if r2.is_empty() || r1.is_empty() {
        return Ok(vec![]);
    }

    let w2 = biv_weighted_deg_2_1(&r2);
    let w1 = biv_weighted_deg_2_1(&r1);
    let w0 = biv_weighted_deg_2_1(&r0);
    let ds2 = biv_deg_s(&r2);
    let ds1 = biv_deg_s(&r1);
    let ds0 = biv_deg_s(&r0);

    if ds2 == 0 && ds1 == 0 {
        return Ok(vec![]);
    }

    // Exact weighted Sylvester resultant u-degree bound: `d_1 * w_2 + d_2 * w_1 - 2 * d_1 * d_2`
    let deg_e1 = (ds1 * w2 + ds2 * w1).saturating_sub(2 * ds1 * ds2);
    let deg_e0 = if r0.is_empty() {
        0
    } else {
        (ds0 * w2 + ds2 * w0).saturating_sub(2 * ds0 * ds2)
    };
    let d_e = deg_e1.max(deg_e0);
    let num_samples = d_e + 1;

    // Select `num_samples` safe evaluation points `u_k in F_p^*` where leading `s`-coeffs
    // `l_2(u_k), l_1(u_k), l_0(u_k)` do not vanish, preventing Sylvester degree drop!
    let lead2 = &r2[ds2];
    let lead1 = &r1[ds1];
    let lead0 = if r0.is_empty() {
        &[][..]
    } else {
        r0[ds0].as_slice()
    };

    let mut us = Vec::with_capacity(num_samples);
    let mut u_cand = 1u64;
    while us.len() < num_samples && u_cand < p {
        if poly_eval_uncounted(lead2, u_cand, p) != 0
            && poly_eval_uncounted(lead1, u_cand, p) != 0
            && (lead0.is_empty() || poly_eval_uncounted(lead0, u_cand, p) != 0)
        {
            us.push(u_cand);
        }
        u_cand += 1;
    }
    if us.len() < num_samples {
        return Err(format!(
            "field modulus p = {p} too small for Bezout resultant interpolation degree D_E = {d_e}"
        ));
    }

    // Build shared subproduct tree over `us`
    let tree = SubproductTree::build(&us, f);

    // Evaluate all `C_{j, i}(u)` across `us` via subproduct-tree multipoint evaluation!
    let eval_biv_all = |biv: &[Vec<u64>], f_ctx: &mut CountedFp| -> Vec<Vec<u64>> {
        let mut by_sample = vec![vec![0u64; biv.len()]; num_samples];
        for (s_pow, coeff_u) in biv.iter().enumerate() {
            if coeff_u.is_empty() {
                continue;
            }
            let vals = tree.multipoint_eval(coeff_u, f_ctx);
            for (k, &v) in vals.iter().enumerate() {
                by_sample[k][s_pow] = v;
            }
        }
        for sample_poly in &mut by_sample {
            *sample_poly = poly_trim(std::mem::take(sample_poly));
        }
        by_sample
    };

    let p2_samples = eval_biv_all(&r2, f);
    let p1_samples = eval_biv_all(&r1, f);
    let p0_samples = if r0.is_empty() {
        vec![]
    } else {
        eval_biv_all(&r0, f)
    };

    // Compute inversion-free scalar resultants `(num, den)` at all `num_samples` nodes
    let mut nums1 = vec![0u64; num_samples];
    let mut nums0 = vec![0u64; num_samples];
    let mut all_dens = Vec::with_capacity(2 * num_samples);

    for k in 0..num_samples {
        let (n1, d1) = pseudo_resultant_unscaled(&p2_samples[k], &p1_samples[k], f);
        nums1[k] = n1;
        all_dens.push(d1);
    }
    if !r0.is_empty() {
        for k in 0..num_samples {
            let (n0, d0) = pseudo_resultant_unscaled(&p2_samples[k], &p0_samples[k], f);
            nums0[k] = n0;
            all_dens.push(d0);
        }
    }

    // Batch-invert all resultant denominators in ONE field inversion!
    let inv_dens = batch_invert_allow_zero(&all_dens, f);
    let mut e1_vals = vec![0u64; num_samples];
    for k in 0..num_samples {
        if nums1[k] != 0 {
            e1_vals[k] = if all_dens[k] == 1 {
                nums1[k]
            } else {
                f.mul(nums1[k], inv_dens[k])
            };
        }
    }

    // Fast subproduct-tree polynomial interpolation in F_p[u] (sharing barycentric weights!)
    let inv_derivs = tree.barycentric_inv_derivatives(f);
    let e1_u = tree.interpolate_with_weights(&e1_vals, &inv_derivs, f);
    let mut g_u = if r0.is_empty() {
        e1_u
    } else {
        let mut e0_vals = vec![0u64; num_samples];
        for k in 0..num_samples {
            if nums0[k] != 0 {
                let d0 = all_dens[num_samples + k];
                e0_vals[k] = if d0 == 1 {
                    nums0[k]
                } else {
                    f.mul(nums0[k], inv_dens[num_samples + k])
                };
            }
        }
        let e0_u = tree.interpolate_with_weights(&e0_vals, &inv_derivs, f);
        poly_gcd(&e1_u, &e0_u, f)
    };

    // Strip any `u^k` factor at `u = 0` (projective infinity of `w_2 = 1 / u`)
    let nz_start = g_u.iter().position(|&c| c != 0).unwrap_or(g_u.len());
    g_u.drain(0..nz_start);
    if g_u.len() <= 1 {
        return Ok(vec![]);
    }

    let mut triples: BTreeSet<[usize; 3]> = BTreeSet::new();
    let two_yr = f.add(yr, yr);
    let three_xr = f.mul(3 % p, xr);
    let three_xr2 = f.mul(three_xr, xr);
    let three_xr2_a = f.add(three_xr2, curve.a);

    for u_star in cz_rational_roots(&g_u, f)? {
        if u_star == 0 {
            continue;
        }
        let p2_u = eval_biv_at_u(&r2, u_star, f);
        let p1_u = eval_biv_at_u(&r1, u_star, f);
        let mut gs = poly_gcd(&p2_u, &p1_u, f);
        if !r0.is_empty() && gs.len() > 1 {
            let p0_u = eval_biv_at_u(&r0, u_star, f);
            gs = poly_gcd(&gs, &p0_u, f);
        }
        if gs.len() <= 1 {
            continue;
        }
        for s_star in cz_rational_roots(&gs, f)? {
            // Factor monic cubic `N_{s*, u*}(z) = z^3 + c_2*z^2 + c_1*z + c_0`
            let u2 = f.mul(u_star, u_star);
            let two_s = f.add(s_star, s_star);
            let c2_v = f.sub(two_s, u2);
            let s2 = f.mul(s_star, s_star);
            let two_yr_u = f.mul(two_yr, u_star);
            let three_xr_u2 = f.mul(three_xr, u2);
            let s2_m_2yru = f.sub(s2, two_yr_u);
            let c1_v = f.sub(s2_m_2yru, three_xr_u2);
            let su = f.mul(s_star, u_star);
            let term_a = f.mul(two_yr, su);
            let term_b = f.mul(three_xr2_a, u2);
            let sum_ab = f.add(term_a, term_b);
            let c0_v = f.neg(sum_ab);

            let cubic_z = vec![c0_v, c1_v, c2_v, 1];
            let z_roots = cz_rational_roots(&cubic_z, f)?;
            if z_roots.len() == 3 {
                let x0 = f.add(z_roots[0], xr);
                let x1 = f.add(z_roots[1], xr);
                let x2 = f.add(z_roots[2], xr);
                let (Some(&i0), Some(&i1), Some(&i2)) = (
                    fb.index_by_x.get(&x0),
                    fb.index_by_x.get(&x1),
                    fb.index_by_x.get(&x2),
                ) else {
                    continue;
                };
                let mut arr = [i0, i1, i2];
                arr.sort_unstable();
                if arr[0] != arr[1] && arr[1] != arr[2] {
                    let s12 =
                        curve.add_counted(Some(fb.points[arr[0]]), Some(fb.points[arr[1]]), f);
                    let s123 = curve.add_counted(s12, Some(fb.points[arr[2]]), f);
                    if s123 == Some(r_target) {
                        triples.insert(arr);
                    }
                }
            }
        }
    }

    Ok(triples.into_iter().collect())
}

/// Summary row for `RR-Padé-S4` (`m = 3`) counted-operation scaling sweep across `B`,
/// paired with same-curve, same-target `EQ-SBM` multiset evaluation on identical `(E/F_p, B, R)`.
#[derive(Clone, Debug)]
pub struct M3ScalingBenchmarkRow {
    pub p: u64,
    pub order: u64,
    pub j_invariant: u64,
    pub b_size: usize,
    pub wt_r2: usize,
    pub wt_r1: usize,
    pub wt_r0: usize,
    pub deg_s_max: usize,
    pub bezout_deg_u: usize,
    pub unsat_ops_fermat: u64,
    pub sat_ops_fermat: u64,
    pub eq_sbm_same_curve_unsat_ops: u64,
    pub eq_sbm_same_curve_sat_ops: u64,
    pub sat_recovered_planted: bool,
}

/// Measure `RR-Padé-S4` (`m = 3`) operation counts and `(2, 1)`-weighted degree bounds
/// on both a deterministic UNSAT query and a planted 3-summand SAT query at width `B`.
pub fn benchmark_rr_pade_s4_at_b(
    curve: &OrdinaryCurveFp,
    b_size: usize,
) -> Result<M3ScalingBenchmarkRow, String> {
    let _ = assert_ordinary_nonspecial_curve(
        curve.p,
        curve.a,
        curve.b,
        Some(curve.order),
        Some(b_size),
    )?;
    let fb = build_rr_pade_factor_base(curve, b_size)?;

    // Planted 3-summand target `P_0 + P_2 + P_{B - 2}`
    let i_a = 0usize;
    let i_b = 2.min(b_size - 2);
    let i_c = b_size - 2;
    let s_ab = curve.add(Some(fb.points[i_a]), Some(fb.points[i_b]));
    let r_sat = curve
        .add(s_ab, Some(fb.points[i_c]))
        .ok_or_else(|| "unexpected identity on planted m=3 sum".to_string())?;

    let mut f_deg = CountedFp::new(curve.p);
    let (r2, r1, r0) = rr_pade_m3_build_bivariate_system(curve, &fb.a0, &fb.b0, r_sat, &mut f_deg);
    let wt2 = biv_weighted_deg_2_1(&r2);
    let wt1 = biv_weighted_deg_2_1(&r1);
    let wt0 = biv_weighted_deg_2_1(&r0);
    let ds_max = biv_deg_s(&r2).max(biv_deg_s(&r1)).max(biv_deg_s(&r0));
    let bezout_u = (biv_deg_s(&r1) * wt2 + biv_deg_s(&r2) * wt1)
        .saturating_sub(2 * biv_deg_s(&r1) * biv_deg_s(&r2));

    let mut f_sat = CountedFp::new(curve.p);
    let sat_hits = rr_pade_m3_resultant_solve(curve, &fb, r_sat, &mut f_sat)?;
    let mut expected = [i_a, i_b, i_c];
    expected.sort_unstable();
    let sat_ok = sat_hits.contains(&expected);
    if !sat_ok {
        return Err(format!(
            "RR-Pade-S4 missed planted triple {expected:?} at B = {b_size} (got {sat_hits:?})"
        ));
    }

    let domain_d: Vec<u64> = fb.points.iter().map(|pt| pt[0]).collect();
    let eq_sat = super::eq_sbm_multiset::eq_sbm_s4_reduced_grevlex_basis(
        &domain_d, r_sat[0], curve.a, curve.b, curve.p,
    );
    let eq_sat_ops = eq_sat.ledger.fermat_ops();

    // Deterministic UNSAT target search (first multiple `[k]P_0` with zero 3-summand hits
    // across all sign combinations, i.e., `S_4(x_1, x_2, x_3, x_R) != 0` on `Sym^3(D)`)
    let mut unsat_ops = 0u64;
    let mut eq_unsat_ops = 0u64;
    for k in 7..(curve.order.min(500)) {
        if let Some(r_cand) = curve.scalar_mul(Some(fb.points[0]), k) {
            if fb.index_by_x.contains_key(&r_cand[0]) {
                continue;
            }
            let eq_u = super::eq_sbm_multiset::eq_sbm_s4_reduced_grevlex_basis(
                &domain_d, r_cand[0], curve.a, curve.b, curve.p,
            );
            if eq_u.zero_orbits_s != 0 {
                continue;
            }
            let mut f_u = CountedFp::new(curve.p);
            let hits = rr_pade_m3_resultant_solve(curve, &fb, r_cand, &mut f_u)?;
            if hits.is_empty() {
                unsat_ops = f_u.ledger.fermat_ops();
                eq_unsat_ops = eq_u.ledger.fermat_ops();
                break;
            }
        }
    }

    Ok(M3ScalingBenchmarkRow {
        p: curve.p,
        order: curve.order,
        j_invariant: curve.j_invariant,
        b_size,
        wt_r2: wt2,
        wt_r1: wt1,
        wt_r0: wt0,
        deg_s_max: ds_max,
        bezout_deg_u: bezout_u,
        unsat_ops_fermat: unsat_ops,
        sat_ops_fermat: f_sat.ledger.fermat_ops(),
        eq_sbm_same_curve_unsat_ops: eq_unsat_ops,
        eq_sbm_same_curve_sat_ops: eq_sat_ops,
        sat_recovered_planted: sat_ok,
    })
}

/// Coordinate-only cold Pure-IC ECDLP solver using `RR-Padé-S4` (`m = 3` bivariate resultant
/// with subproduct-tree fast interpolation), free Abel-Jacobi principal-divisor row
/// `sum_{i=1}^B log_G(P_i) == 0 (mod n)`, Sparse Wiedemann over `Z/nZ`, and `[x]G == Q` verification.
pub fn solve_ecdlp_rr_pade_m3_pure_ic(
    curve: &OrdinaryCurveFp,
    g: EcPoint,
    q: EcPoint,
    b_size: usize,
) -> Result<PureIcEcdlpReport, String> {
    let certified = assert_ordinary_nonspecial_curve(
        curve.p,
        curve.a,
        curve.b,
        Some(curve.order),
        Some(b_size),
    )?;
    if !certified.on_curve(Some(g)) || !certified.on_curve(Some(q)) {
        return Err("generator G or target Q does not lie on E(F_p)".into());
    }
    let n = certified.order;
    if g == q {
        let mut f_ver = CountedFp::new(certified.p);
        let ok = certified.scalar_mul_counted(Some(g), 1, &mut f_ver) == Some(q);
        return Ok(PureIcEcdlpReport {
            solver_name: "RR-Pade-S4-m3-Pure-IC",
            p: certified.p,
            order: n,
            j_invariant: certified.j_invariant,
            b_size,
            trials: 0,
            relations: 0,
            free_abel_jacobi_row_used: false,
            used_sparse_wiedemann: false,
            wiedemann_krylov_degree: 0,
            recovered_scalar: 1,
            verified_on_curve: ok,
            setup_ledger: FieldOpLedger::default(),
            target_sampling_ledger: FieldOpLedger::default(),
            decomp_ledger: FieldOpLedger::default(),
            la_mod_n_ledger: FieldOpLedger::default(),
            verify_ledger: f_ver.ledger,
        });
    }

    let fb = build_rr_pade_factor_base(&certified, b_size)?;
    let mut rows: Vec<SparseModRow> = Vec::new();

    // Free exact Abel-Jacobi principal-divisor row: sum_{i=0}^{B-1} log_G(P_i) == 0 (mod n).
    let aj_terms: Vec<(usize, i64)> = (0..b_size).map(|i| (i, 1i64)).collect();
    rows.push(SparseModRow::normalized(&aj_terms, 0, n));

    if let Some(&idx_g) = fb.index_by_x.get(&g[0]) {
        let sgn = if fb.points[idx_g][1] == g[1] {
            1i64
        } else {
            -1i64
        };
        rows.push(SparseModRow::normalized(&[(idx_g, sgn)], 1, n));
    }

    let mut f_samp = CountedFp::new(certified.p);
    let du0 = 13u64 % n;
    let dv0 = 37u64 % n;
    let step_g0 = certified.scalar_mul_counted(Some(g), du0, &mut f_samp);
    let step_q0 = certified.scalar_mul_counted(Some(q), dv0, &mut f_samp);
    let step_pt0 = certified.add_counted(step_g0, step_q0, &mut f_samp);

    let du1 = 23u64 % n;
    let dv1 = 11u64 % n;
    let step_g1 = certified.scalar_mul_counted(Some(g), du1, &mut f_samp);
    let step_q1 = certified.scalar_mul_counted(Some(q), dv1, &mut f_samp);
    let step_pt1 = certified.add_counted(step_g1, step_q1, &mut f_samp);

    let mut u_cur = 3u64 % n;
    let mut v_cur = 7u64 % n;
    let init_g = certified.scalar_mul_counted(Some(g), u_cur, &mut f_samp);
    let init_q = certified.scalar_mul_counted(Some(q), v_cur, &mut f_samp);
    let mut r_cur = certified.add_counted(init_g, init_q, &mut f_samp);

    let mut f_decomp = CountedFp::new(certified.p);
    let mut la_total = FieldOpLedger::default();
    let max_trials = (20 * n as usize).max(2048);
    let mut last_rank_try_rows = 0usize;

    for trial in 1..=max_trials {
        let (du, dv, step_pt) = if trial & 1 == 1 {
            (du0, dv0, step_pt0)
        } else {
            (du1, dv1, step_pt1)
        };
        r_cur = certified.add_counted(r_cur, step_pt, &mut f_samp);
        u_cur = (u_cur + du) % n;
        v_cur = (v_cur + dv) % n;

        if u_cur == 0 && v_cur == 0 {
            continue;
        }
        if let Some(r_pt) = r_cur {
            let neg_r = certified.neg(Some(r_pt)).unwrap();
            for (sgn, r_try) in [(1i64, r_pt), (-1i64, neg_r)] {
                let triples = rr_pade_m3_resultant_solve(&certified, &fb, r_try, &mut f_decomp)?;
                for [i1, i2, i3] in triples {
                    let raw = [(i1, sgn), (i2, sgn), (i3, sgn), (b_size, -(v_cur as i64))];
                    rows.push(SparseModRow::normalized(&raw, u_cur as i64, n));
                }
            }
        } else if v_cur != 0 {
            rows.push(SparseModRow::normalized(
                &[(b_size, v_cur as i64)],
                -(u_cur as i64),
                n,
            ));
        }

        if rows.len() >= b_size + 2 && rows.len() > last_rank_try_rows {
            last_rank_try_rows = rows.len();
            if let Some(la_out) = solve_sparse_system_mod_n(&rows, b_size + 1, n) {
                la_total.add_assign(&la_out.ledger);
                let x_rec = la_out.solution[b_size] % n;
                let mut f_ver = CountedFp::new(certified.p);
                let check_pt = certified.scalar_mul_counted(Some(g), x_rec, &mut f_ver);
                if check_pt != Some(q) {
                    return Err(format!(
                        "on-curve verification [x]G == Q failed for m=3 x = {x_rec}"
                    ));
                }
                return Ok(PureIcEcdlpReport {
                    solver_name: "RR-Pade-S4-m3-Pure-IC",
                    p: certified.p,
                    order: n,
                    j_invariant: certified.j_invariant,
                    b_size,
                    trials: trial,
                    relations: rows.len(),
                    free_abel_jacobi_row_used: true,
                    used_sparse_wiedemann: la_out.used_wiedemann,
                    wiedemann_krylov_degree: la_out.wiedemann_degree,
                    recovered_scalar: x_rec,
                    verified_on_curve: true,
                    setup_ledger: fb.setup_ledger,
                    target_sampling_ledger: f_samp.ledger,
                    decomp_ledger: f_decomp.ledger,
                    la_mod_n_ledger: la_total,
                    verify_ledger: f_ver.ledger,
                });
            }
        }
    }

    Err(format!(
        "RR-Pade-S4 Pure-IC solver reached trial cap {max_trials} on E/F_{} (rows = {})",
        certified.p,
        rows.len()
    ))
}
