//! `RR-Padé-4B` (`m = 2`, complete 4-sign-branch univariate Padé-Vieta eliminant),
//! head-to-head counted-operation comparison against `f4_fp` Dense 3-variable F4
//! and `qq-horner` (`B_0 = 1`), and coordinate-only cold Pure-IC ECDLP solver
//! `solve_ecdlp_rr_pade_m2_pure_ic` with `[x]G == Q` verification.

use std::collections::{BTreeMap, BTreeSet};

use super::super::f4_fp::{
    addmod, eval, f4, invmod, mulmod, normalise, powmod, reduce, with_field_op_counting, F4Options,
    Ordering, Poly,
};
use super::super::groebner_f4::cmp_monomial;
use super::curve_gate::{assert_ordinary_nonspecial_curve, EcPoint, OrdinaryCurveFp};
use super::pade_graph::{
    build_b0_one_lagrange_interpolant, build_rr_pade_factor_base, try_build_b0_one_split_graph,
    RrPadeFactorBase,
};
use super::poly_arith::{
    cz_rational_roots, poly_add, poly_eval, poly_gcd, poly_mul, poly_neg, poly_scale, poly_shift,
    poly_sub, poly_trim, CountedFp, FieldOpLedger,
};
use super::sparse_la_mod_n::{solve_sparse_system_mod_n, SparseModRow};

/// Canonical signed 2-summand witness `[(i_1, eps_1), (i_2, eps_2)]` (`(i_1, eps_1) <= (i_2, eps_2)`)
/// certifying `eps_1 * P_{i_1} + eps_2 * P_{i_2} == R` on `E(F_p)`.
pub type SignedM2Witness = [(usize, i8); 2];

fn canonical_m2_witness(t1: (usize, i8), t2: (usize, i8)) -> SignedM2Witness {
    if t1 <= t2 {
        [t1, t2]
    } else {
        [t2, t1]
    }
}

/// Complete 4-sign-branch univariate Padé-Vieta `m = 2` solver (`RR-Padé-4B`).
/// Eliminates `z = x - x_R` modulo `N_lambda(z) = z^2 + (3*x_R - lambda^2)*z + (3*x_R^2 + a + 2*y_R*lambda)`
/// with ZERO multivariate Gröbner/F4 work.
pub fn rr_pade_4branch_m2_solve(
    curve: &OrdinaryCurveFp,
    fb: &RrPadeFactorBase,
    r_target: EcPoint,
    f: &mut CountedFp,
) -> Result<Vec<SignedM2Witness>, String> {
    let p = curve.p;
    let [xr, yr] = r_target;
    let mut rels: BTreeSet<SignedM2Witness> = BTreeSet::new();

    let three_xr = f.mul(3 % p, xr);
    let c1_lam = vec![three_xr, 0, p - 1]; // 3*x_R - lambda^2
    let three_xr_sq = f.mul(three_xr, xr);
    let three_xr_sq_a = f.add(three_xr_sq, curve.a);
    let two_yr = f.add(yr, yr);
    let c0_lam = poly_trim(vec![three_xr_sq_a, two_yr]); // (3*x_R^2 + a) + 2*y_R*lambda
    let inv2 = p.div_ceil(2);

    // 1. Degree-4 tangent double check `[+-2]P_i == R` via `disc(lambda) = c_1(lambda)^2 - 4*c_0(lambda) = 0`.
    let c1_sq = poly_mul(&c1_lam, &c1_lam, f);
    let four_c0 = poly_scale(&c0_lam, 4 % p, f);
    let disc_poly = poly_sub(&c1_sq, &four_c0, f);
    for lam in cz_rational_roots(&disc_poly, f)? {
        let lam2 = f.mul(lam, lam);
        let c1_v = f.sub(three_xr, lam2);
        let neg_c1_v = f.neg(c1_v);
        let z1 = f.mul(neg_c1_v, inv2);
        let x1 = f.add(z1, xr);
        if let Some(&idx) = fb.index_by_x.get(&x1) {
            let pi = fb.points[idx];
            if let Some(p2) = curve.add_counted(Some(pi), Some(pi), f) {
                if p2 == r_target {
                    rels.insert([(idx, 1), (idx, 1)]);
                } else if curve.neg(Some(p2)) == Some(r_target) {
                    rels.insert([(idx, -1), (idx, -1)]);
                }
            }
        }
    }

    // 2. Collinear-with-target (`x_1 == x_R`, i.e. `z_1 == 0`) edge case in O(1) ops.
    if let Some(&idx_k) = fb.index_by_x.get(&xr) {
        let pk = fb.points[idx_k];
        if let Some(p2k) = curve.add_counted(Some(pk), Some(pk), f) {
            if let Some(&idx_j) = fb.index_by_x.get(&p2k[0]) {
                let pj = fb.points[idx_j];
                for e1 in [1i8, -1] {
                    for e2 in [1i8, -1] {
                        let pt1 = if e1 == 1 {
                            Some(pk)
                        } else {
                            curve.neg(Some(pk))
                        };
                        let pt2 = if e2 == 1 {
                            Some(pj)
                        } else {
                            curve.neg(Some(pj))
                        };
                        if curve.add_counted(pt1, pt2, f) == Some(r_target) {
                            rels.insert(canonical_m2_witness((idx_k, e1), (idx_j, e2)));
                        }
                    }
                }
            }
        }
    }

    // 3. Single shifted reduction of `A_0(z + x_R)` and `B_0(z + x_R)*(lambda*z - y_R)` mod `N_lambda(z)`.
    let a_sh = poly_shift(&fb.a0, xr, f);
    let b_sh = poly_shift(&fb.b0, xr, f);

    let reduce_z_mod_n = |mut pz: Vec<Vec<u64>>, f_ctx: &mut CountedFp| -> (Vec<u64>, Vec<u64>) {
        for deg in (2..pz.len()).rev() {
            let lead = std::mem::take(&mut pz[deg]);
            if lead.is_empty() {
                continue;
            }
            let prod1 = poly_mul(&lead, &c1_lam, f_ctx);
            let prod0 = poly_mul(&lead, &c0_lam, f_ctx);
            pz[deg - 1] = poly_sub(&pz[deg - 1], &prod1, f_ctx);
            pz[deg - 2] = poly_sub(&pz[deg - 2], &prod0, f_ctx);
        }
        let r1 = if pz.len() > 1 {
            std::mem::take(&mut pz[1])
        } else {
            vec![]
        };
        let r0 = if !pz.is_empty() {
            std::mem::take(&mut pz[0])
        } else {
            vec![]
        };
        (r1, r0)
    };

    let a_pz: Vec<Vec<u64>> = a_sh
        .iter()
        .map(|&c| if c == 0 { vec![] } else { vec![c] })
        .collect();
    let (a1, a0) = reduce_z_mod_n(a_pz, f);

    let mut bl_pz: Vec<Vec<u64>> = vec![vec![]; b_sh.len() + 1];
    let neg_yr = f.neg(yr);
    for (k, &c) in b_sh.iter().enumerate() {
        if c != 0 {
            if neg_yr != 0 {
                let cy = f.mul(neg_yr, c);
                bl_pz[k] = poly_add(&bl_pz[k], &[cy], f);
            }
            bl_pz[k + 1] = poly_add(&bl_pz[k + 1], &[0, c], f);
        }
    }
    let (b1, b0) = reduce_z_mod_n(bl_pz, f);

    // 4. Three 1D univariate GCDs covering all four sign branches `(++, --, +-, -+)`:
    let alp_p = poly_sub(&a1, &b1, f);
    let bet_p = poly_sub(&a0, &b0, f);
    let g_pp = poly_gcd(&alp_p, &bet_p, f);

    let alp_m = poly_add(&a1, &b1, f);
    let bet_m = poly_add(&a0, &b0, f);
    let g_mm = poly_gcd(&alp_m, &bet_m, f);

    let a1_sq_m_b1_sq = poly_mul(&alp_p, &alp_m, f);
    let a0_sq_m_b0_sq = poly_mul(&bet_p, &bet_m, f);
    let a1a0 = poly_mul(&a1, &a0, f);
    let b1b0 = poly_mul(&b1, &b0, f);
    let cross = poly_sub(&a1a0, &b1b0, f);
    let two_cross = poly_add(&cross, &cross, f);
    let c1_diff = poly_mul(&c1_lam, &a1_sq_m_b1_sq, f);
    let c0_diff = poly_mul(&c0_lam, &a1_sq_m_b1_sq, f);
    let m1 = poly_sub(&two_cross, &c1_diff, f);
    let m0 = poly_sub(&a0_sq_m_b0_sq, &c0_diff, f);
    let g_pm = poly_gcd(&m1, &m0, f);

    let mut candidate_lams = BTreeSet::new();
    for g_poly in [&g_pp, &g_mm, &g_pm] {
        for lam in cz_rational_roots(g_poly, f)? {
            candidate_lams.insert(lam);
        }
    }

    // 5. Recover `(z_1, z_2)` from `z^2 + c_1(lam)*z + c_0(lam) = 0` and verify witnesses on-curve.
    for lam in candidate_lams {
        let lam2 = f.mul(lam, lam);
        let bq = f.sub(three_xr, lam2);
        let two_yr_lam = f.mul(two_yr, lam);
        let cq = f.add(three_xr_sq_a, two_yr_lam);
        let bq2 = f.mul(bq, bq);
        let four_cq = f.mul(4 % p, cq);
        let disc = f.sub(bq2, four_cq);
        let Some(sq) = f.sqrt_counted(disc) else {
            continue;
        };
        let neg_bq = f.neg(bq);
        let s1 = f.add(neg_bq, sq);
        let z1 = f.mul(s1, inv2);
        let s2 = f.sub(neg_bq, sq);
        let z2 = f.mul(s2, inv2);
        let x1 = f.add(z1, xr);
        let x2 = f.add(z2, xr);
        let (Some(&i1), Some(&i2)) = (fb.index_by_x.get(&x1), fb.index_by_x.get(&x2)) else {
            continue;
        };
        let lz1 = f.mul(lam, z1);
        let y_line_1 = f.sub(lz1, yr);
        let lz2 = f.mul(lam, z2);
        let y_line_2 = f.sub(lz2, yr);
        let p_y1 = fb.points[i1][1];
        let p_y2 = fb.points[i2][1];
        let e1 = if p_y1 == y_line_1 {
            1i8
        } else if p - p_y1 == y_line_1 {
            -1i8
        } else {
            0
        };
        let e2 = if p_y2 == y_line_2 {
            1i8
        } else if p - p_y2 == y_line_2 {
            -1i8
        } else {
            0
        };
        if e1 != 0 && e2 != 0 {
            let pt1 = if e1 == 1 {
                Some(fb.points[i1])
            } else {
                curve.neg(Some(fb.points[i1]))
            };
            let pt2 = if e2 == 1 {
                Some(fb.points[i2])
            } else {
                curve.neg(Some(fb.points[i2]))
            };
            if curve.add_counted(pt1, pt2, f) == Some(r_target) {
                rels.insert(canonical_m2_witness((i1, e1), (i2, e2)));
            }
        }
    }

    Ok(rels.into_iter().collect())
}

// ---------------------------------------------------------------------------
// Baseline 1: `qq-horner` (`B_0(x) = 1`) 4-branch secant solver
// ---------------------------------------------------------------------------

fn qq_horner_divide_by_secant_quad(
    h: &[u64],
    r_x: u64,
    v_poly: &[u64],
    f: &mut CountedFp,
) -> (Vec<u64>, Vec<u64>) {
    let h_trim = poly_trim(h.to_vec());
    if h_trim.is_empty() {
        return (vec![], vec![]);
    }
    if h_trim.len() == 1 {
        return (vec![], vec![h_trim[0]]);
    }
    // Multiply `poly(m)` by `u(m) = m^2 - r_x`
    let mul_u = |a: &[u64], f_ctx: &mut CountedFp| -> Vec<u64> {
        if a.is_empty() {
            return vec![];
        }
        let mut shifted = vec![0u64; a.len() + 2];
        shifted[2..].copy_from_slice(a);
        let scaled = poly_scale(a, r_x, f_ctx);
        poly_sub(&shifted, &scaled, f_ctx)
    };
    let mut a = vec![*h_trim.last().unwrap()];
    let mut b = vec![h_trim[h_trim.len() - 2]];
    for k in (0..h_trim.len() - 2).rev() {
        let au = mul_u(&a, f);
        let av = poly_mul(&a, v_poly, f);
        let next_a = poly_add(&au, &b, f);
        let hk = if h_trim[k] == 0 {
            vec![]
        } else {
            vec![h_trim[k]]
        };
        let next_b = poly_sub(&hk, &av, f);
        a = next_a;
        b = next_b;
    }
    (a, b)
}

/// `qq-horner` (`B_0 = 1`) 4-branch secant solver on polynomial ordinate graph `y = h(x)`
/// (with optional membership polynomial `F_B(x)` when `y = h(x)` has degree `> B/2`).
pub fn qq_horner_b0_one_m2_solve(
    curve: &OrdinaryCurveFp,
    points: &[EcPoint],
    index_by_x: &BTreeMap<u64, usize>,
    h_poly: &[u64],
    member_poly: Option<&[u64]>,
    r_target: EcPoint,
    f: &mut CountedFp,
) -> Result<Vec<SignedM2Witness>, String> {
    let p = curve.p;
    let [rx, sy] = r_target;
    let neg_rx = f.neg(rx);
    let u_poly = vec![neg_rx, 0, 1]; // m^2 - r_x
    let rx2 = f.mul(rx, rx);
    let v0 = f.add(rx2, curve.a);
    let two_sy = f.add(sy, sy);
    let v_poly = poly_trim(vec![v0, two_sy, rx]); // r_x*m^2 + 2*s_y*m + r_x^2 + a
    let u_sq = poly_mul(&u_poly, &u_poly, f);
    let four_v = poly_scale(&v_poly, 4 % p, f);
    let delta_poly = poly_sub(&u_sq, &four_v, f);

    let (a_h, b_h) = qq_horner_divide_by_secant_quad(h_poly, rx, &v_poly, f);
    let mr_plus_s = poly_trim(vec![sy, rx]);
    let m_poly = vec![0u64, 1];
    let inv2 = p.div_ceil(2);

    let mut cand_triples: Vec<(u64, u64, u64)> = Vec::new();

    // Same-sign `(++)` and `(--)` plus tangent doubling check
    for eps_pos in [true, false] {
        let eps_a = if eps_pos {
            a_h.clone()
        } else {
            poly_neg(&a_h, f)
        };
        let eps_b = if eps_pos {
            b_h.clone()
        } else {
            poly_neg(&b_h, f)
        };
        let c_eps = poly_sub(&eps_a, &m_poly, f);
        let d_eps = poly_add(&eps_b, &mr_plus_s, f);
        let g_dist = poly_gcd(&c_eps, &d_eps, f);
        for m in cz_rational_roots(&g_dist, f)? {
            let u0 = poly_eval(&u_poly, m, f);
            let d0 = poly_eval(&delta_poly, m, f);
            if d0 == 0 {
                let x = f.mul(u0, inv2);
                cand_triples.push((x, x, m));
            } else if let Some(sq) = f.sqrt_counted(d0) {
                let u_plus = f.add(u0, sq);
                let x1 = f.mul(u_plus, inv2);
                let u_minus = f.sub(u0, sq);
                let x2 = f.mul(u_minus, inv2);
                cand_triples.push((x1, x2, m));
            }
        }
        let cu = poly_mul(&c_eps, &u_poly, f);
        let two_d = poly_add(&d_eps, &d_eps, f);
        let t_eps = poly_add(&cu, &two_d, f);
        let g_tan = poly_gcd(&delta_poly, &t_eps, f);
        for m in cz_rational_roots(&g_tan, f)? {
            let u0 = poly_eval(&u_poly, m, f);
            let x = f.mul(u0, inv2);
            cand_triples.push((x, x, m));
        }
    }

    // Opposite-sign `(+-)` and `(-+)`
    let au = poly_mul(&a_h, &u_poly, f);
    let two_b = poly_add(&b_h, &b_h, f);
    let r1_poly = poly_add(&au, &two_b, f);
    let three_rx = f.mul(3 % p, rx);
    let neg_3rx = f.neg(three_rx);
    let neg_2sy = f.neg(two_sy);
    let r2_poly = poly_trim(vec![neg_2sy, neg_3rx, 0, 1]);

    let ah_r1 = poly_mul(&a_h, &r1_poly, f);
    let mut m_r2 = vec![
        0u64;
        if r2_poly.is_empty() {
            0
        } else {
            r2_poly.len() + 1
        }
    ];
    if !r2_poly.is_empty() {
        m_r2[1..].copy_from_slice(&r2_poly);
    }
    let p1_poly = poly_sub(&ah_r1, &m_r2, f);
    let r1_sq = poly_mul(&r1_poly, &r1_poly, f);
    let mut m2_delta = vec![0u64; delta_poly.len() + 2];
    m2_delta[2..].copy_from_slice(&delta_poly);
    let p2_poly = poly_sub(&r1_sq, &m2_delta, f);

    let g12 = poly_gcd(&p1_poly, &p2_poly, f);
    let g123 = if g12.len() <= 1 {
        g12
    } else {
        let ah_sq = poly_mul(&a_h, &a_h, f);
        let ah_sq_d = poly_mul(&ah_sq, &delta_poly, f);
        let r2_sq = poly_mul(&r2_poly, &r2_poly, f);
        let p3_poly = poly_sub(&r2_sq, &ah_sq_d, f);
        poly_gcd(&g12, &p3_poly, f)
    };
    for m in cz_rational_roots(&g123, f)? {
        let u0 = poly_eval(&u_poly, m, f);
        let deltas: Vec<u64> = if m != 0 {
            let r1_v = poly_eval(&r1_poly, m, f);
            let inv_m = f.inv(m);
            vec![f.mul(r1_v, inv_m)]
        } else {
            let a0_v = a_h.first().copied().unwrap_or(0);
            if a0_v != 0 {
                let r2_0 = r2_poly.first().copied().unwrap_or(0);
                let inv_a0 = f.inv(a0_v);
                vec![f.mul(r2_0, inv_a0)]
            } else {
                let d0 = delta_poly.first().copied().unwrap_or(0);
                if d0 == 0 {
                    vec![0]
                } else if let Some(sq) = f.sqrt_counted(d0) {
                    vec![sq, f.neg(sq)]
                } else {
                    vec![]
                }
            }
        };
        for delta in deltas {
            let up = f.add(u0, delta);
            let x1 = f.mul(up, inv2);
            let um = f.sub(u0, delta);
            let x2 = f.mul(um, inv2);
            cand_triples.push((x1, x2, m));
        }
    }

    // Collinear `x == r_x` edge case
    if let Some(&idx_k) = index_by_x.get(&rx) {
        let pk = points[idx_k];
        if let Some(p2k) = curve.add_counted(Some(pk), Some(pk), f) {
            if let Some(&idx_j) = index_by_x.get(&p2k[0]) {
                let pj = points[idx_j];
                for e1 in [1i8, -1] {
                    for e2 in [1i8, -1] {
                        let pt1 = if e1 == 1 {
                            Some(pk)
                        } else {
                            curve.neg(Some(pk))
                        };
                        let pt2 = if e2 == 1 {
                            Some(pj)
                        } else {
                            curve.neg(Some(pj))
                        };
                        if curve.add_counted(pt1, pt2, f) == Some(r_target) {
                            // Handled directly below via rels
                        }
                    }
                }
            }
        }
    }

    let mut rels: BTreeSet<SignedM2Witness> = BTreeSet::new();
    if let Some(&idx_k) = index_by_x.get(&rx) {
        let pk = points[idx_k];
        if let Some(p2k) = curve.add(Some(pk), Some(pk)) {
            if let Some(&idx_j) = index_by_x.get(&p2k[0]) {
                let pj = points[idx_j];
                for e1 in [1i8, -1] {
                    for e2 in [1i8, -1] {
                        let pt1 = if e1 == 1 {
                            Some(pk)
                        } else {
                            curve.neg(Some(pk))
                        };
                        let pt2 = if e2 == 1 {
                            Some(pj)
                        } else {
                            curve.neg(Some(pj))
                        };
                        if curve.add(pt1, pt2) == Some(r_target) {
                            rels.insert(canonical_m2_witness((idx_k, e1), (idx_j, e2)));
                        }
                    }
                }
            }
        }
    }

    for (x1, x2, m) in cand_triples {
        if let Some(mem) = member_poly {
            if poly_eval(mem, x1, f) != 0 || poly_eval(mem, x2, f) != 0 {
                continue;
            }
        }
        let (Some(&i1), Some(&i2)) = (index_by_x.get(&x1), index_by_x.get(&x2)) else {
            continue;
        };
        let dx1 = f.sub(x1, rx);
        let mdx1 = f.mul(m, dx1);
        let y1 = f.sub(mdx1, sy);
        let dx2 = f.sub(x2, rx);
        let mdx2 = f.mul(m, dx2);
        let y2 = f.sub(mdx2, sy);
        let e1 = if points[i1][1] == y1 {
            1i8
        } else if p - points[i1][1] == y1 {
            -1i8
        } else {
            0
        };
        let e2 = if points[i2][1] == y2 {
            1i8
        } else if p - points[i2][1] == y2 {
            -1i8
        } else {
            0
        };
        if e1 != 0 && e2 != 0 {
            let pt1 = if e1 == 1 {
                Some(points[i1])
            } else {
                curve.neg(Some(points[i1]))
            };
            let pt2 = if e2 == 1 {
                Some(points[i2])
            } else {
                curve.neg(Some(points[i2]))
            };
            if curve.add_counted(pt1, pt2, f) == Some(r_target) {
                rels.insert(canonical_m2_witness((i1, e1), (i2, e2)));
            }
        }
    }

    Ok(rels.into_iter().collect())
}

// ---------------------------------------------------------------------------
// Baseline 2: `f4_fp` Dense 3-Variable `(x, z, lambda)` F4 Secant Solver
// ---------------------------------------------------------------------------

fn build_dense_3var_pade_system(
    curve: &OrdinaryCurveFp,
    fb: &RrPadeFactorBase,
    r_target: EcPoint,
) -> Vec<Poly> {
    let p = curve.p;
    let [xr, yr] = r_target;

    // g_1(x, z, lam) = lam^2 - x - z - x_R
    let mut g1 = vec![
        (vec![0, 0, 2], 1),
        (vec![1, 0, 0], p - 1),
        (vec![0, 1, 0], p - 1),
    ];
    if xr != 0 {
        g1.push((vec![0, 0, 0], p - xr));
    }

    // g_2(x, z, lam) = x*z - x_R*lam^2 - 2*y_R*lam - (x_R^2 + a)
    let mut g2 = vec![(vec![1, 1, 0], 1)];
    if xr != 0 {
        g2.push((vec![0, 0, 2], p - xr));
    }
    let two_yr = (2 * yr) % p;
    if two_yr != 0 {
        g2.push((vec![0, 0, 1], p - two_yr));
    }
    let xr2_a = ((xr as u128 * xr as u128 + curve.a as u128) % p as u128) as u64;
    if xr2_a != 0 {
        g2.push((vec![0, 0, 0], p - xr2_a));
    }

    // Squared union equation in slot `var_idx` (0 => x, 1 => z):
    // A_0(v)^2 - B_0(v)^2 * (lam*(v - x_R) - y_R)^2 = 0
    let mut f_tmp = CountedFp::new(p);
    let a0_sq = poly_mul(&fb.a0, &fb.a0, &mut f_tmp);
    let b0_sq = poly_mul(&fb.b0, &fb.b0, &mut f_tmp);

    let build_slot_poly = |slot: usize| -> Poly {
        let mut terms: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
        let mut add_t = |exps: [u32; 3], c: u64| {
            if c == 0 {
                return;
            }
            let e = terms.entry(exps.to_vec()).or_insert(0);
            *e = addmod(*e, c, p);
        };
        for (i, &c) in a0_sq.iter().enumerate() {
            let mut ex = [0u32; 3];
            ex[slot] = i as u32;
            add_t(ex, c);
        }
        // -(B_0(v)^2) * [ lam^2*(v^2 - 2*x_R*v + x_R^2) + lam*(-2*y_R*v + 2*x_R*y_R) + y_R^2 ]
        let neg_2xr = (p - (2 * xr) % p) % p;
        let xr2 = mulmod(xr, xr, p);
        let neg_2yr = (p - two_yr) % p;
        let two_xryr = mulmod(two_yr, xr, p);
        let yr2 = mulmod(yr, yr, p);
        for (i, &b_c) in b0_sq.iter().enumerate() {
            if b_c == 0 {
                continue;
            }
            let neg_bc = (p - b_c) % p;
            let k = i as u32;
            for (dv, dlam, factor) in [
                (2u32, 2u32, 1u64),
                (1, 2, neg_2xr),
                (0, 2, xr2),
                (1, 1, neg_2yr),
                (0, 1, two_xryr),
                (0, 0, yr2),
            ] {
                if factor != 0 {
                    let mut ex = [0u32; 3];
                    ex[slot] = k + dv;
                    ex[2] = dlam;
                    add_t(ex, mulmod(neg_bc, factor, p));
                }
            }
        }
        let raw: Vec<(Vec<u32>, u64)> = terms.into_iter().filter(|&(_, c)| c != 0).collect();
        normalise(&raw, p, Ordering::Grevlex)
    };

    vec![
        normalise(&g1, p, Ordering::Grevlex),
        normalise(&g2, p, Ordering::Grevlex),
        build_slot_poly(0),
        build_slot_poly(1),
    ]
}

fn f4_univariate_in(poly: &Poly) -> Option<(usize, Vec<u64>)> {
    let mut used = BTreeSet::new();
    for (exps, _) in poly {
        for (i, &e) in exps.iter().enumerate() {
            if e > 0 {
                used.insert(i);
            }
        }
    }
    if used.len() != 1 {
        return None;
    }
    let var = *used.iter().next().unwrap();
    let max_d = poly.iter().map(|(e, _)| e[var] as usize).max().unwrap_or(0);
    let mut coeffs = vec![0u64; max_d + 1];
    for (exps, c) in poly {
        coeffs[exps[var] as usize] = *c;
    }
    Some((var, poly_trim(coeffs)))
}

fn f4_specialise(poly: &Poly, var: usize, val: u64, p: u64) -> Poly {
    let raw: Vec<(Vec<u32>, u64)> = poly
        .iter()
        .map(|(exps, c)| {
            let mut red = exps.clone();
            let e = red.remove(var);
            (red, mulmod(*c, powmod(val, e as u64, p), p))
        })
        .collect();
    normalise(&raw, p, Ordering::Grevlex)
}

fn f4_roots_univariate_counted(coeffs: &[u64], p: u64) -> Result<Vec<u64>, String> {
    // Runs inside `with_field_op_counting`: mirror CZ ops via `f4_fp::{addmod, mulmod, invmod}`!
    let mut f = CountedFp::new(p);
    let roots = cz_rational_roots(coeffs, &mut f)?;
    // Sync local `CountedFp` operations into active `f4_fp` atomic counters cleanly:
    for _ in 0..f.ledger.adds {
        let _ = addmod(0, 0, p);
    }
    let non_inv_muls = f.ledger.muls - f.ledger.inv_muls;
    for _ in 0..non_inv_muls {
        let _ = mulmod(1, 1, p);
    }
    for _ in 0..f.ledger.invs {
        let _ = invmod(2.min(p - 1), p);
    }
    Ok(roots)
}

fn f4_fglm_var0_roots(basis: &[Poly], n_vars: usize, p: u64) -> Result<Vec<u64>, String> {
    let leading: Vec<&[u32]> = basis.iter().map(|g| g[0].0.as_slice()).collect();
    let mut caps = vec![0u32; n_vars];
    for (v, cap) in caps.iter_mut().enumerate() {
        *cap = leading
            .iter()
            .filter(|m| m.iter().enumerate().all(|(j, &e)| j == v || e == 0))
            .map(|m| m[v])
            .min()
            .ok_or_else(|| "F4 basis lacks pure power".to_string())?;
    }
    fn walk_stair(
        v: usize,
        cur: &mut Vec<u32>,
        caps: &[u32],
        leading: &[&[u32]],
        out: &mut Vec<Vec<u32>>,
    ) {
        if leading
            .iter()
            .any(|lm| lm.iter().zip(cur.iter()).all(|(a, b)| a <= b))
        {
            return;
        }
        if v == caps.len() {
            out.push(cur.clone());
            return;
        }
        for e in 0..caps[v] {
            cur[v] = e;
            walk_stair(v + 1, cur, caps, leading, out);
        }
        cur[v] = 0;
    }
    let mut std_mons = Vec::new();
    walk_stair(0, &mut vec![0; n_vars], &caps, &leading, &mut std_mons);
    std_mons.sort_by(|a, b| cmp_monomial(a, b, Ordering::Grevlex));
    let dim = std_mons.len();
    if dim == 0 {
        return Ok(vec![]);
    }
    let col_map: BTreeMap<Vec<u32>, usize> = std_mons
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, m)| (m, i))
        .collect();
    let mut mult = vec![vec![0u64; dim]; dim];
    for (row_i, mon) in std_mons.iter().enumerate() {
        let mut prod = mon.clone();
        prod[0] += 1;
        let mono_poly = vec![(prod, 1)];
        let red = reduce(&mono_poly, basis, p, Ordering::Grevlex);
        for (exps, c) in red {
            if let Some(&col) = col_map.get(&exps) {
                mult[row_i][col] = c;
            }
        }
    }
    // Krylov minimal polynomial of `mult` via random/fixed projection + Berlekamp-Massey
    let mut v_cur = vec![0u64; dim];
    v_cur[0] = 1;
    let mut seq = Vec::with_capacity(2 * dim);
    for _ in 0..(2 * dim) {
        let mut proj = 0u64;
        for (i, &vi) in v_cur.iter().enumerate() {
            if vi != 0 {
                proj = addmod(proj, mulmod(vi, ((i + 1) as u64) % p, p), p);
            }
        }
        seq.push(proj);
        let mut nxt = vec![0u64; dim];
        for i in 0..dim {
            for k in 0..dim {
                if mult[k][i] != 0 && v_cur[k] != 0 {
                    nxt[i] = addmod(nxt[i], mulmod(v_cur[k], mult[k][i], p), p);
                }
            }
        }
        v_cur = nxt;
    }
    let mut f_bm = CountedFp::new(p);
    let conn = super::sparse_la_mod_n::berlekamp_massey_mod_n(&seq, &mut f_bm);
    for _ in 0..f_bm.ledger.adds {
        let _ = addmod(0, 0, p);
    }
    for _ in 0..(f_bm.ledger.muls - f_bm.ledger.inv_muls) {
        let _ = mulmod(1, 1, p);
    }
    for _ in 0..f_bm.ledger.invs {
        let _ = invmod(2, p);
    }
    let deg_l = conn.len().saturating_sub(1);
    if deg_l == 0 {
        return Ok(vec![]);
    }
    let mut char_like = vec![0u64; deg_l + 1];
    char_like[deg_l] = 1;
    for i in 1..=deg_l {
        char_like[deg_l - i] = conn[i];
    }
    f4_roots_univariate_counted(&char_like, p)
}

fn f4_extract_recursive(input: &[Poly], n_vars: usize, p: u64) -> Result<Vec<Vec<u64>>, String> {
    if n_vars == 0 {
        let bad = input.iter().flatten().any(|(_, c)| *c % p != 0);
        return Ok(if bad { vec![] } else { vec![vec![]] });
    }
    let rep = f4(input, n_vars, p, &F4Options::new(Ordering::Grevlex, 48));
    if rep.inconsistent {
        return Ok(vec![]);
    }
    if rep.timed_out || rep.pairs_above_bound > 0 {
        return Err("F4 degree cap or timeout exceeded".into());
    }
    let basis = &rep.basis;

    let mut best: Option<(usize, Vec<u64>)> = None;
    for g in basis {
        if let Some((var, coeffs)) = f4_univariate_in(g) {
            let roots = f4_roots_univariate_counted(&coeffs, p)?;
            if best.as_ref().is_none_or(|(_, cur)| roots.len() < cur.len()) {
                best = Some((var, roots));
            }
        }
    }
    let (var, vals) = match best {
        Some(pair) => pair,
        None => (0, f4_fglm_var0_roots(basis, n_vars, p)?),
    };
    let mut out = Vec::new();
    for val in vals {
        let spec: Vec<Poly> = basis
            .iter()
            .map(|g| f4_specialise(g, var, val, p))
            .filter(|g| !g.is_empty())
            .collect();
        for mut child in f4_extract_recursive(&spec, n_vars - 1, p)? {
            child.insert(var, val);
            out.push(child);
        }
    }
    Ok(out)
}

/// Solve the same 4-branch `m = 2` Padé decomposition problem via `f4_fp` Dense 3-variable F4.
pub fn dense_f4_3var_pade_m2_solve(
    curve: &OrdinaryCurveFp,
    fb: &RrPadeFactorBase,
    r_target: EcPoint,
) -> Result<(Vec<SignedM2Witness>, FieldOpLedger), String> {
    let p = curve.p;
    let [xr, yr] = r_target;
    let (res, f4_counts) = with_field_op_counting(|| -> Result<Vec<Vec<u64>>, String> {
        let sys = build_dense_3var_pade_system(curve, fb, r_target);
        let roots = f4_extract_recursive(&sys, 3, p)?;
        let valid: Vec<Vec<u64>> = roots
            .into_iter()
            .filter(|rt| sys.iter().all(|g| eval(g, rt, p) == 0))
            .collect();
        Ok(valid)
    });
    let roots = res?;
    let mut f = CountedFp::new(p);
    f.ledger.adds += f4_counts.field_adds;
    f.ledger.muls += f4_counts.field_muls;
    f.ledger.invs += f4_counts.field_inversions;

    let mut rels: BTreeSet<SignedM2Witness> = BTreeSet::new();
    // Collinear `x == x_R` check (same O(1) boundary case)
    if let Some(&idx_k) = fb.index_by_x.get(&xr) {
        let pk = fb.points[idx_k];
        if let Some(p2k) = curve.add_counted(Some(pk), Some(pk), &mut f) {
            if let Some(&idx_j) = fb.index_by_x.get(&p2k[0]) {
                let pj = fb.points[idx_j];
                for e1 in [1i8, -1] {
                    for e2 in [1i8, -1] {
                        let pt1 = if e1 == 1 {
                            Some(pk)
                        } else {
                            curve.neg(Some(pk))
                        };
                        let pt2 = if e2 == 1 {
                            Some(pj)
                        } else {
                            curve.neg(Some(pj))
                        };
                        if curve.add_counted(pt1, pt2, &mut f) == Some(r_target) {
                            rels.insert(canonical_m2_witness((idx_k, e1), (idx_j, e2)));
                        }
                    }
                }
            }
        }
    }

    for rt in roots {
        let (x1, x2, lam) = (rt[0], rt[1], rt[2]);
        let (Some(&i1), Some(&i2)) = (fb.index_by_x.get(&x1), fb.index_by_x.get(&x2)) else {
            continue;
        };
        let dx1 = f.sub(x1, xr);
        let ldx1 = f.mul(lam, dx1);
        let y1 = f.sub(ldx1, yr);
        let dx2 = f.sub(x2, xr);
        let ldx2 = f.mul(lam, dx2);
        let y2 = f.sub(ldx2, yr);
        let e1 = if fb.points[i1][1] == y1 {
            1i8
        } else if p - fb.points[i1][1] == y1 {
            -1i8
        } else {
            0
        };
        let e2 = if fb.points[i2][1] == y2 {
            1i8
        } else if p - fb.points[i2][1] == y2 {
            -1i8
        } else {
            0
        };
        if e1 != 0 && e2 != 0 {
            let pt1 = if e1 == 1 {
                Some(fb.points[i1])
            } else {
                curve.neg(Some(fb.points[i1]))
            };
            let pt2 = if e2 == 1 {
                Some(fb.points[i2])
            } else {
                curve.neg(Some(fb.points[i2]))
            };
            if curve.add_counted(pt1, pt2, &mut f) == Some(r_target) {
                rels.insert(canonical_m2_witness((i1, e1), (i2, e2)));
            }
        }
    }

    Ok((rels.into_iter().collect(), f.ledger))
}

/// Summary row for head-to-head `m = 2` counted-op comparison at factor-base size `B`.
#[derive(Clone, Debug)]
pub struct M2HeadToHeadRow {
    pub p: u64,
    pub order: u64,
    pub j_invariant: u64,
    pub b_size: usize,
    pub deg_a0: usize,
    pub deg_b0: usize,
    pub targets_tested: usize,
    pub exact_witness_parity: bool,
    pub total_witnesses: usize,
    pub rr_pade_4b_mean_fermat_ops: f64,
    pub rr_pade_4b_mean_f4_charged_ops: f64,
    pub qq_horner_same_base_mean_fermat_ops: f64,
    pub dense_3var_f4_mean_fermat_ops: Option<f64>,
    pub split_b0_one_deg: Option<usize>,
    pub split_b0_one_rejections: Option<usize>,
    pub split_b0_one_qq_mean_fermat_ops: Option<f64>,
}

/// Run head-to-head counted-operation comparison of `RR-Padé-4B` against `f4_fp` Dense 3-var F4
/// and `qq-horner` (`B_0 = 1`: both same-base Lagrange and `d = B - 3` / `d = B/2` split-graph
/// where reachable) across `num_targets` deterministic public targets.
pub fn compare_m2_rr_pade_vs_f4_and_qq_horner(
    curve: &OrdinaryCurveFp,
    b_size: usize,
    num_targets: usize,
    run_dense_f4: bool,
) -> Result<M2HeadToHeadRow, String> {
    let _ = assert_ordinary_nonspecial_curve(
        curve.p,
        curve.a,
        curve.b,
        Some(curve.order),
        Some(b_size),
    )?;
    let fb = build_rr_pade_factor_base(curve, b_size)?;
    let mut f_lag = CountedFp::new(curve.p);
    let (h_lag, mem_lag) = build_b0_one_lagrange_interpolant(&fb.points, curve.p, &mut f_lag);

    let g_pt = fb.points[0];
    let mut rr_fermat_sum = 0u64;
    let mut rr_f4charged_sum = 0u64;
    let mut qq_fermat_sum = 0u64;
    let mut f4_fermat_sum = 0u64;
    let mut total_witnesses = 0usize;

    for t in 1..=num_targets {
        // First 4 targets are deterministic planted SAT witnesses (`++`, `+-`, `-+`, and `[2]P_0` tangent double)
        // so every B >= 6 tests all 4 sign branches + tangent doubles alongside random walk targets.
        let r_pt = match t {
            1 => curve.add(Some(fb.points[0]), Some(fb.points[1])),
            2 => curve.add(Some(fb.points[0]), curve.neg(Some(fb.points[2]))),
            3 => curve.add(curve.neg(Some(fb.points[1])), Some(fb.points[3])),
            4 => curve.add(Some(fb.points[0]), Some(fb.points[0])),
            _ => {
                let scalar = ((t as u64) * 19 + 3) % (curve.order - 1) + 1;
                curve.scalar_mul(Some(g_pt), scalar)
            }
        }
        .ok_or_else(|| "unexpected identity target in m=2 benchmark".to_string())?;

        let mut f_rr = CountedFp::new(curve.p);
        let w_rr = rr_pade_4branch_m2_solve(curve, &fb, r_pt, &mut f_rr)?;
        rr_fermat_sum += f_rr.ledger.fermat_ops();
        rr_f4charged_sum += f_rr.ledger.f4_charged_ops();
        total_witnesses += w_rr.len();

        let mut f_qq = CountedFp::new(curve.p);
        let w_qq = qq_horner_b0_one_m2_solve(
            curve,
            &fb.points,
            &fb.index_by_x,
            &h_lag,
            Some(&mem_lag),
            r_pt,
            &mut f_qq,
        )?;
        qq_fermat_sum += f_qq.ledger.fermat_ops();
        if w_rr != w_qq {
            return Err(format!(
                "witness mismatch between RR-Pade-4B and qq-horner at B={b_size}, target={r_pt:?}"
            ));
        }

        if run_dense_f4 {
            let (w_f4, f4_led) = dense_f4_3var_pade_m2_solve(curve, &fb, r_pt)?;
            f4_fermat_sum += f4_led.fermat_ops();
            if w_rr != w_f4 {
                return Err(format!(
                    "witness mismatch between RR-Pade-4B and Dense 3-var F4 at B={b_size}, target={r_pt:?}"
                ));
            }
        }
    }

    // Also probe `B_0 = 1` split polynomial graph `y = h(x)` (at `B = 6 => d = B - 3 = 3`, `B = 8 => d = 4`)
    let (split_deg, split_rej, split_qq_mean) = if b_size.is_multiple_of(2) && b_size <= 10 {
        let d = b_size / 2;
        if let Some((s_pts, s_h, rejections, _)) = try_build_b0_one_split_graph(curve, d, 256) {
            let s_idx: BTreeMap<u64, usize> =
                s_pts.iter().enumerate().map(|(i, pt)| (pt[0], i)).collect();
            let mut s_ops = 0u64;
            for t in 1..=num_targets {
                let scalar = ((t as u64) * 19 + 3) % (curve.order - 1) + 1;
                let r_pt = curve.scalar_mul(Some(g_pt), scalar).unwrap();
                let mut f_sqq = CountedFp::new(curve.p);
                let _ =
                    qq_horner_b0_one_m2_solve(curve, &s_pts, &s_idx, &s_h, None, r_pt, &mut f_sqq)?;
                s_ops += f_sqq.ledger.fermat_ops();
            }
            (
                Some(d),
                Some(rejections),
                Some(s_ops as f64 / num_targets as f64),
            )
        } else {
            (Some(d), Some(256), None)
        }
    } else {
        (None, None, None)
    };

    let denom = num_targets.max(1) as f64;
    Ok(M2HeadToHeadRow {
        p: curve.p,
        order: curve.order,
        j_invariant: curve.j_invariant,
        b_size,
        deg_a0: fb.a0.len().saturating_sub(1),
        deg_b0: fb.b0.len().saturating_sub(1),
        targets_tested: num_targets,
        exact_witness_parity: true,
        total_witnesses,
        rr_pade_4b_mean_fermat_ops: rr_fermat_sum as f64 / denom,
        rr_pade_4b_mean_f4_charged_ops: rr_f4charged_sum as f64 / denom,
        qq_horner_same_base_mean_fermat_ops: qq_fermat_sum as f64 / denom,
        dense_3var_f4_mean_fermat_ops: run_dense_f4.then_some(f4_fermat_sum as f64 / denom),
        split_b0_one_deg: split_deg,
        split_b0_one_rejections: split_rej,
        split_b0_one_qq_mean_fermat_ops: split_qq_mean,
    })
}

/// End-to-end cold Pure-IC ECDLP report with complete stage-by-stage field-op accounting.
#[derive(Clone, Debug)]
pub struct PureIcEcdlpReport {
    pub solver_name: &'static str,
    pub p: u64,
    pub order: u64,
    pub j_invariant: u64,
    pub b_size: usize,
    pub trials: usize,
    pub relations: usize,
    pub free_abel_jacobi_row_used: bool,
    pub used_sparse_wiedemann: bool,
    pub wiedemann_krylov_degree: usize,
    pub recovered_scalar: u64,
    pub verified_on_curve: bool,
    pub setup_ledger: FieldOpLedger,
    pub target_sampling_ledger: FieldOpLedger,
    pub decomp_ledger: FieldOpLedger,
    pub la_mod_n_ledger: FieldOpLedger,
    pub verify_ledger: FieldOpLedger,
}

/// Coordinate-only cold Pure-IC ECDLP solver using `RR-Padé-4B` (`m = 2`),
/// the free Abel-Jacobi principal-divisor row `sum_{i=1}^B log_G(P_i) == 0 (mod n)`,
/// and Sparse Krylov Wiedemann / modular elimination over `Z/nZ` + `[x]G == Q` verification.
pub fn solve_ecdlp_rr_pade_m2_pure_ic(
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
            solver_name: "RR-Pade-4B-m2-Pure-IC",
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

    // If `x(G)` happens to lie in the factor base (`G == +-P_k`), record that immediate algebraic identity.
    if let Some(&idx_g) = fb.index_by_x.get(&g[0]) {
        let sgn = if fb.points[idx_g][1] == g[1] {
            1i64
        } else {
            -1i64
        };
        rows.push(SparseModRow::normalized(&[(idx_g, sgn)], 1, n));
    }

    // Deterministic 2-stride incremental target sequence `R_t = [u_t]G + [v_t]Q`
    // computed in 1 counted curve addition per trial after cold initialization!
    let mut f_samp = CountedFp::new(certified.p);
    let du0 = 17u64 % n;
    let dv0 = 29u64 % n;
    let step_g0 = certified.scalar_mul_counted(Some(g), du0, &mut f_samp);
    let step_q0 = certified.scalar_mul_counted(Some(q), dv0, &mut f_samp);
    let step_pt0 = certified.add_counted(step_g0, step_q0, &mut f_samp);

    let du1 = 31u64 % n;
    let dv1 = 7u64 % n;
    let step_g1 = certified.scalar_mul_counted(Some(g), du1, &mut f_samp);
    let step_q1 = certified.scalar_mul_counted(Some(q), dv1, &mut f_samp);
    let step_pt1 = certified.add_counted(step_g1, step_q1, &mut f_samp);

    let mut u_cur = 5u64 % n;
    let mut v_cur = 1u64 % n;
    let init_g = certified.scalar_mul_counted(Some(g), u_cur, &mut f_samp);
    let init_q = certified.scalar_mul_counted(Some(q), v_cur, &mut f_samp);
    let mut r_cur = certified.add_counted(init_g, init_q, &mut f_samp);

    let mut f_decomp = CountedFp::new(certified.p);
    let mut la_total = FieldOpLedger::default();
    let max_trials = (16 * n as usize).max(2048);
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
            let hits = rr_pade_4branch_m2_solve(&certified, &fb, r_pt, &mut f_decomp)?;
            for [(i1, e1), (i2, e2)] in hits {
                let raw = [(i1, e1 as i64), (i2, e2 as i64), (b_size, -(v_cur as i64))];
                rows.push(SparseModRow::normalized(&raw, u_cur as i64, n));
            }
        } else if v_cur != 0 {
            rows.push(SparseModRow::normalized(
                &[(b_size, v_cur as i64)],
                -(u_cur as i64),
                n,
            ));
        }

        if rows.len() >= b_size + 2 && rows.len() >= last_rank_try_rows + 2 {
            last_rank_try_rows = rows.len();
            if let Some(la_out) = solve_sparse_system_mod_n(&rows, b_size + 1, n) {
                la_total.add_assign(&la_out.ledger);
                let x_rec = la_out.solution[b_size] % n;
                let mut f_ver = CountedFp::new(certified.p);
                let check_pt = certified.scalar_mul_counted(Some(g), x_rec, &mut f_ver);
                if check_pt != Some(q) {
                    return Err(format!(
                        "on-curve verification [x]G == Q failed for x = {x_rec}"
                    ));
                }
                return Ok(PureIcEcdlpReport {
                    solver_name: "RR-Pade-4B-m2-Pure-IC",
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
        "RR-Pade-4B Pure-IC solver reached trial cap {max_trials} on E/F_{} (rows = {})",
        certified.p,
        rows.len()
    ))
}
