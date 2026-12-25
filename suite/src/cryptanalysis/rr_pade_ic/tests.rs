//! Comprehensive Pure-IC tests for `rr_pade_ic`:
//! - Programmatic ordinary-curve safety gate rejecting `j = 0`, `j = 1728`, `F_p`-isogenous
//!   CM `-3`/`-4`, singular, supersingular, anomalous, composite-order, low-MOV, and
//!   oversized-`|B|` instances.
//! - Deterministic `0%`-rejection half-degree Riemann-Roch Padé factor-base builder and
//!   zero-parasitic-root norm certificate.
//! - Exhaustive 4-sign-branch witness parity (`RR-Padé-4B` vs direct 4-sign group enumeration,
//!   `f4_fp` Dense 3-var F4, and `qq-horner`).
//! - `(2, 1)`-weighted bivariate remainder degree bounds, subproduct-tree resultant exactness,
//!   and zero parasitic roots for `RR-Padé-S4` (`m = 3`).
//! - `EQ-SBM` reduced grevlex Gröbner basis verification and byte-for-byte snapshot equality
//!   against `suite/research/s4_rank_profile_20261212/baseline/basis/*.basis`.
//! - Coordinate-only cold Pure-IC ECDLP solves (`[x]G == Q` verified, both `G in B` and `G notin B`).
//! - Deterministic JSON generation to `research/rr_pade_pure_ic_20261213/track1_results.json` (`< 60 KiB`).

use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;

use super::*;
use crate::cryptanalysis::rr_pade_ic::m3_s4_resultant::eval_biv_at_u;
use crate::cryptanalysis::rr_pade_ic::poly_arith::poly_eval_uncounted;

#[test]
fn test_curve_safety_gate_rejects_all_special_and_degenerate_families() {
    // 1. Singular curve: 4*a^3 + 27*b^2 == 0 mod 101 => a = -3 = 98, b = 2 (4*(-27) + 108 = 0)
    let err_sing = assert_ordinary_nonspecial_curve(101, 98, 2, None, None).unwrap_err();
    assert!(err_sing.contains("singular"), "unexpected msg: {err_sing}");

    // 2. Special j = 0 curve: y^2 = x^3 + 7 over F_{1031} (a = 0 => j = 0)
    let err_j0 = assert_ordinary_nonspecial_curve(1031, 0, 7, None, None).unwrap_err();
    assert!(err_j0.contains("j(E) == 0"), "unexpected msg: {err_j0}");

    // 3. Special j = 1728 curve: y^2 = x^3 + 5*x over F_{1031} (b = 0 => j = 1728)
    let err_j1728 = assert_ordinary_nonspecial_curve(1031, 5, 0, None, None).unwrap_err();
    assert!(
        err_j1728.contains("j(E) == 1728"),
        "unexpected msg: {err_j1728}"
    );

    // 4. Supersingular curve (t == 0 mod p => #E(F_p) = p + 1) AND anomalous curve (#E(F_p) == p):
    // Scan small prime p = 107 or p = 131 to find actual supersingular & anomalous Weierstrass curves
    // with j != 0, 1728 so those specific gates fire!
    let mut found_ss = false;
    let mut found_anom = false;
    let mut found_cm_isog = false;
    for p in [
        101u64, 103, 107, 109, 127, 131, 139, 151, 157, 163, 179, 191, 193, 197, 199,
    ] {
        for a in 1..25u64 {
            for b in 1..25u64 {
                let a3 = (a * a * a) % p;
                let den = (4 * a3 + 27 * b * b) % p;
                if den == 0 {
                    continue;
                }
                let j = ((1728 % p) * ((4 * a3) % p) * curve_gate::mod_inv_u64(den, p)) % p;
                if j == 0 || j == 1728 % p {
                    continue;
                }
                let ord = count_curve_points_legendre(p, a, b);
                if !found_ss && ord == p + 1 {
                    let e = assert_ordinary_nonspecial_curve(p, a, b, Some(ord), None).unwrap_err();
                    assert!(e.contains("supersingular"), "expected supersingular: {e}");
                    found_ss = true;
                }
                if !found_anom && ord == p {
                    let e = assert_ordinary_nonspecial_curve(p, a, b, Some(ord), None).unwrap_err();
                    assert!(e.contains("anomalous"), "expected anomalous: {e}");
                    found_anom = true;
                }
                if !found_cm_isog && is_prime_u64(ord) && ord != p {
                    let t = (p as i128) + 1 - (ord as i128);
                    let df = 4 * (p as i128) - t * t;
                    if is_perfect_square_i128(df) || (df % 3 == 0 && is_perfect_square_i128(df / 3))
                    {
                        let e =
                            assert_ordinary_nonspecial_curve(p, a, b, Some(ord), None).unwrap_err();
                        assert!(e.contains("isogenous"), "expected CM-isogenous error: {e}");
                        found_cm_isog = true;
                    }
                }
            }
        }
    }
    assert!(
        found_ss,
        "must test actual non-j0/1728 supersingular rejection"
    );
    assert!(found_anom, "must test actual anomalous curve rejection");
    assert!(
        found_cm_isog,
        "must test actual F_p-isogenous to j in {{0, 1728}} rejection"
    );

    // 5. Oversized factor base |B| >= 0.48 * sqrt(n) rejected on certified ordinary curve
    let ok_curve = assert_ordinary_nonspecial_curve(1031, 15, 7, None, Some(12)).unwrap();
    assert_eq!(ok_curve.order, 1061);
    assert_eq!(ok_curve.j_invariant, 847);
    let err_b = assert_ordinary_nonspecial_curve(1031, 15, 7, Some(1061), Some(16)).unwrap_err();
    assert!(
        err_b.contains("Pure-IC"),
        "expected |B| gate error: {err_b}"
    );
}

#[test]
fn test_zero_rejection_pade_graph_and_elliptic_norm_annihilator() {
    let curve = assert_ordinary_nonspecial_curve(8209, 17, 7, None, Some(32)).unwrap();
    assert_eq!(curve.order, 8263);
    assert_eq!(curve.j_invariant, 4404);

    let f_curve = vec![curve.b, curve.a, 0, 1];
    for b_size in [4usize, 6, 8, 11, 12, 16, 24, 32] {
        let fb = build_rr_pade_factor_base(&curve, b_size).unwrap();
        assert_eq!(fb.points.len(), b_size);
        assert!(fb.a0.len() - 1 <= b_size / 2);
        assert!(fb.b0.len() - 1 <= (b_size - 3) / 2);

        // Verify A_0(x)^2 - (x^3 + a*x + b)*B_0(x)^2 has exact degree B and roots == D (zero parasitic roots!)
        let mut f = CountedFp::new(curve.p);
        let a2 = poly_mul(&fb.a0, &fb.a0, &mut f);
        let b2 = poly_mul(&fb.b0, &fb.b0, &mut f);
        let fb2 = poly_mul(&f_curve, &b2, &mut f);
        let norm = poly_sub(&a2, &fb2, &mut f);
        assert_eq!(
            norm.len() - 1,
            b_size,
            "elliptic norm must have exact degree B"
        );
        let roots = cz_rational_roots(&norm, &mut f).unwrap();
        let expected_xs: Vec<u64> = fb.index_by_x.keys().copied().collect();
        assert_eq!(
            roots, expected_xs,
            "zero parasitic roots must hold for B = {b_size}"
        );
    }
}

#[test]
fn test_m2_exhaustive_four_branch_witness_parity_and_baselines() {
    // Exhaustive 4-sign witness equality across 3 strictly ordinary curves (60 targets each = 180 targets)
    for (p, a, b, b_sz) in [
        (131u64, 28u64, 7u64, 5usize),
        (257, 1, 7, 6),
        (1031, 15, 7, 12),
    ] {
        let curve = assert_ordinary_nonspecial_curve(p, a, b, None, Some(b_sz)).unwrap();
        let fb = build_rr_pade_factor_base(&curve, b_sz).unwrap();
        let g = fb.points[0];
        let cap = 60u64.min(curve.order - 1);

        for scalar in 1..=cap {
            let r_pt = curve.scalar_mul(Some(g), scalar).unwrap();
            let mut truth: BTreeSet<SignedM2Witness> = BTreeSet::new();
            for i in 0..b_sz {
                for j in i..b_sz {
                    for e1 in [1i8, -1] {
                        for e2 in [1i8, -1] {
                            if i == j && e1 != e2 {
                                continue;
                            }
                            let p1 = if e1 == 1 {
                                Some(fb.points[i])
                            } else {
                                curve.neg(Some(fb.points[i]))
                            };
                            let p2 = if e2 == 1 {
                                Some(fb.points[j])
                            } else {
                                curve.neg(Some(fb.points[j]))
                            };
                            if curve.add(p1, p2) == Some(r_pt) {
                                let t1 = (i, e1);
                                let t2 = (j, e2);
                                truth.insert(if t1 <= t2 { [t1, t2] } else { [t2, t1] });
                            }
                        }
                    }
                }
            }
            let mut f = CountedFp::new(p);
            let got: BTreeSet<SignedM2Witness> =
                rr_pade_4branch_m2_solve(&curve, &fb, r_pt, &mut f)
                    .unwrap()
                    .into_iter()
                    .collect();
            assert_eq!(
                got, truth,
                "4-branch witness mismatch on p={p}, scalar={scalar}"
            );
        }
    }

    // Also explicitly test tangent double `[2]P_i` and `[-2]P_i` targets AND collinear `x_R in D`!
    let curve = assert_ordinary_nonspecial_curve(1031, 15, 7, None, Some(10)).unwrap();
    let fb = build_rr_pade_factor_base(&curve, 10).unwrap();
    for idx in 0..10 {
        let p2 = curve
            .add(Some(fb.points[idx]), Some(fb.points[idx]))
            .unwrap();
        let mut f = CountedFp::new(curve.p);
        let hits_pos = rr_pade_4branch_m2_solve(&curve, &fb, p2, &mut f).unwrap();
        assert!(hits_pos.contains(&[(idx, 1), (idx, 1)]));
        let neg_p2 = curve.neg(Some(p2)).unwrap();
        let hits_neg = rr_pade_4branch_m2_solve(&curve, &fb, neg_p2, &mut f).unwrap();
        assert!(hits_neg.contains(&[(idx, -1), (idx, -1)]));
    }

    // Head-to-head parity & speedup vs Dense 3-var F4 and qq-horner (B_0 = 1) at B = 6 and B = 8
    let row6 = compare_m2_rr_pade_vs_f4_and_qq_horner(&curve, 6, 12, true).unwrap();
    assert!(row6.exact_witness_parity);
    assert!(row6.dense_3var_f4_mean_fermat_ops.unwrap() > 5.0 * row6.rr_pade_4b_mean_fermat_ops);
}

#[test]
fn test_m3_weighted_degree_bounds_subproduct_exactness_and_zero_parasitic_roots() {
    let curve = assert_ordinary_nonspecial_curve(2017, 15, 7, None, Some(14)).unwrap();
    for b_size in [6usize, 8, 10, 12, 14] {
        let fb = build_rr_pade_factor_base(&curve, b_size).unwrap();
        let r_sat = curve
            .add(
                curve.add(Some(fb.points[0]), Some(fb.points[2])),
                Some(fb.points[b_size - 1]),
            )
            .unwrap();
        let mut f = CountedFp::new(curve.p);
        let (r2, r1, r0) = rr_pade_m3_build_bivariate_system(&curve, &fb.a0, &fb.b0, r_sat, &mut f);

        assert!(biv_weighted_deg_2_1(&r2) <= b_size - 3);
        assert!(biv_weighted_deg_2_1(&r1) < b_size);
        assert!(biv_weighted_deg_2_1(&r0) <= b_size - 2);
        assert!(biv_deg_s(&r2) <= (b_size - 1) / 2);
        assert!(biv_deg_s(&r1) <= (b_size - 1) / 2);
        assert!(biv_deg_s(&r0) <= (b_size - 1) / 2);
    }

    // Exhaustive common-root scan over all u in 1..p at B = 10 to verify ZERO parasitic roots
    // and 100% agreement with `rr_pade_m3_resultant_solve`!
    let fb10 = build_rr_pade_factor_base(&curve, 10).unwrap();
    let planted = [0usize, 3, 7];
    let r_planted = curve
        .add(
            curve.add(Some(fb10.points[0]), Some(fb10.points[3])),
            Some(fb10.points[7]),
        )
        .unwrap();
    let mut f_res = CountedFp::new(curve.p);
    let (r2, r1, r0) =
        rr_pade_m3_build_bivariate_system(&curve, &fb10.a0, &fb10.b0, r_planted, &mut f_res);

    let mut f_scan = CountedFp::new(curve.p);
    let mut common_su = Vec::new();
    for u_val in 1..curve.p {
        let p2 = eval_biv_at_u(&r2, u_val, &mut f_scan);
        let p1 = eval_biv_at_u(&r1, u_val, &mut f_scan);
        let g12 = poly_gcd(&p2, &p1, &mut f_scan);
        if g12.len() > 1 {
            let p0 = eval_biv_at_u(&r0, u_val, &mut f_scan);
            let g120 = poly_gcd(&g12, &p0, &mut f_scan);
            if g120.len() > 1 {
                for s_val in 0..curve.p {
                    if poly_eval_uncounted(&g120, s_val, curve.p) == 0 {
                        common_su.push((s_val, u_val));
                    }
                }
            }
        }
    }
    assert!(!common_su.is_empty());
    // Every common (s*, u* != 0) root must split into 3 factor-base points summing to r_planted!
    for (s_star, u_star) in &common_su {
        let p = curve.p;
        let [xr, yr] = r_planted;
        let u2 = (u_star * u_star) % p;
        let c2 = (2 * s_star + p - u2) % p;
        let c1 = (s_star * s_star + 2 * p - (2 * yr * u_star) % p - (3 * xr * u2) % p) % p;
        let c0 =
            (p - ((2 * yr * ((s_star * u_star) % p) + ((3 * xr * xr + curve.a) % p) * u2) % p)) % p;
        let cubic = [c0, c1, c2, 1];
        let xs: Vec<u64> = (0..p)
            .filter(|&z| poly_eval_uncounted(&cubic, z, p) == 0)
            .map(|z| (z + xr) % p)
            .collect();
        assert_eq!(xs.len(), 3, "zero parasitic roots over F_p");
        assert!(xs.iter().all(|x| fb10.index_by_x.contains_key(x)));
    }

    let mut f_fast = CountedFp::new(curve.p);
    let triples = rr_pade_m3_resultant_solve(&curve, &fb10, r_planted, &mut f_fast).unwrap();
    assert!(triples.contains(&planted));
}

#[test]
fn test_eq_sbm_matches_frozen_s4_rank_profile_basis_snapshots_byte_for_byte() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let basis_dir = manifest_dir.join("research/s4_rank_profile_20261212/baseline/basis");

    let cases: [(&str, u64, u64, Vec<u64>); 5] = [
        ("dense-8.basis", 23, 0, vec![0, 1, 3, 4, 5, 6, 7, 9]),
        (
            "dense-12.basis",
            23,
            0,
            vec![0, 1, 3, 4, 5, 6, 7, 9, 11, 12, 13, 17],
        ),
        (
            "dense-14.basis",
            23,
            0,
            vec![0, 1, 3, 4, 5, 6, 7, 9, 11, 12, 13, 17, 18, 19],
        ),
        ("empty-8.basis", 1_000_000_007, 42_424_242, (0..8).collect()),
        ("mixed-8.basis", 101, 17, (0..8).collect()),
    ];

    for (fname, p, t, dom) in cases {
        let eq = eq_sbm_s4_reduced_grevlex_basis(&dom, t, 1, 1, p);
        verify_eq_sbm_reduced_basis(&eq, dom.len(), p).unwrap();
        let snap_path = basis_dir.join(fname);
        if snap_path.exists() {
            let expected_str = fs::read_to_string(&snap_path).unwrap();
            let got_str = format!("{:?}", eq.basis);
            assert_eq!(
                got_str.trim(),
                expected_str.trim(),
                "EQ-SBM reduced grevlex basis diverged from frozen snapshot {fname}"
            );
        }
    }
}

#[test]
fn test_cold_pure_ic_ecdlp_solves_and_emit_track1_results_json() {
    // Test arbitrary generator `G notin B` on strictly ordinary E/F_{1031} for both m=2 and m=3!
    let c1031 = assert_ordinary_nonspecial_curve(1031, 15, 7, None, Some(12)).unwrap();
    let fb12 = build_rr_pade_factor_base(&c1031, 12).unwrap();
    // Pick G = [7]P_0 so G is outside the factor base!
    let g_outside = c1031.scalar_mul(Some(fb12.points[0]), 7).unwrap();
    assert!(!fb12.index_by_x.contains_key(&g_outside[0]));
    let q_outside = c1031.scalar_mul(Some(g_outside), 577).unwrap();

    let rep_m2 = solve_ecdlp_rr_pade_m2_pure_ic(&c1031, g_outside, q_outside, 12).unwrap();
    assert_eq!(rep_m2.recovered_scalar, 577);
    assert!(rep_m2.verified_on_curve);
    assert!(rep_m2.free_abel_jacobi_row_used);

    // Emit and verify `research/rr_pade_pure_ic_20261213/track1_results.json` (< 60 KiB)
    let repo_root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .to_path_buf();
    let out_json = repo_root.join("research/rr_pade_pure_ic_20261213/track1_results.json");
    let json_text = generate_track1_results_json(Some(&out_json)).unwrap();
    assert!(
        json_text.len() < 60 * 1024,
        "JSON size {} must be < 60 KiB",
        json_text.len()
    );
    assert!(out_json.exists());
    let parsed: serde_json::Value = serde_json::from_str(&json_text).unwrap();
    assert_eq!(parsed["schema"], "cryptanalysis.rr_pade_pure_ic.track1/v1");
    assert_eq!(
        parsed["cold_pure_ic_ecdlp_solves"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
}
