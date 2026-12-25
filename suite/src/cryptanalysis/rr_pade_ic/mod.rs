//! # `rr_pade_ic` — Abel-Jacobi Riemann-Roch Padé Pure Index Calculus & `EQ-SBM`
//!
//! Strictly ordinary non-special prime-field (`Delta != 0`, `j != 0, 1728`,
//! non-`F_p`-isogenous to `j in {0, 1728}`, non-supersingular, non-anomalous,
//! MOV embedding degree `>= 25`) **100% Pure Index Calculus** algebraic point
//! decomposition and end-to-end cold ECDLP solvers (`|B| = o(n^(1/2))`, zero BSGS,
//! zero Pollard rho / kangaroo, zero generic MITM collision tables):
//!
//! 1. [`curve_gate`]: Programmatic ordinary non-special curve safety assertions
//!    ([`assert_ordinary_nonspecial_curve`]) and counted affine curve arithmetic.
//! 2. [`poly_arith`]: Counted `F_p` arithmetic ([`CountedFp`], [`FieldOpLedger`]),
//!    Karatsuba + Newton reciprocal univariate division, inversion-free pseudo-remainder
//!    GCD & scalar resultant, Montgomery batch inversion, deterministic Cantor-Zassenhaus
//!    root finding, and [`SubproductTree`] fast multipoint evaluation & interpolation.
//! 3. [`pade_graph`]: Zero-rejection half-degree principal-divisor Riemann-Roch Padé
//!    ordinate-graph builder ([`build_rr_pade_factor_base`]).
//! 4. [`m2_four_branch`]: `RR-Padé-4B` (`m = 2`, complete 4-sign-branch univariate
//!    Padé-Vieta eliminant), head-to-head counted-op comparison against `f4_fp` Dense
//!    3-variable F4 and `qq-horner` (`B_0 = 1`), and cold Pure-IC ECDLP solver
//!    ([`solve_ecdlp_rr_pade_m2_pure_ic`]).
//! 5. [`m3_s4_resultant`]: `RR-Padé-S4` (`m = 3`, `(2, 1)`-weighted 2-variable `(s, u)`
//!    resultant eliminant with subproduct-tree fast interpolation achieving `O~(B^3)`
//!    scaling) and cold Pure-IC ECDLP solver ([`solve_ecdlp_rr_pade_m3_pure_ic`]).
//! 6. [`eq_sbm_multiset`]: `EQ-SBM` étale multiset quotient evaluation + grevlex
//!    Buchberger-Möller exact reduced Gröbner basis solver for `(Q_t(u, v, r)) + I_grid(D)`.
//! 7. [`sparse_la_mod_n`]: Coordinate-preconditioned Sparse Krylov Wiedemann + Berlekamp-Massey
//!    and sparse Gaussian rank solver over `Z/nZ`.

pub mod curve_gate;
pub mod eq_sbm_multiset;
pub mod m2_four_branch;
pub mod m3_s4_resultant;
pub mod pade_graph;
pub mod poly_arith;
pub mod sparse_la_mod_n;

#[cfg(test)]
mod tests;

use std::fs;
use std::path::Path;

use serde_json::{json, Value};

pub use curve_gate::{
    assert_ordinary_nonspecial_curve, count_curve_points_legendre, is_perfect_square_i128,
    is_prime_u64, sqrt_mod_u64, EcPoint, OrdinaryCurveFp,
};
pub use eq_sbm_multiset::{
    cmp_grevlex_3, eq_sbm_s4_reduced_grevlex_basis, generate_grevlex_monomials_3,
    verify_eq_sbm_reduced_basis, EqSbmResult, GrevlexPoly3, Monomial3,
};
pub use m2_four_branch::{
    compare_m2_rr_pade_vs_f4_and_qq_horner, dense_f4_3var_pade_m2_solve, qq_horner_b0_one_m2_solve,
    rr_pade_4branch_m2_solve, solve_ecdlp_rr_pade_m2_pure_ic, M2HeadToHeadRow, PureIcEcdlpReport,
    SignedM2Witness,
};
pub use m3_s4_resultant::{
    benchmark_rr_pade_s4_at_b, biv_deg_s, biv_num_monomials, biv_weighted_deg_2_1,
    rr_pade_m3_build_bivariate_system, rr_pade_m3_resultant_solve, solve_ecdlp_rr_pade_m3_pure_ic,
    BivPolySu, M3ScalingBenchmarkRow,
};
pub use pade_graph::{
    build_b0_one_lagrange_interpolant, build_rr_pade_factor_base, try_build_b0_one_split_graph,
    RrPadeFactorBase,
};
pub use poly_arith::{
    batch_invert_allow_zero, cz_rational_roots, poly_add, poly_divrem, poly_eval, poly_gcd,
    poly_monic, poly_mul, poly_pseudorem, poly_shift, poly_sub, poly_trim,
    pseudo_resultant_unscaled, CountedFp, FieldOpLedger, SubproductTree,
};
pub use sparse_la_mod_n::{
    berlekamp_massey_mod_n, solve_sparse_system_mod_n, SparseLaOutcome, SparseModRow,
};

fn ledger_json(l: &FieldOpLedger) -> Value {
    json!({
        "adds": l.adds,
        "muls": l.muls,
        "inv_muls": l.inv_muls,
        "invs": l.invs,
        "fermat_ops": l.fermat_ops(),
        "f4_charged_ops": l.f4_charged_ops(),
        "unit_inv_ops": l.unit_inv_ops(),
    })
}

fn ecdlp_report_json(rep: &PureIcEcdlpReport) -> Value {
    json!({
        "solver": rep.solver_name,
        "p": rep.p,
        "order": rep.order,
        "j_invariant": rep.j_invariant,
        "b_size": rep.b_size,
        "sub_sqrt_ratio": (rep.b_size as f64) / (rep.order as f64).sqrt(),
        "trials": rep.trials,
        "relations": rep.relations,
        "free_abel_jacobi_row_used": rep.free_abel_jacobi_row_used,
        "used_sparse_wiedemann": rep.used_sparse_wiedemann,
        "wiedemann_krylov_degree": rep.wiedemann_krylov_degree,
        "recovered_scalar": rep.recovered_scalar,
        "verified_on_curve": rep.verified_on_curve,
        "setup_ops": ledger_json(&rep.setup_ledger),
        "sampling_ops": ledger_json(&rep.target_sampling_ledger),
        "decomp_ops": ledger_json(&rep.decomp_ledger),
        "la_mod_n_ops": ledger_json(&rep.la_mod_n_ledger),
        "verify_ops": ledger_json(&rep.verify_ledger),
    })
}

/// Run the deterministic Track 1 Pure-IC benchmark & verification suite and serialize
/// compact JSON (`< 60 KiB`) to `out_path` if provided.
pub fn generate_track1_results_json(out_path: Option<&Path>) -> Result<String, String> {
    // Certified strictly ordinary prime-order test curves (all pass Rule 1 gate):
    let c1031 = assert_ordinary_nonspecial_curve(1031, 15, 7, None, Some(12))?;
    let c2017 = assert_ordinary_nonspecial_curve(2017, 15, 7, None, Some(16))?;
    let c8209 = assert_ordinary_nonspecial_curve(8209, 17, 7, None, Some(32))?;

    // 1. m = 2 Head-to-Head Counted-Op Sweep (`RR-Padé-4B` vs `f4_fp` Dense 3-var F4 vs `qq-horner`)
    let mut m2_rows = Vec::new();
    for (b_sz, run_f4, n_tgts) in [
        (6usize, true, 16usize),
        (8, true, 12),
        (12, false, 20),
        (16, false, 20),
        (24, false, 20),
        (32, false, 20),
    ] {
        let row = compare_m2_rr_pade_vs_f4_and_qq_horner(&c8209, b_sz, n_tgts, run_f4)?;
        m2_rows.push(json!({
            "p": row.p,
            "order": row.order,
            "j_invariant": row.j_invariant,
            "b_size": row.b_size,
            "deg_a0": row.deg_a0,
            "deg_b0": row.deg_b0,
            "targets": row.targets_tested,
            "exact_witness_parity": row.exact_witness_parity,
            "total_witnesses": row.total_witnesses,
            "rr_pade_4b_mean_fermat_ops": (row.rr_pade_4b_mean_fermat_ops * 10.0).round() / 10.0,
            "rr_pade_4b_mean_f4_charged_ops": (row.rr_pade_4b_mean_f4_charged_ops * 10.0).round() / 10.0,
            "ops_over_b_sq": ((row.rr_pade_4b_mean_fermat_ops / ((b_sz * b_sz) as f64)) * 100.0).round() / 100.0,
            "qq_horner_b0_one_same_base_mean_fermat_ops": (row.qq_horner_same_base_mean_fermat_ops * 10.0).round() / 10.0,
            "dense_3var_f4_mean_fermat_ops": row.dense_3var_f4_mean_fermat_ops.map(|v| (v * 10.0).round() / 10.0),
            "speedup_vs_dense_3var_f4": row.dense_3var_f4_mean_fermat_ops.map(|v| ((v / row.rr_pade_4b_mean_fermat_ops) * 100.0).round() / 100.0),
            "speedup_vs_qq_horner_same_base": ((row.qq_horner_same_base_mean_fermat_ops / row.rr_pade_4b_mean_fermat_ops) * 100.0).round() / 100.0,
            "split_b0_one_deg": row.split_b0_one_deg,
            "split_b0_one_rejections": row.split_b0_one_rejections,
            "split_b0_one_qq_mean_fermat_ops": row.split_b0_one_qq_mean_fermat_ops.map(|v| (v * 10.0).round() / 10.0),
        }));
    }

    // 2. m = 3 `RR-Padé-S4` Subproduct-Tree Resultant Scaling Sweep (`B = 6..20`)
    let mut m3_rows = Vec::new();
    for b_sz in [6usize, 8, 10, 12, 14, 16, 20] {
        let r = benchmark_rr_pade_s4_at_b(&c8209, b_sz)?;
        m3_rows.push(json!({
            "p": r.p,
            "order": r.order,
            "j_invariant": r.j_invariant,
            "b_size": r.b_size,
            "wt_r2": r.wt_r2,
            "wt_r1": r.wt_r1,
            "wt_r0": r.wt_r0,
            "deg_s_max": r.deg_s_max,
            "bezout_deg_u": r.bezout_deg_u,
            "unsat_ops_fermat": r.unsat_ops_fermat,
            "sat_ops_fermat": r.sat_ops_fermat,
            "eq_sbm_same_curve_unsat_ops": r.eq_sbm_same_curve_unsat_ops,
            "eq_sbm_same_curve_sat_ops": r.eq_sbm_same_curve_sat_ops,
            "ops_over_b_cubed": ((r.unsat_ops_fermat as f64 / ((b_sz * b_sz * b_sz) as f64)) * 100.0).round() / 100.0,
            "sat_recovered_planted": r.sat_recovered_planted,
        }));
    }

    // 3. `EQ-SBM` across `s4_shared_grid_20261212` panel (`w = 5..14`) + UNSAT controls
    //    (citing `s4_shared_grid_20261212` & `s4_rank_profile_20261212`).
    let d_full = [0u64, 1, 3, 4, 5, 6, 7, 9, 11, 12, 13, 17, 18, 19];
    let shared_grid_ref: [(usize, u64, u64, u64, usize); 8] = [
        (5, 4_400_120, 400_729, 74_658, 7),
        (6, 24_630_813, 1_525_993, 254_863, 11),
        (7, 103_781_516, 4_231_004, 695_674, 16),
        (8, 434_327_288, 21_312_329, 1_694_786, 24),
        (9, 1_482_555_320, 61_819_230, 3_645_054, 33),
        (10, 4_444_238_276, 154_397_114, 7_218_612, 45),
        (12, 16_739_714_158, 698_705_706, 23_196_529, 75),
        (14, 46_503_749_722, 1_857_115_916, 61_822_688, 124),
    ];
    let mut eq_sbm_rows = Vec::new();
    for (w, ord_f4, mult_f4, closure_ops, exp_s) in shared_grid_ref {
        let eq = eq_sbm_s4_reduced_grevlex_basis(&d_full[..w], 0, 1, 1, 23);
        verify_eq_sbm_reduced_basis(&eq, w, 23)?;
        if eq.zero_orbits_s != exp_s {
            return Err(format!("EQ-SBM orbit mismatch at w={w}"));
        }
        let eq_ops = eq.ledger.fermat_ops();
        eq_sbm_rows.push(json!({
            "fixture": format!("p23-t0-w{w}"),
            "w": w,
            "orbits_n": eq.total_orbits_n,
            "zero_orbits_s": eq.zero_orbits_s,
            "num_gb_generators": eq.basis.len(),
            "ordered_f4_ops": ord_f4,
            "multiset_f4_ops": mult_f4,
            "multiset_closure_ops": closure_ops,
            "eq_sbm_fermat_ops": eq_ops,
            "speedup_vs_closure": ((closure_ops as f64 / eq_ops as f64) * 10.0).round() / 10.0,
        }));
    }
    let eq_unsat = eq_sbm_s4_reduced_grevlex_basis(&[0, 1, 2, 3, 4, 5, 6], 123, 1, 1, 1009);
    verify_eq_sbm_reduced_basis(&eq_unsat, 7, 1009)?;
    let unsat_ops = eq_unsat.ledger.fermat_ops();
    eq_sbm_rows.push(json!({
        "fixture": "p1009-t123-w7-UNSAT",
        "w": 7,
        "orbits_n": eq_unsat.total_orbits_n,
        "zero_orbits_s": eq_unsat.zero_orbits_s,
        "num_gb_generators": eq_unsat.basis.len(),
        "multiset_f4_ops": 582_967u64,
        "multiset_closure_ops": 814_376u64,
        "eq_sbm_fermat_ops": unsat_ops,
        "speedup_vs_closure": ((814_376.0 / unsat_ops as f64) * 10.0).round() / 10.0,
    }));

    // 4. Cold Coordinate-Only End-to-End Pure-IC ECDLP Solves (`[x]G == Q` Verified)
    let mut cold_solves = Vec::new();
    for (curve_ref, b_sz, secret) in [
        (&c1031, 12usize, 335u64),
        (&c2017, 16, 630),
        (&c8209, 28, 2597),
    ] {
        let fb_tmp = build_rr_pade_factor_base(curve_ref, b_sz)?;
        let g = fb_tmp.points[0];
        let q = curve_ref.scalar_mul(Some(g), secret).unwrap();
        let rep = solve_ecdlp_rr_pade_m2_pure_ic(curve_ref, g, q, b_sz)?;
        if rep.recovered_scalar != secret || !rep.verified_on_curve {
            return Err("m=2 cold Pure-IC scalar mismatch".into());
        }
        cold_solves.push(ecdlp_report_json(&rep));
    }

    // m = 3 cold Pure-IC solve on strictly ordinary E/F_{1031}
    {
        let fb_s4 = build_rr_pade_factor_base(&c1031, 8)?;
        let g_s4 = fb_s4.points[0];
        let secret_s4 = 421u64;
        let q_s4 = c1031.scalar_mul(Some(g_s4), secret_s4).unwrap();
        let rep_s4 = solve_ecdlp_rr_pade_m3_pure_ic(&c1031, g_s4, q_s4, 8)?;
        if rep_s4.recovered_scalar != secret_s4 || !rep_s4.verified_on_curve {
            return Err("m=3 cold Pure-IC scalar mismatch".into());
        }
        cold_solves.push(ecdlp_report_json(&rep_s4));
    }

    let doc = json!({
        "schema": "cryptanalysis.rr_pade_pure_ic.track1/v1",
        "guardrails": {
            "strictly_ordinary_nonspecial_curves_only": true,
            "excluded_j_invariants": [0, 1728],
            "excluded_fp_isogenous_cm_discriminants": [-3, -4],
            "min_mov_embedding_degree": 25,
            "max_factor_base_sqrt_ratio": 0.48,
            "pure_index_calculus_only": true,
            "zero_bsgs_pollard_rho_kangaroo_mitm": true,
        },
        "attribution": {
            "eq_sbm_prior_baselines": [
                "suite/research/s4_shared_grid_20261212",
                "suite/research/s4_rank_profile_20261212"
            ],
            "m2_prior_baselines": [
                "suite/src/cryptanalysis/f4_fp.rs",
                "suite/src/cryptanalysis/prime_split_graph.rs",
                "suite/src/cryptanalysis/prime_qq_prym_relations.rs"
            ]
        },
        "m2_rr_pade_4b_head_to_head": m2_rows,
        "m3_rr_pade_s4_subproduct_scaling": m3_rows,
        "eq_sbm_multiset_groebner_panel": eq_sbm_rows,
        "cold_pure_ic_ecdlp_solves": cold_solves,
    });

    // Serialize with compact one-record-per-line arrays (< 10 KiB, ~45 lines) for clean PR diff reviewability.
    let fmt_arr = |items: &[Value]| -> String {
        let lines: Vec<String> = items
            .iter()
            .map(|v| format!("    {}", serde_json::to_string(v).unwrap()))
            .collect();
        format!("[\n{}\n  ]", lines.join(",\n"))
    };
    let serialized = format!(
        "{{\n  \"schema\": \"cryptanalysis.rr_pade_pure_ic.track1/v1\",\n  \"guardrails\": {},\n  \"attribution\": {},\n  \"m2_rr_pade_4b_head_to_head\": {},\n  \"m3_rr_pade_s4_same_curve_scaling\": {},\n  \"eq_sbm_p23_shared_grid_groebner_panel\": {},\n  \"cold_pure_ic_ecdlp_solves\": {}\n}}\n",
        serde_json::to_string(&doc["guardrails"]).unwrap(),
        serde_json::to_string(&doc["attribution"]).unwrap(),
        fmt_arr(&m2_rows),
        fmt_arr(&m3_rows),
        fmt_arr(&eq_sbm_rows),
        fmt_arr(&cold_solves),
    );
    let _: Value = serde_json::from_str(&serialized).map_err(|e| e.to_string())?;
    if serialized.len() >= 60 * 1024 {
        return Err(format!(
            "track1_results.json size {} bytes exceeds 60 KiB cap",
            serialized.len()
        ));
    }
    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        fs::write(path, serialized.as_bytes()).map_err(|e| e.to_string())?;
    }
    Ok(serialized)
}
