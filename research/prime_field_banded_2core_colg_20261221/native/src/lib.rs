#![forbid(unsafe_code)]
//! Zero-dependency Pure-IC streaming `2`-core + `col_G`-pivot extraction, Kaltofen–Saunders
//! Sparse Wiedemann, and width-`w` banded relation-graph ECDLP engine (`BANDED-2CORE-COLG-PIVOT-20261221`).

pub mod field_curve;
pub mod linalg_2core;
pub mod solvers;

pub use field_curve::{CurveGuardError, EcPoint, Fp, OpMetrics, OrdinaryCurve, SplitMix64};
pub use linalg_2core::{
    berlekamp_massey_mod_r, extract_2core, solve_markowitz_2core_rref,
    solve_sparse_wiedemann_2core, BandedEchelonModR, IncrementalEchelonModR, RelRow,
    StreamingUnionFindGQ, TwoCoreSubmatrix,
};
pub use solvers::{
    eval_point, run_part_a_paired_stream, run_planted_banded_oracle_control,
    solve_known_rhs_handle_menu, solve_pollard_rho, solve_unconstrained_2core_ic,
    solve_windowed_banded_filter, ColdSolveReceipt, PartAStreamResult,
};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_certification_and_batch_inv_exactness() {
        let err_j0 = OrdinaryCurve::new_certified(1019, 0, 2, 1019, (1, 1), false).unwrap_err();
        assert_eq!(err_j0, CurveGuardError::ExcludedJZero);
        let err_j1728 = OrdinaryCurve::new_certified(1019, 5, 0, 1013, (1, 1), false).unwrap_err();
        assert_eq!(err_j1728, CurveGuardError::ExcludedJ1728);

        let curve = OrdinaryCurve::find_first_ordinary_a_neg3(4099);
        assert!(field_curve::is_prime_u64(curve.n));
        assert_ne!(curve.n, 4099);

        let vals = [1u64, 0, 17, 4098, 4098, 1234, 0, 777];
        let mut out = [0u64; 8];
        let mut m = OpMetrics::default();
        curve.fp.batch_inv(&vals, &mut out, &mut m);
        assert_eq!(m.finv, 1);
        for i in 0..vals.len() {
            if vals[i] == 0 {
                assert_eq!(out[i], 0);
            } else {
                assert_eq!((vals[i] * out[i]) % 4099, 1);
            }
        }
    }

    #[test]
    fn streaming_2core_markowitz_and_wiedemann_parity_m2_and_m3() {
        let curve = OrdinaryCurve::find_first_ordinary_a_neg3(4099);
        for arity_m in [2, 3] {
            let res = run_part_a_paired_stream(&curve, 128, arity_m, 2026122101);
            assert!(res.verified_2core_markowitz);
            assert!(res.verified_2core_wiedemann);
            assert!(res.verified_full_saturation);
            assert!(res.trials_2core < res.trials_full);
            assert!(res.cols_2core <= 128);
        }
    }

    #[test]
    fn banded_solvers_pollard_rho_oracle_and_eval_point_parity() {
        let curve = OrdinaryCurve::find_first_ordinary_a_neg3(65537);
        let mut ops = OpMetrics::default();
        let x_secret = 42_137 % curve.n;
        let q = curve.ec_mul(x_secret, Some(curve.gen), &mut ops).unwrap();

        let r_rho = solve_pollard_rho(&curve, curve.gen, q, 777);
        assert!(r_rho.verified && r_rho.recovered_scalar == x_secret);

        let r_2c = solve_unconstrained_2core_ic(&curve, curve.gen, q, 64, 777);
        assert!(r_2c.verified && r_2c.recovered_scalar == x_secret);

        let r_bw = solve_windowed_banded_filter(&curve, curve.gen, q, 64, 8, 777);
        assert!(r_bw.verified && r_bw.recovered_scalar == x_secret);
        assert!(r_bw.max_observed_bandwidth <= 8);

        let r_kr = solve_known_rhs_handle_menu(&curve, curve.gen, q, 64, 777);
        assert!(r_kr.verified && r_kr.recovered_scalar == x_secret);

        let r_or = run_planted_banded_oracle_control(&curve, 64, 8, 777);
        assert!(r_or.verified && r_or.max_observed_bandwidth <= 8);

        assert_eq!(eval_point(&curve, curve.gen, q), x_secret);
    }
}
