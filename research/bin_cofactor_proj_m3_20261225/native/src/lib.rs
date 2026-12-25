#![forbid(unsafe_code)]

pub mod ecc;
pub mod gf2;
pub mod ic;
pub mod panel2;

use crate::ecc::{BinaryCurve, CurveGroup, GroupOps, Point, PrimeCurve};
use crate::gf2::SplitMix64;
use crate::ic::{
    build_projected_base, build_raw_base, build_subgroup_base, paired_ratio_bootstrap,
    run_ic_solve, run_negation_rho_solve, ClassCensus, FactorBase, IcSolveResult,
};

#[derive(Clone, Debug)]
pub struct RungArmSummary {
    pub arm: String,
    pub base_abscissae: usize,
    pub base_gae_mean: f64,
    pub table_gae_mean: f64,
    pub rel_gae_mean: f64,
    pub total_gae_mean: f64,
    pub native_trace_tests_mean: f64,
    pub s_mean_w0: f64,
    pub s_mean_w01: f64,
    pub s_mean_w1: f64,
    pub pooled_yield_per_probe: f64,
    pub pooled_yield_per_trial: f64,
    pub verified_count: usize,
    pub total_repeats: usize,
    pub census: ClassCensus,
}

#[derive(Clone, Debug)]
pub struct RungComparison {
    pub curve_id: String,
    pub is_binary: bool,
    pub degree_or_bits: u32,
    pub r: u64,
    pub h: u64,
    pub m: usize,
    pub rung_label: String,
    pub target_f: usize,
    pub rho_s_mean: f64,
    pub rho_verified: usize,
    pub rho_total_walks: usize,
    pub arm_a: RungArmSummary,
    pub arm_b: RungArmSummary,
    pub arm_c: RungArmSummary,
    pub ratio_s_a_over_b_w0: (f64, f64, f64),
    pub ratio_s_a_over_c_w0: (f64, f64, f64),
    pub ratio_s_a_over_c_w01: (f64, f64, f64),
    pub ratio_s_a_over_c_w1: (f64, f64, f64),
    pub yield_b_over_a_per_probe: f64,
    pub yield_b_over_a_per_trial: f64,
    pub yield_c_over_b_per_probe: f64,
    pub gap_b_over_rho: f64,
    pub gap_a_over_rho: f64,
    pub bit_identical_a_b_c: bool,
}

fn summarize_arm(
    fb: &FactorBase,
    runs: &[IcSolveResult],
) -> RungArmSummary {
    let n = runs.len() as f64;
    let total_rels: u64 = runs.iter().map(|x| x.relations_found).sum();
    let total_probes: u64 = runs.iter().map(|x| x.probes).sum();
    let total_trials: u64 = runs.iter().map(|x| x.trials).sum();
    let verified_count = runs.iter().filter(|x| x.verified).count();
    RungArmSummary {
        arm: fb.arm.name().to_string(),
        base_abscissae: fb.points.len(),
        base_gae_mean: runs.iter().map(|x| x.base_gae as f64).sum::<f64>() / n,
        table_gae_mean: runs.iter().map(|x| x.table_gae as f64).sum::<f64>() / n,
        rel_gae_mean: runs.iter().map(|x| x.rel_gae as f64).sum::<f64>() / n,
        total_gae_mean: runs.iter().map(|x| x.total_gae as f64).sum::<f64>() / n,
        native_trace_tests_mean: runs.iter().map(|x| x.native_trace_tests as f64).sum::<f64>() / n,
        s_mean_w0: runs.iter().map(|x| x.s_w0).sum::<f64>() / n,
        s_mean_w01: runs.iter().map(|x| x.s_w01).sum::<f64>() / n,
        s_mean_w1: runs.iter().map(|x| x.s_w1).sum::<f64>() / n,
        pooled_yield_per_probe: (total_rels as f64) / (total_probes.max(1) as f64),
        pooled_yield_per_trial: (total_rels as f64) / (total_trials.max(1) as f64),
        verified_count,
        total_repeats: runs.len(),
        census: fb.census.clone(),
    }
}

#[allow(clippy::too_many_arguments)]
pub fn evaluate_curve_rungs<C: CurveGroup>(
    curve_id: &str,
    degree_or_bits: u32,
    curve: &C,
    m2_rungs: &[(&str, usize)],
    m3_rungs: &[(&str, usize)],
    repeats: usize,
    rho_walks: usize,
    bootstrap_resamples: usize,
    curve_idx: u64,
    seed_targets: u64,
    seed_ic: u64,
    seed_rho: u64,
    seed_boot: u64,
) -> Vec<RungComparison> {
    let r = curve.subgroup_order();
    let g = curve.generator();
    let mut tgt_rng = SplitMix64::new(seed_targets ^ (curve_idx.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    let mut dummy = GroupOps::default();
    let mut targets: Vec<(u64, Point)> = Vec::with_capacity(repeats);
    for _ in 0..repeats {
        let k = tgt_rng.gen_range(r - 2) + 2;
        let q = curve.mul(&mut dummy, g, k);
        targets.push((k, q));
    }

    // Run matched negation-quotiented Pollard rho once per target (8 walks per target).
    let mut rho_s_sum = 0.0;
    let mut rho_verified = 0usize;
    let rho_total = repeats * rho_walks;
    for (rep, &(k, q)) in targets.iter().enumerate() {
        for w in 0..rho_walks {
            let wseed = seed_rho
                ^ (curve_idx << 32)
                ^ ((rep as u64) << 12)
                ^ (w as u64)
                ^ 0x5151_C0DE;
            let (_gae, s, ok) = run_negation_rho_solve(curve, q, k, wseed);
            assert!(ok, "Pollard rho failed on {curve_id} rep={rep} walk={w}");
            rho_s_sum += s;
            rho_verified += 1;
        }
    }
    let rho_s_mean = rho_s_sum / (rho_total as f64);

    let mut out = Vec::new();
    let all_rungs: Vec<(usize, &str, usize)> = m2_rungs
        .iter()
        .map(|&(lbl, f)| (2usize, lbl, f))
        .chain(m3_rungs.iter().map(|&(lbl, f)| (3usize, lbl, f)))
        .collect();

    for (ridx, (m, lbl, target_f)) in all_rungs.into_iter().enumerate() {
        let fb_a = build_raw_base(curve, target_f);
        let fb_b = build_projected_base(curve, &fb_a);
        let fb_c = build_subgroup_base(curve, &fb_a);

        let mut runs_a = Vec::with_capacity(repeats);
        let mut runs_b = Vec::with_capacity(repeats);
        let mut runs_c = Vec::with_capacity(repeats);

        for (rep, &(k, q)) in targets.iter().enumerate() {
            let wseed = seed_ic
                ^ (curve_idx << 32)
                ^ ((m as u64) << 24)
                ^ ((ridx as u64) << 16)
                ^ (rep as u64);
            let ra = run_ic_solve(curve, &fb_a, m, q, k, wseed);
            let rb = run_ic_solve(curve, &fb_b, m, q, k, wseed);
            let rc = run_ic_solve(curve, &fb_c, m, q, k, wseed);
            assert!(ra.verified, "Arm A failed verify on {curve_id} m={m} {lbl} rep={rep}");
            assert!(rb.verified, "Arm B failed verify on {curve_id} m={m} {lbl} rep={rep}");
            assert!(rc.verified, "Arm C failed verify on {curve_id} m={m} {lbl} rep={rep}");
            runs_a.push(ra);
            runs_b.push(rb);
            runs_c.push(rc);
        }

        let bit_identical = runs_a.iter().zip(runs_b.iter()).zip(runs_c.iter()).all(
            |((a, b), c)| {
                a.total_gae == b.total_gae
                    && b.total_gae == c.total_gae
                    && a.trials == b.trials
                    && b.trials == c.trials
                    && a.probes == b.probes
                    && b.probes == c.probes
                    && a.relations_found == b.relations_found
                    && b.relations_found == c.relations_found
            },
        );

        let sa_w0: Vec<f64> = runs_a.iter().map(|x| x.s_w0).collect();
        let sb_w0: Vec<f64> = runs_b.iter().map(|x| x.s_w0).collect();
        let sc_w0: Vec<f64> = runs_c.iter().map(|x| x.s_w0).collect();
        let sc_w01: Vec<f64> = runs_c.iter().map(|x| x.s_w01).collect();
        let sc_w1: Vec<f64> = runs_c.iter().map(|x| x.s_w1).collect();

        let bseed = seed_boot ^ (curve_idx << 20) ^ ((m as u64) << 12) ^ (ridx as u64);
        let ratio_ab = paired_ratio_bootstrap(&sa_w0, &sb_w0, bootstrap_resamples, bseed);
        let ratio_ac_0 = paired_ratio_bootstrap(&sa_w0, &sc_w0, bootstrap_resamples, bseed ^ 1);
        let ratio_ac_01 = paired_ratio_bootstrap(&sa_w0, &sc_w01, bootstrap_resamples, bseed ^ 2);
        let ratio_ac_1 = paired_ratio_bootstrap(&sa_w0, &sc_w1, bootstrap_resamples, bseed ^ 3);

        let sum_a = summarize_arm(&fb_a, &runs_a);
        let sum_b = summarize_arm(&fb_b, &runs_b);
        let sum_c = summarize_arm(&fb_c, &runs_c);

        let yb_a_probe = sum_b.pooled_yield_per_probe / sum_a.pooled_yield_per_probe;
        let yb_a_trial = sum_b.pooled_yield_per_trial / sum_a.pooled_yield_per_trial;
        let yc_b_probe = sum_c.pooled_yield_per_probe / sum_b.pooled_yield_per_probe;

        out.push(RungComparison {
            curve_id: curve_id.to_string(),
            is_binary: curve.is_binary(),
            degree_or_bits,
            r,
            h: curve.cofactor(),
            m,
            rung_label: lbl.to_string(),
            target_f,
            rho_s_mean,
            rho_verified,
            rho_total_walks: rho_total,
            gap_b_over_rho: sum_b.s_mean_w0 / rho_s_mean,
            gap_a_over_rho: sum_a.s_mean_w0 / rho_s_mean,
            arm_a: sum_a,
            arm_b: sum_b,
            arm_c: sum_c,
            ratio_s_a_over_b_w0: ratio_ab,
            ratio_s_a_over_c_w0: ratio_ac_0,
            ratio_s_a_over_c_w01: ratio_ac_01,
            ratio_s_a_over_c_w1: ratio_ac_1,
            yield_b_over_a_per_probe: yb_a_probe,
            yield_b_over_a_per_trial: yb_a_trial,
            yield_c_over_b_per_probe: yc_b_probe,
            bit_identical_a_b_c: bit_identical,
        });
    }
    out
}

pub fn build_fixed_ladder_curves() -> (Vec<BinaryCurve>, PrimeCurve) {
    let c15 = BinaryCurve::new(
        "f2m15".to_string(),
        15,
        &[0, 1],
        1,
        0x524b,
        16319,
        2,
        Point::new(0x7b33, 0x6f56),
    );
    let c18 = BinaryCurve::new(
        "f2m18".to_string(),
        18,
        &[0, 3],
        0,
        0x6507,
        32719,
        8,
        Point::new(0x34acd, 0x3ad23),
    );
    let c21 = BinaryCurve::new(
        "f2m21".to_string(),
        21,
        &[0, 2],
        1,
        0x1b6f3b,
        1047281,
        2,
        Point::new(0x38dd7, 0x16960d),
    );
    let c24 = BinaryCurve::new(
        "f2m24".to_string(),
        24,
        &[0, 1, 3, 4],
        0,
        0x5fc9da,
        2097533,
        8,
        Point::new(0xa8bb75, 0xdd68ed),
    );
    let c27 = BinaryCurve::new(
        "f2m27".to_string(),
        27,
        &[0, 1, 2, 5],
        1,
        0x845462,
        22367531,
        6,
        Point::new(0x4525aa1, 0x11f1984),
    );
    let fp24 = PrimeCurve::new(
        "fp24".to_string(),
        10935329,
        5320418,
        8535318,
        10933753,
        1,
        Point::new(258338, 9805035),
    );
    (vec![c15, c18, c21, c24, c27], fp24)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gf2::{BigGf2Elt, BigGf2Field, Gf2Field};
    use crate::panel2::{run_hold_o_audits, run_panel2_degree_audits, run_std_binary_curve_audits};

    #[test]
    fn test_gf2_arithmetic_and_artin_schreier() {
        for &(deg, lt) in &[
            (12u32, &[0u32, 3][..]),
            (15, &[0, 1]),
            (18, &[0, 3]),
            (21, &[0, 2]),
            (24, &[0, 1, 3, 4]),
            (27, &[0, 1, 2, 5]),
        ] {
            let f = Gf2Field::from_low_terms(deg, lt);
            let mut rng = SplitMix64::new(42 + deg as u64);
            for _ in 0..64 {
                let x = (rng.next_u64() & f.mask).max(1);
                let ix = f.inv(x);
                assert_eq!(f.mul(x, ix), 1);
                let sx = f.sqrt(x);
                assert_eq!(f.sq(sx), x);
                let fx = f.fourth_root(x);
                assert_eq!(f.sq(f.sq(fx)), x);
                if let Some(z) = f.solve_artin_schreier(x) {
                    assert_eq!(f.sq(z) ^ z, x);
                    assert_eq!(f.trace(x), 0);
                } else {
                    assert_eq!(f.trace(x), 1);
                }
            }
        }
    }

    #[test]
    fn test_big_gf2_571_hua_and_iota() {
        let f = BigGf2Field::from_low_terms(571, &[0, 2, 5, 10]);
        let mut rng = SplitMix64::new(571);
        let a = f.random_non_f2(&mut rng);
        let b = f.random_non_f2(&mut rng);
        assert_eq!(f.mul(&a, &f.inv(&a)), BigGf2Elt::ONE);
        assert_eq!(f.sq(&f.sqrt(&a)), a);
        // Verify Hua's identity in char 2: a + (a^-1 + (b^-1 + a)^-1)^-1 == a^2 * b.
        let ia = f.inv(&a);
        let ib = f.inv(&b);
        let lhs = a.xor(&f.inv(&ia.xor(&f.inv(&ib.xor(&a)))));
        let rhs = f.mul(&f.sq(&a), &b);
        assert_eq!(lhs, rhs);
        assert_eq!(f.frobenius_orbit_len(&a), 571);
    }

    #[test]
    fn test_fixed_ladder_curves_and_trace_parity() {
        let (bins, fp24) = build_fixed_ladder_curves();
        assert_eq!(bins.len(), 5);
        assert_eq!(fp24.h, 1);
        // Verify exact point count & BSGS point count on f2m15 match h * r = 32638.
        let c15 = &bins[0];
        assert_eq!(BinaryCurve::count_points_exact(&c15.field, c15.a, c15.b), c15.h * c15.r);
        assert_eq!(
            BinaryCurve::count_points_bsgs(&c15.field, c15.a, c15.b, 12345),
            Some(c15.h * c15.r)
        );
        // Verify Kosters-Yeo trace parity equivalence on f2m15 (h = 2).
        let mut ops = GroupOps::default();
        for x in 1..128 {
            if let Some(&p) = c15.points_with_x(x).first() {
                let in_sub = c15.mul(&mut ops, p, c15.r).inf;
                assert_eq!(in_sub, c15.binary_trace_parity_in_2e(x).unwrap());
            }
        }
    }

    #[test]
    fn test_m2_and_m3_projected_and_fp24_control() {
        let (bins, fp24) = build_fixed_ladder_curves();
        let c15 = &bins[0];
        let res = evaluate_curve_rungs(
            "f2m15",
            15,
            c15,
            &[("std", 15)],
            &[("bal", 11)],
            4,
            2,
            200,
            0,
            1001,
            1002,
            1003,
            1004,
        );
        assert_eq!(res.len(), 2);
        assert_eq!(res[0].arm_b.verified_count, 4);
        assert_eq!(res[1].arm_b.verified_count, 4);
        assert!((res[0].arm_a.census.m2_class_zero_fraction - 0.5).abs() < 0.15);
        assert!((res[1].arm_a.census.m3_class_zero_fraction - 0.5).abs() < 0.15);
        assert!((res[0].arm_b.census.m2_class_zero_fraction - 1.0).abs() < 1e-12);
        assert!((res[1].arm_b.census.m3_class_zero_fraction - 1.0).abs() < 1e-12);

        // Prime-order h=1 control must be bit-identical across A, B, C.
        let p_res = evaluate_curve_rungs(
            "fp24",
            24,
            &fp24,
            &[("bal", 64)],
            &[("bal", 32)],
            2,
            2,
            100,
            9,
            2001,
            2002,
            2003,
            2004,
        );
        for row in &p_res {
            assert!(row.bit_identical_a_b_c);
            assert!((row.ratio_s_a_over_b_w0.0 - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn test_panel2_subspace_emptiness_and_hold_o() {
        let degs = run_panel2_degree_audits(&[13, 17, 131], &[12], 13, 64, 999);
        let d12 = degs.iter().find(|d| d.degree == 12).unwrap();
        assert_eq!(d12.nontrivial_subspaces_found, 4);
        assert_eq!(d12.verified_subspace_dims, vec![2, 3, 4, 6]);
        let d13 = degs.iter().find(|d| d.degree == 13).unwrap();
        assert_eq!(d13.nontrivial_subspaces_found, 0);
        let d131 = degs.iter().find(|d| d.degree == 131).unwrap();
        assert_eq!(d131.nontrivial_subspaces_found, 0);

        let stds = run_std_binary_curve_audits();
        assert_eq!(stds.len(), 11);
        assert!(stds.iter().all(|s| s.gcd_h_r == 1 && s.coset_entropy_on_subgroup_bits == 0.0));

        let ho = run_hold_o_audits(&[15], &[2, 4], 777);
        assert_eq!(ho.len(), 2);
        assert!(ho.iter().all(|x| x.two_torsion_additional_subgroup_relations == 0));
    }
}
