#![forbid(unsafe_code)]

mod arm_a;
mod arm_b;
mod ec;
mod fp;
mod stats;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use arm_a::{run_arm_a, ArmASummary};
use arm_b::{run_arm_b, ArmBSummary};
use stats::{json_escape, OlsFit};

const MASTER_SEED: u64 = 0x564f_4c43_414e_4f41;
const TARGETS_PER_CELL: usize = 30;
const SUBSET_PROBE_SAMPLES: usize = 100;
const BOOTSTRAP_RESAMPLES: usize = 1000;
const BOOTSTRAP_SEED: u64 = 9000011;

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n_points\":{}}}",
        f.slope, f.intercept, f.r2, f.ci_low, f.ci_high, f.n_points
    )
}

fn serialize_results(
    arm_a: &ArmASummary,
    arm_b: &ArmBSummary,
    include_timing: bool,
    total_wall_s: f64,
    replay_ok: bool,
) -> String {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str("  \"schema\": \"wave46b.volcano_ag_results/v1\",\n");
    s.push_str("  \"study\": \"PRIME-VOLCANO-NORM-AG-CODE-20261225\",\n");
    s.push_str(&format!("  \"master_seed\": \"0x{:016x}\",\n", MASTER_SEED));
    s.push_str(&format!("  \"replay_bit_identical\": {},\n", replay_ok));
    if include_timing {
        s.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));
    }

    // Arm A
    s.push_str("  \"arm_a\": {\n");
    s.push_str(&format!(
        "    \"maximal_exact_norm_n_hits\": {},\n",
        arm_a.maximal_exact_norm_n_hits
    ));
    s.push_str(&format!("    \"maximal_total\": {},\n", arm_a.maximal_total));
    s.push_str(&format!(
        "    \"r3_collapse_100pct\": {},\n",
        arm_a.r3_collapse_100pct
    ));
    s.push_str(&format!(
        "    \"r4_collapse_100pct\": {},\n",
        arm_a.r4_collapse_100pct
    ));
    s.push_str(&format!(
        "    \"volcano_velu_exact_count\": {},\n",
        arm_a.volcano_velu_exact_count
    ));
    s.push_str(&format!(
        "    \"volcano_velu_total\": {},\n",
        arm_a.volcano_velu_total
    ));
    s.push_str(&format!(
        "    \"mean_speedup_d3\": {:.6},\n",
        arm_a.mean_speedup_d3
    ));
    s.push_str(&format!(
        "    \"mean_speedup_d4\": {:.6},\n",
        arm_a.mean_speedup_d4
    ));
    s.push_str(&format!(
        "    \"mean_speedup_dge7\": {:.6},\n",
        arm_a.mean_speedup_dge7
    ));
    s.push_str(&format!(
        "    \"slope_svp2_euclid\": {},\n",
        fmt_ols(&arm_a.slope_svp2_euclid)
    ));
    s.push_str(&format!(
        "    \"slope_babai2_euclid\": {},\n",
        fmt_ols(&arm_a.slope_babai2_euclid)
    ));
    s.push_str(&format!(
        "    \"slope_r3_nonkernel\": {},\n",
        fmt_ols(&arm_a.slope_r3_nonkernel)
    ));
    s.push_str(&format!(
        "    \"slope_r4_nonkernel\": {},\n",
        fmt_ols(&arm_a.slope_r4_nonkernel)
    ));
    s.push_str(&format!(
        "    \"slope_norm_ball_cold\": {},\n",
        fmt_ols(&arm_a.slope_norm_ball_cold)
    ));
    s.push_str(&format!(
        "    \"slope_generic_rho\": {},\n",
        fmt_ols(&arm_a.slope_generic_rho)
    ));
    s.push_str(&format!(
        "    \"slope_orbit_rho_d3\": {},\n",
        fmt_ols(&arm_a.slope_orbit_rho_d3)
    ));
    s.push_str(&format!(
        "    \"slope_orbit_rho_d4\": {},\n",
        fmt_ols(&arm_a.slope_orbit_rho_d4)
    ));
    s.push_str(&format!(
        "    \"slope_orbit_rho_all\": {},\n",
        fmt_ols(&arm_a.slope_orbit_rho_all)
    ));
    s.push_str("    \"cells\": [\n");
    for (idx, c) in arm_a.cells.iter().enumerate() {
        s.push_str("      {");
        s.push_str(&format!(
            "\"bits\":{},\"label\":{},\"family\":{},\"p\":{},\"order_n\":{},\"trace\":{},\"abs_d\":{},\"conductor_v\":{},\"aut_size\":{},\"lambda\":{},\"explicit_endo_ok\":{},",
            c.bits,
            json_escape(&c.label),
            json_escape(&c.family),
            c.p,
            c.order_n,
            c.trace,
            c.abs_d,
            c.conductor_v,
            c.aut_size,
            c.lambda,
            c.explicit_endo_ok
        ));
        s.push_str(&format!(
            "\"min_alg_norm_qd\":{},\"min_alg_norm_ratio_n\":{:.6},\"svp2_euclid\":{:.6},\"babai2_mean_euclid\":{:.6},\"babai2_mean_alg_norm\":{:.4},",
            c.min_alg_norm_qd,
            c.min_alg_norm_ratio_n,
            c.svp2_euclid,
            c.babai2_mean_euclid,
            c.babai2_mean_alg_norm
        ));
        s.push_str(&format!(
            "\"r3_kernel_vecs\":{},\"r3_max_kernel_norm\":{:.6},\"r3_first_nonkernel_norm\":{:.6},\"r3_babai_mean_euclid\":{:.6},",
            c.r3_kernel_vecs,
            c.r3_max_kernel_norm,
            c.r3_first_nonkernel_norm,
            c.r3_babai_mean_euclid
        ));
        s.push_str(&format!(
            "\"r4_kernel_vecs\":{},\"r4_max_kernel_norm\":{:.6},\"r4_first_nonkernel_norm\":{:.6},\"r4_babai_mean_euclid\":{:.6},",
            c.r4_kernel_vecs,
            c.r4_max_kernel_norm,
            c.r4_first_nonkernel_norm,
            c.r4_babai_mean_euclid
        ));
        s.push_str(&format!(
            "\"norm_ball_b\":{},\"norm_ball_size\":{},\"norm_ball_online_ops30\":{:.4},\"norm_ball_cold_ops30\":{:.4},\"norm_ball_verified\":{},",
            c.norm_ball_b,
            c.norm_ball_size,
            c.norm_ball_online_ops30,
            c.norm_ball_cold_ops30,
            c.norm_ball_verified
        ));
        s.push_str(&format!(
            "\"generic_rho_ops30\":{:.4},\"generic_rho_median\":{:.4},\"generic_rho_ci\":[{:.4},{:.4}],\"orbit_rho_ops30\":{:.4},\"orbit_rho_median\":{:.4},\"orbit_rho_ci\":[{:.4},{:.4}],\"orbit_over_generic_ops\":{:.6},\"rho_verified_count\":{},\"targets_total\":{}",
            c.generic_rho_ops30,
            c.generic_rho_median,
            c.generic_rho_ci.0,
            c.generic_rho_ci.1,
            c.orbit_rho_ops30,
            c.orbit_rho_median,
            c.orbit_rho_ci.0,
            c.orbit_rho_ci.1,
            c.orbit_over_generic_ops,
            c.rho_verified_count,
            c.targets_total
        ));
        if include_timing {
            s.push_str(&format!(
                ",\"generic_rho_wall_ms\":{:.4},\"orbit_rho_wall_ms\":{:.4},\"orbit_over_generic_wall\":{:.6}",
                c.generic_rho_wall_ms, c.orbit_rho_wall_ms, c.orbit_over_generic_wall
            ));
        }
        s.push('}');
        if idx + 1 < arm_a.cells.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Arm B
    s.push_str("  \"arm_b\": {\n");
    s.push_str(&format!(
        "    \"planted_recovery_rate\": {:.6},\n",
        arm_b.planted_recovery_rate
    ));
    s.push_str(&format!(
        "    \"real_target_recovery_rate\": {:.6},\n",
        arm_b.real_target_recovery_rate
    ));
    s.push_str(&format!(
        "    \"sub_dist_survival_rate\": {:.6},\n",
        arm_b.sub_dist_survival_rate
    ));
    s.push_str(&format!(
        "    \"thresh_relation_match_rate\": {:.6},\n",
        arm_b.thresh_relation_match_rate
    ));
    s.push_str(&format!(
        "    \"thresh_nonrel_false_positive_rate\": {:.6},\n",
        arm_b.thresh_nonrel_false_positive_rate
    ));
    s.push_str(&format!(
        "    \"over_linear_solve_rate\": {:.6},\n",
        arm_b.over_linear_solve_rate
    ));
    s.push_str(&format!(
        "    \"over_group_hit_rate\": {:.6},\n",
        arm_b.over_group_hit_rate
    ));
    s.push_str(&format!(
        "    \"slope_rho_ops\": {},\n",
        fmt_ols(&arm_b.slope_rho_ops)
    ));
    s.push_str(&format!(
        "    \"slope_ag_m3_ops\": {},\n",
        fmt_ols(&arm_b.slope_ag_m3_ops)
    ));
    s.push_str(&format!(
        "    \"slope_ag_m4_ops\": {},\n",
        fmt_ols(&arm_b.slope_ag_m4_ops)
    ));
    s.push_str("    \"syndrome_cells\": [\n");
    for (idx, c) in arm_b.syndrome_cells.iter().enumerate() {
        s.push_str(&format!(
            "      {{\"bits\":{},\"m\":{},\"t_decode\":{},\"n_support\":{},\"p\":{},\"order_n\":{},\"planted_recovered\":{},\"planted_total\":{},\"planted_mean_field_ops\":{:.4},\"target_decoded_q\":{},\"target_decoded_neg_q\":{},\"target_total\":{},\"sub_dist_t\":{},\"sub_dist_survivors\":{},\"sub_dist_trials\":{},\"thresh_t\":{},\"thresh_locator_eqs\":{},\"thresh_relation_rank_drop\":{},\"thresh_relation_total\":{},\"thresh_nonrel_rank_drop\":{},\"thresh_nonrel_total\":{},\"over_t\":{},\"over_linear_solvable\":{},\"over_group_law_hits\":{},\"over_trials\":{}}}",
            c.bits,
            c.m,
            c.t_decode,
            c.n_support,
            c.p,
            c.order_n,
            c.planted_recovered,
            c.planted_total,
            c.planted_mean_field_ops,
            c.target_decoded_q,
            c.target_decoded_neg_q,
            c.target_total,
            c.sub_dist_t,
            c.sub_dist_survivors,
            c.sub_dist_trials,
            c.thresh_t,
            c.thresh_locator_eqs,
            c.thresh_relation_rank_drop,
            c.thresh_relation_total,
            c.thresh_nonrel_rank_drop,
            c.thresh_nonrel_total,
            c.over_t,
            c.over_linear_solvable,
            c.over_group_law_hits,
            c.over_trials
        ));
        if idx + 1 < arm_b.syndrome_cells.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("    ],\n");
    s.push_str("    \"e2e_cells\": [\n");
    for (idx, c) in arm_b.e2e_cells.iter().enumerate() {
        s.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"order_n\":{},\"factor_base_n\":{},\"rho_ops30\":{:.4},\"rho_median\":{:.4},\"rho_ci\":[{:.4},{:.4}],\"rho_verified\":{},\"ag_m3_ops30\":{:.4},\"ag_m3_field_ops30\":{:.4},\"ag_m3_verified\":{},\"ag_m3_over_rho_ops\":{:.6},\"ag_m4_ops30\":{:.4},\"ag_m4_found\":{},\"ag_m4_censored\":{},\"ag_m4_over_rho_ops\":{:.6},\"targets_total\":{}",
            c.bits,
            c.p,
            c.order_n,
            c.factor_base_n,
            c.rho_ops30,
            c.rho_median,
            c.rho_ci.0,
            c.rho_ci.1,
            c.rho_verified,
            c.ag_m3_ops30,
            c.ag_m3_field_ops30,
            c.ag_m3_verified,
            c.ag_m3_over_rho_ops,
            c.ag_m4_ops30,
            c.ag_m4_found,
            c.ag_m4_censored,
            c.ag_m4_over_rho_ops,
            c.targets_total
        ));
        if include_timing {
            s.push_str(&format!(
                ",\"rho_wall_ms\":{:.4},\"ag_m3_wall_ms\":{:.4},\"ag_m3_over_rho_wall\":{:.6},\"ag_m4_wall_ms\":{:.4}",
                c.rho_wall_ms, c.ag_m3_wall_ms, c.ag_m3_over_rho_wall, c.ag_m4_wall_ms
            ));
        }
        s.push('}');
        if idx + 1 < arm_b.e2e_cells.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut otto_mode: Option<String> = None;
    let mut otto_seed: u64 = 1;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            "--seeds" => {
                i += 1;
                // Read seeds file to verify it exists and is readable
                let _ = fs::read_to_string(&args[i]).expect("unable to read --seeds file");
            }
            "--otto-arm" => {
                i += 1;
                otto_mode = Some(args[i].clone());
            }
            "--seed" => {
                i += 1;
                otto_seed = args[i].parse::<u64>().expect("valid u64 --seed");
            }
            _ => {}
        }
        i += 1;
    }

    // Otto single-seed arm mode: emit canonical JSON integer metrics to stdout
    if let Some(mode) = otto_mode {
        run_otto_arm(&mode, otto_seed);
        return;
    }

    let t0 = Instant::now();
    let arm_a = run_arm_a(MASTER_SEED, TARGETS_PER_CELL, BOOTSTRAP_RESAMPLES, BOOTSTRAP_SEED);
    let arm_b = run_arm_b(
        MASTER_SEED,
        TARGETS_PER_CELL,
        SUBSET_PROBE_SAMPLES,
        BOOTSTRAP_RESAMPLES,
        BOOTSTRAP_SEED,
    );
    let total_wall_s = t0.elapsed().as_secs_f64();

    // Deterministic bit-identical replay verification on non-timing fields
    let arm_a_rep = run_arm_a(MASTER_SEED, TARGETS_PER_CELL, BOOTSTRAP_RESAMPLES, BOOTSTRAP_SEED);
    let arm_b_rep = run_arm_b(
        MASTER_SEED,
        TARGETS_PER_CELL,
        SUBSET_PROBE_SAMPLES,
        BOOTSTRAP_RESAMPLES,
        BOOTSTRAP_SEED,
    );
    let canon_1 = serialize_results(&arm_a, &arm_b, false, 0.0, true);
    let canon_2 = serialize_results(&arm_a_rep, &arm_b_rep, false, 0.0, true);
    let replay_ok = canon_1 == canon_2;
    assert!(replay_ok, "non-timing replay must be bit-identical");

    let json = serialize_results(&arm_a, &arm_b, true, total_wall_s, replay_ok);

    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("create output dir");
        }
        fs::write(&p, &json).expect("write results.json");
    }

    println!(
        "SUMMARY wall_s={:.3} replay_ok={} arm_a_cells={} max_norm_n={}/{} r3_collapse={} r4_collapse={} svp2_slope={:.4} babai2_slope={:.4} gen_rho_slope={:.4} orb_rho_d3_slope={:.4} d3_speedup={:.3}x d4_speedup={:.3}x arm_b_planted={:.4} arm_b_real={:.4} arm_b_sub_surv={:.4} arm_b_thr_rel={:.4} arm_b_over_grp={:.6} arm_b_m3_slope={:.4}",
        total_wall_s,
        replay_ok,
        arm_a.cells.len(),
        arm_a.maximal_exact_norm_n_hits,
        arm_a.maximal_total,
        arm_a.r3_collapse_100pct,
        arm_a.r4_collapse_100pct,
        arm_a.slope_svp2_euclid.slope,
        arm_a.slope_babai2_euclid.slope,
        arm_a.slope_generic_rho.slope,
        arm_a.slope_orbit_rho_d3.slope,
        arm_a.mean_speedup_d3,
        arm_a.mean_speedup_d4,
        arm_b.planted_recovery_rate,
        arm_b.real_target_recovery_rate,
        arm_b.sub_dist_survival_rate,
        arm_b.thresh_relation_match_rate,
        arm_b.over_group_hit_rate,
        arm_b.slope_ag_m3_ops.slope
    );
}

/// Fast deterministic single-seed arm evaluator for Otto preregistered A/B audit & replay.
fn run_otto_arm(mode: &str, seed: u64) {
    let bits = 16u32;
    let spec = ec::construct_cm_prime_curve(bits, 3, false, MASTER_SEED ^ 0x1111_0001);
    let mut rng = stats::SplitMix64::new(MASTER_SEED ^ (seed.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
    let k = 1 + rng.gen_range(spec.curve.order - 1);
    let q_pt = spec.curve.mul(spec.gen, k);
    match mode {
        "generic_rho" => {
            let (k_hat, ops) = arm_a::pollard_rho_solve(
                &spec.curve,
                spec.gen,
                q_pt,
                arm_a::OrbitModePublic::None.into_mode(),
                seed ^ 0xaa01,
            )
            .expect("rho solve");
            assert_eq!(k_hat, k);
            println!("{{\"group_ops\": {}, \"recovered\": 1}}", ops);
        }
        "orbit_rho_d3" => {
            let (k_hat, ops) = arm_a::pollard_rho_solve(
                &spec.curve,
                spec.gen,
                q_pt,
                arm_a::OrbitModePublic::ForSpec(&spec).into_mode(),
                seed ^ 0xaa01,
            )
            .expect("orbit rho solve");
            assert_eq!(k_hat, k);
            println!("{{\"group_ops\": {}, \"recovered\": 1}}", ops);
        }
        "neg_control_rho" => {
            let (k_hat, ops) = arm_a::pollard_rho_solve(
                &spec.curve,
                spec.gen,
                q_pt,
                arm_a::OrbitModePublic::None.into_mode(),
                seed ^ 0xaa01,
            )
            .expect("neg control rho solve");
            assert_eq!(k_hat, k);
            println!("{{\"group_ops\": {}, \"recovered\": 1}}", ops);
        }
        _ => panic!("unknown --otto-arm {mode}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arm_a::{gauss_reduce_2d_qd, lll_reduce};
    use crate::arm_b::{ag_syndrome_decode, RiemannRochSpace};
    use crate::ec::{
        construct_cm_prime_curve, construct_generic_prime_curve, construct_volcano_floor_curve,
        verify_explicit_endomorphism_action,
    };
    use crate::fp::{is_prime_u64, mod_add, mod_mul};
    use std::collections::HashSet;

    #[test]
    fn test_small_cm_curves_and_exact_norm_n() {
        for &abs_d in &[3u64, 4, 7, 8, 11, 19, 20] {
            let spec = construct_cm_prime_curve(14, abs_d, false, MASTER_SEED ^ abs_d);
            assert!(is_prime_u64(spec.curve.p));
            assert!(is_prime_u64(spec.curve.order));
            assert!(verify_explicit_endomorphism_action(&spec));
            let (v1, _) = gauss_reduce_2d_qd(spec.curve.order, spec.lambda, spec.omega_s, spec.omega_q);
            let qd = v1[0] * v1[0]
                + (spec.omega_s as i128) * v1[0] * v1[1]
                + (spec.omega_q as i128) * v1[1] * v1[1];
            if abs_d == 20 {
                // Class number h(-20) = 2: I_N is either principal (norm N) or non-principal (norm 2N)
                assert!(
                    qd == spec.curve.order as i128 || qd == 2 * (spec.curve.order as i128),
                    "maximal CM |D|=20 shortest ideal vector must have norm N or 2N, got {qd}"
                );
            } else {
                assert_eq!(
                    qd, spec.curve.order as i128,
                    "class-number-1 maximal CM |D|={abs_d} shortest ideal vector must have exact norm N"
                );
            }
        }
    }

    #[test]
    fn test_volcano_velu_3_isogeny_floor() {
        for &crater_d in &[3u64, 4] {
            let floor = construct_volcano_floor_curve(14, crater_d, MASTER_SEED ^ (crater_d << 8));
            assert_eq!(floor.abs_d, 9 * crater_d);
            assert!(verify_explicit_endomorphism_action(&floor));
            let iso = floor.volcano_isogeny.unwrap();
            let dual = floor.volcano_dual.unwrap();
            assert_ne!(iso.src.j_invariant(), iso.dst.j_invariant());
            assert_eq!(dual.dst.j_invariant(), iso.src.j_invariant());
        }
    }

    #[test]
    fn test_lll_rank_collapse_r3_r4() {
        let spec = construct_cm_prime_curve(16, 7, false, MASTER_SEED ^ 77);
        let n = spec.curve.order;
        let lam = spec.lambda;
        let lam2 = mod_mul(lam, lam, n);
        // r=3: {1, omega, omega^2}, omega^2 - omega + 2 = 0 => (2, -1, 1) in kernel
        let basis = vec![
            vec![n as i128, 0, 0],
            vec![-(lam as i128), 1, 0],
            vec![-(lam2 as i128), 0, 1],
        ];
        let red = lll_reduce(basis);
        let mut ker_count = 0usize;
        for v in &red {
            let img_a = v[0] - 2 * v[2];
            let img_b = v[1] + v[2];
            if img_a == 0 && img_b == 0 {
                ker_count += 1;
            }
        }
        assert_eq!(ker_count, 1, "r=3 lift must collapse with 1 exact kernel vector");
    }

    #[test]
    fn test_ag_code_planted_decoding_and_target_obstruction() {
        let spec = construct_generic_prime_curve(14, 0, MASTER_SEED ^ 999);
        let curve = spec.curve;
        let gen = spec.gen;
        let rr = RiemannRochSpace::new(curve, 8);
        let mut support = Vec::new();
        let mut seen = HashSet::new();
        for i in 1..=32u64 {
            let pt = curve.mul(gen, i * 13 + 7);
            seen.insert(pt);
            support.push(pt);
        }
        let h = rr.eval_matrix(&support);
        // Plant weight t = 3 = floor((8-2)/2) error
        let idxs = vec![2usize, 11, 25];
        let errs = vec![17u64, 421, 903];
        let mut syn = vec![0u64; 8];
        for j in 0..8 {
            for (&i, &e) in idxs.iter().zip(errs.iter()) {
                syn[j] = mod_add(syn[j], mod_mul(h[j][i], e, curve.p), curve.p);
            }
        }
        let (decoded, _) = ag_syndrome_decode(&rr, &support, &syn, 3);
        assert_eq!(decoded, Some((idxs, errs)));

        // Target Q not in support cannot be decoded at t = 3
        let mut k = 500u64;
        while seen.contains(&curve.mul(gen, k)) {
            k += 1;
        }
        let q = curve.mul(gen, k);
        let sq = rr.eval_basis(q);
        assert_eq!(ag_syndrome_decode(&rr, &support, &sq, 3).0, None);
    }

    #[test]
    fn test_pollard_rho_exact_recovery_all_orbit_modes() {
        for &abs_d in &[3u64, 4, 7] {
            let spec = construct_cm_prime_curve(14, abs_d, false, MASTER_SEED ^ (abs_d + 100));
            let k = 1234 % (spec.curve.order - 1) + 1;
            let q = spec.curve.mul(spec.gen, k);
            let (k1, _) = arm_a::pollard_rho_solve(
                &spec.curve,
                spec.gen,
                q,
                arm_a::OrbitModePublic::None.into_mode(),
                42,
            )
            .expect("generic rho");
            let (k2, _) = arm_a::pollard_rho_solve(
                &spec.curve,
                spec.gen,
                q,
                arm_a::OrbitModePublic::ForSpec(&spec).into_mode(),
                42,
            )
            .expect("orbit rho");
            assert_eq!(k1, k);
            assert_eq!(k2, k);
        }
    }
}
