#![forbid(unsafe_code)]

mod ec;
mod panel1_subset_sum;
mod panel2_ecdlp;
mod prng;
mod stats;

use crate::panel1_subset_sum::{run_panel1, Panel1Report};
use crate::panel2_ecdlp::{run_panel2, Panel2Report};
use crate::prng::load_stream_seeds;
use crate::stats::OlsFit;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r_squared\":{:.6},\"se_slope\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"log2_ops30\":{:.6},\"ops30\":{:.2}}}",
        fit.n,
        fit.slope,
        fit.intercept,
        fit.r_squared,
        fit.se_slope,
        fit.ci95_low,
        fit.ci95_high,
        fit.log2_ops30,
        fit.ops30,
    )
}

fn serialize_results(p1: &Panel1Report, p2: &Panel2Report, wall_s: f64) -> String {
    let mut out = String::with_capacity(64 * 1024);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"study_id\": \"PRIME-HGJ-BCJ-REPRESENTATION-20261225\",");
    let _ = writeln!(out, "  \"wall_s\": {:.6},", wall_s);

    // Panel 1
    let _ = writeln!(out, "  \"panel1_summary\": {{");
    let _ = writeln!(out, "    \"total_instances\": {},", p1.total_instances);
    let _ = writeln!(out, "    \"total_mitm_verified\": {},", p1.total_mitm_verified);
    let _ = writeln!(out, "    \"total_hgj_verified\": {},", p1.total_hgj_verified);
    let _ = writeln!(out, "    \"total_bcj_verified\": {},", p1.total_bcj_verified);
    let _ = writeln!(out, "    \"mitm_ols\": {},", fmt_ols(&p1.mitm_ols));
    let _ = writeln!(out, "    \"hgj_ols\": {},", fmt_ols(&p1.hgj_ols));
    let _ = writeln!(out, "    \"bcj_ols\": {}", fmt_ols(&p1.bcj_ols));
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel1_by_bit\": [");
    for (i, r) in p1.by_bit.iter().enumerate() {
        let comma = if i + 1 < p1.by_bit.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"b\":{},\"instances\":{},\"mitm_verified\":{},\"hgj_verified\":{},\"bcj_verified\":{},\"mitm_mean_ops\":{:.3},\"hgj_mean_ops\":{:.3},\"bcj_mean_ops\":{:.3},\"mitm_mean_us\":{:.2},\"hgj_mean_us\":{:.2},\"bcj_mean_us\":{:.2},\"hgj_mean_trials\":{:.3},\"bcj_mean_trials\":{:.3},\"ratio_mitm_over_hgj\":{:.4},\"ratio_mitm_over_bcj\":{:.4}}}{}",
            r.b,
            r.instances,
            r.mitm_verified,
            r.hgj_verified,
            r.bcj_verified,
            r.mitm_mean_ops,
            r.hgj_mean_ops,
            r.bcj_mean_ops,
            r.mitm_mean_us,
            r.hgj_mean_us,
            r.bcj_mean_us,
            r.hgj_mean_trials,
            r.bcj_mean_trials,
            r.ratio_mitm_over_hgj,
            r.ratio_mitm_over_bcj,
            comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Panel 2 summary
    let _ = writeln!(out, "  \"panel2_summary\": {{");
    let _ = writeln!(out, "    \"smooth_curves\": {},", p2.smooth_rows.len());
    let _ = writeln!(out, "    \"smooth_total_trials\": {},", p2.smooth_total_trials);
    let _ = writeln!(out, "    \"smooth_total_hits\": {},", p2.smooth_total_hits);
    let _ = writeln!(out, "    \"smooth_min_survival\": {:.6},", p2.smooth_min_survival);
    let _ = writeln!(out, "    \"prime_curves\": {},", p2.curve_audit_rows.len());
    let _ = writeln!(out, "    \"max_abs_z_filter_pooled\": {:.6},", p2.max_abs_z_filter_pooled);
    let _ = writeln!(out, "    \"max_abs_z_curve_pooled\": {:.6},", p2.max_abs_z_curve_pooled);
    let _ = writeln!(out, "    \"max_abs_z_filter_r\": {:.6},", p2.max_abs_z_filter_r);
    let _ = writeln!(
        out,
        "    \"overall_mean_r_times_survival\": {:.6},",
        p2.overall_mean_r_times_survival
    );
    let _ = writeln!(out, "    \"total_e2e_instances\": {},", p2.total_e2e_instances);
    let _ = writeln!(out, "    \"bsgs_total_verified\": {},", p2.bsgs_total_verified);
    let _ = writeln!(out, "    \"hgj_fixed_total_verified\": {},", p2.hgj_fixed_total_verified);
    let _ = writeln!(out, "    \"bcj_grow_total_verified\": {},", p2.bcj_grow_total_verified);
    let _ = writeln!(out, "    \"rho_total_verified\": {},", p2.rho_total_verified);
    let _ = writeln!(out, "    \"bsgs_ols\": {},", fmt_ols(&p2.bsgs_ols));
    let _ = writeln!(out, "    \"hgj_fixed_ols\": {},", fmt_ols(&p2.hgj_fixed_ols));
    let _ = writeln!(out, "    \"hgj_fixed_ideal_ols\": {},", fmt_ols(&p2.hgj_fixed_ideal_ols));
    let _ = writeln!(out, "    \"bcj_grow_ols\": {},", fmt_ols(&p2.bcj_grow_ols));
    let _ = writeln!(out, "    \"bcj_grow_ideal_ols\": {},", fmt_ols(&p2.bcj_grow_ideal_ols));
    let _ = writeln!(out, "    \"rho_ols\": {}", fmt_ols(&p2.rho_ols));
    let _ = writeln!(out, "  }},");

    // Smooth control rows
    let _ = writeln!(out, "  \"panel2_smooth_rows\": [");
    for (i, r) in p2.smooth_rows.iter().enumerate() {
        let comma = if i + 1 < p2.smooth_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"cofactor\":{},\"p\":{},\"order\":{},\"prime_subgroup_order\":{},\"hgj_trials\":{},\"hgj_hits\":{},\"hgj_survival\":{:.6},\"bcj_trials\":{},\"bcj_hits\":{},\"bcj_survival\":{:.6},\"mean_list_reduction_ratio\":{:.4}}}{}",
            r.cofactor,
            r.p,
            r.order,
            r.prime_subgroup_order,
            r.hgj_trials,
            r.hgj_hits,
            r.hgj_survival,
            r.bcj_trials,
            r.bcj_hits,
            r.bcj_survival,
            r.mean_list_reduction_ratio,
            comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Filter pooled rows
    let _ = writeln!(out, "  \"panel2_filter_pooled\": [");
    for (i, r) in p2.filter_pooled.iter().enumerate() {
        let comma = if i + 1 < p2.filter_pooled.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"filter\":\"{}\",\"total_trials\":{},\"total_hits\":{},\"expected_hits\":{:.2},\"pooled_z\":{:.4},\"mean_r_times_survival\":{:.6}}}{}",
            r.filter,
            r.total_trials,
            r.total_hits,
            r.expected_hits,
            r.pooled_z,
            r.mean_r_times_survival,
            comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Filter x R x RepFamily rows
    let _ = writeln!(out, "  \"panel2_filter_r_rows\": [");
    for (i, r) in p2.filter_r_rows.iter().enumerate() {
        let comma = if i + 1 < p2.filter_r_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"filter\":\"{}\",\"r\":{},\"rep_family\":\"{}\",\"trials\":{},\"hits\":{},\"survival\":{:.6},\"expected\":{:.6},\"r_times_survival\":{:.6},\"z_score\":{:.4},\"fixed_c0_trials\":{},\"fixed_c0_hits\":{},\"fixed_c0_survival\":{:.6}}}{}",
            r.filter,
            r.r,
            r.rep_family,
            r.trials,
            r.hits,
            r.survival,
            r.expected,
            r.r_times_survival,
            r.z_score,
            r.fixed_c0_trials,
            r.fixed_c0_hits,
            r.fixed_c0_survival,
            comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Per-curve audit rows
    let _ = writeln!(out, "  \"panel2_curve_audit\": [");
    for (i, r) in p2.curve_audit_rows.iter().enumerate() {
        let comma = if i + 1 < p2.curve_audit_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"index\":{},\"bits\":{},\"family\":\"{}\",\"p\":{},\"order\":{},\"total_trials\":{},\"total_hits\":{},\"expected_hits\":{:.2},\"pooled_z\":{:.4},\"mean_r_times_survival\":{:.6}}}{}",
            r.index,
            r.bits,
            r.family,
            r.p,
            r.order,
            r.total_trials,
            r.total_hits,
            r.expected_hits,
            r.pooled_z,
            r.mean_r_times_survival,
            comma
        );
    }
    let _ = writeln!(out, "  ],");

    // E2E by bit rows
    let _ = writeln!(out, "  \"panel2_e2e_by_bit\": [");
    for (i, r) in p2.e2e_by_bit.iter().enumerate() {
        let comma = if i + 1 < p2.e2e_by_bit.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"bits\":{},\"curves\":{},\"instances\":{},\"mean_log2_n\":{:.4},\"mean_sqrt_n\":{:.2},\"bsgs_verified\":{},\"bsgs_mean_ops\":{:.2},\"bsgs_mean_mem\":{:.2},\"bsgs_mean_us\":{:.2},\"bsgs_s\":{:.4},\"hgj_fixed_verified\":{},\"hgj_fixed_mean_ops\":{:.2},\"hgj_fixed_mean_ideal_ops\":{:.2},\"hgj_fixed_mean_pairs\":{:.3},\"hgj_fixed_mean_mem\":{:.2},\"hgj_fixed_mean_us\":{:.2},\"hgj_fixed_s\":{:.4},\"bcj_grow_r\":{},\"bcj_grow_verified\":{},\"bcj_grow_mean_ops\":{:.2},\"bcj_grow_mean_ideal_ops\":{:.2},\"bcj_grow_mean_pairs\":{:.3},\"bcj_grow_mean_mem\":{:.2},\"bcj_grow_mean_us\":{:.2},\"bcj_grow_s\":{:.4},\"rho_verified\":{},\"rho_mean_ops\":{:.2},\"rho_mean_mem\":{:.2},\"rho_mean_us\":{:.2},\"rho_s\":{:.4},\"rho_restarts\":{}}}{}",
            r.bits,
            r.curves,
            r.instances,
            r.mean_log2_n,
            r.mean_sqrt_n,
            r.bsgs_verified,
            r.bsgs_mean_ops,
            r.bsgs_mean_mem,
            r.bsgs_mean_us,
            r.bsgs_s,
            r.hgj_fixed_verified,
            r.hgj_fixed_mean_ops,
            r.hgj_fixed_mean_ideal_ops,
            r.hgj_fixed_mean_pairs,
            r.hgj_fixed_mean_mem,
            r.hgj_fixed_mean_us,
            r.hgj_fixed_s,
            r.bcj_grow_r,
            r.bcj_grow_verified,
            r.bcj_grow_mean_ops,
            r.bcj_grow_mean_ideal_ops,
            r.bcj_grow_mean_pairs,
            r.bcj_grow_mean_mem,
            r.bcj_grow_mean_us,
            r.bcj_grow_s,
            r.rho_verified,
            r.rho_mean_ops,
            r.rho_mean_mem,
            r.rho_mean_us,
            r.rho_s,
            r.rho_restarts,
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds <SEEDS.json>");
    let out_path = out_path.expect("missing --out <results.json>");

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let streams = load_stream_seeds(&seeds_text).expect("failed to parse stream seeds");
    let get = |k: &str| *streams.get(k).unwrap_or_else(|| panic!("missing stream {k}"));

    let p1 = run_panel1(
        get("panel1_subset_sum_instances"),
        get("panel1_hgj_trials"),
        get("panel1_bcj_trials"),
        16,
        512,
    );

    let p2 = run_panel2(
        get("panel2_smooth_curves"),
        get("panel2_smooth_targets"),
        get("panel2_prime_curves"),
        get("panel2_prime_targets"),
        get("panel2_rep_audit"),
        get("panel2_nonhom_solver"),
        get("panel2_rho_walks"),
    );

    let wall_s = t0.elapsed().as_secs_f64();
    let json_out = serialize_results(&p1, &p2, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json_out).expect("failed to write results.json");

    eprintln!(
        "Wave 53D complete in {:.3}s | P1 MITM={:.4} HGJ={:.4} BCJ={:.4} ({}/{}/{}) | P2 smooth={}/{} max|Z|_filt={:.3} max|Z|_curve={:.3} rho_exp={:.4} hgj_exp={:.4} bcj_exp={:.4}",
        wall_s,
        p1.mitm_ols.slope,
        p1.hgj_ols.slope,
        p1.bcj_ols.slope,
        p1.total_mitm_verified,
        p1.total_hgj_verified,
        p1.total_bcj_verified,
        p2.smooth_total_hits,
        p2.smooth_total_trials,
        p2.max_abs_z_filter_pooled,
        p2.max_abs_z_curve_pooled,
        p2.rho_ols.slope,
        p2.hgj_fixed_ols.slope,
        p2.bcj_grow_ols.slope,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{generate_prime_order_curve, generate_smooth_cofactor_curve, is_prime, Point};
    use crate::panel1_subset_sum::{generate_instance, solve_bcj_signed, solve_hgj_01, solve_mitm};
    use crate::panel2_ecdlp::{
        eval_filter, solve_bsgs_mitm, solve_nonhom_rep_ecdlp, solve_pollard_rho_w16,
    };
    use crate::prng::SplitMix64;

    #[test]
    fn test_subset_sum_mitm_hgj_bcj_exact() {
        let mut rng_i = SplitMix64::new(1001);
        let mut rng_h = SplitMix64::new(1002);
        let mut rng_b = SplitMix64::new(1003);
        for &b in &[16u32, 20, 24] {
            let inst = generate_instance(b, &mut rng_i);
            let rm = solve_mitm(&inst);
            let rh = solve_hgj_01(&inst, &mut rng_h, 512);
            let rb = solve_bcj_signed(&inst, &mut rng_b, 512);
            assert!(rm.verified, "MITM failed at b={b}");
            assert!(rh.verified, "HGJ failed at b={b}");
            assert!(rb.verified, "BCJ failed at b={b}");
        }
    }

    #[test]
    fn test_prime_and_smooth_curves_exact() {
        let mut rng = SplitMix64::new(2026);
        let mut used = Vec::new();
        let c_prime = generate_prime_order_curve(14, "generic", &mut rng, &mut used);
        assert!(is_prime(c_prime.order));
        assert!(c_prime.is_on_curve(c_prime.generator));
        assert_eq!(c_prime.mul(c_prime.order, c_prime.generator), Point::Infinity);

        let c_smooth = generate_smooth_cofactor_curve(16, 12, &mut rng, &mut used);
        assert_eq!(c_smooth.order, 16 * c_smooth.prime_subgroup_order);
        assert!(is_prime(c_smooth.prime_subgroup_order));
        assert_eq!(c_smooth.mul(c_smooth.order, c_smooth.generator), Point::Infinity);
        assert_ne!(c_smooth.mul(c_smooth.order / 2, c_smooth.generator), Point::Infinity);

        // Homomorphism check: phi(X + Y) == phi(X) + phi(Y)
        let n0 = c_smooth.prime_subgroup_order;
        let x = c_smooth.mul(1234, c_smooth.generator);
        let y = c_smooth.mul(5678, c_smooth.generator);
        let lhs = c_smooth.mul(n0, c_smooth.add(x, y));
        let rhs = c_smooth.add(c_smooth.mul(n0, x), c_smooth.mul(n0, y));
        assert_eq!(lhs, rhs);
    }

    #[test]
    fn test_e2e_ecdlp_solvers_all_verify() {
        let mut rng = SplitMix64::new(3030);
        let mut used = Vec::new();
        let curve = generate_prime_order_curve(14, "j0", &mut rng, &mut used);
        let k = 1 + rng.gen_range(curve.order - 1);
        let q = curve.mul(k, curve.generator);

        let (ok_bsgs, _, _, _) = solve_bsgs_mitm(&curve, q);
        let (ok_hgj, _, _, _, _, _) = solve_nonhom_rep_ecdlp(&curve, q, 8, false, &mut rng);
        let (ok_bcj, _, _, _, _, _) = solve_nonhom_rep_ecdlp(&curve, q, 4, true, &mut rng);
        let (ok_rho, _, _, _, _) = solve_pollard_rho_w16(&curve, q, &mut rng, 16);
        assert!(ok_bsgs);
        assert!(ok_hgj);
        assert!(ok_bcj);
        assert!(ok_rho);
    }

    #[test]
    fn test_filters_in_range() {
        let mut rng = SplitMix64::new(4040);
        let mut used = Vec::new();
        let curve = generate_prime_order_curve(14, "generic", &mut rng, &mut used);
        let pt = curve.mul(77, curve.generator);
        for fidx in 0..4 {
            for &r in &[4u64, 8, 16, 32, 64] {
                assert!(eval_filter(&curve, pt, fidx, r) < r);
            }
        }
    }

    #[test]
    fn test_ols_exact_line() {
        let xs = [16.0, 20.0, 24.0, 28.0];
        let ys = [1.0 + 0.35 * 16.0, 1.0 + 0.35 * 20.0, 1.0 + 0.35 * 24.0, 1.0 + 0.35 * 28.0];
        let fit = stats::ols_log2(&xs, &ys);
        assert!((fit.slope - 0.35).abs() < 1e-12);
        assert!((fit.intercept - 1.0).abs() < 1e-12);
        assert!((fit.r_squared - 1.0).abs() < 1e-12);
    }
}
