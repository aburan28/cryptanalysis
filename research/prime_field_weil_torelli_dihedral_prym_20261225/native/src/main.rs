#![forbid(unsafe_code)]

//! CLI entry point for `EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001`.
//! Reads frozen `SEEDS.json`, executes Arm A and Arm B, and emits structured JSON
//! to `--out <path>` (zero external dependencies).

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;
use weil_torelli_dihedral_prym::arm_a::{run_arm_a, ArmAResults};
use weil_torelli_dihedral_prym::arm_b::{run_arm_b, ArmBResults};

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let val_str = rest[colon + 1..].trim_start();
    let end = val_str
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(val_str.len());
    val_str[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {key}"))
}

fn extract_u32_list(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    rest[lb + 1..lb + 1 + rb]
        .split(',')
        .map(|s| s.trim().parse::<u32>().expect("bad u32"))
        .collect()
}

fn format_json(arm_a: &ArmAResults, arm_b: &ArmBResults, total_ms: u64) -> String {
    let mut s = String::with_capacity(32768);
    let q2 = &arm_a.n3_censuses[0];
    let q3 = &arm_a.n3_censuses[1];
    let q2_pair_cov = q2.irred_pairs_matched as f64 / q2.irred_pairs_total as f64;
    let q3_pair_cov = q3.irred_pairs_matched as f64 / q3.irred_pairs_total as f64;
    let hom_total = arm_b.total_curves * 4;
    let hom_passed =
        arm_b.hom_b1_passed + arm_b.hom_b2a_passed + arm_b.hom_b2b_passed + arm_b.hom_b2c_passed;
    let hom_rate = hom_passed as f64 / hom_total as f64;
    let e2e_total = arm_b.total_curves * 4 + arm_b.planted_control_total;
    let e2e_passed = arm_b.e2e_rho_verified
        + arm_b.e2e_rho_aa_verified
        + arm_b.e2e_bielliptic_verified
        + arm_b.e2e_s3_verified
        + arm_b.planted_control_passed;
    let e2e_rate = e2e_passed as f64 / e2e_total as f64;
    let r18 = arm_b.rungs.last().unwrap();
    let falsifier_triggered = q2.irred_pairs_matched < q2.irred_pairs_total
        || q3.irred_pairs_matched < q3.irred_pairs_total
        || r18.s3_vs_rho_ops30 < 1.0
        || r18.bielliptic_vs_rho_ops30 < 1.0
        || arm_b.ols_s3.ci95_high < 0.75;

    s.push_str("{\n");
    s.push_str("  \"study_id\": \"EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001\",\n");
    s.push_str(&format!("  \"total_wall_ms\": {total_ms},\n"));
    s.push_str(&format!("  \"arm_a_q2_pair_coverage\": {q2_pair_cov:.6},\n"));
    s.push_str(&format!("  \"arm_a_q3_pair_coverage\": {q3_pair_cov:.6},\n"));
    s.push_str(&format!("  \"arm_b_homomorphism_exact_rate\": {hom_rate:.6},\n"));
    s.push_str(&format!("  \"arm_b_e2e_exact_solve_rate\": {e2e_rate:.6},\n"));
    s.push_str(&format!(
        "  \"arm_b_s3_vs_rho_18b_ops30\": {:.6},\n",
        r18.s3_vs_rho_ops30
    ));
    s.push_str(&format!(
        "  \"arm_b_bielliptic_vs_rho_18b_ops30\": {:.6},\n",
        r18.bielliptic_vs_rho_ops30
    ));
    s.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    s.push_str("  \"transfers_to_prime_field_fp\": false,\n");

    // Arm A
    s.push_str("  \"arm_a\": {\n");
    s.push_str(&format!("    \"total_elapsed_ms\": {},\n", arm_a.total_elapsed_ms));
    s.push_str(&format!(
        "    \"f2_orbit_crosscheck_exact\": {},\n",
        arm_a.f2_orbit_crosscheck_exact
    ));
    s.push_str(&format!("    \"q5_aa_replay_exact\": {},\n", arm_a.q5_aa_replay_exact));
    s.push_str(&format!(
        "    \"q5_aa_replicate_union_matched\": {},\n",
        arm_a.q5_aa_replicate_union_matched
    ));
    s.push_str(&format!(
        "    \"loglog_curves_per_class_slope\": {:.6},\n",
        arm_a.loglog_curves_per_class_slope
    ));

    // n=2 controls
    s.push_str("    \"n2_controls\": [\n");
    for (i, c) in arm_a.n2_controls.iter().enumerate() {
        s.push_str("      {\n");
        s.push_str(&format!("        \"q\": {},\n", c.q));
        s.push_str(&format!("        \"trials\": {},\n", c.trials));
        s.push_str(&format!("        \"smooth\": {},\n", c.smooth));
        s.push_str(&format!("        \"a1_zero_slice\": {},\n", c.a1_zero_slice));
        s.push_str(&format!("        \"irred_total\": {},\n", c.irred_total));
        s.push_str(&format!("        \"irred_matched\": {},\n", c.irred_matched));
        s.push_str(&format!("        \"irred_pairs_total\": {},\n", c.irred_pairs_total));
        s.push_str(&format!("        \"irred_pairs_matched\": {},\n", c.irred_pairs_matched));
        s.push_str(&format!("        \"subfield_total\": {},\n", c.subfield_total));
        s.push_str(&format!("        \"subfield_matched\": {},\n", c.subfield_matched));
        s.push_str(&format!("        \"ec_realized_all\": {},\n", c.ec_realized_all));
        s.push_str(&format!("        \"elapsed_ms\": {},\n", c.elapsed_ms));
        s.push_str("        \"classes\": [\n");
        for (j, r) in c.classes.iter().enumerate() {
            s.push_str(&format!(
                "          {{\"t\": {}, \"is_subfield\": {}, \"order_fq2\": {}, \"order_mod4\": {}, \"hits\": {}, \"newton_obstructed\": {}, \"hnr_obstructed\": {}}}",
                r.t, r.is_subfield, r.order_fq2, r.order_mod4, r.hits, r.newton_obstructed, r.hnr_obstructed
            ));
            if j + 1 < c.classes.len() {
                s.push(',');
            }
            s.push('\n');
        }
        s.push_str("        ]\n      }");
        if i + 1 < arm_a.n2_controls.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("    ],\n");

    // n=3 censuses
    s.push_str("    \"n3_censuses\": [\n");
    for (i, c) in arm_a.n3_censuses.iter().enumerate() {
        s.push_str("      {\n");
        s.push_str(&format!("        \"q\": {},\n", c.q));
        s.push_str(&format!("        \"hyper_mode\": \"{}\",\n", c.hyper_mode));
        s.push_str(&format!("        \"quartic_mode\": \"{}\",\n", c.quartic_mode));
        s.push_str(&format!("        \"hyper_trials\": {},\n", c.hyper_trials));
        s.push_str(&format!("        \"hyper_smooth\": {},\n", c.hyper_smooth));
        s.push_str(&format!("        \"hyper_slice\": {},\n", c.hyper_slice));
        s.push_str(&format!("        \"quartic_trials\": {},\n", c.quartic_trials));
        s.push_str(&format!("        \"quartic_smooth\": {},\n", c.quartic_smooth));
        s.push_str(&format!("        \"quartic_slice\": {},\n", c.quartic_slice));
        s.push_str(&format!("        \"ciani_smooth\": {},\n", c.ciani_smooth));
        s.push_str(&format!("        \"ciani_slice\": {},\n", c.ciani_slice));
        s.push_str(&format!("        \"irred_total\": {},\n", c.irred_total));
        s.push_str(&format!("        \"irred_matched_hyper\": {},\n", c.irred_matched_hyper));
        s.push_str(&format!("        \"irred_matched_quartic\": {},\n", c.irred_matched_quartic));
        s.push_str(&format!("        \"irred_matched_union\": {},\n", c.irred_matched_union));
        s.push_str(&format!("        \"irred_odd_t_total\": {},\n", c.irred_odd_t_total));
        s.push_str(&format!("        \"irred_odd_t_hyper\": {},\n", c.irred_odd_t_hyper));
        s.push_str(&format!("        \"irred_odd_t_quartic\": {},\n", c.irred_odd_t_quartic));
        s.push_str(&format!("        \"irred_odd_t_ciani\": {},\n", c.irred_odd_t_ciani));
        s.push_str(&format!("        \"irred_pairs_total\": {},\n", c.irred_pairs_total));
        s.push_str(&format!("        \"irred_pairs_matched\": {},\n", c.irred_pairs_matched));
        s.push_str(&format!("        \"subfield_total\": {},\n", c.subfield_total));
        s.push_str(&format!("        \"subfield_matched_union\": {},\n", c.subfield_matched_union));
        s.push_str(&format!("        \"ec_realized_all\": {},\n", c.ec_realized_all));
        s.push_str(&format!("        \"pgl3_total_slice_orbits\": {},\n", c.pgl3_total_slice_orbits));
        s.push_str(&format!("        \"deg4_singular_filtered\": {},\n", c.deg4_singular_filtered));
        s.push_str(&format!("        \"elapsed_ms\": {},\n", c.elapsed_ms));
        s.push_str("        \"classes\": [\n");
        for (j, r) in c.classes.iter().enumerate() {
            s.push_str(&format!(
                "          {{\"t\": {}, \"is_subfield\": {}, \"is_odd_t\": {}, \"order_fq3\": {}, \"order_mod4\": {}, \"hyper_hits\": {}, \"quartic_hits\": {}, \"ciani_hits\": {}, \"pgl3_orbits\": {}, \"newton_obstructed\": {}, \"min_explicit_isogeny_deg\": {}}}",
                r.t, r.is_subfield, r.is_odd_t, r.order_fq3, r.order_mod4, r.hyper_hits, r.quartic_hits, r.ciani_hits, r.pgl3_orbits, r.newton_obstructed, r.min_explicit_isogeny_deg
            ));
            if j + 1 < c.classes.len() {
                s.push(',');
            }
            s.push('\n');
        }
        s.push_str("        ]\n      }");
        if i + 1 < arm_a.n3_censuses.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("    ]\n  },\n");

    // Arm B
    s.push_str("  \"arm_b\": {\n");
    s.push_str(&format!("    \"total_elapsed_ms\": {},\n", arm_b.total_elapsed_ms));
    s.push_str(&format!("    \"total_curves\": {},\n", arm_b.total_curves));
    s.push_str(&format!("    \"hom_b1_passed\": {},\n", arm_b.hom_b1_passed));
    s.push_str(&format!("    \"hom_b2a_passed\": {},\n", arm_b.hom_b2a_passed));
    s.push_str(&format!("    \"hom_b2b_passed\": {},\n", arm_b.hom_b2b_passed));
    s.push_str(&format!("    \"hom_b2c_passed\": {},\n", arm_b.hom_b2c_passed));
    s.push_str(&format!("    \"e2e_rho_verified\": {},\n", arm_b.e2e_rho_verified));
    s.push_str(&format!("    \"e2e_rho_aa_verified\": {},\n", arm_b.e2e_rho_aa_verified));
    s.push_str(&format!(
        "    \"e2e_bielliptic_verified\": {},\n",
        arm_b.e2e_bielliptic_verified
    ));
    s.push_str(&format!("    \"e2e_s3_verified\": {},\n", arm_b.e2e_s3_verified));
    s.push_str(&format!(
        "    \"planted_control_passed\": {},\n",
        arm_b.planted_control_passed
    ));
    s.push_str(&format!(
        "    \"planted_control_total\": {},\n",
        arm_b.planted_control_total
    ));
    let fmt_ols = |name: &str, o: &weil_torelli_dihedral_prym::arm_b::OlsFit| {
        format!(
            "    \"{name}\": {{\"slope\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}}},\n",
            o.slope, o.ci95_low, o.ci95_high, o.r2
        )
    };
    s.push_str(&fmt_ols("ols_rho", &arm_b.ols_rho));
    s.push_str(&fmt_ols("ols_rho_aa", &arm_b.ols_rho_aa));
    s.push_str(&fmt_ols("ols_bielliptic", &arm_b.ols_bielliptic));
    s.push_str(&fmt_ols("ols_s3", &arm_b.ols_s3));
    s.push_str("    \"rungs\": [\n");
    for (i, r) in arm_b.rungs.iter().enumerate() {
        s.push_str("      {\n");
        s.push_str(&format!("        \"bits\": {},\n", r.bits));
        s.push_str(&format!("        \"curves\": {},\n", r.curves));
        s.push_str(&format!("        \"median_p\": {},\n", r.median_p));
        s.push_str(&format!("        \"rho_median_ops30\": {:.2},\n", r.rho_median_ops30));
        s.push_str(&format!(
            "        \"rho_aa_median_ops30\": {:.2},\n",
            r.rho_aa_median_ops30
        ));
        s.push_str(&format!("        \"rho_aa_ratio\": {:.6},\n", r.rho_aa_ratio));
        s.push_str(&format!(
            "        \"bielliptic_median_ops30\": {:.2},\n",
            r.bielliptic_median_ops30
        ));
        s.push_str(&format!("        \"s3_median_ops30\": {:.2},\n", r.s3_median_ops30));
        s.push_str(&format!(
            "        \"bielliptic_vs_rho_ops30\": {:.4},\n",
            r.bielliptic_vs_rho_ops30
        ));
        s.push_str(&format!("        \"s3_vs_rho_ops30\": {:.4},\n", r.s3_vs_rho_ops30));
        s.push_str(&format!("        \"rho_median_wall_us\": {:.2},\n", r.rho_median_wall_us));
        s.push_str(&format!(
            "        \"bielliptic_median_wall_us\": {:.2},\n",
            r.bielliptic_median_wall_us
        ));
        s.push_str(&format!("        \"s3_median_wall_us\": {:.2},\n", r.s3_median_wall_us));
        s.push_str(&format!("        \"splitting_probes\": {},\n", r.splitting.probes));
        s.push_str(&format!(
            "        \"s3_pullback_full_split_rate\": {:.6},\n",
            r.splitting.s3_pullback_full_split_rate
        ));
        s.push_str(&format!(
            "        \"s3_random_full_split_rate\": {:.6},\n",
            r.splitting.s3_random_full_split_rate
        ));
        s.push_str(&format!(
            "        \"s3_pullback_fb_split_rate\": {:.6},\n",
            r.splitting.s3_pullback_fb_split_rate
        ));
        s.push_str(&format!(
            "        \"s3_null_fb_split_rate\": {:.6},\n",
            r.splitting.s3_null_fb_split_rate
        ));
        s.push_str(&format!(
            "        \"s3_fb_excess_ratio\": {:.6},\n",
            r.splitting.s3_fb_excess_ratio
        ));
        s.push_str(&format!(
            "        \"d6_avg_fp_fiber_size\": {:.6},\n",
            r.splitting.d6_avg_fp_fiber_size
        ));
        s.push_str(&format!(
            "        \"d4_avg_fp_fiber_size\": {:.6}\n",
            r.splitting.d4_avg_fp_fiber_size
        ));
        s.push_str("      }");
        if i + 1 < arm_b.rungs.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("    ]\n  }\n}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let seeds_json = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let t_total = Instant::now();

    let arm_a = run_arm_a(
        extract_u64(&seeds_json, "q5_quartic_sample_size"),
        extract_u64(&seeds_json, "q5_quartic_seed"),
        extract_u64(&seeds_json, "q5_quartic_aa_seed"),
        extract_u64(&seeds_json, "q7_hyper_sample_size"),
        extract_u64(&seeds_json, "q7_hyper_seed"),
        extract_u64(&seeds_json, "q7_quartic_sample_size"),
        extract_u64(&seeds_json, "q7_quartic_seed"),
    );

    let arm_b = run_arm_b(
        &extract_u32_list(&seeds_json, "rungs_bits"),
        extract_u64(&seeds_json, "curves_per_rung") as usize,
        extract_u64(&seeds_json, "curve_gen_seed"),
        extract_u64(&seeds_json, "target_scalar_seed"),
        extract_u64(&seeds_json, "rho_primary_seed"),
        extract_u64(&seeds_json, "rho_aa_seed"),
        extract_u64(&seeds_json, "bielliptic_ic_seed"),
        extract_u64(&seeds_json, "s3_ic_seed"),
        extract_u64(&seeds_json, "splitting_probe_seed"),
        extract_u64(&seeds_json, "splitting_probes_per_curve") as usize,
        extract_u64(&seeds_json, "planted_control_seed"),
        extract_u64(&seeds_json, "planted_control_count") as usize,
    );

    let total_ms = t_total.elapsed().as_millis() as u64;
    let out_json = format_json(&arm_a, &arm_b, total_ms);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, out_json).expect("failed to write measurements.json");
    println!(
        "DONE EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001 total_wall_ms={} arm_a_ms={} arm_b_ms={}",
        total_ms, arm_a.total_elapsed_ms, arm_b.total_elapsed_ms
    );
}
