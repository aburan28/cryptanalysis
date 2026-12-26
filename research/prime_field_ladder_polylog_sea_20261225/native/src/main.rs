#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_ladder_polylog_sea::curves::generate_montgomery_prime_subgroup_curve;
use prime_ladder_polylog_sea::field::Rng;
use prime_ladder_polylog_sea::panel1_ladder::{
    pollard_kangaroo_w16, run_panel1, solve_ladder_msolve, Panel1Report,
};
use prime_ladder_polylog_sea::panel2_polylog::{run_panel2, Panel2Report};
use prime_ladder_polylog_sea::panel3_sea::{run_panel3, Panel3Report};

/// Minimal zero-dependency parser for the frozen SEEDS.json integer arrays and scalar fields.
struct SeedsConfig {
    p1_bit_widths: Vec<usize>,
    p1_curve_bits: Vec<u32>,
    p1_curve_gen_seeds: Vec<u64>,
    p1_instances_per_curve_per_b: usize,
    p1_instance_seed_base: u64,
    p1_known_prefix_bits: Vec<usize>,
    p1_known_prefix_free_bits: usize,
    p1_known_prefix_seed_base: u64,
    p1_msolve_timeout_s: u64,
    p1_rho_trials_per_b: usize,
    p1_rho_seed_base: u64,

    p2_curve_bits: Vec<u32>,
    p2_curves_per_bit: usize,
    p2_curve_seed_base: u64,
    p2_reciprocity_pairs_per_curve: usize,
    p2_cathelineau_checks_per_curve: usize,
    p2_samples_per_curve: usize,
    p2_dilog_max_bits: u32,
    p2_permutation_trials: usize,
    p2_permutation_seed: u64,
    p2_fp_star_bits: Vec<u32>,
    p2_fp_star_targets_per_prime: usize,
    p2_fp_star_seed: u64,

    p3_curve_bits: Vec<u32>,
    p3_curves_per_bit: usize,
    p3_curve_seed_base: u64,
    p3_ells: Vec<usize>,
    p3_samples_per_curve: usize,
    p3_permutation_trials: usize,
    p3_permutation_seed: u64,
    p3_cofactor_curves_per_ell: usize,
    p3_cofactor_bits: u32,
    p3_cofactor_samples_per_curve: usize,
    p3_cofactor_seed_base: u64,
}

fn section_slice<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON section {}", key));
    let start = text[pos..]
        .find('{')
        .map(|i| pos + i)
        .expect("missing section opening brace");
    let mut depth = 0usize;
    for (off, ch) in text[start..].char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return &text[start..=start + off];
                }
            }
            _ => {}
        }
    }
    panic!("unclosed JSON section {}", key);
}

fn parse_u64_field(sec: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = sec
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let after_colon = sec[pos + needle.len()..]
        .split_once(':')
        .expect("missing colon")
        .1
        .trim_start();
    let num: String = after_colon
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num.parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {}", key))
}

fn parse_u64_array(sec: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\"", key);
    let pos = sec
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {}", key));
    let rest = &sec[pos + needle.len()..];
    let lbr = rest.find('[').expect("missing [");
    let rbr = rest[lbr..].find(']').expect("missing ]");
    rest[lbr + 1..lbr + rbr]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("valid u64 in array"))
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    let s1 = section_slice(&text, "panel1_ladder");
    let s2 = section_slice(&text, "panel2_polylog");
    let s3 = section_slice(&text, "panel3_sea");
    SeedsConfig {
        p1_bit_widths: parse_u64_array(s1, "bit_widths")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1_curve_bits: parse_u64_array(s1, "curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p1_curve_gen_seeds: parse_u64_array(s1, "curve_gen_seeds"),
        p1_instances_per_curve_per_b: parse_u64_field(s1, "instances_per_curve_per_b") as usize,
        p1_instance_seed_base: parse_u64_field(s1, "instance_seed_base"),
        p1_known_prefix_bits: parse_u64_array(s1, "known_prefix_bits")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1_known_prefix_free_bits: parse_u64_field(s1, "known_prefix_free_bits") as usize,
        p1_known_prefix_seed_base: parse_u64_field(s1, "known_prefix_seed_base"),
        p1_msolve_timeout_s: parse_u64_field(s1, "msolve_timeout_s"),
        p1_rho_trials_per_b: parse_u64_field(s1, "rho_trials_per_b") as usize,
        p1_rho_seed_base: parse_u64_field(s1, "rho_seed_base"),

        p2_curve_bits: parse_u64_array(s2, "curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p2_curves_per_bit: parse_u64_field(s2, "curves_per_bit") as usize,
        p2_curve_seed_base: parse_u64_field(s2, "curve_seed_base"),
        p2_reciprocity_pairs_per_curve: parse_u64_field(s2, "reciprocity_pairs_per_curve") as usize,
        p2_cathelineau_checks_per_curve: parse_u64_field(s2, "cathelineau_checks_per_curve")
            as usize,
        p2_samples_per_curve: parse_u64_field(s2, "samples_per_curve") as usize,
        p2_dilog_max_bits: parse_u64_field(s2, "dilog_max_bits") as u32,
        p2_permutation_trials: parse_u64_field(s2, "permutation_trials") as usize,
        p2_permutation_seed: parse_u64_field(s2, "permutation_seed"),
        p2_fp_star_bits: parse_u64_array(s2, "fp_star_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p2_fp_star_targets_per_prime: parse_u64_field(s2, "fp_star_targets_per_prime") as usize,
        p2_fp_star_seed: parse_u64_field(s2, "fp_star_seed"),

        p3_curve_bits: parse_u64_array(s3, "curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p3_curves_per_bit: parse_u64_field(s3, "curves_per_bit") as usize,
        p3_curve_seed_base: parse_u64_field(s3, "curve_seed_base"),
        p3_ells: parse_u64_array(s3, "ells")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_samples_per_curve: parse_u64_field(s3, "samples_per_curve") as usize,
        p3_permutation_trials: parse_u64_field(s3, "permutation_trials") as usize,
        p3_permutation_seed: parse_u64_field(s3, "permutation_seed"),
        p3_cofactor_curves_per_ell: parse_u64_field(s3, "cofactor_curves_per_ell") as usize,
        p3_cofactor_bits: parse_u64_field(s3, "cofactor_bits") as u32,
        p3_cofactor_samples_per_curve: parse_u64_field(s3, "cofactor_samples_per_curve") as usize,
        p3_cofactor_seed_base: parse_u64_field(s3, "cofactor_seed_base"),
    }
}

fn format_summary_json(
    wall_s: f64,
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
) -> String {
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-LADDER-POLYLOG-SEA-20261225\",\n");
    s.push_str(&format!("  \"total_wall_s\": {:.4},\n", wall_s));

    // Panel 1
    s.push_str("  \"panel1_ladder\": {\n");
    s.push_str("    \"curves\": [\n");
    for (i, &(p, a, n)) in p1.curve_params.iter().enumerate() {
        let comma = if i + 1 < p1.curve_params.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"p\": {}, \"A\": {}, \"N\": {}}}{}\n",
            p, a, n, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str(&format!(
        "    \"fit_rows\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}}},\n",
        p1.fit_rows.slope, p1.fit_rows.intercept, p1.fit_rows.r2
    ));
    s.push_str(&format!(
        "    \"fit_dim\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}}},\n",
        p1.fit_dim.slope, p1.fit_dim.intercept, p1.fit_dim.r2
    ));
    s.push_str(&format!(
        "    \"fit_cells\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}}},\n",
        p1.fit_cells.slope, p1.fit_cells.intercept, p1.fit_cells.r2
    ));
    s.push_str(&format!(
        "    \"fit_rho\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}}},\n",
        p1.fit_rho.slope, p1.fit_rho.intercept, p1.fit_rho.r2
    ));
    s.push_str("    \"per_bit\": [\n");
    for (i, row) in p1.per_bit.iter().enumerate() {
        let comma = if i + 1 < p1.per_bit.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"b\": {}, \"n_instances\": {}, \"n_recovered\": {}, \"n_censored\": {}, \"mean_d_f4\": {:.3}, \"mean_rows_reduced\": {:.2}, \"mean_max_dim\": {:.2}, \"mean_max_cells\": {:.2}, \"mean_wall_ms\": {:.2}, \"rho_mean_gae\": {:.2}, \"rho_n_recovered\": {}, \"rho_n_trials\": {}}}{}\n",
            row.b, row.n_instances, row.n_recovered, row.n_censored, row.mean_d_f4,
            row.mean_rows_reduced, row.mean_max_dim, row.mean_max_cells, row.mean_wall_ms,
            row.rho_mean_gae, row.rho_n_recovered, row.rho_n_trials, comma
        ));
    }
    s.push_str("    ],\n");
    let kp_rec = p1.known_prefix_runs.iter().filter(|r| r.exact_match).count();
    let kp_rows = p1
        .known_prefix_runs
        .iter()
        .map(|r| r.rows_reduced as f64)
        .sum::<f64>()
        / p1.known_prefix_runs.len().max(1) as f64;
    let kp_cells = p1
        .known_prefix_runs
        .iter()
        .map(|r| r.max_mat_cells as f64)
        .sum::<f64>()
        / p1.known_prefix_runs.len().max(1) as f64;
    s.push_str(&format!(
        "    \"known_prefix_control\": {{\"n_instances\": {}, \"n_recovered\": {}, \"mean_rows_reduced\": {:.2}, \"mean_max_cells\": {:.2}}}\n",
        p1.known_prefix_runs.len(), kp_rec, kp_rows, kp_cells
    ));
    s.push_str("  },\n");

    // Panel 2
    s.push_str("  \"panel2_polylog\": {\n");
    s.push_str(&format!("    \"n_curves\": {},\n", p2.n_curves));
    s.push_str(&format!(
        "    \"reciprocity_passed\": {},\n    \"reciprocity_total\": {},\n",
        p2.reciprocity_passed, p2.reciprocity_total
    ));
    s.push_str(&format!(
        "    \"cathelineau_passed\": {},\n    \"cathelineau_total\": {},\n",
        p2.cathelineau_passed, p2.cathelineau_total
    ));
    s.push_str(&format!("    \"total_samples\": {},\n", p2.total_samples));
    s.push_str(&format!("    \"dilog_samples\": {},\n", p2.dilog_samples));
    s.push_str(&format!("    \"max_mi_bits\": {:.6},\n", p2.max_mi_bits));
    s.push_str(&format!("    \"max_abs_z\": {:.4},\n", p2.max_abs_z));
    s.push_str(&format!(
        "    \"fp_star_control\": {{\"primes\": {:?}, \"total_targets\": {}, \"total_recovered\": {}, \"legendre_mi_bits\": {:.6}, \"legendre_z\": {:.3}}},\n",
        p2.fp_star_control.primes,
        p2.fp_star_control.total_targets,
        p2.fp_star_control.total_recovered,
        p2.fp_star_control.legendre_mi.mi_bits,
        p2.fp_star_control.legendre_mi.z_score
    ));
    s.push_str("    \"stats\": [\n");
    for (i, st) in p2.stats.iter().enumerate() {
        let comma = if i + 1 < p2.stats.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"stat\": \"{}\", \"target\": \"{}\", \"n\": {}, \"mi_bits\": {:.6}, \"null_mean\": {:.6}, \"null_std\": {:.6}, \"z\": {:.4}}}{}\n",
            st.stat_name, st.target_name, st.res.n_samples, st.res.mi_bits,
            st.res.null_mean_bits, st.res.null_std_bits, st.res.z_score, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3
    s.push_str("  \"panel3_sea\": {\n");
    s.push_str(&format!("    \"n_curves\": {},\n", p3.n_curves));
    s.push_str(&format!("    \"n_pairs\": {},\n", p3.n_pairs));
    s.push_str(&format!("    \"elkies_pairs\": {},\n", p3.elkies_pairs));
    s.push_str(&format!("    \"atkin_pairs\": {},\n", p3.atkin_pairs));
    s.push_str(&format!(
        "    \"classification_matches\": {},\n",
        p3.classification_matches
    ));
    s.push_str(&format!(
        "    \"velu_isogenies_built\": {},\n",
        p3.velu_isogenies_built
    ));
    s.push_str(&format!(
        "    \"velu_order_preserved\": {},\n",
        p3.velu_order_preserved
    ));
    s.push_str(&format!(
        "    \"velu_hom_verified\": {},\n",
        p3.velu_hom_verified
    ));
    s.push_str(&format!(
        "    \"prime_order_total_samples\": {},\n",
        p3.prime_order_total_samples
    ));
    s.push_str(&format!(
        "    \"prime_order_lift_checked\": {},\n    \"prime_order_lift_true\": {},\n",
        p3.prime_order_lift_checked, p3.prime_order_lift_true
    ));
    s.push_str(&format!("    \"max_mi_bits\": {:.6},\n", p3.max_mi_bits));
    s.push_str(&format!("    \"max_abs_z\": {:.4},\n", p3.max_abs_z));
    s.push_str("    \"cofactor_controls\": [\n");
    for (i, cc) in p3.cofactor_controls.iter().enumerate() {
        let comma = if i + 1 < p3.cofactor_controls.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"ell\": {}, \"n_curves\": {}, \"n_samples\": {}, \"lift_accuracy\": {:.6}, \"kernel_accuracy\": {:.6}, \"lift_mi_bits\": {:.6}, \"lift_z\": {:.3}}}{}\n",
            cc.ell, cc.n_curves, cc.n_samples, cc.lift_accuracy, cc.kernel_accuracy,
            cc.lift_mi.mi_bits, cc.lift_mi.z_score, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"stats\": [\n");
    for (i, st) in p3.stats.iter().enumerate() {
        let comma = if i + 1 < p3.stats.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"ell\": {}, \"stat\": \"{}\", \"target\": \"{}\", \"n\": {}, \"mi_bits\": {:.6}, \"null_mean\": {:.6}, \"null_std\": {:.6}, \"z\": {:.4}}}{}\n",
            st.ell, st.stat_name, st.target_name, st.res.n_samples, st.res.mi_bits,
            st.res.null_mean_bits, st.res.null_std_bits, st.res.z_score, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

fn run_otto_arm(arm: &str, seed: u64, metrics_path: &str) {
    // Compare matched W=16 Pollard kangaroo GAE (baseline) vs radical Montgomery-ladder F4 rows_reduced (treatment)
    // on b = 6 bit scalar window over the frozen 14-bit Montgomery curve.
    let (curve, _n, p_pt) = generate_montgomery_prime_subgroup_curve(14, 2026122502);
    let b = 6usize;
    let mut rng = Rng::new(seed ^ 0x4811_1000);
    let delta = rng.gen_range(1u64 << b);
    let (work_units, exact_ok) = if arm == "baseline" {
        let q_shifted = curve.mul(delta, p_pt);
        let (rec, gae) = pollard_kangaroo_w16(&curve, p_pt, q_shifted, b, seed);
        (gae, u64::from(rec == delta))
    } else if arm == "treatment" {
        let r = solve_ladder_msolve(&curve, p_pt, b, delta, &[], 15);
        (r.rows_reduced, u64::from(r.exact_match && !r.censored))
    } else {
        panic!("unknown --otto-arm {}", arm);
    };
    let json = format!(
        "{{\"work_units\": {}, \"exact_ok\": {}}}\n",
        work_units, exact_ok
    );
    fs::write(metrics_path, json).expect("write OTTO_METRICS");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if let Some(pos) = args.iter().position(|a| a == "--otto-arm") {
        let arm = &args[pos + 1];
        let seed_str = env::var("OTTO_SEED").unwrap_or_else(|_| "1".to_string());
        let seed = seed_str.parse::<u64>().expect("valid OTTO_SEED");
        let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env var");
        run_otto_arm(arm, seed, &metrics_path);
        return;
    }

    let mut seeds_path = "SEEDS.json".to_string();
    let mut out_path = "results/summary.json".to_string();
    let mut i = 1usize;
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
            other => panic!("unknown arg: {}", other),
        }
    }

    let t0 = Instant::now();
    let cfg = load_seeds(&seeds_path);

    let p1 = run_panel1(
        &cfg.p1_bit_widths,
        &cfg.p1_curve_bits,
        &cfg.p1_curve_gen_seeds,
        cfg.p1_instances_per_curve_per_b,
        cfg.p1_instance_seed_base,
        &cfg.p1_known_prefix_bits,
        cfg.p1_known_prefix_free_bits,
        cfg.p1_known_prefix_seed_base,
        cfg.p1_msolve_timeout_s,
        cfg.p1_rho_trials_per_b,
        cfg.p1_rho_seed_base,
    );
    let p2 = run_panel2(
        &cfg.p2_curve_bits,
        cfg.p2_curves_per_bit,
        cfg.p2_curve_seed_base,
        cfg.p2_reciprocity_pairs_per_curve,
        cfg.p2_cathelineau_checks_per_curve,
        cfg.p2_samples_per_curve,
        cfg.p2_dilog_max_bits,
        cfg.p2_permutation_trials,
        cfg.p2_permutation_seed,
        &cfg.p2_fp_star_bits,
        cfg.p2_fp_star_targets_per_prime,
        cfg.p2_fp_star_seed,
    );
    let p3 = run_panel3(
        &cfg.p3_curve_bits,
        cfg.p3_curves_per_bit,
        cfg.p3_curve_seed_base,
        &cfg.p3_ells,
        cfg.p3_samples_per_curve,
        cfg.p3_permutation_trials,
        cfg.p3_permutation_seed,
        cfg.p3_cofactor_curves_per_ell,
        cfg.p3_cofactor_bits,
        cfg.p3_cofactor_samples_per_curve,
        cfg.p3_cofactor_seed_base,
    );

    let wall_s = t0.elapsed().as_secs_f64();
    let json = format_summary_json(wall_s, &p1, &p2, &p3);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, &json).expect("write summary.json");

    println!("PRIME-LADDER-POLYLOG-SEA-20261225 complete in {:.2}s", wall_s);
    println!(
        "Panel 1 (IDEA-111): c_rows={:.4} (R2={:.4}), c_dim={:.4}, c_cells={:.4}, c_rho={:.4}",
        p1.fit_rows.slope, p1.fit_rows.r2, p1.fit_dim.slope, p1.fit_cells.slope, p1.fit_rho.slope
    );
    println!(
        "Panel 2 (IDEA-119): reciprocity={}/{}, cathelineau={}/{}, max_MI={:.6}, max_|Z|={:.3}, Fp*_rec={}/{}",
        p2.reciprocity_passed, p2.reciprocity_total, p2.cathelineau_passed, p2.cathelineau_total,
        p2.max_mi_bits, p2.max_abs_z, p2.fp_star_control.total_recovered, p2.fp_star_control.total_targets
    );
    println!(
        "Panel 3 (SEA): pairs={}/{} match (Elkies={}, Atkin={}), Velu_ord={}/{}, lift={}/{}, max_MI={:.6}, max_|Z|={:.3}",
        p3.classification_matches, p3.n_pairs, p3.elkies_pairs, p3.atkin_pairs,
        p3.velu_order_preserved, p3.velu_isogenies_built,
        p3.prime_order_lift_true, p3.prime_order_lift_checked,
        p3.max_mi_bits, p3.max_abs_z
    );
}
