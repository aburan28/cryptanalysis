#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_tate_tropical::panel1_singular::{run_panel1a, run_panel1b};
use prime_tate_tropical::panel2_tate::run_panel2;
use prime_tate_tropical::panel3_cold::run_panel3;

fn parse_u64_field(json: &str, key: &str) -> Option<u64> {
    let pat = format!("\"{}\":", key);
    let idx = json.find(&pat)?;
    let rest = json[idx + pat.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().ok()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from(
        "research/prime_field_tate_curve_tropical_valuation_20261225/SEEDS.json",
    );
    let mut out_path = String::from(
        "benchmarks/20261225-prime-tate-curve-tropical-valuation/results.json",
    );
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }

    let t_start = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {}", seeds_path, e));

    // Read frozen seeds from SEEDS.json (with exact section offsets)
    let p1a_idx = seeds_text.find("\"panel1_cusp\"").expect("panel1_cusp");
    let p1b_idx = seeds_text.find("\"panel1_node\"").expect("panel1_node");
    let p2_idx = seeds_text.find("\"panel2_tate\"").expect("panel2_tate");
    let p3_idx = seeds_text.find("\"panel3_cold_fp\"").expect("panel3_cold_fp");

    let seed_p1a = parse_u64_field(&seeds_text[p1a_idx..p1b_idx], "seed").expect("p1a seed");
    let seed_p1b = parse_u64_field(&seeds_text[p1b_idx..p2_idx], "seed").expect("p1b seed");
    let seed_p2 = parse_u64_field(&seeds_text[p2_idx..p3_idx], "seed").expect("p2 seed");
    let seed_p3 = parse_u64_field(&seeds_text[p3_idx..], "seed").expect("p3 seed");

    let p1a = run_panel1a(seed_p1a, &[12, 14, 16, 18, 20, 22, 24], 3, 200, 4);
    let p1b = run_panel1b(seed_p1b, &[16, 18, 20, 22, 24, 26, 28, 30], 2, 200, 3, 3);
    let p2 = run_panel2(seed_p2, &[5, 7, 11, 13], &[2, 3, 4, 5], 20, 30, 20);
    let p3 = run_panel3(
        seed_p3,
        &[12, 14, 16, 18, 20],
        &[8, 8, 6, 6, 4],
        &[5, 7, 11, 13],
        &[2, 3, 4],
        320,
        400,
        &[12, 14, 16, 18],
        4,
        2,
    );

    let elapsed_s = t_start.elapsed().as_secs_f64();

    // Evaluate falsifier trigger
    let falsifier_triggered = p3.good_reduction_count != p3.total_curves
        || p3.canon_mi_bc_mod_n >= 0.005
        || p3.crt_mi_bc_mod_n >= 0.005
        || p3.canon_max_z_mod_n >= 3.0
        || p3.crt_max_z_mod_n >= 3.0
        || p3.total_trop_pruned > 0
        || p3.s3_ic_loses_to_rho_count != p3.e2e_curves
        || p3.s3_ic_ols.slope < 0.65;

    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"PRIME-TATE-CURVE-TROPICAL-VALUATION-COLLAPSE-20261225\",\n");
    json.push_str("  \"spec_id\": \"EXP-PTCTV-001\",\n");
    json.push_str("  \"wave\": \"78D\",\n");
    json.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    json.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    json.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if falsifier_triggered {
            "FALSIFIER_TRIGGERED"
        } else {
            "CLOSED_OBSTRUCTED"
        }
    ));

    // Panel 1A JSON
    json.push_str("  \"panel1a_cusp\": {\n");
    json.push_str(&format!("    \"total_primes\": {},\n", p1a.rows.len()));
    json.push_str(&format!("    \"total_hom_pairs\": {},\n", p1a.total_hom_pairs));
    json.push_str(&format!("    \"total_hom_exact\": {},\n", p1a.total_hom_exact));
    json.push_str(&format!("    \"total_targets\": {},\n", p1a.total_targets));
    json.push_str(&format!("    \"o1_verified\": {},\n", p1a.o1_verified));
    json.push_str(&format!("    \"rho_verified\": {},\n", p1a.rho_verified));
    json.push_str(&format!(
        "    \"o1_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}}},\n",
        p1a.o1_ols.slope, p1a.o1_ols.intercept, p1a.o1_ols.r2, p1a.o1_ols.se_slope
    ));
    json.push_str(&format!(
        "    \"rho_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}}},\n",
        p1a.rho_ols.slope, p1a.rho_ols.intercept, p1a.rho_ols.r2, p1a.rho_ols.se_slope
    ));
    json.push_str(&format!("    \"speedup_18b_ops\": {:.4},\n", p1a.speedup_18b));
    json.push_str(&format!("    \"speedup_24b_ops\": {:.4},\n", p1a.speedup_24b));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p1a.rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"hom_exact\": {}, \"hom_pairs\": {}, \"o1_verified\": {}, \"rho_verified\": {}, \"targets\": {}, \"o1_mean_ops30\": {:.2}, \"rho_mean_ops30\": {:.2}, \"o1_mean_ns\": {:.2}, \"rho_mean_ns\": {:.2}, \"ops_speedup\": {:.2}, \"wall_speedup\": {:.2}}}{}\n",
            r.bits, r.p, r.hom_exact, r.hom_pairs, r.o1_verified, r.rho_verified, r.targets,
            r.o1_mean_ops30, r.rho_mean_ops30, r.o1_mean_ns, r.rho_mean_ns, r.ops_speedup, r.wall_speedup, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 1B JSON
    json.push_str("  \"panel1b_node\": {\n");
    json.push_str(&format!("    \"total_primes\": {},\n", p1b.rows.len()));
    json.push_str(&format!("    \"total_hom_pairs\": {},\n", p1b.total_hom_pairs));
    json.push_str(&format!("    \"total_hom_exact\": {},\n", p1b.total_hom_exact));
    json.push_str(&format!("    \"total_targets\": {},\n", p1b.total_targets));
    json.push_str(&format!("    \"ic_verified\": {},\n", p1b.ic_verified));
    json.push_str(&format!("    \"rho_verified\": {},\n", p1b.rho_verified));
    json.push_str(&format!(
        "    \"ic_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}}},\n",
        p1b.ic_ols.slope, p1b.ic_ols.intercept, p1b.ic_ols.r2, p1b.ic_ols.se_slope
    ));
    json.push_str(&format!(
        "    \"rho_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}}},\n",
        p1b.rho_ols.slope, p1b.rho_ols.intercept, p1b.rho_ols.r2, p1b.rho_ols.se_slope
    ));
    json.push_str(&format!(
        "    \"ic_beats_rho_ops_26_30\": {},\n",
        p1b.ic_beats_rho_ops_26_30
    ));
    json.push_str(&format!(
        "    \"ic_beats_rho_wall_26_30\": {},\n",
        p1b.ic_beats_rho_wall_26_30
    ));
    json.push_str(&format!("    \"total_26_30\": {},\n", p1b.total_26_30));
    json.push_str(&format!("    \"speedup_30b_ops\": {:.4},\n", p1b.speedup_30b_ops));
    json.push_str(&format!("    \"speedup_30b_wall\": {:.4},\n", p1b.speedup_30b_wall));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p1b.rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"ell\": {}, \"fb_size\": {}, \"hom_exact\": {}, \"hom_pairs\": {}, \"ic_verified\": {}, \"rho_verified\": {}, \"targets\": {}, \"ic_mean_ops30\": {:.2}, \"rho_mean_ops30\": {:.2}, \"ic_mean_ns\": {:.2}, \"rho_mean_ns\": {:.2}, \"ops_speedup\": {:.4}, \"wall_speedup\": {:.4}}}{}\n",
            r.bits, r.p, r.ell, r.fb_size, r.hom_exact, r.hom_pairs, r.ic_verified, r.rho_verified, r.targets,
            r.ic_mean_ops30, r.rho_mean_ops30, r.ic_mean_ns, r.rho_mean_ns, r.ops_speedup, r.wall_speedup, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2 JSON
    json.push_str("  \"panel2_tate\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    json.push_str(&format!("    \"delta_exact_count\": {},\n", p2.delta_exact_count));
    json.push_str(&format!("    \"total_eq_checked\": {},\n", p2.total_eq_checked));
    json.push_str(&format!("    \"total_eq_exact\": {},\n", p2.total_eq_exact));
    json.push_str(&format!("    \"total_hom_checked\": {},\n", p2.total_hom_checked));
    json.push_str(&format!("    \"total_hom_exact\": {},\n", p2.total_hom_exact));
    json.push_str(&format!(
        "    \"total_trop_hom_exact\": {},\n",
        p2.total_trop_hom_exact
    ));
    json.push_str(&format!("    \"total_dlp_checked\": {},\n", p2.total_dlp_checked));
    json.push_str(&format!(
        "    \"total_dlp_mod_n_exact\": {},\n",
        p2.total_dlp_mod_n_exact
    ));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"ell\": {}, \"n\": {}, \"k\": {}, \"c\": {}, \"delta_exact\": {}, \"delta_val\": {}, \"eq_exact\": {}, \"eq_checked\": {}, \"hom_exact\": {}, \"trop_hom_exact\": {}, \"hom_checked\": {}, \"dlp_mod_n_exact\": {}, \"dlp_checked\": {}}}{}\n",
            r.ell, r.n, r.k, r.c, r.delta_exact, r.delta_val, r.eq_exact, r.eq_checked,
            r.hom_exact, r.trop_hom_exact, r.hom_checked, r.dlp_mod_n_exact, r.dlp_checked, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 3 JSON
    json.push_str("  \"panel3_cold_fp\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    json.push_str(&format!(
        "    \"good_reduction_count\": {},\n",
        p3.good_reduction_count
    ));
    json.push_str(&format!(
        "    \"bad_lifts_verified\": {},\n",
        p3.bad_lifts_verified
    ));
    json.push_str(&format!("    \"crt_total_targets\": {},\n", p3.crt_total_targets));
    json.push_str(&format!(
        "    \"canon_mi_raw_mod_n\": {:.6},\n",
        p3.canon_mi_raw_mod_n
    ));
    json.push_str(&format!(
        "    \"canon_mi_bc_mod_n\": {:.6},\n",
        p3.canon_mi_bc_mod_n
    ));
    json.push_str(&format!(
        "    \"canon_max_z_mod_n\": {:.4},\n",
        p3.canon_max_z_mod_n
    ));
    json.push_str(&format!("    \"canon_mi_raw_lsb\": {:.6},\n", p3.canon_mi_raw_lsb));
    json.push_str(&format!("    \"canon_mi_bc_lsb\": {:.6},\n", p3.canon_mi_bc_lsb));
    json.push_str(&format!("    \"canon_auc_lsb\": {:.6},\n", p3.canon_auc_lsb));
    json.push_str(&format!("    \"canon_max_z_lsb\": {:.4},\n", p3.canon_max_z_lsb));
    json.push_str(&format!("    \"crt_mi_raw_mod_n\": {:.6},\n", p3.crt_mi_raw_mod_n));
    json.push_str(&format!("    \"crt_mi_bc_mod_n\": {:.6},\n", p3.crt_mi_bc_mod_n));
    json.push_str(&format!("    \"crt_max_z_mod_n\": {:.4},\n", p3.crt_max_z_mod_n));
    json.push_str(&format!("    \"crt_mi_raw_lsb\": {:.6},\n", p3.crt_mi_raw_lsb));
    json.push_str(&format!("    \"crt_mi_bc_lsb\": {:.6},\n", p3.crt_mi_bc_lsb));
    json.push_str(&format!("    \"crt_auc_lsb\": {:.6},\n", p3.crt_auc_lsb));
    json.push_str(&format!("    \"crt_max_z_lsb\": {:.4},\n", p3.crt_max_z_lsb));
    json.push_str(&format!(
        "    \"total_trop_triples\": {},\n",
        p3.total_trop_triples
    ));
    json.push_str(&format!("    \"total_trop_000\": {},\n", p3.total_trop_000));
    json.push_str(&format!("    \"total_trop_pruned\": {},\n", p3.total_trop_pruned));
    json.push_str(&format!(
        "    \"min_trop_term_count\": {},\n",
        p3.min_trop_term_count
    ));
    json.push_str(&format!("    \"e2e_curves\": {},\n", p3.e2e_curves));
    json.push_str(&format!("    \"total_rho_targets\": {},\n", p3.total_rho_targets));
    json.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p3.total_rho_verified
    ));
    json.push_str(&format!(
        "    \"total_s3_ic_targets\": {},\n",
        p3.total_s3_ic_targets
    ));
    json.push_str(&format!(
        "    \"total_s3_ic_verified\": {},\n",
        p3.total_s3_ic_verified
    ));
    json.push_str(&format!(
        "    \"s3_ic_loses_to_rho_count\": {},\n",
        p3.s3_ic_loses_to_rho_count
    ));
    json.push_str(&format!(
        "    \"rho_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}}},\n",
        p3.rho_ols.slope, p3.rho_ols.intercept, p3.rho_ols.r2, p3.rho_ols.se_slope
    ));
    json.push_str(&format!(
        "    \"s3_ic_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}}},\n",
        p3.s3_ic_ols.slope, p3.s3_ic_ols.intercept, p3.s3_ic_ols.r2, p3.s3_ic_ols.se_slope
    ));
    json.push_str(&format!(
        "    \"s3_ic_over_rho_18b_ops\": {:.4},\n",
        p3.s3_ic_over_rho_18b_ops
    ));
    json.push_str(&format!(
        "    \"s3_ic_over_rho_18b_wall\": {:.4},\n",
        p3.s3_ic_over_rho_18b_wall
    ));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p3.rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"vp_delta\": {}, \"tropical_cycle_n\": {}, \"bad_ell\": {}, \"bad_n\": {}, \"bad_delta_val\": {}, \"bad_c4_val\": {}, \"trop_triples\": {}, \"trop_000\": {}, \"trop_min_terms\": {}, \"trop_pruned\": {}, \"e2e_tested\": {}, \"rho_verified\": {}, \"rho_targets\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_ns\": {:.2}, \"s3_ic_verified\": {}, \"s3_ic_targets\": {}, \"s3_ic_fb_size\": {}, \"s3_ic_mean_ops30\": {:.2}, \"s3_ic_mean_ns\": {:.2}, \"s3_ic_over_rho_ops\": {:.4}, \"s3_ic_over_rho_wall\": {:.4}, \"s3_ic_trop_checked\": {}, \"s3_ic_trop_pruned\": {}, \"s3_ic_poly_verified\": {}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order, r.vp_delta, r.tropical_cycle_n,
            r.bad_ell, r.bad_n, r.bad_delta_val, r.bad_c4_val,
            r.trop_triples, r.trop_zero_zero_zero, r.trop_min_term_count, r.trop_pruned,
            r.e2e_tested, r.rho_verified, r.rho_targets, r.rho_mean_ops30, r.rho_mean_ns,
            r.s3_ic_verified, r.s3_ic_targets, r.s3_ic_fb_size, r.s3_ic_mean_ops30, r.s3_ic_mean_ns,
            r.s3_ic_over_rho_ops, r.s3_ic_over_rho_wall, r.s3_ic_trop_checked, r.s3_ic_trop_pruned, r.s3_ic_poly_verified,
            comma
        ));
    }
    json.push_str("    ]\n  }\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &json).expect("write results.json");

    eprintln!(
        "Wave 78D complete in {:.3}s | P1A cusp hom={}/{} o1_slope={:.4} 24b_sp={:.1}x | P1B node hom={}/{} ic_slope={:.4} 30b_ops={:.2}x wall={:.2}x | P2 tate eq={}/{} hom={}/{} dlp={}/{} | P3 cold good={}/{} crt_targets={} canon_MI_bc={:.6} crt_MI_bc={:.6} canon_AUC={:.4} crt_AUC={:.4} maxZ={:.2}/{:.2} trop_pruned={} rho_slope={:.4} s3_slope={:.4} 18b_s3/rho={:.2}x",
        elapsed_s,
        p1a.total_hom_exact, p1a.total_hom_pairs, p1a.o1_ols.slope, p1a.speedup_24b,
        p1b.total_hom_exact, p1b.total_hom_pairs, p1b.ic_ols.slope, p1b.speedup_30b_ops, p1b.speedup_30b_wall,
        p2.total_eq_exact, p2.total_eq_checked, p2.total_hom_exact, p2.total_hom_checked, p2.total_dlp_mod_n_exact, p2.total_dlp_checked,
        p3.good_reduction_count, p3.total_curves, p3.crt_total_targets,
        p3.canon_mi_bc_mod_n, p3.crt_mi_bc_mod_n, p3.canon_auc_lsb, p3.crt_auc_lsb,
        p3.canon_max_z_mod_n.max(p3.canon_max_z_lsb), p3.crt_max_z_mod_n.max(p3.crt_max_z_lsb),
        p3.total_trop_pruned, p3.rho_ols.slope, p3.s3_ic_ols.slope, p3.s3_ic_over_rho_18b_ops
    );
}
