#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use prime_additive_comb_bsg::{
    generate_corpus, run_panel1, run_panel2, run_panel3, SeedManifest,
};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("--seeds PATH required");
    let out_path = out_path.expect("--out PATH required");

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = SeedManifest::parse_json(&seeds_text).expect("failed to parse SEEDS.json");

    let corpus = generate_corpus(seeds.corpus_curve_gen);
    let (p1_rows, p1_sum) = run_panel1(&corpus, &seeds);
    let p2 = run_panel2(&corpus, &seeds);
    let (p3_rows, p3_sum) = run_panel3(&corpus, &seeds);
    let wall_s = t0.elapsed().as_secs_f64();

    // Emit clean deterministic JSON
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225\",\n");
    out.push_str("  \"expspec_id\": \"EXP-PACBS-001\",\n");
    out.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));
    out.push_str(&format!("  \"corpus_curves\": {},\n", corpus.len()));

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p1_sum.total_curves));
    out.push_str(&format!(
        "    \"all_exact_identities_ok\": {},\n",
        p1_sum.all_exact_identities_ok
    ));
    out.push_str(&format!("    \"ap_doubling_max\": {:.6},\n", p1_sum.ap_doubling_max));
    out.push_str(&format!(
        "    \"ap_energy_ratio_min\": {:.6},\n",
        p1_sum.ap_energy_ratio_min
    ));
    out.push_str(&format!(
        "    \"ap_energy_ratio_max\": {:.6},\n",
        p1_sum.ap_energy_ratio_max
    ));
    out.push_str(&format!(
        "    \"fp_sub_doubling_max\": {:.6},\n",
        p1_sum.fp_sub_doubling_max
    ));
    out.push_str(&format!(
        "    \"fp_sub_energy_ratio_min\": {:.6},\n",
        p1_sum.fp_sub_energy_ratio_min
    ));
    out.push_str(&format!(
        "    \"fp_sub_energy_ratio_max\": {:.6},\n",
        p1_sum.fp_sub_energy_ratio_max
    ));
    out.push_str(&format!(
        "    \"bsg_noisy_energy_ratio_min\": {:.6},\n",
        p1_sum.bsg_noisy_energy_ratio_min
    ));
    out.push_str(&format!(
        "    \"bsg_core_precision_min\": {:.6},\n",
        p1_sum.bsg_core_precision_min
    ));
    out.push_str(&format!(
        "    \"bsg_core_recall_min\": {:.6},\n",
        p1_sum.bsg_core_recall_min
    ));
    out.push_str(&format!(
        "    \"all_collapse_verified\": {}\n",
        p1_sum.all_collapse_verified
    ));
    out.push_str("  },\n");

    // Panel 1 rows
    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 == p1_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"k_ap\": {}, \"d_sub\": {}, \"ap_sumset\": {}, \"ap_doubling\": {:.6}, \"ap_energy\": {}, \"ap_energy_formula\": {}, \"ap_energy_over_rand\": {:.4}, \"ap_max_r\": {}, \"fp_int_sumset\": {}, \"fp_int_energy\": {}, \"fp_int_exact_ok\": {}, \"fp_sub_prodset\": {}, \"fp_sub_doubling\": {:.6}, \"fp_sub_energy\": {}, \"fp_sub_energy_formula\": {}, \"fp_sub_energy_over_rand\": {:.4}, \"bsg_noisy_energy_over_rand\": {:.4}, \"bsg_core_precision\": {:.6}, \"bsg_core_recall\": {:.6}, \"o1_lookup_verified\": {}, \"bsgs_steps\": {}, \"bsgs_verified\": {}}}{}\n",
            r.bits, r.p, r.n, r.k_ap, r.d_sub, r.ap_sumset, r.ap_doubling, r.ap_energy,
            r.ap_energy_formula, r.ap_energy_over_rand, r.ap_max_r, r.fp_int_sumset,
            r.fp_int_energy, r.fp_int_exact_ok, r.fp_sub_prodset, r.fp_sub_doubling,
            r.fp_sub_energy, r.fp_sub_energy_formula, r.fp_sub_energy_over_rand,
            r.bsg_noisy_energy_over_rand, r.bsg_core_precision, r.bsg_core_recall,
            r.o1_lookup_verified, r.bsgs_steps, r.bsgs_verified, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    out.push_str(&format!(
        "    \"total_ec_parity_checks\": {},\n",
        p2.total_ec_parity_checks
    ));
    out.push_str(&format!(
        "    \"total_ec_parity_passed\": {},\n",
        p2.total_ec_parity_passed
    ));
    out.push_str(&format!(
        "    \"dir1_max_abs_z_energy\": {:.6},\n",
        p2.dir1_max_abs_z_energy
    ));
    out.push_str(&format!(
        "    \"dir1_max_abs_z_sumset\": {:.6},\n",
        p2.dir1_max_abs_z_sumset
    ));
    out.push_str(&format!("    \"dir2_max_abs_z\": {:.6}\n", p2.dir2_max_abs_z));
    out.push_str("  },\n");

    // Panel 2 Dir 1 agg
    out.push_str("  \"panel2_dir1_agg\": [\n");
    for (idx, r) in p2.dir1_agg.iter().enumerate() {
        let comma = if idx + 1 == p2.dir1_agg.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"regime\": \"{}\", \"family\": \"{}\", \"curves\": {}, \"mean_k\": {:.4}, \"mean_doubling\": {:.4}, \"mean_sumset_ratio\": {:.6}, \"mean_e_over_erand\": {:.6}, \"mean_e_over_brand\": {:.6}, \"z_e_over_erand\": {:.4}, \"z_sumset_ratio\": {:.4}, \"mean_max_r_nonzero\": {:.4}, \"rand_mean_max_r_nonzero\": {:.4}, \"mean_threefold_cov\": {:.6}, \"mean_threefold_ratio\": {:.6}, \"sym_mean_sumset_ratio\": {:.6}, \"sym_mean_e_nonzero_ratio\": {:.6}, \"sym_mean_max_r_nonzero\": {:.4}, \"sym_rand_mean_max_r_nonzero\": {:.4}}}{}\n",
            r.regime, r.family, r.curves, r.mean_k, r.mean_doubling, r.mean_sumset_ratio,
            r.mean_e_over_erand, r.mean_e_over_brand, r.z_e_over_erand, r.z_sumset_ratio,
            r.mean_max_r_nonzero, r.rand_mean_max_r_nonzero, r.mean_threefold_cov,
            r.mean_threefold_ratio, r.sym_mean_sumset_ratio, r.sym_mean_e_nonzero_ratio,
            r.sym_mean_max_r_nonzero, r.sym_rand_mean_max_r_nonzero, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 Dir 1 by bits
    out.push_str("  \"panel2_dir1_by_bits\": [\n");
    for (idx, r) in p2.dir1_by_bits.iter().enumerate() {
        let comma = if idx + 1 == p2.dir1_by_bits.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"regime\": \"{}\", \"family\": \"{}\", \"mean_k\": {:.4}, \"mean_doubling\": {:.4}, \"mean_e_over_erand\": {:.6}, \"mean_sumset_ratio\": {:.6}, \"mean_max_r_nonzero\": {:.4}, \"mean_threefold_cov\": {:.6}}}{}\n",
            r.bits, r.regime, r.family, r.mean_k, r.mean_doubling, r.mean_e_over_erand,
            r.mean_sumset_ratio, r.mean_max_r_nonzero, r.mean_threefold_cov, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 Dir 2 agg
    out.push_str("  \"panel2_dir2_agg\": [\n");
    for (idx, r) in p2.dir2_agg.iter().enumerate() {
        let comma = if idx + 1 == p2.dir2_agg.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"regime\": \"{}\", \"curves\": {}, \"mean_k\": {:.4}, \"ec_ap_mean_doubling\": {:.6}, \"ec_ap_mean_e_over_rand\": {:.4}, \"fp_add_mean_doubling\": {:.4}, \"fp_add_sumset_ratio\": {:.6}, \"fp_add_e_over_erand\": {:.6}, \"fp_add_z\": {:.4}, \"fp_mul_mean_doubling\": {:.4}, \"fp_mul_prodset_ratio\": {:.6}, \"fp_mul_e_over_erand\": {:.6}, \"fp_mul_z\": {:.4}}}{}\n",
            r.regime, r.curves, r.mean_k, r.ec_ap_mean_doubling, r.ec_ap_mean_e_over_rand,
            r.fp_add_mean_doubling, r.fp_add_sumset_ratio, r.fp_add_e_over_erand, r.fp_add_z,
            r.fp_mul_mean_doubling, r.fp_mul_prodset_ratio, r.fp_mul_e_over_erand, r.fp_mul_z, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 Dir 2 by bits
    out.push_str("  \"panel2_dir2_by_bits\": [\n");
    for (idx, r) in p2.dir2_by_bits.iter().enumerate() {
        let comma = if idx + 1 == p2.dir2_by_bits.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"regime\": \"{}\", \"mean_k\": {:.4}, \"ec_ap_doubling\": {:.6}, \"fp_add_doubling\": {:.4}, \"fp_add_e_over_erand\": {:.6}, \"fp_mul_doubling\": {:.4}, \"fp_mul_e_over_erand\": {:.6}}}{}\n",
            r.bits, r.regime, r.mean_k, r.ec_ap_doubling, r.fp_add_doubling,
            r.fp_add_e_over_erand, r.fp_mul_doubling, r.fp_mul_e_over_erand, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 summary
    let write_map = |buf: &mut String, m: &std::collections::BTreeMap<String, f64>| {
        buf.push('{');
        for (idx, (k, v)) in m.iter().enumerate() {
            let comma = if idx + 1 == m.len() { "" } else { ", " };
            buf.push_str(&format!("\"{k}\": {:.6}{comma}", v));
        }
        buf.push('}');
    };

    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3_sum.total_curves));
    out.push_str(&format!("    \"total_solves\": {},\n", p3_sum.total_solves));
    out.push_str(&format!(
        "    \"total_verified\": {},\n",
        p3_sum.total_verified
    ));
    out.push_str(&format!(
        "    \"total_s3_checks_passed\": {},\n",
        p3_sum.total_s3_checks_passed
    ));
    out.push_str(&format!(
        "    \"rho_wins_group_ops\": {},\n",
        p3_sum.rho_wins_group_ops
    ));
    out.push_str(&format!(
        "    \"rho_wins_fmul\": {},\n",
        p3_sum.rho_wins_fmul
    ));
    out.push_str("    \"ols_ops_slopes\": ");
    write_map(&mut out, &p3_sum.ols_ops_slopes);
    out.push_str(",\n");
    out.push_str("    \"ols_fmul_slopes\": ");
    write_map(&mut out, &p3_sum.ols_fmul_slopes);
    out.push_str(",\n");
    out.push_str("    \"ols_wall_slopes\": ");
    write_map(&mut out, &p3_sum.ols_wall_slopes);
    out.push_str(",\n");
    out.push_str("    \"yield_ratio_vs_rand\": ");
    write_map(&mut out, &p3_sum.yield_ratio_vs_rand);
    out.push_str(",\n");
    out.push_str("    \"ops_ratio_at_18b_vs_rho\": ");
    write_map(&mut out, &p3_sum.ops_ratio_at_18b_vs_rho);
    out.push('\n');
    out.push_str("  },\n");

    // Panel 3 rows
    out.push_str("  \"panel3_by_bits\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 == p3_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"mean_n\": {:.2}, \"mean_k\": {:.2}, \"solver\": \"{}\", \"curves\": {}, \"verified\": {}, \"mean_group_ops\": {:.2}, \"mean_fmul\": {:.2}, \"mean_wall_ns\": {:.1}, \"mean_yield\": {:.8}, \"mean_relations\": {:.2}}}{}\n",
            r.bits, r.mean_n, r.mean_k, r.solver, r.curves, r.verified, r.mean_group_ops,
            r.mean_fmul, r.mean_wall_ns, r.mean_yield, r.mean_relations, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &out).expect("failed to write output JSON");
    println!(
        "Wave 76B probe finished in {:.3}s: P1 exact={}, P2 parity={}/{}, dir1_max|Z|={:.3}, dir2_max|Z|={:.3}, P3 verified={}/{}, rho_wins={}/{}",
        wall_s,
        p1_sum.all_exact_identities_ok,
        p2.total_ec_parity_passed,
        p2.total_ec_parity_checks,
        p2.dir1_max_abs_z_energy.max(p2.dir1_max_abs_z_sumset),
        p2.dir2_max_abs_z,
        p3_sum.total_verified,
        p3_sum.total_solves,
        p3_sum.rho_wins_group_ops,
        p3_sum.total_curves,
    );
}
