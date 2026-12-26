#![forbid(unsafe_code)]

//! Wave 86A (`PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225`, `EXP-PGL2-001`):
//! Zero-dependency exact Rust harness for mod-ell Galois representations,
//! Balasubramanian-Koblitz torsion-field extension degrees, Miller-loop Weil
//! pairings over F_{p^2} and F_p, live MOV index calculus, and cold prime-order
//! E(F_p) self-pairing & Borel 11a1 invariance benchmarks.

mod fp2;
mod panels;
mod rng;
mod solvers;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use panels::{
    run_panel1, run_panel2, run_panel3, run_panel4, Panel1CurveEllRow, Panel1Output, Panel2Output,
    Panel3Output, Panel4Output, Panel4RhoCurveRow, StudyConfig,
};
use rng::OlsFit;

// ============================================================================
// Zero-Dep SEEDS.json Parser
// ============================================================================

fn parse_u64_key(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("failed to parse u64 for {key}"))
}

fn parse_u32_array_key(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("bad u32 in array"))
        .collect()
}

fn load_config(path: &Path) -> StudyConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    StudyConfig {
        panel2_curve_gen: parse_u64_key(&text, "panel2_curve_gen"),
        panel2_pairing_pairs: parse_u64_key(&text, "panel2_pairing_pairs"),
        panel2_mov_targets: parse_u64_key(&text, "panel2_mov_targets"),
        panel2_mov_ic_walk: parse_u64_key(&text, "panel2_mov_ic_walk"),
        panel2_rho_walks: parse_u64_key(&text, "panel2_rho_walks"),
        panel3_cold_curves: parse_u64_key(&text, "panel3_cold_curves"),
        panel3_self_pairing: parse_u64_key(&text, "panel3_self_pairing"),
        panel3_borel_11a1_scan: parse_u64_key(&text, "panel3_borel_11a1_scan"),
        panel3_surj_37a1_scan: parse_u64_key(&text, "panel3_surj_37a1_scan"),
        panel3_borel_leakage_samples: parse_u64_key(&text, "panel3_borel_leakage_samples"),
        panel4_cold_rho_targets: parse_u64_key(&text, "panel4_cold_rho_targets"),
        panel4_cold_rho_walks: parse_u64_key(&text, "panel4_cold_rho_walks"),
        panel4_11a1_rho_targets: parse_u64_key(&text, "panel4_11a1_rho_targets"),
        panel4_11a1_rho_walks: parse_u64_key(&text, "panel4_11a1_rho_walks"),
        panel4_37a1_rho_targets: parse_u64_key(&text, "panel4_37a1_rho_targets"),
        panel4_37a1_rho_walks: parse_u64_key(&text, "panel4_37a1_rho_walks"),
        max_prime_core: parse_u64_key(&text, "max_prime_core"),
        max_prime_extended: parse_u64_key(&text, "max_prime_extended"),
        panel2_bits: parse_u32_array_key(&text, "subgroup_bits"),
        panel2_pairs_per_curve: parse_u64_key(&text, "bilinearity_pairs_per_curve") as usize,
        panel2_rho_seeds: parse_u64_key(&text, "rho_seeds_per_curve") as usize,
        panel3_cold_bits: parse_u32_array_key(&text, "cold_curve_bits"),
        panel3_self_pairs_per_curve: parse_u64_key(&text, "self_pairing_pairs_per_curve") as usize,
        panel3_small_k_threshold: parse_u64_key(&text, "small_k_threshold"),
        panel3_global_bits: parse_u32_array_key(&text, "global_reduction_bits"),
        panel3_borel_samples_per_curve: parse_u64_key(&text, "borel_leakage_samples_per_curve")
            as usize,
        panel3_mi_bins: parse_u64_key(&text, "mi_bins") as usize,
        panel4_cold_bench_curves: parse_u64_key(&text, "cold_bench_curves") as usize,
        panel4_rho_seeds: parse_u64_key(&text, "rho_seeds_per_curve") as usize,
    }
}

// ============================================================================
// Exact JSON Emitter (Zero External Crates)
// ============================================================================

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}",
        f.slope, f.intercept, f.r2, f.se_slope, f.ci95_low, f.ci95_high, f.n
    )
}

fn fmt_p1_row(r: &Panel1CurveEllRow) -> String {
    format!(
        "{{\"label\": \"{}\", \"role\": \"{}\", \"ell\": {}, \"max_prime\": {}, \"good_primes\": {}, \"split\": {}, \"nonsplit\": {}, \"ramified\": {}, \"trace_zero\": {}, \"split_or_ram_frac\": {:.6}, \"nonsplit_frac\": {:.6}, \"trace_zero_frac\": {:.6}, \"chi2_3cat\": {:.4}, \"chi2_p_val\": {:.6e}, \"sqrt_chi2\": {:.4}, \"z_nonsplit\": {:.4}, \"z_trace_zero\": {:.4}}}",
        r.label, r.role, r.ell, r.max_prime, r.good_primes, r.split, r.nonsplit, r.ramified,
        r.trace_zero, r.split_or_ram_frac, r.nonsplit_frac, r.trace_zero_frac, r.chi2_3cat,
        r.chi2_p_val, r.sqrt_chi2, r.z_nonsplit, r.z_trace_zero
    )
}

fn fmt_p4_row(r: &Panel4RhoCurveRow) -> String {
    format!(
        "{{\"index\": {}, \"family\": \"{}\", \"bits\": {}, \"p\": {}, \"n\": {}, \"k_embed\": {}, \"seeds_verified\": {}, \"seeds_total\": {}, \"mean_walk_ops\": {:.3}, \"mean_group_ops\": {:.3}, \"mean_s_factor\": {:.6}, \"total_restarts\": {}, \"fpk_single_mul_floor\": {}, \"fpk_miller_floor\": {}}}",
        r.index, r.family, r.bits, r.p, r.n, r.k_embed, r.seeds_verified, r.seeds_total,
        r.mean_walk_ops, r.mean_group_ops, r.mean_s_factor, r.total_restarts,
        r.fpk_single_mul_floor, r.fpk_miller_floor
    )
}

fn render_results_json(
    p1: &Panel1Output,
    p2: &Panel2Output,
    p3: &Panel3Output,
    p4: &Panel4Output,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"study_id\": \"PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225\",").unwrap();
    writeln!(s, "  \"expspec_id\": \"EXP-PGL2-001\",").unwrap();
    writeln!(s, "  \"wave\": \"Wave 86A\",").unwrap();
    writeln!(s, "  \"wall_s\": {:.4},", wall_s).unwrap();

    // Panel 1
    writeln!(s, "  \"panel1_gl2_exact\": [").unwrap();
    for (i, g) in p1.gl2_exact.iter().enumerate() {
        let comma = if i + 1 < p1.gl2_exact.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"ell\": {}, \"group_order\": {}, \"split_count\": {}, \"nonsplit_count\": {}, \"ramified_count\": {}, \"trace_zero_count\": {}, \"p_split\": {:.6}, \"p_nonsplit\": {:.6}, \"p_ramified\": {:.6}, \"p_trace_zero\": {:.6}}}{}",
            g.ell, g.group_order, g.split_count, g.nonsplit_count, g.ramified_count, g.trace_zero_count,
            g.p_split, g.p_nonsplit, g.p_ramified, g.p_trace_zero, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel1_rows_core_3500\": [").unwrap();
    for (i, r) in p1.rows_core_3500.iter().enumerate() {
        let comma = if i + 1 < p1.rows_core_3500.len() { "," } else { "" };
        writeln!(s, "    {}{}", fmt_p1_row(r), comma).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel1_rows_ext_4500\": [").unwrap();
    for (i, r) in p1.rows_ext_4500.iter().enumerate() {
        let comma = if i + 1 < p1.rows_ext_4500.len() { "," } else { "" };
        writeln!(s, "    {}{}", fmt_p1_row(r), comma).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 2
    writeln!(s, "  \"panel2_summary\": {{").unwrap();
    writeln!(s, "    \"total_curves\": {},", p2.total_curves).unwrap();
    writeln!(s, "    \"frob_matrix_ok_count\": {},", p2.frob_matrix_ok_count).unwrap();
    writeln!(s, "    \"total_pairs_checked\": {},", p2.total_pairs_checked).unwrap();
    writeln!(s, "    \"total_alt_ok\": {},", p2.total_alt_ok).unwrap();
    writeln!(s, "    \"total_bilin_ok\": {},", p2.total_bilin_ok).unwrap();
    writeln!(s, "    \"total_shifted_unshifted_ok\": {},", p2.total_shifted_unshifted_ok).unwrap();
    writeln!(s, "    \"mov_verified_count\": {},", p2.mov_verified_count).unwrap();
    writeln!(s, "    \"rho_verified_count\": {},", p2.rho_verified_count).unwrap();
    writeln!(s, "    \"rho_total_runs\": {},", p2.rho_total_runs).unwrap();
    writeln!(s, "    \"mov_ops_ols\": {},", fmt_ols(&p2.mov_ops_ols)).unwrap();
    writeln!(s, "    \"rho_walk_ops_ols\": {},", fmt_ols(&p2.rho_walk_ops_ols)).unwrap();
    writeln!(s, "    \"rho_group_ops_ols\": {}", fmt_ols(&p2.rho_group_ops_ols)).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel2_records\": [").unwrap();
    for (i, r) in p2.records.iter().enumerate() {
        let comma = if i + 1 < p2.records.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"index\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"cofactor\": {}, \"k_embed\": {}, \"frob_matrix_ok\": {}, \"nondeg_ok\": {}, \"alt_ok\": {}, \"bilin_ok\": {}, \"shifted_unshifted_ok\": {}, \"pairs_checked\": {}, \"mov_verified\": {}, \"mov_fb_size\": {}, \"mov_fb_bound\": {}, \"mov_rels_collected\": {}, \"mov_rels_verified\": {}, \"mov_trials\": {}, \"mov_total_ops\": {}, \"mov_pairing_ops\": {}, \"mov_relation_ops\": {}, \"mov_la_ops\": {}, \"mov_descent_ops\": {}, \"rho_verified_count\": {}, \"rho_mean_walk_ops\": {:.3}, \"rho_mean_group_ops\": {:.3}, \"rho_mean_s\": {:.6}}}{}",
            r.index, r.bits, r.p, r.n, r.cofactor, r.k_embed, r.frob_matrix_ok, r.nondeg_ok,
            r.alt_ok, r.bilin_ok, r.shifted_unshifted_ok, r.pairs_checked, r.mov_verified,
            r.mov_fb_size, r.mov_fb_bound, r.mov_rels_collected, r.mov_rels_verified,
            r.mov_trials, r.mov_total_ops, r.mov_pairing_ops, r.mov_relation_ops, r.mov_la_ops,
            r.mov_descent_ops, r.rho_verified_count, r.rho_mean_walk_ops, r.rho_mean_group_ops,
            r.rho_mean_s, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 3
    writeln!(s, "  \"panel3_summary\": {{").unwrap();
    writeln!(s, "    \"cold_total_curves\": {},", p3.cold_curves.len()).unwrap();
    writeln!(s, "    \"cold_n2_not_div_count\": {},", p3.cold_n2_not_div_count).unwrap();
    writeln!(s, "    \"cold_small_k_count\": {},", p3.cold_small_k_count).unwrap();
    writeln!(s, "    \"cold_median_k_over_n\": {:.6},", p3.cold_median_k_over_n).unwrap();
    writeln!(s, "    \"cold_min_k\": {},", p3.cold_min_k).unwrap();
    writeln!(s, "    \"cold_max_k\": {},", p3.cold_max_k).unwrap();
    writeln!(s, "    \"cold_logk_vs_logn_ols\": {},", fmt_ols(&p3.cold_logk_vs_logn_ols)).unwrap();
    writeln!(s, "    \"self_pairing_total\": {},", p3.self_pairing_total).unwrap();
    writeln!(s, "    \"self_pairing_trivial_ok\": {},", p3.self_pairing_trivial_ok).unwrap();
    writeln!(s, "    \"self_pairing_mi_bits\": {:.6},", p3.self_pairing_mi_bits).unwrap();
    writeln!(s, "    \"borel_11a1_total_curves\": {},", p3.borel_11a1_curves.len()).unwrap();
    writeln!(s, "    \"borel_11a1_median_k_over_n\": {:.6},", p3.borel_11a1_median_k_over_n).unwrap();
    writeln!(s, "    \"borel_11a1_logk_ols\": {},", fmt_ols(&p3.borel_11a1_logk_ols)).unwrap();
    writeln!(s, "    \"borel_11a1_small_k_count\": {},", p3.borel_11a1_small_k_count).unwrap();
    writeln!(s, "    \"surj_37a1_total_curves\": {},", p3.surj_37a1_curves.len()).unwrap();
    writeln!(s, "    \"surj_37a1_median_k_over_n\": {:.6},", p3.surj_37a1_median_k_over_n).unwrap();
    writeln!(s, "    \"surj_37a1_logk_ols\": {},", fmt_ols(&p3.surj_37a1_logk_ols)).unwrap();
    writeln!(s, "    \"surj_37a1_small_k_count\": {},", p3.surj_37a1_small_k_count).unwrap();
    writeln!(s, "    \"matched_cold16_median_k_over_n\": {:.6},", p3.matched_cold16_median_k_over_n).unwrap();
    writeln!(s, "    \"matched_cold16_logk_ols\": {},", fmt_ols(&p3.matched_cold16_logk_ols)).unwrap();
    writeln!(s, "    \"borel_velu5_equiv_ok\": {},", p3.borel_velu5_equiv_ok).unwrap();
    writeln!(s, "    \"borel_velu5_equiv_total\": {},", p3.borel_velu5_equiv_total).unwrap();
    writeln!(s, "    \"borel_velu5_j_match_count\": {},", p3.borel_velu5_j_match_count).unwrap();
    writeln!(s, "    \"borel_pooled_samples\": {},", p3.borel_pooled_samples).unwrap();
    writeln!(s, "    \"borel_pooled_auc_parity\": {:.6},", p3.borel_pooled_auc_parity).unwrap();
    writeln!(s, "    \"borel_pooled_auc_msb\": {:.6},", p3.borel_pooled_auc_msb).unwrap();
    writeln!(s, "    \"borel_pooled_mi_raw_bits\": {:.6},", p3.borel_pooled_mi_raw_bits).unwrap();
    writeln!(s, "    \"borel_pooled_mi_bc_bits\": {:.6}", p3.borel_pooled_mi_bc_bits).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel3_cold_records\": [").unwrap();
    for (i, c) in p3.cold_curves.iter().enumerate() {
        let comma = if i + 1 < p3.cold_curves.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"index\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"group_order\": {}, \"cofactor\": {}, \"n\": {}, \"n2_not_div_order\": {}, \"k_embed\": {}, \"k_over_n\": {:.6}, \"self_pairing_checked\": {}, \"self_pairing_eq1\": {}}}{}",
            c.index, c.bits, c.curve.p, c.curve.a, c.curve.b, c.group_order, c.cofactor, c.n, c.n2_not_div_order,
            c.k_embed, c.k_over_n, c.self_pairing_checked, c.self_pairing_eq1, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel3_borel_11a1_records\": [").unwrap();
    for (i, r) in p3.borel_audit_records.iter().enumerate() {
        let comma = if i + 1 < p3.borel_audit_records.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"index\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"k_embed\": {}, \"k_over_n\": {:.6}, \"velu5_equiv_ok\": {}, \"velu5_equiv_total\": {}, \"velu5_j_match_11a2\": {}, \"samples\": {}, \"auc_parity\": {:.6}, \"mi_raw_bits\": {:.6}, \"mi_bc_bits\": {:.6}}}{}",
            r.index, r.bits, r.p, r.n, r.k_embed, r.k_over_n, r.velu5_equiv_ok, r.velu5_equiv_total,
            r.velu5_j_match_11a2, r.samples, r.auc_parity, r.mi_raw_bits, r.mi_bc_bits, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 4
    writeln!(s, "  \"panel4_summary\": {{").unwrap();
    writeln!(s, "    \"cold_random_verified\": {},", p4.cold_random_verified).unwrap();
    writeln!(s, "    \"cold_random_total\": {},", p4.cold_random_total).unwrap();
    writeln!(s, "    \"cold_random_mean_s\": {:.6},", p4.cold_random_mean_s).unwrap();
    writeln!(s, "    \"cold_random_walk_ols\": {},", fmt_ols(&p4.cold_random_walk_ols)).unwrap();
    writeln!(s, "    \"cold_random_group_ols\": {},", fmt_ols(&p4.cold_random_group_ols)).unwrap();
    writeln!(s, "    \"borel_11a1_verified\": {},", p4.borel_11a1_verified).unwrap();
    writeln!(s, "    \"borel_11a1_total\": {},", p4.borel_11a1_total).unwrap();
    writeln!(s, "    \"borel_11a1_mean_s\": {:.6},", p4.borel_11a1_mean_s).unwrap();
    writeln!(s, "    \"borel_11a1_walk_ols\": {},", fmt_ols(&p4.borel_11a1_walk_ols)).unwrap();
    writeln!(s, "    \"borel_11a1_group_ols\": {},", fmt_ols(&p4.borel_11a1_group_ols)).unwrap();
    writeln!(s, "    \"surj_37a1_verified\": {},", p4.surj_37a1_verified).unwrap();
    writeln!(s, "    \"surj_37a1_total\": {},", p4.surj_37a1_total).unwrap();
    writeln!(s, "    \"surj_37a1_mean_s\": {:.6},", p4.surj_37a1_mean_s).unwrap();
    writeln!(s, "    \"surj_37a1_walk_ols\": {},", fmt_ols(&p4.surj_37a1_walk_ols)).unwrap();
    writeln!(s, "    \"surj_37a1_group_ols\": {},", fmt_ols(&p4.surj_37a1_group_ols)).unwrap();
    writeln!(s, "    \"ratio_11a1_vs_37a1_s\": {:.6},", p4.ratio_11a1_vs_37a1_s).unwrap();
    writeln!(s, "    \"welch_z_11a1_vs_37a1\": {:.4},", p4.welch_z_11a1_vs_37a1).unwrap();
    writeln!(s, "    \"ratio_11a1_vs_cold_s\": {:.6},", p4.ratio_11a1_vs_cold_s).unwrap();
    writeln!(s, "    \"welch_z_11a1_vs_cold\": {:.4},", p4.welch_z_11a1_vs_cold).unwrap();
    writeln!(s, "    \"fpk_floor_curves_total\": {},", p4.fpk_floor_curves_total).unwrap();
    writeln!(s, "    \"fpk_floor_worse_than_rho_count\": {},", p4.fpk_floor_worse_than_rho_count).unwrap();
    writeln!(s, "    \"fpk_single_mul_ols\": {},", fmt_ols(&p4.fpk_single_mul_ols)).unwrap();
    writeln!(s, "    \"fpk_miller_floor_ols\": {},", fmt_ols(&p4.fpk_miller_floor_ols)).unwrap();
    writeln!(s, "    \"fpk_median_floor_over_sqrt_n\": {:.4}", p4.fpk_median_floor_over_sqrt_n).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel4_cold_random_rows\": [").unwrap();
    for (i, r) in p4.cold_random_rows.iter().enumerate() {
        let comma = if i + 1 < p4.cold_random_rows.len() { "," } else { "" };
        writeln!(s, "    {}{}", fmt_p4_row(r), comma).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel4_borel_11a1_rows\": [").unwrap();
    for (i, r) in p4.borel_11a1_rows.iter().enumerate() {
        let comma = if i + 1 < p4.borel_11a1_rows.len() { "," } else { "" };
        writeln!(s, "    {}{}", fmt_p4_row(r), comma).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel4_surj_37a1_rows\": [").unwrap();
    for (i, r) in p4.surj_37a1_rows.iter().enumerate() {
        let comma = if i + 1 < p4.surj_37a1_rows.len() { "," } else { "" };
        writeln!(s, "    {}{}", fmt_p4_row(r), comma).unwrap();
    }
    writeln!(s, "  ]").unwrap();
    writeln!(s, "}}").unwrap();
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t0 = Instant::now();
    let cfg = load_config(Path::new(&seeds_path));

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let p4 = run_panel4(&cfg, &p3);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = render_results_json(&p1, &p2, &p3, &p4, wall_s);
    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(out_p, json).expect("write results.json");

    eprintln!(
        "Wave 86A complete in {:.3}s: P2 MOV slope={:.4} vs Rho={:.4}; P3 cold k/N med={:.4}, logk slope={:.4}, self-pair={}/{}; P3 11a1 AUC={:.5} MI_bc={:.6}; P4 Welch Z(11a1 vs 37a1)={:+.3}, Z(11a1 vs cold)={:+.3}",
        wall_s,
        p2.mov_ops_ols.slope,
        p2.rho_walk_ops_ols.slope,
        p3.cold_median_k_over_n,
        p3.cold_logk_vs_logn_ols.slope,
        p3.self_pairing_trivial_ok,
        p3.self_pairing_total,
        p3.borel_pooled_auc_parity,
        p3.borel_pooled_mi_bc_bits,
        p4.welch_z_11a1_vs_37a1,
        p4.welch_z_11a1_vs_cold,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp2::{CurveFp, Fp2, GlobalCurveQ, PointFp, VeluIsogeny};
    use crate::panels::enumerate_gl2;
    use crate::rng::{is_prime_u64, mult_order_mod_prime, SplitMix64};
    use crate::solvers::{mov_weil_zi_ic_solve, pollard_rho_w16_neg};

    #[test]
    fn test_gl2_exact_enumeration() {
        let g5 = enumerate_gl2(5);
        assert_eq!(g5.group_order, 480);
        assert_eq!(g5.split_count, 180);
        assert_eq!(g5.nonsplit_count, 200);
        assert_eq!(g5.ramified_count, 100);
        assert_eq!(g5.trace_zero_count, 100);

        let g7 = enumerate_gl2(7);
        assert_eq!(g7.group_order, 2016);
        assert_eq!(g7.split_count, 840);
        assert_eq!(g7.nonsplit_count, 882);
        assert_eq!(g7.ramified_count, 294);
        assert_eq!(g7.trace_zero_count, 294);
    }

    #[test]
    fn test_11a1_borel_and_velu5() {
        let g11a1 = GlobalCurveQ {
            label: "11a1",
            role: "borel",
            a1: 0,
            a2: -1,
            a3: 1,
            a4: -10,
            a6: -20,
            conductor: 11,
        };
        let g11a2 = GlobalCurveQ {
            label: "11a2",
            role: "codomain",
            a1: 0,
            a2: -1,
            a3: 1,
            a4: -7820,
            a6: -263580,
            conductor: 11,
        };
        // p = 107: good prime != 11 with 5 || #E(F_107)
        let p = 107u64;
        let ap = g11a1.frobenius_trace_small_p(p);
        assert_eq!((p as i64 + 1 - ap) % 5, 0);
        let c = g11a1.reduce_short_weierstrass(p);
        let ord = c.count_points_exact();
        assert_eq!(ord, (p as i64 + 1 - ap) as u64);
        assert_eq!(ord % 5, 0);
        assert_ne!(ord % 25, 0);
        let n = ord / 5;
        let mut rng = SplitMix64::new(42);
        let mut t5 = PointFp::Inf;
        for _ in 0..100 {
            let pt = c.random_point(&mut rng);
            let cand = c.mul(pt, n);
            if !matches!(cand, PointFp::Inf) && matches!(c.mul(cand, 5), PointFp::Inf) {
                t5 = cand;
                break;
            }
        }
        assert!(!matches!(t5, PointFp::Inf));
        let phi = VeluIsogeny::from_kernel(c, t5, 5);
        assert_eq!(phi.codomain.j_invariant(), g11a2.reduce_short_weierstrass(p).j_invariant());
        let p1 = c.random_point(&mut rng);
        let p2 = c.random_point(&mut rng);
        assert_eq!(phi.eval(c.add(p1, p2)), phi.codomain.add(phi.eval(p1), phi.eval(p2)));
    }

    #[test]
    fn test_weil_pairing_k2_and_mov_solve() {
        // p = 4 * 1009 - 1 = 4035 (not prime); try p = 12 * 1009 - 1 = 12107 (prime! 12107 % 4 == 3)
        let n = 1009u64;
        assert!(is_prime_u64(n));
        let p = 12 * n - 1;
        assert!(is_prime_u64(p) && p % 4 == 3);
        assert_eq!(mult_order_mod_prime(p, n), 2);
        let curve = CurveFp::new(p, 1, 0);
        let mut rng = SplitMix64::new(12345);
        let g = loop {
            let pt = curve.random_point(&mut rng);
            let cand = curve.mul(pt, 12);
            if !matches!(cand, PointFp::Inf) && matches!(curve.mul(cand, n), PointFp::Inf) {
                break cand;
            }
        };
        let g2 = curve.lift_fp2(g);
        let p2 = curve.distortion_iota(g);
        assert!(curve.is_on_curve_fp2(p2));
        assert_eq!(curve.frob_fp2(g2), g2);
        assert_eq!(curve.frob_fp2(p2), curve.neg_fp2(p2));

        let (e_base, _) = curve.weil_pairing_fp2_unshifted(n, g2, p2).unwrap();
        let (e_sh, _) = curve.weil_pairing_fp2(n, g2, p2, &mut rng);
        assert_eq!(e_base, e_sh);
        assert_ne!(e_base, Fp2::ONE);
        assert_eq!(e_base.pow(n, p), Fp2::ONE);

        // Alternating and bilinearity
        let (e_self, _) = curve.weil_pairing_fp2(n, g2, g2, &mut rng);
        assert_eq!(e_self, Fp2::ONE);
        let a = 137u64;
        let b = 419u64;
        let (e_ab, _) = curve
            .weil_pairing_fp2_unshifted(n, curve.mul_fp2(g2, a), curve.mul_fp2(p2, b))
            .unwrap();
        assert_eq!(e_ab, e_base.pow((a * b) % n, p));

        // Direct F_p self-pairing == 1
        let q = curve.mul(g, 333);
        assert_eq!(curve.weil_pairing_fp(n, g, q, &mut rng), 1);

        // Live MOV solve & matched Pollard rho
        let mov = mov_weil_zi_ic_solve(&curve, g, q, p2, n, 777);
        assert!(mov.verified && mov.k_recovered == 333);
        let rho = pollard_rho_w16_neg(&curve, g, q, n, 888);
        assert!(rho.verified && rho.k_recovered == 333);
    }

    #[test]
    fn test_bsgs_point_count_exact() {
        // Cross-check BSGS against exact Legendre sum on a prime > 10000
        let p = 10007u64;
        let curve = CurveFp::new(p, 7, 19);
        let bsgs = curve.count_points_exact();
        let mut leg_sum = 0i64;
        for x in 0..p {
            leg_sum += i64::from(rng::legendre_u64(curve.rhs(x), p));
        }
        let exact = (i128::from(p) + 1 + i128::from(leg_sum)) as u64;
        assert_eq!(bsgs, exact);
    }
}
