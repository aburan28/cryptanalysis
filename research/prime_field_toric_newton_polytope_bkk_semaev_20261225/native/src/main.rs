#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_toric_bkk_semaev::ecdlp::{
    EcdlpSolveResult, solve_cold_neg1_rho_w16, solve_fp3_weil_control, solve_s3_fp_ic,
};
use prime_toric_bkk_semaev::fp::{EcFp3, generate_prime_order_curve};
use prime_toric_bkk_semaev::semaev::{
    run_bkk_sharpness_audit, run_polytope_census_and_fb_scaling, weil_descent_s3_fp3_polytopes,
};
use prime_toric_bkk_semaev::toric_solver::run_positive_control_a;
use prime_toric_bkk_semaev::{SplitMix64, ols_slope};

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn parse_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest[lb..].find(']').unwrap() + lb;
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim().parse::<u64>().unwrap())
        .collect()
}

fn summarize_method(solves: &[EcdlpSolveResult]) -> (usize, usize, f64, f64, f64, f64) {
    let total = solves.len();
    let verified = solves.iter().filter(|s| s.verified).count();
    let xs: Vec<f64> = solves.iter().map(|s| s.bits).collect();
    let ys_calls: Vec<f64> = solves
        .iter()
        .map(|s| (s.calls_or_steps.max(1) as f64).log2())
        .collect();
    let ys_fmuls: Vec<f64> = solves
        .iter()
        .map(|s| (s.fmuls.max(1) as f64).log2())
        .collect();
    let ys_wall: Vec<f64> = solves
        .iter()
        .map(|s| (s.wall_ns.max(1) as f64).log2())
        .collect();
    let (slope_calls, _) = ols_slope(&xs, &ys_calls);
    let (slope_fmuls, _) = ols_slope(&xs, &ys_fmuls);
    let (slope_wall, _) = ols_slope(&xs, &ys_wall);
    let mean_fmuls_max_bit = {
        let max_b = solves
            .iter()
            .map(|s| s.bits.round() as u32)
            .max()
            .unwrap_or(0);
        let top: Vec<f64> = solves
            .iter()
            .filter(|s| (s.bits.round() as u32) == max_b)
            .map(|s| s.fmuls as f64)
            .collect();
        if top.is_empty() {
            0.0
        } else {
            top.iter().sum::<f64>() / (top.len() as f64)
        }
    };
    (
        total,
        verified,
        slope_calls,
        slope_fmuls,
        slope_wall,
        mean_fmuls_max_bit,
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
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
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_total = Instant::now();
    let seeds_json = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    // Parse streams & parameters from immutable SEEDS.json
    let seed_p1 = parse_u64_field(&seeds_json, "panel1_toric_controls");
    let seed_p2_curves = parse_u64_field(&seeds_json, "panel2_fp3_weil_curves");
    let seed_p2_targets = parse_u64_field(&seeds_json, "panel2_fp3_weil_targets");
    let seed_p3_sharp_curves = parse_u64_field(&seeds_json, "panel3_bkk_sharpness_curves");
    let seed_p3_sharp_trials = parse_u64_field(&seeds_json, "panel3_bkk_sharpness_trials");
    let seed_p3_e2e_curves = parse_u64_field(&seeds_json, "panel3_e2e_curves");
    let seed_p3_e2e_targets = parse_u64_field(&seeds_json, "panel3_e2e_targets");
    let seed_p3_rho = parse_u64_field(&seeds_json, "panel3_rho_walks");
    let seed_p3_ic = parse_u64_field(&seeds_json, "panel3_ic_trials");

    let p1_primes = parse_u64_array(&seeds_json, "primes");
    let p1_instances = parse_u64_field(&seeds_json, "instances_per_family") as usize;
    let p2_mv_primes = parse_u64_array(&seeds_json, "mv_audit_primes");
    let p2_weil_primes = parse_u64_array(&seeds_json, "weil_ecdlp_primes");
    let p2_weil_targets = parse_u64_field(&seeds_json, "weil_targets_per_prime") as usize;
    let fb_sizes = parse_u64_array(&seeds_json, "fb_sizes");
    let sharp_bits: Vec<u32> = parse_u64_array(&seeds_json, "sharpness_bit_lengths")
        .into_iter()
        .map(|b| b as u32)
        .collect();
    let sharp_curves_per_bit = parse_u64_field(&seeds_json, "sharpness_curves_per_bit") as usize;
    let sharp_trials_per_curve =
        parse_u64_field(&seeds_json, "sharpness_trials_per_curve") as usize;
    let sharp_fb_size = parse_u64_field(&seeds_json, "sharpness_fb_size") as usize;
    let e2e_bits: Vec<u32> = parse_u64_array(&seeds_json, "e2e_bit_lengths")
        .into_iter()
        .map(|b| b as u32)
        .collect();
    let e2e_curves_per_bit = parse_u64_field(&seeds_json, "e2e_curves_per_bit") as usize;
    let rho_targets_per_curve = parse_u64_field(&seeds_json, "rho_targets_per_curve") as usize;
    let ic_targets_per_curve = parse_u64_field(&seeds_json, "ic_targets_per_curve") as usize;

    // -------------------------------------------------------------------------
    // Panel 1: Live Positive Control A (Exact 2D/3D Hull, MV, Sparse Toric Resultant)
    // -------------------------------------------------------------------------
    let mut rng_p1 = SplitMix64::new(seed_p1);
    let p1_families = run_positive_control_a(&p1_primes, p1_instances, &mut rng_p1);

    // -------------------------------------------------------------------------
    // Panel 2: Live Positive Control B (F_{p^3} Weil-Descent O(1) MV & Sub-Rho Solves)
    // -------------------------------------------------------------------------
    let mut rng_p2_curves = SplitMix64::new(seed_p2_curves);
    let mut rng_p2_targets = SplitMix64::new(seed_p2_targets);
    let mut weil_mv_rows = Vec::new();
    for &p in &p2_mv_primes {
        let (r1, r2) = weil_descent_s3_fp3_polytopes(p, &mut rng_p2_curves);
        weil_mv_rows.push(r1);
        weil_mv_rows.push(r2);
    }

    let mut weil_solves: Vec<EcdlpSolveResult> = Vec::new();
    for &p in &p2_weil_primes {
        let c3 = EcFp3::generate_prime_order(p, &mut rng_p2_curves);
        let g3 = c3.generator();
        for _ in 0..p2_weil_targets {
            let k = 1 + rng_p2_targets.next_range(c3.order - 1);
            let q3 = c3.mul(g3, k);
            weil_solves.push(solve_fp3_weil_control(&c3, g3, q3, &mut rng_p2_targets));
        }
    }

    // -------------------------------------------------------------------------
    // Panel 3A: Exact Newt(S_3) / Newt(S_4) Geometry Census & Factor-Base MV Scaling
    // -------------------------------------------------------------------------
    let (census, fb_mv_rows) = run_polytope_census_and_fb_scaling(&fb_sizes);

    // -------------------------------------------------------------------------
    // Panel 3B: BKK Sharpness & Face-System Non-Degeneracy Audit (9,600 cold instances)
    // -------------------------------------------------------------------------
    let mut rng_sharp_c = SplitMix64::new(seed_p3_sharp_curves);
    let mut rng_sharp_t = SplitMix64::new(seed_p3_sharp_trials);
    let sharpness = run_bkk_sharpness_audit(
        &sharp_bits,
        sharp_curves_per_bit,
        sharp_trials_per_curve,
        sharp_fb_size,
        &mut rng_sharp_c,
        &mut rng_sharp_t,
    );

    // -------------------------------------------------------------------------
    // Panel 3C: End-to-End Live ECDLP Benchmarks (12b..18b, 100% verified)
    // -------------------------------------------------------------------------
    let mut rng_e2e_c = SplitMix64::new(seed_p3_e2e_curves);
    let mut rng_e2e_t = SplitMix64::new(seed_p3_e2e_targets);
    let mut rng_rho = SplitMix64::new(seed_p3_rho);
    let mut rng_ic = SplitMix64::new(seed_p3_ic);

    let mut rho_solves: Vec<EcdlpSolveResult> = Vec::new();
    let mut toric_ic_solves: Vec<EcdlpSolveResult> = Vec::new();
    let mut dense_ic_solves: Vec<EcdlpSolveResult> = Vec::new();

    for &bits in &e2e_bits {
        for _ in 0..e2e_curves_per_bit {
            let curve = generate_prime_order_curve(bits, &mut rng_e2e_c);
            let g = curve.generator();
            for t_idx in 0..rho_targets_per_curve {
                let k = 1 + rng_e2e_t.next_range(curve.order - 1);
                let q = curve.mul(g, k);
                rho_solves.push(solve_cold_neg1_rho_w16(&curve, g, q, &mut rng_rho));
                if t_idx < ic_targets_per_curve {
                    toric_ic_solves.push(solve_s3_fp_ic(&curve, g, q, false, &mut rng_ic));
                    dense_ic_solves.push(solve_s3_fp_ic(&curve, g, q, true, &mut rng_ic));
                }
            }
        }
    }

    let (rho_tot, rho_ver, rho_sc, rho_sf, rho_sw, rho_top_fmuls) = summarize_method(&rho_solves);
    let (tic_tot, tic_ver, tic_sc, tic_sf, tic_sw, tic_top_fmuls) =
        summarize_method(&toric_ic_solves);
    let (dic_tot, dic_ver, dic_sc, dic_sf, dic_sw, dic_top_fmuls) =
        summarize_method(&dense_ic_solves);
    let (wl_tot, wl_ver, wl_sc, wl_sf, wl_sw, wl_top_fmuls) = summarize_method(&weil_solves);

    struct BitSummary {
        rho_fmuls: f64,
        rho_wall_ns: f64,
        toric_fmuls: f64,
        toric_wall_ns: f64,
        dense_fmuls: f64,
        dense_wall_ns: f64,
        toric_dim: usize,
        dense_dim: usize,
    }
    let mut by_bit: BTreeMap<u32, BitSummary> = BTreeMap::new();
    for &b in &e2e_bits {
        let avg = |v: &[EcdlpSolveResult], f: fn(&EcdlpSolveResult) -> f64| -> f64 {
            let sub: Vec<f64> = v
                .iter()
                .filter(|s| (s.bits.round() as u32) == b)
                .map(f)
                .collect();
            if sub.is_empty() {
                0.0
            } else {
                sub.iter().sum::<f64>() / (sub.len() as f64)
            }
        };
        let t_dim = toric_ic_solves
            .iter()
            .find(|s| (s.bits.round() as u32) == b)
            .map(|s| s.matrix_dim)
            .unwrap_or(0);
        let d_dim = dense_ic_solves
            .iter()
            .find(|s| (s.bits.round() as u32) == b)
            .map(|s| s.matrix_dim)
            .unwrap_or(0);
        by_bit.insert(
            b,
            BitSummary {
                rho_fmuls: avg(&rho_solves, |s| s.fmuls as f64),
                rho_wall_ns: avg(&rho_solves, |s| s.wall_ns as f64),
                toric_fmuls: avg(&toric_ic_solves, |s| s.fmuls as f64),
                toric_wall_ns: avg(&toric_ic_solves, |s| s.wall_ns as f64),
                dense_fmuls: avg(&dense_ic_solves, |s| s.fmuls as f64),
                dense_wall_ns: avg(&dense_ic_solves, |s| s.wall_ns as f64),
                toric_dim: t_dim,
                dense_dim: d_dim,
            },
        );
    }

    let wall_s = t_total.elapsed().as_secs_f64();

    // Serialize deterministic JSON output
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225\",\n");
    j.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Panel 1
    j.push_str("  \"panel1_positive_control_a\": [\n");
    for (idx, f) in p1_families.iter().enumerate() {
        let comma = if idx + 1 < p1_families.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"name\": \"{}\", \"dim\": {}, \"bezout\": {}, \"mixed_volume\": {}, \"bkk_compression\": {:.4}, \"instances\": {}, \"planted_recovered\": {}, \"max_roots_seen\": {}, \"bkk_bound_violations\": {}, \"toric_rows\": {}, \"toric_cols\": {}, \"dense_rows\": {}, \"dense_cols\": {}, \"matrix_cell_ratio\": {:.4}, \"mean_toric_fmuls\": {:.2}, \"mean_dense_fmuls\": {:.2}, \"fmul_speedup\": {:.4}}}{comma}\n",
            f.name,
            f.dim,
            f.bezout,
            f.mixed_volume,
            f.bkk_compression,
            f.instances,
            f.planted_recovered,
            f.max_roots_seen,
            f.bkk_bound_violations,
            f.toric_rows,
            f.toric_cols,
            f.dense_rows,
            f.dense_cols,
            f.matrix_cell_ratio,
            f.mean_toric_fmuls,
            f.mean_dense_fmuls,
            f.fmul_speedup
        ));
    }
    j.push_str("  ],\n");

    // Panel 2
    j.push_str("  \"panel2_fp3_weil_mv_audit\": [\n");
    for (idx, r) in weil_mv_rows.iter().enumerate() {
        let comma = if idx + 1 < weil_mv_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"mode\": \"{}\", \"monomial_counts\": [{}, {}, {}], \"total_degrees\": [{}, {}, {}], \"bezout\": {}, \"mixed_volume\": {}, \"bkk_compression\": {:.4}}}{comma}\n",
            r.p,
            r.mode,
            r.monomial_counts[0],
            r.monomial_counts[1],
            r.monomial_counts[2],
            r.total_degrees[0],
            r.total_degrees[1],
            r.total_degrees[2],
            r.bezout,
            r.mixed_volume,
            r.bkk_compression
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_fp3_weil_ecdlp\": [\n");
    for (idx, s) in weil_solves.iter().enumerate() {
        let comma = if idx + 1 < weil_solves.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"group_order\": {}, \"bits\": {:.4}, \"fb_size\": {}, \"calls\": {}, \"fmuls\": {}, \"wall_ns\": {}, \"verified\": {}}}{comma}\n",
            s.field_p, s.group_order, s.bits, s.fb_size, s.calls_or_steps, s.fmuls, s.wall_ns, s.verified
        ));
    }
    j.push_str("  ],\n");

    // Panel 3A: Census & Factor-Base MV
    j.push_str("  \"panel3a_polytope_census\": [\n");
    for (idx, c) in census.iter().enumerate() {
        let comma = if idx + 1 < census.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_family\": \"{}\", \"poly_name\": \"{}\", \"dim\": {}, \"monomials\": {}, \"extreme_vertices\": {}, \"total_degree\": {}, \"normalized_vol\": {}, \"dense_simplex_vol\": {}, \"cube_vol\": {}, \"ratio_vs_dense\": {:.4}, \"corner_max_present\": {}}}{comma}\n",
            c.curve_family,
            c.poly_name,
            c.dim,
            c.monomials,
            c.extreme_vertices,
            c.total_degree,
            c.normalized_vol,
            c.dense_simplex_vol,
            c.cube_vol,
            c.ratio_vs_dense,
            c.corner_max_present
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel3a_fb_mv_scaling\": [\n");
    for (idx, r) in fb_mv_rows.iter().enumerate() {
        let comma = if idx + 1 < fb_mv_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_family\": \"{}\", \"fb_size\": {}, \"mv2_s3_slice\": {}, \"bez2_s3_slice\": {}, \"mv3_s3\": {}, \"bez3_s3\": {}, \"mv3_s4_slice\": {}, \"bez3_s4_slice\": {}}}{comma}\n",
            r.curve_family,
            r.fb_size,
            r.mv2_s3_slice,
            r.bez2_s3_slice,
            r.mv3_s3,
            r.bez3_s3,
            r.mv3_s4_slice,
            r.bez3_s4_slice
        ));
    }
    j.push_str("  ],\n");

    // Panel 3B: BKK Sharpness
    j.push_str(&format!(
        "  \"panel3b_bkk_sharpness\": {{\"total_curves\": {}, \"total_cold_instances\": {}, \"fb_size\": {}, \"mv_per_instance\": {}, \"cold_exact_bkk_sharp_count\": {}, \"cold_exact_bkk_sharp_rate\": {:.6}, \"cold_face_inf_drops\": {}, \"cold_face_zero_drops\": {}, \"null_exact_bkk_sharp_count\": {}, \"null_exact_bkk_sharp_rate\": {:.6}, \"cold_mean_fp_torus_ratio\": {:.6}, \"cold_std_fp_torus_ratio\": {:.6}, \"null_mean_fp_torus_ratio\": {:.6}, \"null_std_fp_torus_ratio\": {:.6}, \"welch_z_fp_torus_ratio\": {:.4}, \"max_roots_exceeding_mv\": {}}},\n",
        sharpness.total_curves,
        sharpness.total_cold_instances,
        sharpness.fb_size,
        sharpness.mv_per_instance,
        sharpness.cold_exact_bkk_sharp_count,
        sharpness.cold_exact_bkk_sharp_rate,
        sharpness.cold_face_inf_drops,
        sharpness.cold_face_zero_drops,
        sharpness.null_exact_bkk_sharp_count,
        sharpness.null_exact_bkk_sharp_rate,
        sharpness.cold_mean_fp_torus_ratio,
        sharpness.cold_std_fp_torus_ratio,
        sharpness.null_mean_fp_torus_ratio,
        sharpness.null_std_fp_torus_ratio,
        sharpness.welch_z_fp_torus_ratio,
        sharpness.max_roots_exceeding_mv
    ));

    // Panel 3C: E2E Benchmarks
    j.push_str("  \"panel3c_e2e_summary\": {\n");
    j.push_str(&format!(
        "    \"cold_neg1_rho_w16\": {{\"total\": {rho_tot}, \"verified\": {rho_ver}, \"slope_calls\": {rho_sc:.4}, \"slope_fmuls\": {rho_sf:.4}, \"slope_wall\": {rho_sw:.4}, \"mean_fmuls_max_bit\": {rho_top_fmuls:.1}}},\n"
    ));
    j.push_str(&format!(
        "    \"toric_bkk_s3_fp_ic\": {{\"total\": {tic_tot}, \"verified\": {tic_ver}, \"slope_calls\": {tic_sc:.4}, \"slope_fmuls\": {tic_sf:.4}, \"slope_wall\": {tic_sw:.4}, \"mean_fmuls_max_bit\": {tic_top_fmuls:.1}}},\n"
    ));
    j.push_str(&format!(
        "    \"dense_bezout_s3_fp_ic\": {{\"total\": {dic_tot}, \"verified\": {dic_ver}, \"slope_calls\": {dic_sc:.4}, \"slope_fmuls\": {dic_sf:.4}, \"slope_wall\": {dic_sw:.4}, \"mean_fmuls_max_bit\": {dic_top_fmuls:.1}}},\n"
    ));
    j.push_str(&format!(
        "    \"toric_bkk_fp3_weil_control\": {{\"total\": {wl_tot}, \"verified\": {wl_ver}, \"slope_calls\": {wl_sc:.4}, \"slope_fmuls\": {wl_sf:.4}, \"slope_wall\": {wl_sw:.4}, \"mean_fmuls_max_bit\": {wl_top_fmuls:.1}}},\n"
    ));
    j.push_str(&format!(
        "    \"total_solves\": {}, \"total_verified\": {}, \"toric_vs_dense_18b_fmul_ratio\": {:.4}, \"toric_vs_rho_18b_fmul_ratio\": {:.4}\n",
        rho_tot + tic_tot + dic_tot + wl_tot,
        rho_ver + tic_ver + dic_ver + wl_ver,
        dic_top_fmuls / tic_top_fmuls.max(1.0),
        tic_top_fmuls / rho_top_fmuls.max(1.0)
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel3c_e2e_by_bit\": [\n");
    for (idx, (&b, bs)) in by_bit.iter().enumerate() {
        let comma = if idx + 1 < by_bit.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {b}, \"rho_fmuls\": {:.1}, \"rho_wall_ns\": {:.1}, \"toric_ic_fmuls\": {:.1}, \"toric_ic_wall_ns\": {:.1}, \"dense_ic_fmuls\": {:.1}, \"dense_ic_wall_ns\": {:.1}, \"toric_mat_dim\": {}, \"dense_mat_dim\": {}, \"dense_over_toric_fmul\": {:.4}, \"toric_over_rho_fmul\": {:.4}}}{comma}\n",
            bs.rho_fmuls,
            bs.rho_wall_ns,
            bs.toric_fmuls,
            bs.toric_wall_ns,
            bs.dense_fmuls,
            bs.dense_wall_ns,
            bs.toric_dim,
            bs.dense_dim,
            bs.dense_fmuls / bs.toric_fmuls.max(1.0),
            bs.toric_fmuls / bs.rho_fmuls.max(1.0)
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, j).expect("failed to write results.json");
    eprintln!("prime_toric_bkk_semaev completed in {wall_s:.3} s -> {out_path}");
}
