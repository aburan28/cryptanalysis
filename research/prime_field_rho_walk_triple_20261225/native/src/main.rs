#![forbid(unsafe_code)]

mod ec;
mod fp;
mod panel1;
mod panel2;
mod panel3;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{find_generic_prime_curve, find_glv4_curve, find_glv6_curve, Curve};

fn parse_u64_field(json: &str, key: &str, default_val: u64) -> u64 {
    let needle = format!("\"{key}\"");
    if let Some(pos) = json.find(&needle) {
        let rest = &json[pos + needle.len()..];
        if let Some(colon) = rest.find(':') {
            let after = rest[colon + 1..].trim_start();
            let digits: String = after
                .chars()
                .take_while(|c| c.is_ascii_digit())
                .collect();
            if let Ok(v) = digits.parse::<u64>() {
                return v;
            }
        }
    }
    default_val
}

fn section<'a>(json: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    if let Some(pos) = json.find(&needle) {
        &json[pos..]
    } else {
        json
    }
}

#[allow(clippy::too_many_arguments)]
fn write_measurements_json(
    out_path: &Path,
    wall_s: f64,
    generic_curves: &[Curve],
    glv4_curves: &[Curve],
    glv6_curves: &[Curve],
    p1: &panel1::Panel1Output,
    p2: &panel2::Panel2Output,
    p3: &panel3::Panel3Output,
) {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"PRIME-RHO-WALK-TRIPLE-20261225\",\n");
    s.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Verdict computation from frozen decision rules.
    let p1_ok = p1.total_solves == p1.total_verified && p1.all_batched_lose;
    let p2_ok = p2.aa_determinism_bit_exact
        && p2.aa_ops_per_step_rel_diff <= 0.02
        && p2.shared_index_zero_inter_walk
        && p2.shared_index_diff_invariant_100pct
        && p2.no_arm_breaks_one_add_floor
        && p2.epoch_rotation_penalized_vs_fixed_neg;
    let p3_slopes_ok = p3
        .ols_fits
        .iter()
        .all(|f| (0.46..=0.54).contains(&f.slope_steps));
    let p3_ok = p3.total_trap_starts >= 100_000
        && p3.escape_full_max_short_trap_rate < 0.001
        && p3.escape_full_max_overhead_pct < 2.0
        && p3.e2e_total_solves >= 1000
        && p3.e2e_total_solves == p3.e2e_total_verified
        && p3_slopes_ok;
    let verdict = if p1_ok && p2_ok && p3_ok {
        "TRIPLE_LEADS_RESOLVED_CONSTANT_FACTORS_ONLY"
    } else {
        "INCONCLUSIVE_OR_UNEXPECTED"
    };

    s.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    s.push_str("  \"controls\": {\n");
    s.push_str(&format!("    \"panel1_ok\": {p1_ok},\n"));
    s.push_str(&format!("    \"panel2_ok\": {p2_ok},\n"));
    s.push_str(&format!("    \"panel3_ok\": {p3_ok},\n"));
    s.push_str(&format!(
        "    \"panel1_all_batched_lose\": {},\n",
        p1.all_batched_lose
    ));
    s.push_str(&format!(
        "    \"panel2_aa_bit_exact\": {},\n",
        p2.aa_determinism_bit_exact
    ));
    s.push_str(&format!(
        "    \"panel2_aa_ops_per_step_rel_diff\": {:.6},\n",
        p2.aa_ops_per_step_rel_diff
    ));
    s.push_str(&format!(
        "    \"panel2_shared_index_zero_inter_walk\": {},\n",
        p2.shared_index_zero_inter_walk
    ));
    s.push_str(&format!(
        "    \"panel2_shared_index_diff_invariant_100pct\": {},\n",
        p2.shared_index_diff_invariant_100pct
    ));
    s.push_str(&format!(
        "    \"panel2_no_arm_breaks_one_add_floor\": {},\n",
        p2.no_arm_breaks_one_add_floor
    ));
    s.push_str(&format!(
        "    \"panel2_epoch_rotation_penalized\": {},\n",
        p2.epoch_rotation_penalized_vs_fixed_neg
    ));
    s.push_str(&format!(
        "    \"panel3_total_trap_starts\": {},\n",
        p3.total_trap_starts
    ));
    s.push_str(&format!(
        "    \"panel3_escape_full_max_short_trap_rate\": {:.6},\n",
        p3.escape_full_max_short_trap_rate
    ));
    s.push_str(&format!(
        "    \"panel3_escape_full_max_trap_rate\": {:.6},\n",
        p3.escape_full_max_trap_rate
    ));
    s.push_str(&format!(
        "    \"panel3_escape_full_max_overhead_pct\": {:.4},\n",
        p3.escape_full_max_overhead_pct
    ));
    s.push_str(&format!(
        "    \"panel3_e2e_solves\": {},\n",
        p3.e2e_total_solves
    ));
    s.push_str(&format!(
        "    \"panel3_e2e_verified\": {},\n",
        p3.e2e_total_verified
    ));
    s.push_str(&format!("    \"panel3_ols_slopes_ok\": {p3_slopes_ok}\n"));
    s.push_str("  },\n");

    // Curves catalog
    s.push_str("  \"curves\": [\n");
    let all_curves: Vec<&Curve> = generic_curves
        .iter()
        .chain(glv4_curves.iter())
        .chain(glv6_curves.iter())
        .collect();
    for (i, c) in all_curves.iter().enumerate() {
        let comma = if i + 1 < all_curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\": \"{}\", \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"cofactor\": {}, \"aut_order\": {}}}{comma}\n",
            c.aut_kind.name(),
            c.bits,
            c.p,
            c.a,
            c.b,
            c.r,
            c.cofactor,
            c.aut_kind.order()
        ));
    }
    s.push_str("  ],\n");

    // Panel 1
    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"total_solves\": {},\n", p1.total_solves));
    s.push_str(&format!("    \"total_verified\": {},\n", p1.total_verified));
    s.push_str("    \"random_map_control\": [\n");
    for (i, r) in p1.random_map_control.iter().enumerate() {
        let comma = if i + 1 < p1.random_map_control.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"k\": {}, \"var_measured\": {:.5}, \"var_theory\": {:.5}, \"max_indegree\": {}, \"mean_steps\": {:.2}, \"step_ratio\": {:.5}, \"step_ratio_theory\": {:.5}, \"net_cand_work_ratio\": {:.5}, \"net_cand_work_theory\": {:.5}}}{comma}\n",
            r.k,
            r.var_indegree_measured,
            r.var_indegree_theory,
            r.max_indegree,
            r.mean_steps,
            r.step_ratio,
            r.step_ratio_theory,
            r.net_cand_work_ratio,
            r.net_cand_work_theory
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"ec_16b_census\": [\n");
    for (i, r) in p1.ec_16b_census.iter().enumerate() {
        let comma = if i + 1 < p1.ec_16b_census.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"variant\": \"{}\", \"k\": {}, \"shared_pm\": {}, \"n_points\": {}, \"var_measured\": {:.5}, \"var_theory\": {:.5}, \"max_indegree\": {}, \"pred_step_ratio\": {:.5}}}{comma}\n",
            r.variant,
            r.k,
            r.shared_pm,
            r.n_points,
            r.var_indegree_measured,
            r.var_indegree_theory,
            r.max_indegree,
            r.pred_step_ratio
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"solve_cells\": [\n");
    for (i, c) in p1.solve_cells.iter().enumerate() {
        let comma = if i + 1 < p1.solve_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"r\": {}, \"variant\": \"{}\", \"k\": {}, \"solves\": {}, \"verified\": {}, \"mean_steps\": {:.2}, \"c_const\": {:.5}, \"step_ratio_vs_k1\": {:.5}}}{comma}\n",
            c.bits,
            c.r,
            c.variant,
            c.k,
            c.solves,
            c.verified,
            c.mean_steps,
            c.c_const,
            c.step_ratio_vs_k1
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"pricing_rows\": [\n");
    for (i, r) in p1.pricing_rows.iter().enumerate() {
        let comma = if i + 1 < p1.pricing_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"variant\": \"{}\", \"k\": {}, \"shared_pm\": {}, \"batch_w\": {}, \"fmul_per_step\": {:.4}, \"fsqr_per_step\": {:.4}, \"finv_per_step\": {:.5}, \"ops30_per_step\": {:.4}, \"ns_per_step\": {:.3}, \"step_ratio_pooled\": {:.5}, \"net_ops30_ratio\": {:.5}, \"net_ns_ratio\": {:.5}}}{comma}\n",
            r.variant,
            r.k,
            r.shared_pm,
            r.batch_w,
            r.fmul_per_step,
            r.fsqr_per_step,
            r.finv_per_step,
            r.ops30_per_step,
            r.ns_per_step,
            r.step_ratio_pooled,
            r.net_ops30_ratio,
            r.net_ns_ratio
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 2
    s.push_str("  \"panel2\": {\n");
    s.push_str("    \"cells\": [\n");
    for (i, c) in p2.cells.iter().enumerate() {
        let comma = if i + 1 < p2.cells.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"r\": {}, \"arm\": \"{}\", \"instances\": {}, \"solved\": {}, \"verified\": {}, \"censored\": {}, \"mean_steps\": {:.2}, \"mean_ops30\": {:.2}, \"ec_adds_per_step\": {:.5}, \"ops30_ratio_vs_plain\": {:.5}, \"step_ratio_vs_plain\": {:.5}, \"same_tick_inter_walk_collisions\": {}, \"cross_tick_dp_collisions\": {}, \"intra_walk_collisions\": {}, \"diff_checks_total\": {}, \"diff_checks_passed\": {}}}{comma}\n",
            c.bits,
            c.r,
            c.arm,
            c.instances,
            c.solved,
            c.verified,
            c.censored,
            c.mean_steps,
            c.mean_ops30,
            c.ec_adds_per_step,
            c.ops30_ratio_vs_plain,
            c.step_ratio_vs_plain,
            c.same_tick_inter_walk_collisions,
            c.cross_tick_dp_collisions,
            c.intra_walk_collisions,
            c.diff_checks_total,
            c.diff_checks_passed
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3
    s.push_str("  \"panel3\": {\n");
    s.push_str("    \"trap_cells\": [\n");
    for (i, c) in p3.trap_cells.iter().enumerate() {
        let comma = if i + 1 < p3.trap_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"family\": \"{}\", \"aut_order\": {}, \"dp_bits\": {}, \"mode\": \"{}\", \"starts\": {}, \"dp_reached\": {}, \"trapped_total\": {}, \"trapped_2cycle\": {}, \"trapped_short_3_to_16\": {}, \"trapped_long_cap\": {}, \"short_trap_rate\": {:.6}, \"trap_rate\": {:.6}, \"total_steps\": {}, \"escape_steps\": {}, \"escape_overhead_pct\": {:.4}}}{comma}\n",
            c.bits,
            c.family,
            c.aut_order,
            c.dp_bits,
            c.mode,
            c.starts,
            c.dp_reached,
            c.trapped_total,
            c.trapped_2cycle,
            c.trapped_short_3_to_16,
            c.trapped_long_cap,
            c.short_trap_rate,
            c.trap_rate,
            c.total_steps,
            c.escape_steps,
            c.escape_overhead_pct
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"e2e_cells\": [\n");
    for (i, c) in p3.e2e_cells.iter().enumerate() {
        let comma = if i + 1 < p3.e2e_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"variant\": \"{}\", \"aut_order\": {}, \"r\": {}, \"solves\": {}, \"verified\": {}, \"mean_steps\": {:.2}, \"c_const\": {:.5}, \"mean_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"norm_step_ratio_vs_plain\": {:.5}, \"norm_wall_ratio_vs_plain\": {:.5}, \"escape_overhead_pct\": {:.4}}}{comma}\n",
            c.bits,
            c.variant,
            c.aut_order,
            c.r,
            c.solves,
            c.verified,
            c.mean_steps,
            c.c_const,
            c.mean_ops30,
            c.mean_wall_ns,
            c.norm_step_ratio_vs_plain,
            c.norm_wall_ratio_vs_plain,
            c.escape_overhead_pct
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"ols_fits\": [\n");
    for (i, f) in p3.ols_fits.iter().enumerate() {
        let comma = if i + 1 < p3.ols_fits.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"variant\": \"{}\", \"slope_steps\": {:.5}, \"intercept_steps\": {:.5}, \"mean_norm_step_ratio\": {:.5}, \"mean_norm_wall_ratio\": {:.5}, \"theoretical_ratio\": {:.5}}}{comma}\n",
            f.variant,
            f.slope_steps,
            f.intercept_steps,
            f.mean_norm_step_ratio,
            f.mean_norm_wall_ratio,
            f.theoretical_ratio
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(out_path, s).expect("write measurements.json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("research/prime_field_rho_walk_triple_20261225/SEEDS.json");
    let mut out_path =
        String::from("research/prime_field_rho_walk_triple_20261225/results/measurements.json");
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
            _ => {
                i += 1;
            }
        }
    }

    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let curve_seed = parse_u64_field(&seeds_json, "curve_selection_seed", 2026122500);
    let s1 = section(&seeds_json, "panel1_best_of_k");
    let p1_seed = parse_u64_field(s1, "seed", 2026122501);
    let p1_branches = parse_u64_field(s1, "branches", 256) as usize;
    let p1_timing_steps = parse_u64_field(s1, "timing_steps_per_cell", 131072) as usize;
    let p1_rmap_n = parse_u64_field(s1, "random_map_n", 65536) as usize;
    let p1_rmap_reps = parse_u64_field(s1, "random_map_replicates", 8) as usize;

    let s2 = section(&seeds_json, "panel2_correlated_walks");
    let p2_seed = parse_u64_field(s2, "seed", 2026122502);
    let p2_aa_seed = parse_u64_field(s2, "aa_seed", 2026122592);
    let p2_w = parse_u64_field(s2, "batch_width", 16) as usize;
    let p2_branches = parse_u64_field(s2, "branches", 64) as usize;
    let p2_epoch = parse_u64_field(s2, "epoch_length", 64);
    let p2_max_mult = parse_u64_field(s2, "max_steps_multiplier", 40);

    let s3 = section(&seeds_json, "panel3_pool_class_quotient");
    let p3_seed = parse_u64_field(s3, "seed", 2026122503);
    let p3_branches = parse_u64_field(s3, "branches", 64) as usize;

    let t_start = Instant::now();

    // Generate deterministic public synthetic prime-order curves.
    let generic_bits = [16u32, 18, 20, 22, 24, 26, 28];
    let aut_bits = [20u32, 22, 24, 26, 28];
    let generic_curves: Vec<Curve> = generic_bits
        .iter()
        .map(|&b| find_generic_prime_curve(b, curve_seed))
        .collect();
    let glv4_curves: Vec<Curve> = aut_bits
        .iter()
        .map(|&b| find_glv4_curve(b, curve_seed))
        .collect();
    let glv6_curves: Vec<Curve> = aut_bits
        .iter()
        .map(|&b| find_glv6_curve(b, curve_seed))
        .collect();
    let t_curves = t_start.elapsed().as_secs_f64();

    // Panel 1: best-of-k in-degree & Montgomery batched pricing (16..24b)
    let p1_curves: Vec<Curve> = generic_curves
        .iter()
        .filter(|c| (16..=24).contains(&c.bits))
        .cloned()
        .collect();
    let p1_solves = [(16, 48), (18, 48), (20, 32), (22, 24), (24, 16)];
    let p1 = panel1::run_panel1(
        &p1_curves,
        p1_branches,
        &p1_solves,
        p1_timing_steps,
        p1_rmap_n,
        p1_rmap_reps,
        p1_seed,
    );
    let t_p1 = t_start.elapsed().as_secs_f64();

    // Panel 2: correlated walks & shared sums (18..24b)
    let p2_curves: Vec<Curve> = generic_curves
        .iter()
        .filter(|c| (18..=24).contains(&c.bits))
        .cloned()
        .collect();
    let p2_solves = [(18, 32), (20, 24), (22, 16), (24, 12)];
    let p2 = panel2::run_panel2(
        &p2_curves,
        p2_w,
        p2_branches,
        p2_epoch,
        &p2_solves,
        p2_max_mult,
        p2_seed,
        p2_aa_seed,
    );
    let t_p2 = t_start.elapsed().as_secs_f64();

    // Panel 3: production-density DP trap audit (162,000 starts) + 1,280 E2E verified solves
    let trap_bits = [24u32, 26, 28];
    let trap_dp_bits = [10u32, 11, 12, 13];
    let trap_starts = [(10, 3000u64), (11, 1500), (12, 1000), (13, 500)];
    let e2e_bits = [20u32, 22, 24, 26, 28];
    let e2e_solves = [(20, 120usize), (22, 80), (24, 60), (26, 40), (28, 20)];
    let p3 = panel3::run_panel3(
        &generic_curves,
        &glv4_curves,
        &glv6_curves,
        p3_branches,
        &trap_bits,
        &trap_dp_bits,
        &trap_starts,
        &e2e_bits,
        &e2e_solves,
        p3_seed,
    );

    let wall_s = t_start.elapsed().as_secs_f64();
    write_measurements_json(
        Path::new(&out_path),
        wall_s,
        &generic_curves,
        &glv4_curves,
        &glv6_curves,
        &p1,
        &p2,
        &p3,
    );

    println!(
        "PRIME-RHO-WALK-TRIPLE-20261225 done in {wall_s:.2}s (curves={t_curves:.2}s, p1={:.2}s, p2={:.2}s, p3={:.2}s)",
        t_p1 - t_curves,
        t_p2 - t_p1,
        wall_s - t_p2
    );
    println!(
        "  Panel 1: {}/{} verified solves, all_batched_lose={}",
        p1.total_verified, p1.total_solves, p1.all_batched_lose
    );
    println!(
        "  Panel 2: zero_inter_walk={}, diff_inv_100pct={}, no_floor_break={}, epoch_penalized={}, aa_exact={}, aa_diff={:.5}",
        p2.shared_index_zero_inter_walk,
        p2.shared_index_diff_invariant_100pct,
        p2.no_arm_breaks_one_add_floor,
        p2.epoch_rotation_penalized_vs_fixed_neg,
        p2.aa_determinism_bit_exact,
        p2.aa_ops_per_step_rel_diff
    );
    println!(
        "  Panel 3: trap_starts={}, esc_full_max_short_trap={:.6}, esc_full_max_long_cap={:.6}, esc_full_max_ovhd={:.3}%, e2e={}/{} verified",
        p3.total_trap_starts,
        p3.escape_full_max_short_trap_rate,
        p3.escape_full_max_trap_rate,
        p3.escape_full_max_overhead_pct,
        p3.e2e_total_verified,
        p3.e2e_total_solves
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::{mul_mod, MontCtx, OpCounter, Rng64};

    #[test]
    fn test_montgomery_arith_and_batch_inv() {
        let p = 1_000_003u32;
        let m = MontCtx::new(p);
        let mut rng = Rng64::new(42);
        let w = 32;
        let mut raw = Vec::with_capacity(w);
        let mut mont_in = Vec::with_capacity(w);
        for i in 0..w {
            let v = if i == 7 { 0 } else { (rng.next_range((p - 1) as u64) + 1) as u32 };
            raw.push(v);
            mont_in.push(m.encode(v));
        }
        let mut scratch = vec![0u32; w];
        let mut out = vec![0u32; w];
        let mut ops = OpCounter::default();
        m.batch_inv(&mont_in, &mut scratch, &mut out, &mut ops);
        assert_eq!(ops.finv, 1);
        assert_eq!(ops.fmul, 3 * (w as u64 - 1));
        for i in 0..w {
            if raw[i] == 0 {
                assert_eq!(out[i], 0);
            } else {
                let prod = m.decode(m.mul(mont_in[i], out[i]));
                assert_eq!(prod, 1);
            }
        }
    }

    #[test]
    fn test_curve_families_and_endomorphisms() {
        let cg = find_generic_prime_curve(16, 2026122500);
        assert_eq!(cg.cofactor, 1);
        assert!(cg.scalar_mul(cg.r, cg.g).inf);

        let c4 = find_glv4_curve(16, 2026122500);
        assert!(c4.cofactor == 2 || c4.cofactor == 4);
        assert_eq!(c4.apply_aut(c4.g), c4.scalar_mul(c4.lambda, c4.g));
        assert_eq!(mul_mod(c4.lambda, c4.lambda, c4.r), c4.r - 1);

        let c6 = find_glv6_curve(16, 2026122500);
        assert_eq!(c6.cofactor, 1);
        assert_eq!(c6.apply_aut(c6.g), c6.scalar_mul(c6.lambda, c6.g));
        let l3 = mul_mod(c6.lambda2, c6.lambda, c6.r);
        assert_eq!(l3, 1);

        // Verify canonicalization idempotence & exact scalar relation on all 3 families.
        for c in [&cg, &c4, &c6] {
            let mut ops = OpCounter::default();
            for k in 1u64..20 {
                let pt = c.scalar_mul(k, c.g);
                let mp = c.to_mont_pt(pt);
                let (cp, mult, _) = c.canonicalize_mont(mp, &mut ops);
                let expected = c.scalar_mul(mul_mod(k, mult, c.r), c.g);
                assert_eq!(c.decode_mont_pt(cp), expected);
                // Canonicalizing twice must be idempotent with mult == 1.
                let (cp2, mult2, _) = c.canonicalize_mont(cp, &mut ops);
                assert_eq!(cp, cp2);
                assert_eq!(mult2, 1);
            }
        }
    }

    #[test]
    fn test_panel1_random_map_positive_control() {
        let rows = panel1::run_random_mapping_control(4096, 12, 12345);
        assert_eq!(rows.len(), 4);
        // Variance increases monotonically and net work > 1.0 for all k >= 2.
        for w in rows.windows(2) {
            assert!(w[1].var_indegree_measured > w[0].var_indegree_measured);
            assert!(w[1].step_ratio < w[0].step_ratio);
        }
        for row in &rows[1..] {
            assert!(row.net_cand_work_ratio > 1.3);
        }
    }

    #[test]
    fn test_panel2_shared_index_zero_inter_walk() {
        let c16 = find_generic_prime_curve(16, 2026122500);
        let out = panel2::run_panel2(
            &[c16],
            8,
            32,
            32,
            &[(16, 4)],
            30,
            2026122502,
            2026122592,
        );
        assert!(out.shared_index_zero_inter_walk);
        assert!(out.shared_index_diff_invariant_100pct);
        assert!(out.no_arm_breaks_one_add_floor);
    }

    #[test]
    fn test_panel3_e2e_solves_all_aut_families() {
        let cg = find_generic_prime_curve(16, 2026122500);
        let c4 = find_glv4_curve(16, 2026122500);
        let c6 = find_glv6_curve(16, 2026122500);
        let out = panel3::run_panel3(
            &[cg],
            &[c4],
            &[c6],
            32,
            &[16],
            &[5],
            &[(5, 200)],
            &[16],
            &[(16, 8)],
            2026122503,
        );
        assert_eq!(out.e2e_total_solves, 32);
        assert_eq!(out.e2e_total_verified, 32);
        assert_eq!(out.escape_full_max_short_trap_rate, 0.0);
        assert!(out.escape_full_max_trap_rate < 0.08);
    }
}
