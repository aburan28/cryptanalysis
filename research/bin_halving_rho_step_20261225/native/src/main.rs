//! BIN-HALVING-RHO-STEP-20261225
//! Resolves the sole remaining open item of `LEAD-RHO-cheaper-step-primitives` (`KR-RHO-6654ba`):
//! Zhang-Wang Binary Point-Halving Pollard Rho Step Walk on `sect113r1` (`n = 113`)
//! and Toy-to-Medium (`n in {23, 29, 37, 43}`) Ordinary Binary Curves.

#![forbid(unsafe_code)]

mod gf2_113;
mod sect113;
mod toy_ecdlp;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

const PANEL1_VERIFY_SEED: u64 = 2026122571;
const PANEL1_TABLE_SEED: u64 = 2026122572;
const PANEL1_BENCH_SEED: u64 = 2026122573;
const PANEL2_TABLE_SEED: u64 = 2026122581;
const PANEL2_TARGET_SEED: u64 = 2026122582;
const PANEL2_WALK_SEED: u64 = 2026122583;
const PANEL2_CTRL_SEED: u64 = 2026122584;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_start = Instant::now();
    let p1 = sect113::run_panel1(PANEL1_VERIFY_SEED, PANEL1_TABLE_SEED, PANEL1_BENCH_SEED);
    let p2 = toy_ecdlp::run_panel2(
        PANEL2_TABLE_SEED,
        PANEL2_TARGET_SEED,
        PANEL2_WALK_SEED,
        PANEL2_CTRL_SEED,
    );
    let elapsed_s = t_start.elapsed().as_secs_f64();

    // Combine Panel 1 ns/step ratio and Panel 2 step-count ratio into net ns/useful_step
    struct CombinedRow {
        w: usize,
        p_h: f64,
        arm: String,
        rho_ns: f64,
        rho_steps_n43: f64,
        rho_steps_geom: f64,
        net_ratio_n43: f64,
        net_ratio_geom: f64,
    }
    let mut combined_rows: Vec<CombinedRow> = Vec::new();
    for &w in &[1usize, 16, 64] {
        for track in &p2.ols_tracks {
            if let Some(arm_row) = p1
                .arm_rows
                .iter()
                .find(|r| r.w == w && r.arm == track.arm)
            {
                combined_rows.push(CombinedRow {
                    w,
                    p_h: track.p_h,
                    arm: track.arm.clone(),
                    rho_ns: arm_row.ratio_vs_affine,
                    rho_steps_n43: track.n43_step_ratio_vs_p0,
                    rho_steps_geom: track.geom_mean_step_ratio_vs_p0,
                    net_ratio_n43: arm_row.ratio_vs_affine * track.n43_step_ratio_vs_p0,
                    net_ratio_geom: arm_row.ratio_vs_affine * track.geom_mean_step_ratio_vs_p0,
                });
            }
        }
    }

    let panel1_halving_verify_rate =
        p1.verify_halving_passed as f64 / p1.verify_halving_total as f64;
    let panel1_mixed_verify_rate =
        p1.verify_mixed_steps_passed as f64 / p1.verify_mixed_steps_total as f64;
    let panel1_aa_all_pass = p1.aa_controls.iter().all(|c| c.pass);
    let panel1_max_aa_dev = p1
        .aa_controls
        .iter()
        .map(|c| c.max_abs_dev_from_1)
        .fold(0.0f64, f64::max);

    let panel1_best_mixed_ns_ratio_w64 = p1
        .arm_rows
        .iter()
        .filter(|r| r.w == 64 && r.p_h > 0.0 && r.p_h < 1.0)
        .map(|r| r.ratio_vs_affine)
        .fold(f64::INFINITY, f64::min);

    let best_net_w64 = combined_rows
        .iter()
        .filter(|r| r.w == 64 && r.p_h > 0.0)
        .min_by(|a, b| a.net_ratio_n43.total_cmp(&b.net_ratio_n43))
        .expect("missing W=64 combined rows");
    let best_net_w1 = combined_rows
        .iter()
        .filter(|r| r.w == 1 && r.p_h > 0.0)
        .min_by(|a, b| a.net_ratio_n43.total_cmp(&b.net_ratio_n43))
        .expect("missing W=1 combined rows");
    let best_net_w16 = combined_rows
        .iter()
        .filter(|r| r.w == 16 && r.p_h > 0.0)
        .min_by(|a, b| a.net_ratio_n43.total_cmp(&b.net_ratio_n43))
        .expect("missing W=16 combined rows");

    let panel2_exact_solve_rate = p2.total_verified as f64 / p2.total_solves as f64;
    let panel2_replay_rate = p2.total_replay_ok as f64 / p2.total_solves as f64;
    let panel2_min_ols = p2
        .ols_tracks
        .iter()
        .map(|t| t.ols_beta)
        .fold(f64::INFINITY, f64::min);
    let panel2_max_ols = p2
        .ols_tracks
        .iter()
        .map(|t| t.ols_beta)
        .fold(f64::NEG_INFINITY, f64::max);

    let panel1_falsifier = p1.verify_halving_passed != p1.verify_halving_total
        || p1.verify_mixed_steps_passed != p1.verify_mixed_steps_total
        || !p1.verify_ld_passed
        || !panel1_aa_all_pass;
    let panel2_falsifier = p2.total_verified != p2.total_solves
        || p2.total_replay_ok != p2.total_solves
        || p2.total_degenerate_collisions != 0
        || p2
            .degenerate_ctrl_rows
            .iter()
            .any(|r| r.endpoint_exact_matches != r.walks)
        || panel2_min_ols < 0.46
        || panel2_max_ols > 0.54;
    let falsifier_triggered = panel1_falsifier || panel2_falsifier;

    let verdict = if falsifier_triggered {
        "FALSIFIER_TRIGGERED"
    } else if best_net_w64.net_ratio_n43 < 0.95 {
        "OPEN_BINARY_STEP_PRIMITIVE_LEAD"
    } else if best_net_w64.net_ratio_n43 >= 1.00 {
        "CLOSED_OBSTRUCTED_COST_MODEL"
    } else {
        "MARGINAL_INCONCLUSIVE"
    };

    // Emit clean structured JSON without external crates
    let mut j = String::with_capacity(32_768);
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"BIN-HALVING-RHO-STEP-20261225\",\n");
    j.push_str("  \"atlas_lead\": \"LEAD-RHO-cheaper-step-primitives\",\n");
    j.push_str("  \"known_result_ref\": \"KR-RHO-6654ba\",\n");
    j.push_str(&format!("  \"verdict\": \"{}\",\n", verdict));
    j.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    j.push_str(&format!("  \"panel1_falsifier\": {},\n", panel1_falsifier));
    j.push_str(&format!("  \"panel2_falsifier\": {},\n", panel2_falsifier));
    j.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    j.push_str(&format!(
        "  \"panel1_halving_verify_rate\": {:.6},\n",
        panel1_halving_verify_rate
    ));
    j.push_str(&format!(
        "  \"panel1_mixed_verify_rate\": {:.6},\n",
        panel1_mixed_verify_rate
    ));
    j.push_str(&format!("  \"panel1_verify_ld_passed\": {},\n", p1.verify_ld_passed));
    j.push_str(&format!("  \"panel1_aa_all_pass\": {},\n", panel1_aa_all_pass));
    j.push_str(&format!("  \"panel1_max_aa_dev\": {:.6},\n", panel1_max_aa_dev));
    j.push_str(&format!(
        "  \"panel1_best_mixed_ns_ratio_w64\": {:.6},\n",
        panel1_best_mixed_ns_ratio_w64
    ));
    j.push_str(&format!("  \"panel2_total_solves\": {},\n", p2.total_solves));
    j.push_str(&format!("  \"panel2_total_verified\": {},\n", p2.total_verified));
    j.push_str(&format!("  \"panel2_total_replay_ok\": {},\n", p2.total_replay_ok));
    j.push_str(&format!(
        "  \"panel2_exact_solve_rate\": {:.6},\n",
        panel2_exact_solve_rate
    ));
    j.push_str(&format!(
        "  \"panel2_replay_rate\": {:.6},\n",
        panel2_replay_rate
    ));
    j.push_str(&format!(
        "  \"panel2_degenerate_ctrl_collisions\": {},\n",
        p2.total_degenerate_collisions
    ));
    j.push_str(&format!("  \"panel2_min_ols_exponent\": {:.6},\n", panel2_min_ols));
    j.push_str(&format!("  \"panel2_max_ols_exponent\": {:.6},\n", panel2_max_ols));
    j.push_str(&format!(
        "  \"best_net_ns_per_useful_step_w1\": {:.6},\n",
        best_net_w1.net_ratio_n43
    ));
    j.push_str(&format!(
        "  \"best_net_arm_w1\": \"{}\",\n",
        best_net_w1.arm
    ));
    j.push_str(&format!(
        "  \"best_net_ns_per_useful_step_w16\": {:.6},\n",
        best_net_w16.net_ratio_n43
    ));
    j.push_str(&format!(
        "  \"best_net_arm_w16\": \"{}\",\n",
        best_net_w16.arm
    ));
    j.push_str(&format!(
        "  \"best_net_ns_per_useful_step_w64\": {:.6},\n",
        best_net_w64.net_ratio_n43
    ));
    j.push_str(&format!(
        "  \"best_net_ns_per_useful_step_w64_geom\": {:.6},\n",
        best_net_w64.net_ratio_geom
    ));
    j.push_str(&format!(
        "  \"best_net_arm_w64\": \"{}\",\n",
        best_net_w64.arm
    ));
    j.push_str(&format!("  \"anti_dce_sink\": \"0x{:032x}\",\n", p1.sink));

    // Microbench
    let mb = &p1.microbench;
    j.push_str("  \"panel1_microbench\": {\n");
    j.push_str(&format!("    \"mul_ns\": {:.4},\n", mb.mul_ns));
    j.push_str(&format!("    \"sqr_ns\": {:.4},\n", mb.sqr_ns));
    j.push_str(&format!("    \"inv_ns\": {:.4},\n", mb.inv_ns));
    j.push_str(&format!("    \"half_trace_ns\": {:.4},\n", mb.half_trace_ns));
    j.push_str(&format!("    \"sqrt_ns\": {:.4},\n", mb.sqrt_ns));
    j.push_str(&format!("    \"trace_ns\": {:.4},\n", mb.trace_ns));
    j.push_str(&format!("    \"inv_over_mul\": {:.4},\n", mb.inv_over_mul));
    j.push_str(&format!("    \"ht_over_mul\": {:.4},\n", mb.ht_over_mul));
    j.push_str(&format!("    \"sqrt_over_mul\": {:.4}\n", mb.sqrt_over_mul));
    j.push_str("  },\n");

    // AA controls
    j.push_str("  \"panel1_aa_controls\": [\n");
    for (idx, c) in p1.aa_controls.iter().enumerate() {
        let comma = if idx + 1 < p1.aa_controls.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"w\": {}, \"median_a_ns\": {:.4}, \"median_b_ns\": {:.4}, \"ratio_a_over_b\": {:.6}, \"max_abs_dev_from_1\": {:.6}, \"pass\": {}}}{}\n",
            c.w, c.median_a_ns, c.median_b_ns, c.ratio_a_over_b, c.max_abs_dev_from_1, c.pass, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1 arm rows
    j.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.arm_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.arm_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"w\": {}, \"arm\": \"{}\", \"p_h\": {:.2}, \"median_ns_per_step\": {:.4}, \"mean_ns_per_step\": {:.4}, \"iqr_ns_per_step\": {:.4}, \"ratio_vs_affine\": {:.6}, \"empirical_mul_eq\": {:.4}, \"muls_per_step\": {:.4}, \"invs_per_step\": {:.6}, \"ht_per_step\": {:.4}, \"sqrt_per_step\": {:.4}}}{}\n",
            r.w, r.arm, r.p_h, r.median_ns_per_step, r.mean_ns_per_step, r.iqr_ns_per_step,
            r.ratio_vs_affine, r.empirical_mul_eq, r.muls_per_step, r.invs_per_step, r.ht_per_step, r.sqrt_per_step, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 cell rows
    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2.cell_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.cell_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n\": {}, \"r\": {}, \"sqrt_r\": {:.4}, \"p_h\": {:.2}, \"arm\": \"{}\", \"solves\": {}, \"verified\": {}, \"replay_ok\": {}, \"mean_steps\": {:.4}, \"se_steps\": {:.4}, \"mean_c_over_sqrt_r\": {:.6}, \"se_c_over_sqrt_r\": {:.6}, \"step_ratio_vs_p0\": {:.6}, \"mean_fruitless_cycles\": {:.4}, \"fruitless_rate_per_chain\": {:.6}}}{}\n",
            r.n, r.r, r.sqrt_r, r.p_h, r.arm, r.solves, r.verified, r.replay_ok,
            r.mean_steps, r.se_steps, r.mean_c_over_sqrt_r, r.se_c_over_sqrt_r,
            r.step_ratio_vs_p0, r.mean_fruitless_cycles, r.fruitless_rate_per_chain, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 degenerate control
    j.push_str("  \"panel2_degenerate_ctrl\": [\n");
    for (idx, r) in p2.degenerate_ctrl_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.degenerate_ctrl_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n\": {}, \"r\": {}, \"walks\": {}, \"steps_per_walk\": {}, \"total_steps\": {}, \"nontrivial_collisions\": {}, \"endpoint_exact_matches\": {}}}{}\n",
            r.n, r.r, r.walks, r.steps_per_walk, r.total_steps, r.nontrivial_collisions, r.endpoint_exact_matches, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 OLS tracks
    j.push_str("  \"panel2_ols_tracks\": [\n");
    for (idx, t) in p2.ols_tracks.iter().enumerate() {
        let comma = if idx + 1 < p2.ols_tracks.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p_h\": {:.2}, \"arm\": \"{}\", \"ols_beta\": {:.6}, \"geom_mean_step_ratio_vs_p0\": {:.6}, \"n43_step_ratio_vs_p0\": {:.6}}}{}\n",
            t.p_h, t.arm, t.ols_beta, t.geom_mean_step_ratio_vs_p0, t.n43_step_ratio_vs_p0, comma
        ));
    }
    j.push_str("  ],\n");

    // Combined net ns/useful_step rows
    j.push_str("  \"combined_net_rows\": [\n");
    for (idx, r) in combined_rows.iter().enumerate() {
        let comma = if idx + 1 < combined_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"w\": {}, \"p_h\": {:.2}, \"arm\": \"{}\", \"rho_ns\": {:.6}, \"rho_steps_n43\": {:.6}, \"rho_steps_geom\": {:.6}, \"net_ratio_n43\": {:.6}, \"net_ratio_geom\": {:.6}}}{}\n",
            r.w, r.p_h, r.arm, r.rho_ns, r.rho_steps_n43, r.rho_steps_geom, r.net_ratio_n43, r.net_ratio_geom, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, &j).expect("failed to write measurements JSON");

    println!(
        "BIN-HALVING-RHO-STEP-20261225: verdict={} falsifier={} elapsed={:.3}s | P1 verify={}/{} mixed={}/{} AA_max_dev={:.4} | P2 solves={}/{} replay={}/{} p100_coll={} OLS=[{:.4},{:.4}] | best_net W1={:.4} ({}) W16={:.4} ({}) W64={:.4} ({})",
        verdict,
        falsifier_triggered,
        elapsed_s,
        p1.verify_halving_passed,
        p1.verify_halving_total,
        p1.verify_mixed_steps_passed,
        p1.verify_mixed_steps_total,
        panel1_max_aa_dev,
        p2.total_verified,
        p2.total_solves,
        p2.total_replay_ok,
        p2.total_solves,
        p2.total_degenerate_collisions,
        panel2_min_ols,
        panel2_max_ols,
        best_net_w1.net_ratio_n43,
        best_net_w1.arm,
        best_net_w16.net_ratio_n43,
        best_net_w16.arm,
        best_net_w64.net_ratio_n43,
        best_net_w64.arm
    );
}
