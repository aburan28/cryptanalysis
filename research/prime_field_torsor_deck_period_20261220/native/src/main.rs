#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use torsor_deck::{
    measure_planted_control_cell, measure_prime_order_cell, measure_uniform_null_cell,
    select_planted_control, select_prime_order_curves, CellMeasurement, MeasureConfig,
    PrimeFieldCtx, Rng64, SelectorKind,
};

fn format_cell_json(c: &CellMeasurement) -> String {
    format!(
        concat!(
            "    {{\"panel\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, ",
            "\"k\": {}, \"p_mod_k\": {}, \"selector\": \"{}\", ",
            "\"hom_pairs\": {}, \"hom_violations\": {}, \"hom_violation_rate\": {:.6}, ",
            "\"entropy_bits\": {:.6}, \"mi_bits\": {:.6}, \"mi_null_mean\": {:.6}, ",
            "\"mi_null_p95\": {:.6}, \"mi_null_p99\": {:.6}, \"perm_p_value\": {:.6}}}"
        ),
        c.panel,
        c.p,
        c.a,
        c.b,
        c.order,
        c.k,
        c.p_mod_k,
        c.selector,
        c.hom_pairs,
        c.hom_violations,
        c.hom_violation_rate,
        c.entropy_bits,
        c.mi_bits,
        c.mi_null_mean,
        c.mi_null_p95,
        c.mi_null_p99,
        c.perm_p_value
    )
}

fn run_full(out_path: &str) {
    let t0 = Instant::now();
    let root_seed = 2026122007u64;
    let shift_c_seed = 2026122077u64;
    let hom_pairs = 10_000usize;
    let mi_points = 4_096usize;
    let perm_trials = 200usize;
    let ks = [2usize, 3, 5, 7];

    let mut rng = Rng64::new(root_seed);
    let mut shift_rng = Rng64::new(shift_c_seed);

    let ctx_100003 = PrimeFieldCtx::new(100_003);
    let ctx_131071 = PrimeFieldCtx::new(131_071);
    let ctx_100591 = PrimeFieldCtx::new(100_591);

    let mut all_cells: Vec<CellMeasurement> = Vec::new();
    let mut curve_meta_json: Vec<String> = Vec::new();

    let panels: [(&PrimeFieldCtx, usize, &'static str); 3] = [
        (&ctx_100003, 3, "primary"),
        (&ctx_131071, 3, "primary"),
        (&ctx_100591, 2, "auxiliary_mod210"),
    ];

    for (ctx, count, panel_name) in panels {
        let curves = select_prime_order_curves(ctx, count, panel_name);
        for c in &curves {
            let shift_c = 1 + shift_rng.gen_range(c.p - 1);
            curve_meta_json.push(format!(
                "    {{\"panel\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"j_inv\": {}, \"shift_c\": {}}}",
                c.panel, c.p, c.a, c.b, c.order, c.j_inv, shift_c
            ));
            for &k in &ks {
                for &sel in &SelectorKind::ALL {
                    let cell = measure_prime_order_cell(
                        c,
                        ctx,
                        k,
                        sel,
                        MeasureConfig {
                            shift_c,
                            hom_pairs,
                            mi_points,
                            perm_trials,
                        },
                        &mut rng,
                    );
                    all_cells.push(cell);
                }
            }
        }
    }

    // Planted controls (k | #E(F_p))
    let planted_specs: [(&PrimeFieldCtx, usize); 3] =
        [(&ctx_100003, 2), (&ctx_100003, 3), (&ctx_131071, 5)];
    let mut planted_cells: Vec<CellMeasurement> = Vec::new();
    for (ctx, k) in planted_specs {
        let ctrl = select_planted_control(ctx, k);
        let cell =
            measure_planted_control_cell(&ctrl, ctx, hom_pairs, mi_points, perm_trials, &mut rng);
        planted_cells.push(cell);
    }

    // Aggregate statistics and falsifier check
    let mut min_v_hom_primary = 1.0f64;
    let mut max_mi_primary = 0.0f64;
    let mut min_v_hom_all = 1.0f64;
    let mut max_mi_all = 0.0f64;
    let mut falsifier_fired = false;

    for c in &all_cells {
        if c.hom_violation_rate < min_v_hom_all {
            min_v_hom_all = c.hom_violation_rate;
        }
        if c.mi_bits > max_mi_all {
            max_mi_all = c.mi_bits;
        }
        if c.panel == "primary" {
            if c.hom_violation_rate < min_v_hom_primary {
                min_v_hom_primary = c.hom_violation_rate;
            }
            if c.mi_bits > max_mi_primary {
                max_mi_primary = c.mi_bits;
            }
        }
        if c.hom_violation_rate < 0.05 || c.mi_bits >= 0.05 {
            falsifier_fired = true;
        }
    }

    let planted_total_violations: usize = planted_cells.iter().map(|c| c.hom_violations).sum();
    let elapsed_s = t0.elapsed().as_secs_f64();

    let mut per_k_summary: Vec<String> = Vec::new();
    for &k in &ks {
        let sub: Vec<&CellMeasurement> = all_cells.iter().filter(|c| c.k == k).collect();
        let n = sub.len() as f64;
        let mean_v = sub.iter().map(|c| c.hom_violation_rate).sum::<f64>() / n;
        let min_v = sub
            .iter()
            .map(|c| c.hom_violation_rate)
            .fold(1.0f64, f64::min);
        let max_v = sub
            .iter()
            .map(|c| c.hom_violation_rate)
            .fold(0.0f64, f64::max);
        let mean_mi = sub.iter().map(|c| c.mi_bits).sum::<f64>() / n;
        let max_mi = sub.iter().map(|c| c.mi_bits).fold(0.0f64, f64::max);
        let expected_v = ((k - 1) as f64) / (k as f64);
        per_k_summary.push(format!(
            "    {{\"k\": {}, \"cells\": {}, \"expected_uniform_v_hom\": {:.6}, \"mean_v_hom\": {:.6}, \"min_v_hom\": {:.6}, \"max_v_hom\": {:.6}, \"mean_mi_bits\": {:.6}, \"max_mi_bits\": {:.6}}}",
            k,
            sub.len(),
            expected_v,
            mean_v,
            min_v,
            max_v,
            mean_mi,
            max_mi
        ));
    }

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"TORSOR-DECK-20261220\",\n",
            "  \"runtime_seconds\": {:.6},\n",
            "  \"hom_pairs_per_cell\": {},\n",
            "  \"mi_points_per_cell\": {},\n",
            "  \"perm_null_trials\": {},\n",
            "  \"prime_order_cells_count\": {},\n",
            "  \"planted_control_cells_count\": {},\n",
            "  \"min_v_hom_primary\": {:.6},\n",
            "  \"max_mi_primary\": {:.6},\n",
            "  \"min_v_hom_all\": {:.6},\n",
            "  \"max_mi_all\": {:.6},\n",
            "  \"planted_total_violations\": {},\n",
            "  \"falsifier_fired\": {},\n",
            "  \"curves\": [\n{}\n  ],\n",
            "  \"per_k_summary\": [\n{}\n  ],\n",
            "  \"prime_order_cells\": [\n{}\n  ],\n",
            "  \"planted_control_cells\": [\n{}\n  ]\n",
            "}}\n"
        ),
        elapsed_s,
        hom_pairs,
        mi_points,
        perm_trials,
        all_cells.len(),
        planted_cells.len(),
        min_v_hom_primary,
        max_mi_primary,
        min_v_hom_all,
        max_mi_all,
        planted_total_violations,
        falsifier_fired,
        curve_meta_json.join(",\n"),
        per_k_summary.join(",\n"),
        all_cells
            .iter()
            .map(format_cell_json)
            .collect::<Vec<_>>()
            .join(",\n"),
        planted_cells
            .iter()
            .map(format_cell_json)
            .collect::<Vec<_>>()
            .join(",\n")
    );

    fs::write(out_path, &json).expect("failed to write results JSON");
    println!(
        "TORSOR-DECK-20261220 complete in {:.3}s | cells={} | min_v_hom_primary={:.4} | max_mi_primary={:.6} | planted_violations={} | falsifier_fired={}",
        elapsed_s,
        all_cells.len(),
        min_v_hom_primary,
        max_mi_primary,
        planted_total_violations,
        falsifier_fired
    );
}

/// Otto single-seed mode: emits integer metrics JSON to stdout.
/// Seed encodes `(curve_idx, k_idx, sel_idx)` deterministically across the prime-order panel
/// (or planted control panel for `planted_control`).
fn run_otto(arm: &str, seed: u64) {
    let ks = [2usize, 3, 5, 7];
    let hom_pairs = 10_000usize;
    let mi_points = 4_096usize;
    let mut rng = Rng64::new(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(1337));

    match arm {
        "baseline" | "aa" => {
            let p = if seed.is_multiple_of(2) {
                100_003u64
            } else {
                131_071u64
            };
            let ctx = PrimeFieldCtx::new(p);
            let curves = select_prime_order_curves(&ctx, 3, "primary");
            let c = &curves[(seed as usize) % 3];
            let k = ks[((seed / 3) as usize) % ks.len()];
            let (violations, mi) = measure_uniform_null_cell(c, k, hom_pairs, mi_points, &mut rng);
            let mi_microbits = (mi * 1_000_000.0).round() as u64;
            println!(
                "{{\"hom_violations_per_10k\": {}, \"mi_microbits\": {}}}",
                violations, mi_microbits
            );
        }
        "candidate" => {
            let p = if seed.is_multiple_of(2) {
                100_003u64
            } else {
                131_071u64
            };
            let ctx = PrimeFieldCtx::new(p);
            let curves = select_prime_order_curves(&ctx, 3, "primary");
            let c = &curves[(seed as usize) % 3];
            let k = ks[((seed / 3) as usize) % ks.len()];
            let sel = SelectorKind::ALL[((seed / 12) as usize) % SelectorKind::ALL.len()];
            let shift_c = 1 + ((seed.wrapping_mul(7919) + 104_729) % (p - 1));
            let cell = measure_prime_order_cell(
                c,
                &ctx,
                k,
                sel,
                MeasureConfig {
                    shift_c,
                    hom_pairs,
                    mi_points,
                    perm_trials: 10,
                },
                &mut rng,
            );
            let mi_microbits = (cell.mi_bits * 1_000_000.0).round() as u64;
            println!(
                "{{\"hom_violations_per_10k\": {}, \"mi_microbits\": {}}}",
                cell.hom_violations, mi_microbits
            );
        }
        "planted_control" => {
            let specs = [(100_003u64, 2usize), (100_003u64, 3usize), (131_071u64, 5usize)];
            let (p, k) = specs[(seed as usize) % specs.len()];
            let ctx = PrimeFieldCtx::new(p);
            let ctrl = select_planted_control(&ctx, k);
            let cell = measure_planted_control_cell(&ctrl, &ctx, hom_pairs, mi_points, 10, &mut rng);
            let mi_microbits = (cell.mi_bits * 1_000_000.0).round() as u64;
            println!(
                "{{\"hom_violations_per_10k\": {}, \"mi_microbits\": {}}}",
                cell.hom_violations, mi_microbits
            );
        }
        other => panic!("unknown arm: {other}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut mode = "full".to_string();
    let mut out_path = "results-summary.json".to_string();
    let mut arm = "candidate".to_string();
    let mut seed = 1u64;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" => {
                i += 1;
                mode = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            "--arm" => {
                i += 1;
                arm = args[i].clone();
            }
            "--seed" => {
                i += 1;
                seed = args[i].parse().expect("invalid --seed");
            }
            other => {
                // Support otto passing seed as bare positional arg if needed
                if let Ok(s) = other.parse::<u64>() {
                    seed = s;
                } else {
                    panic!("unknown argument: {other}");
                }
            }
        }
        i += 1;
    }

    match mode.as_str() {
        "full" => run_full(&out_path),
        "otto" => run_otto(&arm, seed),
        other => panic!("unknown mode: {other}"),
    }
}
