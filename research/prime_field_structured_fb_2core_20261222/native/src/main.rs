#![forbid(unsafe_code)]

use std::fs;
use std::path::Path;
use std::time::Instant;

use structured_fb_2core::{
    build_factor_base, ec_mul_unchecked, generate_curves, measure_yield, solve_2core_1lp,
    solve_pollard_rho, FbKind, Rng,
};

fn median_f64(mut vals: Vec<f64>) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn median_u64(mut vals: Vec<u64>) -> u64 {
    vals.sort_unstable();
    let n = vals.len();
    if n == 0 {
        return 0;
    }
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        (vals[n / 2 - 1] + vals[n / 2]) / 2
    }
}

struct ArmSummary {
    arm: &'static str,
    bits: u32,
    stream: &'static str,
    fb_size: usize,
    solves: usize,
    verified: usize,
    median_yield_per_probe: f64,
    median_collapse_trial: u64,
    median_full_rels: u64,
    median_lp_rels: u64,
    median_total_fp_ops: u64,
    median_ops30: u64,
    median_wall_ns: f64,
}

fn main() {
    let t0 = Instant::now();
    let curve_bits: [u32; 3] = [16, 18, 20];
    let fb_sizes = |b: u32| match b {
        16 => 32usize,
        18 => 64usize,
        20 => 128usize,
        _ => unreachable!(),
    };
    let curves_per_bit = 4usize;
    let targets_per_curve = 4usize;
    let fixed_probes_for_yield = 2000u64;
    let rho_branches = 16usize;
    let streams: [(&'static str, u64); 2] =
        [("stream_a", 2026122211), ("stream_a_prime", 2026122229)];
    let fb_kinds: [FbKind; 5] = [
        FbKind::Random,
        FbKind::ScalarAp,
        FbKind::XWindow,
        FbKind::DoublingChain,
        FbKind::ControlPlantedLinear,
    ];

    let mut curve_rng = Rng::new(2026122201);
    let mut all_curves = Vec::new();
    for &bits in &curve_bits {
        all_curves.push((bits, generate_curves(bits, curves_per_bit, &mut curve_rng)));
    }

    let mut summaries: Vec<ArmSummary> = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for &(bits, ref curves) in &all_curves {
        let k = fb_sizes(bits);
        for &(stream_name, stream_seed) in &streams {
            let mut target_rng = Rng::new(stream_seed ^ (bits as u64 * 0x9e3779b9));
            let mut targets = Vec::with_capacity(curves.len() * targets_per_curve);
            for (ci, c) in curves.iter().enumerate() {
                for _ in 0..targets_per_curve {
                    let x_true = 1 + target_rng.next_range(c.r - 1);
                    let q = ec_mul_unchecked(c.g, x_true, c.a, c.p);
                    targets.push((ci, q));
                }
            }

            // FB arms
            for &kind in &fb_kinds {
                let mut yields = Vec::new();
                let mut trials = Vec::new();
                let mut fulls = Vec::new();
                let mut lps = Vec::new();
                let mut fp_ops = Vec::new();
                let mut ops30s = Vec::new();
                let mut walls = Vec::new();
                let mut verified = 0usize;
                let planted = kind == FbKind::ControlPlantedLinear;

                let mut arm_rng = Rng::new(
                    stream_seed
                        .wrapping_add(bits as u64 * 1009)
                        .wrapping_add(kind as u64 * 10007),
                );
                let fbs: Vec<_> = curves
                    .iter()
                    .map(|c| build_factor_base(c, kind, k, &mut arm_rng))
                    .collect();

                for &(ci, q) in &targets {
                    let c = &curves[ci];
                    let fb = &fbs[ci];
                    let y = measure_yield(c, q, fb, planted, fixed_probes_for_yield, &mut arm_rng);
                    yields.push(y.yield_per_probe);

                    let sw = Instant::now();
                    let sr = solve_2core_1lp(c, q, fb, planted, &mut arm_rng);
                    let dt = sw.elapsed().as_nanos() as f64;
                    if sr.verified {
                        verified += 1;
                    }
                    trials.push(sr.collapse_trial);
                    fulls.push(sr.full_rels);
                    lps.push(sr.lp_rels);
                    fp_ops.push(sr.total_fp_ops);
                    ops30s.push(sr.ops30);
                    walls.push(dt);
                }

                total_solves += targets.len();
                total_verified += verified;
                summaries.push(ArmSummary {
                    arm: kind.as_str(),
                    bits,
                    stream: stream_name,
                    fb_size: k,
                    solves: targets.len(),
                    verified,
                    median_yield_per_probe: median_f64(yields),
                    median_collapse_trial: median_u64(trials),
                    median_full_rels: median_u64(fulls),
                    median_lp_rels: median_u64(lps),
                    median_total_fp_ops: median_u64(fp_ops),
                    median_ops30: median_u64(ops30s),
                    median_wall_ns: median_f64(walls),
                });
            }

            // Pollard rho W=16 baseline
            {
                let mut trials = Vec::new();
                let mut fp_ops = Vec::new();
                let mut ops30s = Vec::new();
                let mut walls = Vec::new();
                let mut verified = 0usize;
                let mut rho_rng = Rng::new(stream_seed.wrapping_add(bits as u64 * 65537));

                for &(ci, q) in &targets {
                    let c = &curves[ci];
                    let sw = Instant::now();
                    let sr = solve_pollard_rho(c, q, rho_branches, &mut rho_rng);
                    let dt = sw.elapsed().as_nanos() as f64;
                    if sr.verified {
                        verified += 1;
                    }
                    trials.push(sr.collapse_trial);
                    fp_ops.push(sr.total_fp_ops);
                    ops30s.push(sr.ops30);
                    walls.push(dt);
                }

                total_solves += targets.len();
                total_verified += verified;
                summaries.push(ArmSummary {
                    arm: "cyclefree_pollard_rho_w16",
                    bits,
                    stream: stream_name,
                    fb_size: 0,
                    solves: targets.len(),
                    verified,
                    median_yield_per_probe: 0.0,
                    median_collapse_trial: median_u64(trials),
                    median_full_rels: 0,
                    median_lp_rels: 0,
                    median_total_fp_ops: median_u64(fp_ops),
                    median_ops30: median_u64(ops30s),
                    median_wall_ns: median_f64(walls),
                });
            }
        }
    }

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Compute ratios at p=20 bits for falsifier evaluation
    let lookup = |arm: &str, bits: u32, stream: &str| -> &ArmSummary {
        summaries
            .iter()
            .find(|s| s.arm == arm && s.bits == bits && s.stream == stream)
            .unwrap()
    };

    let mut falsifier_triggered = false;
    let mut control_passed = true;
    let structured = ["fb_scalar_ap", "fb_x_window", "fb_doubling_chain"];
    for arm in structured {
        let ra = lookup("fb_random", 20, "stream_a");
        let rb = lookup("fb_random", 20, "stream_a_prime");
        let sa = lookup(arm, 20, "stream_a");
        let sb = lookup(arm, 20, "stream_a_prime");
        let yield_ok = (sa.median_yield_per_probe / ra.median_yield_per_probe >= 1.25)
            && (sb.median_yield_per_probe / rb.median_yield_per_probe >= 1.25);
        let ops_ok = (sa.median_ops30 as f64 / ra.median_ops30 as f64 <= 0.80)
            && (sb.median_ops30 as f64 / rb.median_ops30 as f64 <= 0.80);
        if (yield_ok || ops_ok) && total_verified == total_solves {
            falsifier_triggered = true;
        }
    }
    {
        let ra = lookup("fb_random", 20, "stream_a");
        let rb = lookup("fb_random", 20, "stream_a_prime");
        let ca = lookup("control_planted_linear", 20, "stream_a");
        let cb = lookup("control_planted_linear", 20, "stream_a_prime");
        let yield_ok = (ca.median_yield_per_probe / ra.median_yield_per_probe >= 1.25)
            && (cb.median_yield_per_probe / rb.median_yield_per_probe >= 1.25);
        let ops_ok = (ca.median_ops30 as f64 / ra.median_ops30 as f64 <= 0.80)
            && (cb.median_ops30 as f64 / rb.median_ops30 as f64 <= 0.80);
        if !(yield_ok && ops_ok) {
            control_passed = false;
        }
    }

    // Write JSON output manually (zero external deps)
    let results_dir = Path::new("../results");
    fs::create_dir_all(results_dir).expect("create results dir");
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"STRUCTURED-FB-2CORE-20261222\",\n");
    json.push_str(&format!("  \"total_solves\": {total_solves},\n"));
    json.push_str(&format!("  \"total_verified\": {total_verified},\n"));
    json.push_str(&format!(
        "  \"all_verified\": {},\n",
        total_verified == total_solves
    ));
    json.push_str(&format!("  \"elapsed_seconds\": {elapsed_s:.4},\n"));
    json.push_str(&format!("  \"control_passed\": {control_passed},\n"));
    json.push_str(&format!(
        "  \"falsifier_triggered\": {falsifier_triggered},\n"
    ));
    json.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if !control_passed {
            "VOID_CONTROL_FAILED"
        } else if falsifier_triggered {
            "H0_REJECTED"
        } else {
            "H0_NOT_REJECTED"
        }
    ));

    // Curves metadata
    json.push_str("  \"curves\": [\n");
    let mut first_c = true;
    for &(bits, ref curves) in &all_curves {
        for c in curves {
            if !first_c {
                json.push_str(",\n");
            }
            first_c = false;
            json.push_str(&format!(
                "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"j\": {}}}",
                bits, c.p, c.a, c.b, c.r, c.j
            ));
        }
    }
    json.push_str("\n  ],\n");

    // Summaries
    json.push_str("  \"rows\": [\n");
    for (i, s) in summaries.iter().enumerate() {
        let rand_ref = lookup("fb_random", s.bits, s.stream);
        let rho_ref = lookup("cyclefree_pollard_rho_w16", s.bits, s.stream);
        let yield_ratio = if s.arm == "cyclefree_pollard_rho_w16"
            || rand_ref.median_yield_per_probe == 0.0
        {
            0.0
        } else {
            s.median_yield_per_probe / rand_ref.median_yield_per_probe
        };
        let ops30_ratio = s.median_ops30 as f64 / rand_ref.median_ops30 as f64;
        let rho_ratio = s.median_ops30 as f64 / rho_ref.median_ops30 as f64;
        let sep = if i + 1 == summaries.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"arm\": \"{}\", \"bits\": {}, \"stream\": \"{}\", \"fb_size\": {}, \"solves\": {}, \"verified\": {}, \"median_yield_per_probe\": {:.6}, \"median_collapse_trial\": {}, \"median_full_rels\": {}, \"median_lp_rels\": {}, \"median_total_fp_ops\": {}, \"median_ops30\": {}, \"median_wall_ns\": {:.1}, \"yield_ratio_vs_random\": {:.4}, \"ops30_ratio_vs_random\": {:.4}, \"ops30_ratio_vs_rho\": {:.4}}}{}\n",
            s.arm,
            s.bits,
            s.stream,
            s.fb_size,
            s.solves,
            s.verified,
            s.median_yield_per_probe,
            s.median_collapse_trial,
            s.median_full_rels,
            s.median_lp_rels,
            s.median_total_fp_ops,
            s.median_ops30,
            s.median_wall_ns,
            yield_ratio,
            ops30_ratio,
            rho_ratio,
            sep
        ));
    }
    json.push_str("  ]\n}\n");

    let out_path = results_dir.join("measurements.json");
    fs::write(&out_path, json).expect("write measurements.json");

    println!(
        "STRUCTURED-FB-2CORE-20261222: {}/{} verified, elapsed={:.3}s, control_passed={}, verdict={}",
        total_verified,
        total_solves,
        elapsed_s,
        control_passed,
        if !control_passed {
            "VOID_CONTROL_FAILED"
        } else if falsifier_triggered {
            "H0_REJECTED"
        } else {
            "H0_NOT_REJECTED"
        }
    );
    assert_eq!(total_verified, total_solves, "verification failed");
    assert!(control_passed, "positive control failed");
}
