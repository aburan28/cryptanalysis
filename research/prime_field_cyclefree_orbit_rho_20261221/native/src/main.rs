#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use orbit_rho::{
    dp_trailing_bits, find_certified_curve, ols_fit, plant_challenge, solve_dp_walk,
    solve_plain_brent_k20, CurveFamily, CurveSpec, SolveOutcome, ROOT_SEED, STREAM_WALK_AA,
    STREAM_WALK_PRIMARY,
};

const K_LADDER: [u32; 5] = [14, 18, 22, 26, 28];
const INSTANCES_PER_CELL: usize = 16;

#[derive(Clone, Debug)]
struct ArmSummary {
    arm: &'static str,
    family: &'static str,
    k_bits: u32,
    p: u64,
    r: u64,
    dp_bits: u32,
    n: usize,
    exact_recoveries: usize,
    mean_walk_adds: f64,
    median_walk_adds: u64,
    mean_s_dp: f64,
    median_s_dp: f64,
    mean_s_total: f64,
    mean_s_fops: f64,
    mean_restarts: f64,
    max_restarts: u64,
    mean_stab_doublings: f64,
    mean_dp_stored: f64,
}

fn summarize_arm(
    arm: &'static str,
    curve: &CurveSpec,
    outcomes: &[SolveOutcome],
    expected_ds: &[u64],
) -> ArmSummary {
    let n = outcomes.len();
    assert_eq!(n, expected_ds.len());
    let sqrt_r = (curve.r as f64).sqrt();
    let mut exact = 0usize;
    let mut adds: Vec<u64> = Vec::with_capacity(n);
    let mut sum_adds = 0.0;
    let mut sum_total = 0.0;
    let mut sum_fops_meq = 0.0;
    let mut sum_restarts = 0.0;
    let mut max_restarts = 0u64;
    let mut sum_stab = 0.0;
    let mut sum_dp = 0.0;

    for (o, &d_true) in outcomes.iter().zip(expected_ds.iter()) {
        if o.verified_on_curve && o.recovered_d == d_true {
            exact += 1;
        }
        adds.push(o.walk_group_adds);
        sum_adds += o.walk_group_adds as f64;
        sum_total += o.total_group_ops as f64;
        sum_fops_meq += o.walk_field_ops.mul_equiv() as f64;
        sum_restarts += o.fruitless_restarts as f64;
        if o.fruitless_restarts > max_restarts {
            max_restarts = o.fruitless_restarts;
        }
        sum_stab += o.stabilizer_doublings as f64;
        sum_dp += o.dp_stored as f64;
    }
    adds.sort_unstable();
    let med_adds = if n % 2 == 1 {
        adds[n / 2]
    } else {
        (adds[n / 2 - 1] + adds[n / 2]) / 2
    };
    let nf = n as f64;
    let mean_walk_adds = sum_adds / nf;

    ArmSummary {
        arm,
        family: curve.family.as_str(),
        k_bits: curve.k_bits,
        p: curve.p,
        r: curve.r,
        dp_bits: dp_trailing_bits(curve.k_bits),
        n,
        exact_recoveries: exact,
        mean_walk_adds,
        median_walk_adds: med_adds,
        mean_s_dp: mean_walk_adds / sqrt_r,
        median_s_dp: (med_adds as f64) / sqrt_r,
        mean_s_total: (sum_total / nf) / sqrt_r,
        mean_s_fops: (sum_fops_meq / nf) / (11.0 * sqrt_r),
        mean_restarts: sum_restarts / nf,
        max_restarts,
        mean_stab_doublings: sum_stab / nf,
        mean_dp_stored: sum_dp / nf,
    }
}

fn run_otto_mode(arm: &str, seed_raw: u64) {
    // Seeds 1..=16 (or 1001..=1016 for A/A) evaluate k = 22 on j = 0;
    // seeds 17..=32 (or 1017..=1032 for A/A) evaluate k = 26 on j = 0.
    let (base_seed, walk_stream) = if seed_raw >= 1000 {
        (seed_raw - 1000, STREAM_WALK_AA)
    } else {
        (seed_raw, STREAM_WALK_PRIMARY)
    };
    assert!(
        (1..=32).contains(&base_seed),
        "otto seed base must lie in 1..=32, got {}",
        seed_raw
    );
    let (k_bits, instance_idx) = if base_seed <= 16 {
        (22u32, base_seed - 1)
    } else {
        (26u32, base_seed - 17)
    };
    let curve = find_certified_curve(CurveFamily::J0, k_bits);
    let (d_secret, q) = plant_challenge(&curve, instance_idx);

    let out = match arm {
        "baseline" | "aa" => solve_dp_walk(&curve, q, instance_idx, walk_stream, 1, 32, false),
        "naive_neg_k8" => solve_dp_walk(&curve, q, instance_idx, walk_stream, 2, 8, false),
        "canon_orbit2" => solve_dp_walk(&curve, q, instance_idx, walk_stream, 2, 32, true),
        "canon_orbit6" => solve_dp_walk(&curve, q, instance_idx, walk_stream, 6, 32, true),
        _ => panic!("unknown otto arm {}", arm),
    };
    assert_eq!(
        out.recovered_d, d_secret,
        "coordinate-only scalar recovery mismatch in otto arm {}",
        arm
    );
    let s_dp_milli = (((out.walk_group_adds as f64) / (curve.r as f64).sqrt()) * 1000.0).round() as u64;
    let s_fops_milli =
        (((out.walk_field_ops.mul_equiv() as f64) / (11.0 * (curve.r as f64).sqrt())) * 1000.0)
            .round() as u64;
    println!(
        "{{\"walk_group_adds\":{},\"fops_meq\":{},\"fruitless_restarts\":{},\"s_dp_milli\":{},\"s_fops_milli\":{},\"exact_recovery\":1}}",
        out.walk_group_adds,
        out.walk_field_ops.mul_equiv(),
        out.fruitless_restarts,
        s_dp_milli,
        s_fops_milli
    );
}

#[derive(Clone, Debug)]
struct FitEntry {
    arm: &'static str,
    family: &'static str,
    beta_hat: f64,
    se_beta: f64,
    r2: f64,
    falsifier_sub_045: bool,
}

fn run_full_benchmark(out_path: Option<&str>) {
    let t0 = Instant::now();
    let families = [CurveFamily::Ordinary, CurveFamily::J1728, CurveFamily::J0];

    let mut summaries: Vec<ArmSummary> = Vec::new();
    let mut curve_records: Vec<CurveSpec> = Vec::new();
    let mut replay_mismatches = 0usize;
    let mut replay_checks = 0usize;

    for &fam in &families {
        for &k in &K_LADDER {
            let curve = find_certified_curve(fam, k);
            curve_records.push(curve.clone());

            let mut secrets = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut targets = Vec::with_capacity(INSTANCES_PER_CELL);
            for idx in 0..(INSTANCES_PER_CELL as u64) {
                let (d, q) = plant_challenge(&curve, idx);
                secrets.push(d);
                targets.push(q);
            }

            let mut brent_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut dp20_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut dp32_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut dp32_aa_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut naive8_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut orb2_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut orb4_outs = Vec::with_capacity(INSTANCES_PER_CELL);
            let mut orb6_outs = Vec::with_capacity(INSTANCES_PER_CELL);

            for (i, &q) in targets.iter().enumerate() {
                let idx = i as u64;
                let br = solve_plain_brent_k20(&curve, q, idx, STREAM_WALK_PRIMARY);
                brent_outs.push(br.brent);
                dp20_outs.push(br.dp_k20);

                dp32_outs.push(solve_dp_walk(
                    &curve,
                    q,
                    idx,
                    STREAM_WALK_PRIMARY,
                    1,
                    32,
                    false,
                ));
                dp32_aa_outs.push(solve_dp_walk(&curve, q, idx, STREAM_WALK_AA, 1, 32, false));
                naive8_outs.push(solve_dp_walk(
                    &curve,
                    q,
                    idx,
                    STREAM_WALK_PRIMARY,
                    2,
                    8,
                    false,
                ));

                let o2 = solve_dp_walk(&curve, q, idx, STREAM_WALK_PRIMARY, 2, 32, true);
                if k == 22 {
                    replay_checks += 1;
                    let o2_rep = solve_dp_walk(&curve, q, idx, STREAM_WALK_PRIMARY, 2, 32, true);
                    if o2 != o2_rep {
                        replay_mismatches += 1;
                    }
                }
                orb2_outs.push(o2);

                if fam == CurveFamily::J1728 {
                    let o4 = solve_dp_walk(&curve, q, idx, STREAM_WALK_PRIMARY, 4, 32, true);
                    if k == 22 {
                        replay_checks += 1;
                        let o4_rep =
                            solve_dp_walk(&curve, q, idx, STREAM_WALK_PRIMARY, 4, 32, true);
                        if o4 != o4_rep {
                            replay_mismatches += 1;
                        }
                    }
                    orb4_outs.push(o4);
                }
                if fam == CurveFamily::J0 {
                    let o6 = solve_dp_walk(&curve, q, idx, STREAM_WALK_PRIMARY, 6, 32, true);
                    if k == 22 {
                        replay_checks += 1;
                        let o6_rep =
                            solve_dp_walk(&curve, q, idx, STREAM_WALK_PRIMARY, 6, 32, true);
                        if o6 != o6_rep {
                            replay_mismatches += 1;
                        }
                    }
                    orb6_outs.push(o6);
                }
            }

            summaries.push(summarize_arm("plain_brent_k20", &curve, &brent_outs, &secrets));
            summaries.push(summarize_arm("plain_dp_k20", &curve, &dp20_outs, &secrets));
            summaries.push(summarize_arm("plain_dp_k32", &curve, &dp32_outs, &secrets));
            summaries.push(summarize_arm(
                "plain_dp_k32_aa",
                &curve,
                &dp32_aa_outs,
                &secrets,
            ));
            summaries.push(summarize_arm("naive_neg_k8", &curve, &naive8_outs, &secrets));
            summaries.push(summarize_arm("canon_dp_orbit2", &curve, &orb2_outs, &secrets));
            if fam == CurveFamily::J1728 {
                summaries.push(summarize_arm("canon_dp_orbit4", &curve, &orb4_outs, &secrets));
            }
            if fam == CurveFamily::J0 {
                summaries.push(summarize_arm("canon_dp_orbit6", &curve, &orb6_outs, &secrets));
            }
        }
    }

    // Compute OLS log-log scaling exponents `log(mean_walk_adds) = c + beta_hat * log(r)` across k in {14..28}.
    let arm_family_pairs: &[(&str, &str)] = &[
        ("plain_brent_k20", "ordinary"),
        ("plain_brent_k20", "j1728"),
        ("plain_brent_k20", "j0"),
        ("plain_dp_k32", "ordinary"),
        ("plain_dp_k32", "j1728"),
        ("plain_dp_k32", "j0"),
        ("naive_neg_k8", "ordinary"),
        ("naive_neg_k8", "j1728"),
        ("naive_neg_k8", "j0"),
        ("canon_dp_orbit2", "ordinary"),
        ("canon_dp_orbit2", "j1728"),
        ("canon_dp_orbit2", "j0"),
        ("canon_dp_orbit4", "j1728"),
        ("canon_dp_orbit6", "j0"),
    ];

    let mut fits: Vec<FitEntry> = Vec::new();
    let mut any_falsifier = false;
    for &(arm, fam) in arm_family_pairs {
        let rows: Vec<&ArmSummary> = summaries
            .iter()
            .filter(|s| s.arm == arm && s.family == fam)
            .collect();
        let xs: Vec<f64> = rows.iter().map(|s| (s.r as f64).ln()).collect();
        let ys: Vec<f64> = rows.iter().map(|s| s.mean_walk_adds.ln()).collect();
        let (beta_hat, se_beta, r2) = ols_fit(&xs, &ys);
        let falsifier = beta_hat < 0.45;
        if falsifier {
            any_falsifier = true;
        }
        fits.push(FitEntry {
            arm,
            family: fam,
            beta_hat,
            se_beta,
            r2,
            falsifier_sub_045: falsifier,
        });
    }

    let wall_s = t0.elapsed().as_secs_f64();
    let total_solves: usize = summaries.iter().map(|s| s.n).sum();
    let total_exact: usize = summaries.iter().map(|s| s.exact_recoveries).sum();

    println!(
        "CYCLEFREE-AUT-ORBIT-RHO-20261221 completed in {:.3}s | exact={}/{} | replay_mismatches={}/{} | falsifier={}",
        wall_s, total_exact, total_solves, replay_mismatches, replay_checks, any_falsifier
    );
    println!(
        "{:<10} {:>2} {:<16} {:>6} {:>8} {:>8} {:>10}",
        "family", "k", "arm", "exact", "S_dp", "S_fops", "restarts"
    );
    for s in &summaries {
        if s.arm == "plain_dp_k20" || s.arm == "plain_dp_k32_aa" {
            continue;
        }
        println!(
            "{:<10} {:>2} {:<16} {:>2}/{:<3} {:>8.4} {:>8.4} {:>10.2}",
            s.family,
            s.k_bits,
            s.arm,
            s.exact_recoveries,
            s.n,
            s.mean_s_dp,
            s.mean_s_fops,
            s.mean_restarts
        );
    }
    println!("\nOLS scaling fits log(walk_adds) ~ beta_hat * log(r) across k in {{14,18,22,26,28}}:");
    for f in &fits {
        println!(
            "  {:<16} {:<10} beta_hat = {:.4} +- {:.4} (R^2 = {:.5}) falsifier={}",
            f.arm, f.family, f.beta_hat, f.se_beta, f.r2, f.falsifier_sub_045
        );
    }

    if let Some(path) = out_path {
        let json = render_json_summary(
            wall_s,
            total_solves,
            total_exact,
            replay_checks,
            replay_mismatches,
            any_falsifier,
            &curve_records,
            &summaries,
            &fits,
        );
        fs::write(path, json).expect("failed to write JSON summary");
    }
}

#[allow(clippy::too_many_arguments)]
fn render_json_summary(
    wall_s: f64,
    total_solves: usize,
    total_exact: usize,
    replay_checks: usize,
    replay_mismatches: usize,
    any_falsifier: bool,
    curves: &[CurveSpec],
    summaries: &[ArmSummary],
    fits: &[FitEntry],
) -> String {
    let mut out = String::with_capacity(32_768);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"CYCLEFREE-AUT-ORBIT-RHO-20261221\",\n");
    out.push_str(&format!("  \"root_seed\": {},\n", ROOT_SEED));
    out.push_str(&format!("  \"wall_seconds\": {:.6},\n", wall_s));
    out.push_str(&format!("  \"total_solves\": {},\n", total_solves));
    out.push_str(&format!("  \"total_exact_recoveries\": {},\n", total_exact));
    out.push_str(&format!("  \"replay_checks_k22\": {},\n", replay_checks));
    out.push_str(&format!("  \"replay_mismatches\": {},\n", replay_mismatches));
    out.push_str(&format!("  \"falsifier_fired\": {},\n", any_falsifier));

    out.push_str("  \"curves\": [\n");
    for (i, c) in curves.iter().enumerate() {
        let comma = if i + 1 == curves.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"family\": \"{}\", \"k_bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"cofactor\": {}, \"r\": {}, \"generator\": [{}, {}], \"beta\": {}, \"iota\": {}, \"lam4\": {}, \"lam6\": {}}}{}\n",
            c.family.as_str(),
            c.k_bits,
            c.p,
            c.a,
            c.b,
            c.cofactor,
            c.r,
            c.generator.0,
            c.generator.1,
            c.beta,
            c.iota,
            c.lam4,
            c.lam6,
            comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"cells\": [\n");
    for (i, s) in summaries.iter().enumerate() {
        let comma = if i + 1 == summaries.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"family\": \"{}\", \"k_bits\": {}, \"arm\": \"{}\", \"p\": {}, \"r\": {}, \"dp_bits\": {}, \"n\": {}, \"exact_recoveries\": {}, \"mean_walk_adds\": {:.4}, \"median_walk_adds\": {}, \"mean_s_dp\": {:.6}, \"median_s_dp\": {:.6}, \"mean_s_total\": {:.6}, \"mean_s_fops\": {:.6}, \"mean_restarts\": {:.4}, \"max_restarts\": {}, \"mean_stab_doublings\": {:.4}, \"mean_dp_stored\": {:.2}}}{}\n",
            s.family,
            s.k_bits,
            s.arm,
            s.p,
            s.r,
            s.dp_bits,
            s.n,
            s.exact_recoveries,
            s.mean_walk_adds,
            s.median_walk_adds,
            s.mean_s_dp,
            s.median_s_dp,
            s.mean_s_total,
            s.mean_s_fops,
            s.mean_restarts,
            s.max_restarts,
            s.mean_stab_doublings,
            s.mean_dp_stored,
            comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"scaling_fits\": [\n");
    for (i, f) in fits.iter().enumerate() {
        let comma = if i + 1 == fits.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"arm\": \"{}\", \"family\": \"{}\", \"beta_hat\": {:.6}, \"se_beta\": {:.6}, \"r2\": {:.6}, \"falsifier_sub_045\": {}}}{}\n",
            f.arm, f.family, f.beta_hat, f.se_beta, f.r2, f.falsifier_sub_045, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut mode = "bench".to_string();
    let mut arm = String::new();
    let mut seed: u64 = 1;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" => {
                i += 1;
                mode = args[i].clone();
            }
            "--arm" => {
                i += 1;
                arm = args[i].clone();
            }
            "--seed" => {
                i += 1;
                seed = args[i].parse().expect("invalid --seed");
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown argument {}", other),
        }
        i += 1;
    }

    if mode == "otto" {
        assert!(!arm.is_empty(), "--arm required in --mode otto");
        run_otto_mode(&arm, seed);
    } else {
        run_full_benchmark(out_path.as_deref());
    }
}
