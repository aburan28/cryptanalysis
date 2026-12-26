#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use lhw_preproc_frontier::{
    binom, ec_scalar_mul_verify, solve_online_no_precomp, CoppersmithFixedAdvice, Point,
    RandomizedPermSplitAdvice, SingleSolveOutcome, SplitMix64, WeightRestrictedBlDp, BATCH_W,
    BL_DP_BITS, BL_MAX_CHAIN, BL_ONLINE_WALK_CAP, CURVE_A, CURVE_B, CURVE_J, CURVE_N, GX, GY, P,
};

const ADVICE_MASKS_SEED: u64 = 2026122301;
const BL_OFFLINE_SEED: u64 = 2026122302;
const ONLINE_FALLBACK_SEED: u64 = 2026122303;
const STREAM_A_SEED: u64 = 2026122311;
const STREAM_AA_SEED: u64 = 2026122322;
const DEFAULT_N_TARGETS: usize = 32;

#[derive(Clone, Debug)]
struct CellRow {
    m: usize,
    w: usize,
    s_budget: usize,
    s_stored: usize,
    arm: &'static str,
    stream: &'static str,
    universe_u: u64,
    p_split_single: f64,
    n: usize,
    verified: usize,
    p_offline_group_ops: u64,
    offline_ops30: u64,
    advice_hits: usize,
    epsilon_advice: f64,
    t_advice_group_ops: f64,
    t_over_epsilon: f64,
    t_online_group_ops: f64,
    online_ops30: f64,
    wall_us_per_solve: f64,
    st_over_u: f64,
    st2_over_u: f64,
    st2_over_u2: f64,
}

#[derive(Clone, Copy, Debug)]
struct CellMeta {
    m: usize,
    w: usize,
    s_budget: usize,
    s_stored: usize,
    arm: &'static str,
    stream: &'static str,
    p_offline_group_ops: u64,
    offline_ops30: u64,
}

fn summarize_outcomes(meta: CellMeta, outcomes: &[SingleSolveOutcome], elapsed_s: f64) -> CellRow {
    let CellMeta {
        m,
        w,
        s_budget,
        s_stored,
        arm,
        stream,
        p_offline_group_ops,
        offline_ops30,
    } = meta;
    let n = outcomes.len();
    let universe_u = binom(m, w);
    let p_split_single =
        (binom(m / 2, w / 2) * binom(m - m / 2, w - w / 2)) as f64 / (universe_u as f64);
    let verified = outcomes.iter().filter(|o| o.verified).count();
    let advice_hits = outcomes.iter().filter(|o| o.advice_hit).count();
    let epsilon_advice = (advice_hits as f64) / (n as f64);

    let sum_adv_gops: u64 = outcomes.iter().map(|o| o.advice_ops.group_ops).sum();
    let sum_tot_gops: u64 = outcomes.iter().map(|o| o.total_online_ops.group_ops).sum();
    let sum_tot_ops30: u64 = outcomes.iter().map(|o| o.total_online_ops.ops30()).sum();

    let t_advice_group_ops = (sum_adv_gops as f64) / (n as f64);
    let eff_eps = epsilon_advice.max(1.0 / (universe_u as f64));
    let t_over_epsilon = if t_advice_group_ops > 0.0 {
        t_advice_group_ops / eff_eps
    } else {
        0.0
    };
    let t_online_group_ops = (sum_tot_gops as f64) / (n as f64);
    let online_ops30 = (sum_tot_ops30 as f64) / (n as f64);
    let wall_us_per_solve = (elapsed_s * 1.0e6) / (n as f64);

    let s_f = s_budget as f64;
    let u_f = universe_u as f64;
    let st_over_u = (s_f * t_online_group_ops) / u_f;
    let st2_over_u = (s_f * t_online_group_ops * t_online_group_ops) / u_f;
    let st2_over_u2 = st2_over_u / u_f;

    CellRow {
        m,
        w,
        s_budget,
        s_stored,
        arm,
        stream,
        universe_u,
        p_split_single,
        n,
        verified,
        p_offline_group_ops,
        offline_ops30,
        advice_hits,
        epsilon_advice,
        t_advice_group_ops,
        t_over_epsilon,
        t_online_group_ops,
        online_ops30,
        wall_us_per_solve,
        st_over_u,
        st2_over_u,
        st2_over_u2,
    }
}

fn generate_targets(m: usize, w: usize, n_targets: usize, base_seed: u64) -> Vec<(u64, Point)> {
    let cell_seed = base_seed ^ ((m as u64) << 20) ^ ((w as u64) << 8);
    let mut rng = SplitMix64::new(cell_seed);
    let mut masks = Vec::with_capacity(n_targets);
    while masks.len() < n_targets {
        let cand = rng.sample_lhw_mask(m, w);
        if !masks.contains(&cand) {
            masks.push(cand);
        }
    }
    masks
        .into_iter()
        .map(|x| (x, ec_scalar_mul_verify(Point::GENERATOR, x)))
        .collect()
}

fn main() {
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut n_targets = DEFAULT_N_TARGETS;

    let args: Vec<String> = env::args().collect();
    let mut idx = 1usize;
    while idx < args.len() {
        match args[idx].as_str() {
            "--out" => {
                idx += 1;
                out_path = PathBuf::from(&args[idx]);
            }
            "--n" => {
                idx += 1;
                n_targets = args[idx].parse().expect("valid --n");
            }
            other => panic!("unknown CLI flag: {other}"),
        }
        idx += 1;
    }

    let t_start = Instant::now();
    let regimes = [(32usize, 4usize), (32, 5), (32, 6), (40, 4), (40, 5), (40, 6)];
    let s_budgets = [64usize, 256, 1024, 4096];
    let streams: [(&'static str, u64); 2] = [("A", STREAM_A_SEED), ("A_prime", STREAM_AA_SEED)];

    let mut rows: Vec<CellRow> = Vec::with_capacity(regimes.len() * s_budgets.len() * 4 * 2);

    for &(m, w) in &regimes {
        // Pre-generate blind target streams for (m, w) once so all S and arms face identical blind Q targets.
        let targets_a = generate_targets(m, w, n_targets, streams[0].1);
        let targets_aa = generate_targets(m, w, n_targets, streams[1].1);

        for &s_budget in &s_budgets {
            let cell_tag = ((m as u64) << 32) ^ ((w as u64) << 24) ^ (s_budget as u64);
            let arm1 = CoppersmithFixedAdvice::build(m, w, s_budget);
            let arm2 =
                WeightRestrictedBlDp::build(m, w, s_budget, BL_OFFLINE_SEED ^ cell_tag);
            let arm3 = RandomizedPermSplitAdvice::build(
                m,
                w,
                s_budget,
                ADVICE_MASKS_SEED ^ cell_tag,
                arm1.offline_ops.group_ops,
            );

            assert!(arm1.table.len() <= s_budget);
            assert!(arm2.dp_table.len() <= s_budget);
            assert!(arm3.table.len() <= s_budget);
            assert!(
                arm3.offline_ops.group_ops <= arm1.offline_ops.group_ops,
                "Arm 3 offline P must not exceed Arm 1 offline P"
            );

            for (s_idx, &(stream_name, _)) in streams.iter().enumerate() {
                let targets = if s_idx == 0 { &targets_a } else { &targets_aa };
                let fb_base = ONLINE_FALLBACK_SEED ^ cell_tag ^ ((s_idx as u64) << 48);

                // Arm 1: coppersmith_split_advice
                let t0 = Instant::now();
                let mut out1 = Vec::with_capacity(n_targets);
                for (i, &(x_true, q)) in targets.iter().enumerate() {
                    let res = arm1.solve(q, fb_base ^ (0x1000 + i as u64));
                    assert!(res.verified && res.recovered_x == x_true);
                    out1.push(res);
                }
                rows.push(summarize_outcomes(
                    CellMeta {
                        m,
                        w,
                        s_budget,
                        s_stored: arm1.table.len(),
                        arm: "coppersmith_split_advice",
                        stream: stream_name,
                        p_offline_group_ops: arm1.offline_ops.group_ops,
                        offline_ops30: arm1.offline_ops.ops30(),
                    },
                    &out1,
                    t0.elapsed().as_secs_f64(),
                ));

                // Arm 2: weight_restricted_bl_dp
                let t0 = Instant::now();
                let mut out2 = Vec::with_capacity(n_targets);
                for (i, &(x_true, q)) in targets.iter().enumerate() {
                    let res = arm2.solve(q, fb_base ^ (0x2000 + i as u64));
                    assert!(res.verified && res.recovered_x == x_true);
                    out2.push(res);
                }
                rows.push(summarize_outcomes(
                    CellMeta {
                        m,
                        w,
                        s_budget,
                        s_stored: arm2.dp_table.len(),
                        arm: "weight_restricted_bl_dp",
                        stream: stream_name,
                        p_offline_group_ops: arm2.offline_ops.group_ops,
                        offline_ops30: arm2.offline_ops.ops30(),
                    },
                    &out2,
                    t0.elapsed().as_secs_f64(),
                ));

                // Arm 3: randomized_perm_split_advice
                let t0 = Instant::now();
                let mut out3 = Vec::with_capacity(n_targets);
                for (i, &(x_true, q)) in targets.iter().enumerate() {
                    let res = arm3.solve(q, fb_base ^ (0x3000 + i as u64));
                    assert!(res.verified && res.recovered_x == x_true);
                    out3.push(res);
                }
                rows.push(summarize_outcomes(
                    CellMeta {
                        m,
                        w,
                        s_budget,
                        s_stored: arm3.table.len(),
                        arm: "randomized_perm_split_advice",
                        stream: stream_name,
                        p_offline_group_ops: arm3.offline_ops.group_ops,
                        offline_ops30: arm3.offline_ops.ops30(),
                    },
                    &out3,
                    t0.elapsed().as_secs_f64(),
                ));

                // Arm 4: online_coppersmith_babystep_no_precomp
                let t0 = Instant::now();
                let mut out4 = Vec::with_capacity(n_targets);
                for (i, &(x_true, q)) in targets.iter().enumerate() {
                    let res = solve_online_no_precomp(
                        q,
                        m,
                        w,
                        s_budget,
                        fb_base ^ (0x4000 + i as u64),
                    );
                    assert!(res.verified && res.recovered_x == x_true);
                    out4.push(res);
                }
                let s_online_cap = s_budget.min(binom(m / 2, w / 2) as usize);
                rows.push(summarize_outcomes(
                    CellMeta {
                        m,
                        w,
                        s_budget,
                        s_stored: s_online_cap,
                        arm: "online_coppersmith_babystep_no_precomp",
                        stream: stream_name,
                        p_offline_group_ops: 0,
                        offline_ops30: 0,
                    },
                    &out4,
                    t0.elapsed().as_secs_f64(),
                ));
            }
        }
    }

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let total_solves: usize = rows.iter().map(|r| r.n).sum();
    let total_verified: usize = rows.iter().map(|r| r.verified).sum();
    let all_exact_verified = total_solves == total_verified;
    let exact_recovery_rate = (total_verified as f64) / (total_solves as f64);

    let min_st_over_u = rows
        .iter()
        .map(|r| r.st_over_u)
        .fold(f64::INFINITY, f64::min);

    let find_row = |m: usize, w: usize, s: usize, arm: &str, stream: &str| -> &CellRow {
        rows.iter()
            .find(|r| {
                r.m == m && r.w == w && r.s_budget == s && r.arm == arm && r.stream == stream
            })
            .expect("row exists")
    };

    let mut min_m40_w56_st2_over_u2 = f64::INFINITY;
    let mut min_m40_w56_s4096_perm_vs_fixed_ops30_gain = f64::INFINITY;
    let mut max_m40_w56_s4096_perm_vs_fixed_ops30_gain = 0.0f64;
    let mut min_m40_w56_s4096_perm_vs_bl_ops30_gain = f64::INFINITY;
    let mut falsifier_triggered = false;

    for &w in &[5usize, 6] {
        for &s in &s_budgets {
            for &(stream_name, _) in &streams {
                let r1 = find_row(40, w, s, "coppersmith_split_advice", stream_name);
                let r2 = find_row(40, w, s, "weight_restricted_bl_dp", stream_name);
                let r3 = find_row(40, w, s, "randomized_perm_split_advice", stream_name);
                for r in [r1, r2, r3] {
                    min_m40_w56_st2_over_u2 = min_m40_w56_st2_over_u2.min(r.st2_over_u2);
                }
                if s == 4096 {
                    let g_fixed = r1.online_ops30 / r3.online_ops30;
                    let g_bl = r2.online_ops30 / r3.online_ops30;
                    min_m40_w56_s4096_perm_vs_fixed_ops30_gain =
                        min_m40_w56_s4096_perm_vs_fixed_ops30_gain.min(g_fixed);
                    max_m40_w56_s4096_perm_vs_fixed_ops30_gain =
                        max_m40_w56_s4096_perm_vs_fixed_ops30_gain.max(g_fixed);
                    min_m40_w56_s4096_perm_vs_bl_ops30_gain =
                        min_m40_w56_s4096_perm_vs_bl_ops30_gain.min(g_bl);
                }
            }
            // Check pre-registered falsifier at (m = 40, w, S) across both streams:
            let a1 = find_row(40, w, s, "coppersmith_split_advice", "A");
            let a2 = find_row(40, w, s, "weight_restricted_bl_dp", "A");
            let a3 = find_row(40, w, s, "randomized_perm_split_advice", "A");
            let p1 = find_row(40, w, s, "coppersmith_split_advice", "A_prime");
            let p2 = find_row(40, w, s, "weight_restricted_bl_dp", "A_prime");
            let p3 = find_row(40, w, s, "randomized_perm_split_advice", "A_prime");

            let arm3_triggers_cell = a3.st_over_u < 0.50
                && p3.st_over_u < 0.50
                && a3.st2_over_u2 < 0.25
                && p3.st2_over_u2 < 0.25
                && (a1.online_ops30 / a3.online_ops30) >= 1.50
                && (p1.online_ops30 / p3.online_ops30) >= 1.50
                && (a2.online_ops30 / a3.online_ops30) >= 1.50
                && (p2.online_ops30 / p3.online_ops30) >= 1.50;
            if arm3_triggers_cell {
                falsifier_triggered = true;
            }
        }
    }

    // Pooled Stream A vs Stream A' relative drift across all 24 cells per arm.
    let arms = [
        "coppersmith_split_advice",
        "weight_restricted_bl_dp",
        "randomized_perm_split_advice",
        "online_coppersmith_babystep_no_precomp",
    ];
    let mut pooled_drifts = Vec::new();
    for &arm in &arms {
        let sum_a: f64 = rows
            .iter()
            .filter(|r| r.arm == arm && r.stream == "A")
            .map(|r| r.t_online_group_ops)
            .sum();
        let sum_aa: f64 = rows
            .iter()
            .filter(|r| r.arm == arm && r.stream == "A_prime")
            .map(|r| r.t_online_group_ops)
            .sum();
        let drift = (sum_a - sum_aa).abs() / sum_a.max(1.0);
        pooled_drifts.push((arm, drift));
    }

    // Format clean deterministic JSON without external crates.
    let mut json = String::with_capacity(131_072);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"LHW-PREPROCESSING-FRONTIER-20261223\",\n");
    json.push_str("  \"atlas_lead\": \"LEAD-RHO-lhw-preprocessing-frontier\",\n");
    json.push_str("  \"idea_ref\": \"IDEA-20260930-79abd9\",\n");
    json.push_str(&format!(
        "  \"curve\": {{\"label\": \"mersenne61_ord\", \"p\": \"{P}\", \"a\": \"{CURVE_A}\", \"b\": \"{CURVE_B}\", \"n\": \"{CURVE_N}\", \"j_invariant\": \"{CURVE_J}\", \"gx\": \"{GX}\", \"gy\": \"{GY}\"}},\n"
    ));
    json.push_str(&format!("  \"n_targets_per_cell\": {n_targets},\n"));
    json.push_str(&format!("  \"batch_width_w\": {BATCH_W},\n"));
    json.push_str(&format!("  \"bl_dp_bits\": {BL_DP_BITS},\n"));
    json.push_str(&format!("  \"bl_max_chain\": {BL_MAX_CHAIN},\n"));
    json.push_str(&format!("  \"bl_online_walk_cap\": {BL_ONLINE_WALK_CAP},\n"));
    json.push_str(&format!("  \"total_cells\": {},\n", rows.len()));
    json.push_str(&format!("  \"total_solves\": {total_solves},\n"));
    json.push_str(&format!("  \"total_verified\": {total_verified},\n"));
    json.push_str(&format!("  \"exact_recovery_rate\": {exact_recovery_rate:.6},\n"));
    json.push_str(&format!("  \"all_exact_verified\": {all_exact_verified},\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str(&format!("  \"min_st_over_u\": {min_st_over_u:.6},\n"));
    json.push_str(&format!(
        "  \"min_m40_w56_st2_over_u2\": {min_m40_w56_st2_over_u2:.8},\n"
    ));
    json.push_str(&format!(
        "  \"min_m40_w56_s4096_perm_vs_fixed_ops30_gain\": {min_m40_w56_s4096_perm_vs_fixed_ops30_gain:.6},\n"
    ));
    json.push_str(&format!(
        "  \"max_m40_w56_s4096_perm_vs_fixed_ops30_gain\": {max_m40_w56_s4096_perm_vs_fixed_ops30_gain:.6},\n"
    ));
    json.push_str(&format!(
        "  \"min_m40_w56_s4096_perm_vs_bl_ops30_gain\": {min_m40_w56_s4096_perm_vs_bl_ops30_gain:.6},\n"
    ));
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    json.push_str("  \"pooled_stream_rel_drift_by_arm\": {\n");
    for (i, &(arm, drift)) in pooled_drifts.iter().enumerate() {
        let comma = if i + 1 < pooled_drifts.len() { "," } else { "" };
        json.push_str(&format!("    \"{arm}\": {drift:.6}{comma}\n"));
    }
    json.push_str("  },\n");
    json.push_str("  \"rows\": [\n");
    for (i, r) in rows.iter().enumerate() {
        let comma = if i + 1 < rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"s_budget\": {}, \"s_stored\": {}, \"arm\": \"{}\", \"stream\": \"{}\", \"universe_u\": {}, \"p_split_single\": {:.6}, \"n\": {}, \"verified\": {}, \"p_offline_group_ops\": {}, \"offline_ops30\": {}, \"advice_hits\": {}, \"epsilon_advice\": {:.6}, \"t_advice_group_ops\": {:.3}, \"t_over_epsilon\": {:.3}, \"t_online_group_ops\": {:.3}, \"online_ops30\": {:.3}, \"wall_us_per_solve\": {:.3}, \"st_over_u\": {:.6}, \"st2_over_u\": {:.3}, \"st2_over_u2\": {:.8}}}{comma}\n",
            r.m,
            r.w,
            r.s_budget,
            r.s_stored,
            r.arm,
            r.stream,
            r.universe_u,
            r.p_split_single,
            r.n,
            r.verified,
            r.p_offline_group_ops,
            r.offline_ops30,
            r.advice_hits,
            r.epsilon_advice,
            r.t_advice_group_ops,
            r.t_over_epsilon,
            r.t_online_group_ops,
            r.online_ops30,
            r.wall_us_per_solve,
            r.st_over_u,
            r.st2_over_u,
            r.st2_over_u2
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "DONE: {total_verified}/{total_solves} exact verified solves in {elapsed_s:.3}s -> {} (falsifier_triggered={falsifier_triggered}, min_st_over_u={min_st_over_u:.4})",
        out_path.display()
    );
}
