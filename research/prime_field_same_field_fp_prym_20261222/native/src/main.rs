#![forbid(unsafe_code)]
//! Zero-dependency measurement harness for `SAME-FIELD-FP-PRYM-GLUING-20261222`:
//! Same-field `F_p` (`n = 1`) genus-2 HLP `(2,2)`-gluing (`hlp_g2_prym`) and genus-3 split Ciani
//! plane-quartic Diem secant sieve (`ciani_g3_diem`) vs engineered `E(F_p)` `m = 5` IC (`ec_m5_ic`)
//! and `W = 16` `cyclefree_pollard_rho` across `p in {8191, 32771, 131071, 524287}` (`13..19` bits).

mod baselines;
mod ciani_g3;
mod fp_ec;
mod hlp_g2;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use baselines::{solve_cyclefree_pollard_rho, solve_ec_m5_ic};
use ciani_g3::{run_symmetry_collapse_panel, solve_ciani_g3_diem, CianiQuarticG3, SymmetryPanelResult};
use fp_ec::{Curve, OpCounters, SolveOutcome, SplitMix64};
use hlp_g2::{solve_hlp_g2_prym, HlpGluedCoverG2};

#[derive(Clone, Copy)]
struct FrozenCurveSpec {
    label: &'static str,
    bits: u32,
    p: u64,
    q3_d: u64,
    q3_e: u64,
    q3_f: u64,
    q3_s0: u64,
    e_a: u64,
    e_b: u64,
    e_j: u64,
    e_order: u64,
    cofactor: u64,
    r: u64,
    gx: u64,
    gy: u64,
    hlp_x0: u64,
    hlp_lambda: u64,
    aux_a: u64,
    aux_b: u64,
    aux_order: u64,
    aux_lpf: u64,
    fb_k: usize,
    rho_dp_bits: u32,
}

const FROZEN_CURVES: [FrozenCurveSpec; 4] = [
    FrozenCurveSpec {
        label: "c13",
        bits: 13,
        p: 8191,
        q3_d: 4,
        q3_e: 15,
        q3_f: 3,
        q3_s0: 7402,
        e_a: 7519,
        e_b: 2304,
        e_j: 5845,
        e_order: 8182,
        cofactor: 2,
        r: 4091,
        gx: 4204,
        gy: 1132,
        hlp_x0: 60,
        hlp_lambda: 1,
        aux_a: 7416,
        aux_b: 777,
        aux_order: 8100,
        aux_lpf: 5,
        fb_k: 26,
        rho_dp_bits: 3,
    },
    FrozenCurveSpec {
        label: "c15",
        bits: 15,
        p: 32771,
        q3_d: 1,
        q3_e: 22,
        q3_f: 3,
        q3_s0: 29990,
        e_a: 19666,
        e_b: 11710,
        e_j: 15108,
        e_order: 32986,
        cofactor: 2,
        r: 16493,
        gx: 455,
        gy: 12758,
        hlp_x0: 63,
        hlp_lambda: 1,
        aux_a: 4370,
        aux_b: 175,
        aux_order: 32768,
        aux_lpf: 2,
        fb_k: 51,
        rho_dp_bits: 4,
    },
    FrozenCurveSpec {
        label: "c17",
        bits: 17,
        p: 131071,
        q3_d: 4,
        q3_e: 12,
        q3_f: 3,
        q3_s0: 82255,
        e_a: 130639,
        e_b: 2816,
        e_j: 60245,
        e_order: 131126,
        cofactor: 2,
        r: 65563,
        gx: 65554,
        gy: 12286,
        hlp_x0: 11,
        hlp_lambda: 1,
        aux_a: 109519,
        aux_b: 13567,
        aux_order: 131250,
        aux_lpf: 7,
        fb_k: 102,
        rho_dp_bits: 5,
    },
    FrozenCurveSpec {
        label: "c19",
        bits: 19,
        p: 524287,
        q3_d: 3,
        q3_e: 33,
        q3_f: 5,
        q3_s0: 51836,
        e_a: 520399,
        e_b: 474239,
        e_j: 504465,
        e_order: 524386,
        cofactor: 2,
        r: 262193,
        gx: 436522,
        gy: 505480,
        hlp_x0: 164,
        hlp_lambda: 1,
        aux_a: 507647,
        aux_b: 471105,
        aux_order: 523908,
        aux_lpf: 11,
        fb_k: 205,
        rho_dp_bits: 5,
    },
];

const ARMS: [&str; 4] = [
    "hlp_g2_prym",
    "ciani_g3_diem",
    "ec_m5_ic",
    "cyclefree_pollard_rho",
];

const N_SOLVES_PER_CELL: usize = 6;
const SEED_A_SECRETS: u64 = 2026122251;
const SEED_A_SOLVER: u64 = 2026122252;
const SEED_AA_SECRETS: u64 = 2026122253;
const SEED_AA_SOLVER: u64 = 2026122254;
const SEED_SYM_PANEL: u64 = 2026122255;

struct CellSummary {
    curve: &'static str,
    bits: u32,
    p: u64,
    r: u64,
    arm: &'static str,
    stream: &'static str,
    n_solves: usize,
    verified_solves: usize,
    fb_cols: usize,
    pure_ic_fb_ratio: f64,
    mean_ops30: f64,
    median_ops30: f64,
    mean_wall_ns: f64,
    median_wall_ns: f64,
    mean_trials: f64,
    mean_relations: f64,
    empirical_smooth_prob: f64,
    outcomes: Vec<SolveOutcome>,
}

fn median_u64(vals: &[u64]) -> f64 {
    let mut v = vals.to_vec();
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2] as f64
    } else {
        (v[n / 2 - 1] as f64 + v[n / 2] as f64) * 0.5
    }
}

fn ols_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = lx.iter().zip(&ly).map(|(x, y)| (x - mx) * (y - my)).sum();
    let den: f64 = lx.iter().map(|x| (x - mx) * (x - mx)).sum();
    num / den
}

fn run_arm_solve(
    spec: &FrozenCurveSpec,
    arm: &str,
    q: (u64, u64),
    solver_seed: u64,
) -> SolveOutcome {
    let curve = Curve::new(spec.p, spec.e_a, spec.e_b);
    let g = (spec.gx, spec.gy);
    match arm {
        "hlp_g2_prym" => solve_hlp_g2_prym(
            curve,
            g,
            spec.r,
            spec.cofactor,
            q,
            spec.hlp_x0,
            spec.hlp_lambda,
            spec.fb_k,
            solver_seed,
        ),
        "ciani_g3_diem" => solve_ciani_g3_diem(
            curve,
            g,
            spec.r,
            spec.cofactor,
            q,
            spec.q3_d,
            spec.q3_e,
            spec.q3_f,
            spec.q3_s0,
            spec.fb_k,
            solver_seed,
        ),
        "ec_m5_ic" => solve_ec_m5_ic(curve, g, spec.r, spec.cofactor, q, solver_seed),
        "cyclefree_pollard_rho" => {
            solve_cyclefree_pollard_rho(curve, g, spec.r, q, spec.rho_dp_bits, solver_seed)
        }
        _ => panic!("unknown arm {arm}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let suite_t0 = Instant::now();

    // Validate curve invariants before running
    for spec in &FROZEN_CURVES {
        assert_eq!(spec.cofactor * spec.r, spec.e_order);
        let mut c = OpCounters::default();
        let curve = Curve::new(spec.p, spec.e_a, spec.e_b);
        let g_pt = Some((spec.gx, spec.gy));
        assert!(curve.is_on_curve(g_pt));
        assert!(curve.is_on_curve(curve.neg(g_pt)));
        assert!(curve.mul(spec.r, g_pt, &mut c).is_none());
        let hlp = HlpGluedCoverG2::build(curve, spec.hlp_x0, spec.hlp_lambda, &mut c);
        assert_eq!(hlp.aux_e1.a, spec.aux_a);
        assert_eq!(hlp.aux_e1.b, spec.aux_b);
        assert!(hlp.check_discriminant_matched());
        let q3 = CianiQuarticG3::build(curve, spec.q3_d, spec.q3_e, spec.q3_f, spec.q3_s0, &mut c);
        let mut found_lift = false;
        for mult in 1..20u64 {
            if let Some(pt) = curve.mul(mult, g_pt, &mut c) {
                if let Some((qx, qy)) = q3.lift_e_to_q3(pt, &mut c) {
                    assert!(q3.is_on_q3(qx, qy));
                    found_lift = true;
                    break;
                }
            }
        }
        assert!(found_lift);
    }

    let mut cells: Vec<CellSummary> = Vec::with_capacity(32);
    let streams = [
        ("A", SEED_A_SECRETS, SEED_A_SOLVER),
        ("Ap", SEED_AA_SECRETS, SEED_AA_SOLVER),
    ];

    for &(stream_name, sec_seed_base, sol_seed_base) in &streams {
        for (c_idx, spec) in FROZEN_CURVES.iter().enumerate() {
            let curve = Curve::new(spec.p, spec.e_a, spec.e_b);
            let g = (spec.gx, spec.gy);
            let mut sec_rng = SplitMix64::new(sec_seed_base ^ ((c_idx as u64 + 1) * 0x517C_C1B7));
            let mut secrets = Vec::with_capacity(N_SOLVES_PER_CELL);
            let mut targets = Vec::with_capacity(N_SOLVES_PER_CELL);
            let mut dummy_c = OpCounters::default();
            for _ in 0..N_SOLVES_PER_CELL {
                let xs = sec_rng.next_range(1, spec.r);
                let qt = curve.mul(xs, Some(g), &mut dummy_c).expect("non-identity Q");
                secrets.push(xs);
                targets.push(qt);
            }

            for (a_idx, &arm) in ARMS.iter().enumerate() {
                let mut sol_rng = SplitMix64::new(
                    sol_seed_base
                        ^ ((c_idx as u64 + 1) * 0x9E37_79B9)
                        ^ ((a_idx as u64 + 1) * 0xBF58_476D),
                );
                let mut outcomes = Vec::with_capacity(N_SOLVES_PER_CELL);
                let mut verified_solves = 0usize;
                for s_idx in 0..N_SOLVES_PER_CELL {
                    let s_seed = sol_rng.next_u64();
                    let out = run_arm_solve(spec, arm, targets[s_idx], s_seed);
                    let mut vc = OpCounters::default();
                    let check_q = curve.mul(out.x, Some(g), &mut vc);
                    if check_q == Some(targets[s_idx]) && out.x == secrets[s_idx] {
                        verified_solves += 1;
                    }
                    outcomes.push(out);
                }

                let n = outcomes.len() as f64;
                let ops_vec: Vec<u64> = outcomes.iter().map(|o| o.ops30).collect();
                let wall_vec: Vec<u64> = outcomes.iter().map(|o| o.wall_ns).collect();
                let sum_trials: u64 = outcomes.iter().map(|o| o.trials).sum();
                let sum_rels: u64 = outcomes.iter().map(|o| o.relations).sum();
                let fb_cols = outcomes[0].fb_cols;
                let pure_ic_fb_ratio = (fb_cols as f64) / (spec.r as f64).sqrt();
                let empirical_smooth_prob = if sum_trials > 0 {
                    (sum_rels as f64) / (sum_trials as f64)
                } else {
                    0.0
                };

                cells.push(CellSummary {
                    curve: spec.label,
                    bits: spec.bits,
                    p: spec.p,
                    r: spec.r,
                    arm,
                    stream: stream_name,
                    n_solves: N_SOLVES_PER_CELL,
                    verified_solves,
                    fb_cols,
                    pure_ic_fb_ratio,
                    mean_ops30: ops_vec.iter().sum::<u64>() as f64 / n,
                    median_ops30: median_u64(&ops_vec),
                    mean_wall_ns: wall_vec.iter().sum::<u64>() as f64 / n,
                    median_wall_ns: median_u64(&wall_vec),
                    mean_trials: sum_trials as f64 / n,
                    mean_relations: sum_rels as f64 / n,
                    empirical_smooth_prob,
                    outcomes,
                });
            }
        }
    }

    // Run Symmetry-Collapse Panel across all 4 primes
    let mut sym_panels: Vec<(&'static str, u64, SymmetryPanelResult)> = Vec::with_capacity(4);
    for (c_idx, spec) in FROZEN_CURVES.iter().enumerate() {
        let curve = Curve::new(spec.p, spec.e_a, spec.e_b);
        let panel = run_symmetry_collapse_panel(
            curve,
            (spec.gx, spec.gy),
            spec.r,
            spec.cofactor,
            spec.q3_d,
            spec.q3_e,
            spec.q3_f,
            spec.q3_s0,
            spec.fb_k,
            SEED_SYM_PANEL ^ (c_idx as u64 + 1),
        );
        sym_panels.push((spec.label, spec.p, panel));
    }

    let total_wall_s = suite_t0.elapsed().as_secs_f64();
    let total_solves: usize = cells.iter().map(|c| c.n_solves).sum();
    let total_verified: usize = cells.iter().map(|c| c.verified_solves).sum();
    let exact_recovery_rate = (total_verified as f64) / (total_solves as f64);
    assert_eq!(total_solves, 192);
    assert_eq!(total_verified, 192);

    // Compute pooled (A + Ap) metrics, ratios vs rho & m5, local slopes, and falsifier checks
    struct PooledRow {
        curve: &'static str,
        bits: u32,
        p: u64,
        r: u64,
        arm: &'static str,
        fb_cols: usize,
        pure_ic_fb_ratio: f64,
        mean_ops30: f64,
        median_ops30: f64,
        mean_wall_ns: f64,
        median_wall_ns: f64,
        mean_trials: f64,
        mean_relations: f64,
        empirical_smooth_prob: f64,
    }

    let mut pooled: Vec<PooledRow> = Vec::with_capacity(16);
    for spec in &FROZEN_CURVES {
        for &arm in &ARMS {
            let matching: Vec<&CellSummary> = cells
                .iter()
                .filter(|c| c.curve == spec.label && c.arm == arm)
                .collect();
            let mut all_ops = Vec::with_capacity(2 * N_SOLVES_PER_CELL);
            let mut all_wall = Vec::with_capacity(2 * N_SOLVES_PER_CELL);
            let mut sum_trials = 0u64;
            let mut sum_rels = 0u64;
            for mc in &matching {
                for o in &mc.outcomes {
                    all_ops.push(o.ops30);
                    all_wall.push(o.wall_ns);
                    sum_trials += o.trials;
                    sum_rels += o.relations;
                }
            }
            let n = all_ops.len() as f64;
            pooled.push(PooledRow {
                curve: spec.label,
                bits: spec.bits,
                p: spec.p,
                r: spec.r,
                arm,
                fb_cols: matching[0].fb_cols,
                pure_ic_fb_ratio: matching[0].pure_ic_fb_ratio,
                mean_ops30: all_ops.iter().sum::<u64>() as f64 / n,
                median_ops30: median_u64(&all_ops),
                mean_wall_ns: all_wall.iter().sum::<u64>() as f64 / n,
                median_wall_ns: median_u64(&all_wall),
                mean_trials: sum_trials as f64 / n,
                mean_relations: sum_rels as f64 / n,
                empirical_smooth_prob: if sum_trials > 0 {
                    (sum_rels as f64) / (sum_trials as f64)
                } else {
                    0.0
                },
            });
        }
    }

    let get_pooled = |cv: &str, arm: &str| -> &PooledRow {
        pooled.iter().find(|r| r.curve == cv && r.arm == arm).unwrap()
    };

    // Scaling slopes per arm
    struct ArmSlopes {
        arm: &'static str,
        slope_13_15: f64,
        slope_15_17: f64,
        slope_17_19: f64,
        ols_slope: f64,
    }
    let ps_f: Vec<f64> = FROZEN_CURVES.iter().map(|s| s.p as f64).collect();
    let mut slopes: Vec<ArmSlopes> = Vec::with_capacity(4);
    for &arm in &ARMS {
        let ys: Vec<f64> = FROZEN_CURVES
            .iter()
            .map(|s| get_pooled(s.label, arm).mean_ops30)
            .collect();
        let loc = |i: usize, j: usize| -> f64 {
            (ys[j].ln() - ys[i].ln()) / (ps_f[j].ln() - ps_f[i].ln())
        };
        slopes.push(ArmSlopes {
            arm,
            slope_13_15: loc(0, 1),
            slope_15_17: loc(1, 2),
            slope_17_19: loc(2, 3),
            ols_slope: ols_log_slope(&ps_f, &ys),
        });
    }

    let rho_c19 = get_pooled("c19", "cyclefree_pollard_rho");
    let mut falsifier_triggered = false;
    let mut falsifier_json_rows = Vec::new();
    for &cand_arm in &["hlp_g2_prym", "ciani_g3_diem"] {
        let row_c19 = get_pooled("c19", cand_arm);
        let sl = slopes.iter().find(|s| s.arm == cand_arm).unwrap();
        let trig = sl.slope_17_19 < 0.50
            && row_c19.mean_ops30 < rho_c19.mean_ops30
            && row_c19.mean_wall_ns < rho_c19.mean_wall_ns
            && exact_recovery_rate == 1.0;
        if trig {
            falsifier_triggered = true;
        }
        falsifier_json_rows.push(format!(
            "    {{\"arm\": \"{}\", \"local_slope_17_19\": {:.6}, \"ols_slope\": {:.6}, \"c19_mean_ops30\": {:.2}, \"c19_rho_ops30\": {:.2}, \"ops30_ratio_vs_rho\": {:.4}, \"c19_mean_wall_ns\": {:.2}, \"c19_rho_wall_ns\": {:.2}, \"wall_ratio_vs_rho\": {:.4}, \"exact_recovery_rate\": {:.6}, \"triggered\": {}}}",
            cand_arm,
            sl.slope_17_19,
            sl.ols_slope,
            row_c19.mean_ops30,
            rho_c19.mean_ops30,
            row_c19.mean_ops30 / rho_c19.mean_ops30,
            row_c19.mean_wall_ns,
            rho_c19.mean_wall_ns,
            row_c19.mean_wall_ns / rho_c19.mean_wall_ns,
            exact_recovery_rate,
            trig
        ));
    }

    // Serialize JSON without external dependencies
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"SAME-FIELD-FP-PRYM-GLUING-20261222\",\n");
    json.push_str(&format!("  \"total_solves\": {total_solves},\n"));
    json.push_str(&format!("  \"total_verified\": {total_verified},\n"));
    json.push_str(&format!("  \"exact_recovery_rate\": {exact_recovery_rate:.6},\n"));
    json.push_str(&format!("  \"total_wall_s\": {total_wall_s:.4},\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));

    json.push_str("  \"falsifier_checks\": [\n");
    json.push_str(&falsifier_json_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"scaling_slopes\": [\n");
    let slope_rows: Vec<String> = slopes
        .iter()
        .map(|s| {
            format!(
                "    {{\"arm\": \"{}\", \"local_slope_13_15\": {:.6}, \"local_slope_15_17\": {:.6}, \"local_slope_17_19\": {:.6}, \"ols_slope_ops30_vs_p\": {:.6}}}",
                s.arm, s.slope_13_15, s.slope_15_17, s.slope_17_19, s.ols_slope
            )
        })
        .collect();
    json.push_str(&slope_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"symmetry_collapse_panel\": [\n");
    let sym_rows: Vec<String> = sym_panels
        .iter()
        .map(|(lbl, p_val, sp)| {
            format!(
                "    {{\"curve\": \"{}\", \"p\": {}, \"fb_k\": {}, \"sym_lines_tested\": {}, \"sym_split_lines\": {}, \"sym_surviving_rank\": {}, \"asym_lines_tested\": {}, \"asym_split_lines\": {}, \"asym_surviving_rank\": {}}}",
                lbl,
                p_val,
                sp.fb_k,
                sp.sym_lines_tested,
                sp.sym_split_lines,
                sp.sym_surviving_rank,
                sp.asym_lines_tested,
                sp.asym_split_lines,
                sp.asym_surviving_rank
            )
        })
        .collect();
    json.push_str(&sym_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"pooled\": [\n");
    let pooled_rows_str: Vec<String> = pooled
        .iter()
        .map(|pr| {
            let rho_r = get_pooled(pr.curve, "cyclefree_pollard_rho");
            let m5_r = get_pooled(pr.curve, "ec_m5_ic");
            let spec = FROZEN_CURVES.iter().find(|s| s.label == pr.curve).unwrap();
            format!(
                "    {{\"curve\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"e_j\": {}, \"aux_order\": {}, \"aux_lpf\": {}, \"arm\": \"{}\", \"fb_cols\": {}, \"pure_ic_fb_ratio\": {:.6}, \"mean_ops30\": {:.2}, \"median_ops30\": {:.2}, \"ops30_ratio_vs_rho\": {:.4}, \"ops30_ratio_vs_m5\": {:.4}, \"mean_wall_ns\": {:.2}, \"median_wall_ns\": {:.2}, \"wall_ratio_vs_rho\": {:.4}, \"mean_trials\": {:.2}, \"mean_relations\": {:.2}, \"empirical_smooth_prob\": {:.8e}}}",
                pr.curve,
                pr.bits,
                pr.p,
                pr.r,
                spec.e_j,
                spec.aux_order,
                spec.aux_lpf,
                pr.arm,
                pr.fb_cols,
                pr.pure_ic_fb_ratio,
                pr.mean_ops30,
                pr.median_ops30,
                pr.mean_ops30 / rho_r.mean_ops30,
                pr.mean_ops30 / m5_r.mean_ops30,
                pr.mean_wall_ns,
                pr.median_wall_ns,
                pr.mean_wall_ns / rho_r.mean_wall_ns,
                pr.mean_trials,
                pr.mean_relations,
                pr.empirical_smooth_prob
            )
        })
        .collect();
    json.push_str(&pooled_rows_str.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"cells\": [\n");
    let cell_rows_str: Vec<String> = cells
        .iter()
        .map(|cs| {
            format!(
                "    {{\"curve\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"arm\": \"{}\", \"stream\": \"{}\", \"n_solves\": {}, \"verified_solves\": {}, \"fb_cols\": {}, \"pure_ic_fb_ratio\": {:.6}, \"mean_ops30\": {:.2}, \"median_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"median_wall_ns\": {:.2}, \"mean_trials\": {:.2}, \"mean_relations\": {:.2}, \"empirical_smooth_prob\": {:.8e}}}",
                cs.curve,
                cs.bits,
                cs.p,
                cs.r,
                cs.arm,
                cs.stream,
                cs.n_solves,
                cs.verified_solves,
                cs.fb_cols,
                cs.pure_ic_fb_ratio,
                cs.mean_ops30,
                cs.median_ops30,
                cs.mean_wall_ns,
                cs.median_wall_ns,
                cs.mean_trials,
                cs.mean_relations,
                cs.empirical_smooth_prob
            )
        })
        .collect();
    json.push_str(&cell_rows_str.join(",\n"));
    json.push_str("\n  ]\n}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "DONE: {}/{} verified [x]G==Q in {:.3}s | falsifier_triggered={} | wrote {}",
        total_verified,
        total_solves,
        total_wall_s,
        falsifier_triggered,
        out_path.display()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp_ec::Fp;

    #[test]
    fn test_barrett_and_batch_inv() {
        for &p in &[8191u64, 32771, 131071, 524287] {
            let fp = Fp::new(p);
            let mut c = OpCounters::default();
            let mut rng = SplitMix64::new(p ^ 0x1234);
            let mut vals = Vec::new();
            for _ in 0..64 {
                let a = rng.next_range(0, p);
                let b = rng.next_range(0, p);
                assert_eq!(fp.mul(a, b, &mut c), ((a as u128 * b as u128) % p as u128) as u64);
                vals.push(a);
            }
            let mut prefix = Vec::new();
            let mut invs = Vec::new();
            batch_inv_fp_test(&fp, &vals, &mut prefix, &mut invs, &mut c);
            for (&v, &iv) in vals.iter().zip(&invs) {
                if v == 0 {
                    assert_eq!(iv, 0);
                } else {
                    assert_eq!(fp.mul(v, iv, &mut c), 1);
                }
            }
        }
    }

    fn batch_inv_fp_test(
        fp: &Fp,
        vals: &[u64],
        prefix: &mut Vec<u64>,
        invs: &mut Vec<u64>,
        c: &mut OpCounters,
    ) {
        crate::fp_ec::batch_inv_fp(fp, vals, prefix, invs, c);
    }

    #[test]
    fn test_prime_order_zero_fp_roots_hlp_gluing() {
        // Strictly prime-order curve E / F_257 with #E(F_257) = 251 (prime, 0 F_p-roots of x^3 + ax + b):
        // y^2 = x^3 + 1*x + 3 over F_257 -> check 0 F_p-roots and discriminant-matched HLP gluing!
        let p = 257u64;
        let fp = Fp::new(p);
        let mut c = OpCounters::default();
        // Find an odd prime-order curve over F_257 with 0 F_257-roots of x^3 + a x + b
        let mut found = false;
        for a in 1..20u64 {
            for b in 1..20u64 {
                let cv = Curve::new(p, a, b);
                let mut roots = 0;
                let mut ord = 1u64;
                for x in 0..p {
                    let rhs = cv.eval_rhs(x, &mut c);
                    if rhs == 0 {
                        roots += 1;
                    } else if fp.legendre(rhs, &mut c) == 1 {
                        ord += 2;
                    }
                }
                if roots == 0 && ord == 251 {
                    // Build HLP (2,2)-glued genus-2 curve C_2 / F_257 with distinct non-isomorphic E'!
                    for x0 in 1..30u64 {
                        let cover = HlpGluedCoverG2::build(cv, x0, 1, &mut c);
                        if cover.aux_e1.a != cv.a || cover.aux_e1.b != cv.b {
                            assert!(cover.check_discriminant_matched());
                            // Verify phi_2 maps points on C_2(F_257) onto E(F_257)!
                            let mut mapped = 0;
                            for cx in 1..p {
                                let f6 = cover.eval_f6(cx, &mut c);
                                if let Some(cy) = fp.sqrt(f6, &mut c) {
                                    let img = cover.phi2(cx, cy, &mut c);
                                    assert!(cv.is_on_curve(img));
                                    mapped += 1;
                                }
                            }
                            assert!(mapped > 40);
                            found = true;
                            break;
                        }
                    }
                }
                if found {
                    break;
                }
            }
            if found {
                break;
            }
        }
        assert!(found, "Expected prime-order 0-root HLP gluing over F_257");
    }

    #[test]
    fn test_ciani_v4_orbit_and_symmetry_collapse_c13() {
        let spec = &FROZEN_CURVES[0];
        let mut c = OpCounters::default();
        let curve = Curve::new(spec.p, spec.e_a, spec.e_b);
        let q3 = CianiQuarticG3::build(curve, spec.q3_d, spec.q3_e, spec.q3_f, spec.q3_s0, &mut c);

        // Verify Kani-Rosen V_4 orbit sum pi_X(P) + pi_X(sX P) + pi_X(sY P) + pi_X(sZ P) == O_E
        let (x, y) = (1..30u64)
            .find_map(|m| {
                let pt = curve.mul(m, Some((spec.gx, spec.gy)), &mut c)?;
                q3.lift_e_to_q3(pt, &mut c)
            })
            .expect("find liftable point on E[r]");
        assert!(q3.is_on_q3(x, y));
        let nx = curve.fp.neg(x);
        let ny = curve.fp.neg(y);
        let p1 = q3.pi_x(x, y, &mut c);
        let p2 = q3.pi_x(nx, y, &mut c);
        let p3 = q3.pi_x(x, ny, &mut c);
        let p4 = q3.pi_x(nx, ny, &mut c);
        assert_eq!(p1, p2);
        assert_eq!(p3, curve.neg(p1));
        assert_eq!(p4, curve.neg(p1));
        let sum = curve.add(curve.add(p1, p2, &mut c), curve.add(p3, p4, &mut c), &mut c);
        assert!(sum.is_none());

        let panel = run_symmetry_collapse_panel(
            curve,
            (spec.gx, spec.gy),
            spec.r,
            spec.cofactor,
            spec.q3_d,
            spec.q3_e,
            spec.q3_f,
            spec.q3_s0,
            spec.fb_k,
            SEED_SYM_PANEL,
        );
        assert_eq!(panel.sym_surviving_rank, 0);
        assert_eq!(panel.asym_surviving_rank, spec.fb_k);
    }

    #[test]
    fn test_all_four_arms_blind_recovery_c13() {
        let spec = &FROZEN_CURVES[0];
        let mut c = OpCounters::default();
        let curve = Curve::new(spec.p, spec.e_a, spec.e_b);
        let g = (spec.gx, spec.gy);
        let secret = 1777u64;
        let q = curve.mul(secret, Some(g), &mut c).unwrap();
        for &arm in &ARMS {
            let out = run_arm_solve(spec, arm, q, 0xCAFE_BABE_1234);
            assert_eq!(out.x, secret, "arm {arm} failed recovery");
            assert_eq!(curve.mul(out.x, Some(g), &mut c), Some(q));
        }
    }
}
