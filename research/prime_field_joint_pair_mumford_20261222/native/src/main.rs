#![forbid(unsafe_code)]
//! Zero-dependency Rust harness for `JOINT-PAIR-MUMFORD-PROJECTION-20261222`
//! closing exotic atlas lead `LEAD-EXO-split-jacobian-projection`.
//!
//! Executes:
//! 1. Cold blind `E(F_p)` DLP matrix across `c16, c18, c19, c20` (`p in {65521, 262139, 524287, 1048573}`),
//!    4 arms (`self_glued_g2`, `twist_glued_g2`, `ec_m5_ic`, `cyclefree_pollard_rho`),
//!    2 streams (`A`, `Ap`), 4 solves/cell = 128 verified `[x]G == Q` solves.
//! 2. Planted homomorphic genus-2 Cantor DLP control (`planted_g2_cantor_ctrl`) across
//!    `16, 18, 20`-bit prime-order genus-2 Jacobians (`q in {251, 509, 1021}`,
//!    `#Jac in {60727, 242059, 1041983}`), 2 streams × 4 solves = 24 verified
//!    `[x]_{Cantor} D_0 == D_target` solves (152 total blind DLP solves).
//! 3. Non-isogenous joint-pair Mumford encoding `(P_1, P_2) -> D(P_1, P_2) = (u(x), v(x))`
//!    homomorphism, standardized correlation (`|z|` sigma), and excess mutual information panel.
//! 4. Diagonal vs asymmetric `(2,2)` self/twist-glued projected Mumford smoothness panel.

mod baselines;
mod cantor_g2;
mod fp_ec;
mod glued_g2;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use baselines::{solve_cyclefree_pollard_rho, solve_ec_m5_ic};
use cantor_g2::{
    run_noniso_joint_pair_panel, solve_planted_g2_cantor_ctrl, HyperellipticG2, MumfordDivG2,
    NonIsoMumfordPanelRow, PolyFp,
};
use fp_ec::{Curve, Fp, OpCounters, SolveOutcome, SplitMix64};
use glued_g2::{
    run_projected_smoothness_panel, solve_self_glued_g2, solve_twist_glued_g2,
    ProjectedSmoothnessRow,
};

#[derive(Clone, Copy)]
struct CurveSpec {
    label: &'static str,
    bits: u32,
    p: u64,
    palindromic_b: u64,
    twist_d: u64,
    a: u64,
    b: u64,
    t_shift: u64,
    j: u64,
    order: u64,
    cofactor: u64,
    r: u64,
    trace: i64,
    gx: u64,
    gy: u64,
    aux_c1: u64,
    aux_c0: u64,
    fb_k: usize,
    rho_dp_bits: u32,
}

#[derive(Clone, Copy)]
struct PlantedG2Spec {
    label: &'static str,
    q: u64,
    c1: u64,
    c0: u64,
    jac_order_r: u64,
    jac_bits: u32,
    fb_b: usize,
    d0_u1: u64,
    d0_u0: u64,
    d0_v1: u64,
    d0_v0: u64,
}

/// Exact frozen fixtures matching `SEEDS.json`.
const CURVES: [CurveSpec; 4] = [
    CurveSpec {
        label: "c16",
        bits: 16,
        p: 65521,
        palindromic_b: 35,
        twist_d: 17,
        a: 21421,
        b: 23398,
        t_shift: 21829,
        j: 11052,
        order: 65822,
        cofactor: 2,
        r: 32911,
        trace: -300,
        gx: 22163,
        gy: 16657,
        aux_c1: 3,
        aux_c0: 5,
        fb_k: 74,
        rho_dp_bits: 4,
    },
    CurveSpec {
        label: "c18",
        bits: 18,
        p: 262139,
        palindromic_b: 38,
        twist_d: 2,
        a: 174266,
        b: 34628,
        t_shift: 174747,
        j: 39807,
        order: 261614,
        cofactor: 2,
        r: 130807,
        trace: 526,
        gx: 245277,
        gy: 86744,
        aux_c1: 3,
        aux_c0: 5,
        fb_k: 146,
        rho_dp_bits: 4,
    },
    CurveSpec {
        label: "c19",
        bits: 19,
        p: 524287,
        palindromic_b: 17,
        twist_d: 3,
        a: 174661,
        b: 387973,
        t_shift: 174757,
        j: 139810,
        order: 523426,
        cofactor: 2,
        r: 261713,
        trace: 862,
        gx: 180782,
        gy: 141966,
        aux_c1: 3,
        aux_c0: 5,
        fb_k: 206,
        rho_dp_bits: 5,
    },
    CurveSpec {
        label: "c20",
        bits: 20,
        p: 1048573,
        palindromic_b: 32,
        twist_d: 2,
        a: 349173,
        b: 75146,
        t_shift: 349514,
        j: 533836,
        order: 1048438,
        cofactor: 2,
        r: 524219,
        trace: 136,
        gx: 386538,
        gy: 492826,
        aux_c1: 3,
        aux_c0: 5,
        fb_k: 290,
        rho_dp_bits: 5,
    },
];

const PLANTED_G2: [PlantedG2Spec; 3] = [
    PlantedG2Spec {
        label: "g2_ctrl_16b",
        q: 251,
        c1: 2,
        c0: 14,
        jac_order_r: 60727,
        jac_bits: 16,
        fb_b: 28,
        d0_u1: 247,
        d0_u0: 3,
        d0_v1: 27,
        d0_v0: 18,
    },
    PlantedG2Spec {
        label: "g2_ctrl_18b",
        q: 509,
        c1: 1,
        c0: 13,
        jac_order_r: 242059,
        jac_bits: 18,
        fb_b: 44,
        d0_u1: 500,
        d0_u0: 20,
        d0_v1: 494,
        d0_v0: 218,
    },
    PlantedG2Spec {
        label: "g2_ctrl_20b",
        q: 1021,
        c1: 2,
        c0: 21,
        jac_order_r: 1041983,
        jac_bits: 20,
        fb_b: 68,
        d0_u1: 1007,
        d0_u0: 48,
        d0_v1: 183,
        d0_v0: 996,
    },
];

const ARMS: [&str; 4] = [
    "self_glued_g2",
    "twist_glued_g2",
    "ec_m5_ic",
    "cyclefree_pollard_rho",
];

const N_SOLVES_PER_CELL: usize = 4;
const N_MI_SAMPLES_PER_STREAM: usize = 512;
const N_SMOOTH_PROBES_PER_STREAM: usize = 32768;

const SEED_A_SECRETS: u64 = 2026122281;
const SEED_A_SOLVER: u64 = 2026122282;
const SEED_AA_SECRETS: u64 = 2026122283;
const SEED_AA_SOLVER: u64 = 2026122284;
const SEED_PANEL_A: u64 = 2026122285;
const SEED_PANEL_AA: u64 = 2026122286;
const SEED_CTRL_A: u64 = 2026122287;
const SEED_CTRL_AA: u64 = 2026122288;

#[derive(Clone, Debug)]
struct CellSummary {
    curve: String,
    bits: u32,
    p: u64,
    r: u64,
    arm: String,
    stream: String,
    n_solves: usize,
    verified_solves: usize,
    fb_cols: usize,
    pure_ic_fb_ratio: f64,
    mean_ops30: f64,
    mean_wall_ns: f64,
    mean_trials: f64,
    mean_smooth_hits: f64,
    mean_relations: f64,
    empirical_smooth_prob: f64,
    rand_deg2_theory_prob: f64,
    solver_smooth_boost_vs_rand_deg2: f64,
}

#[derive(Clone, Debug)]
struct PooledRow {
    curve: String,
    bits: u32,
    p: u64,
    r: u64,
    arm: String,
    n_solves: usize,
    verified_solves: usize,
    fb_cols: usize,
    pure_ic_fb_ratio: f64,
    mean_ops30: f64,
    ops30_ratio_vs_rho: f64,
    ops30_ratio_vs_m5: f64,
    mean_wall_ns: f64,
    wall_ratio_vs_rho: f64,
    mean_trials: f64,
    mean_smooth_hits: f64,
    mean_relations: f64,
    empirical_smooth_prob: f64,
    rand_deg2_theory_prob: f64,
    solver_smooth_boost_vs_rand_deg2: f64,
}

#[derive(Clone, Debug)]
struct PlantedCtrlCell {
    label: String,
    stream: String,
    q: u64,
    jac_order_r: u64,
    jac_bits: u32,
    fb_b: usize,
    n_solves: usize,
    verified_solves: usize,
    mean_ops30: f64,
    mean_wall_ns: f64,
    mean_trials: f64,
    mean_relations: f64,
    empirical_smooth_prob: f64,
}

fn ols_slope_log_log(xs_p: &[f64], ys_ops: &[f64]) -> f64 {
    let n = xs_p.len() as f64;
    let lx: Vec<f64> = xs_p.iter().map(|p| p.ln()).collect();
    let ly: Vec<f64> = ys_ops.iter().map(|y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

fn run_all_measurements() -> String {
    let t_global = Instant::now();
    let streams = [
        ("A", SEED_A_SECRETS, SEED_A_SOLVER),
        ("Ap", SEED_AA_SECRETS, SEED_AA_SOLVER),
    ];

    // 1. Cold blind ECDLP matrix (4 curves x 4 arms x 2 streams x 4 solves = 128 solves)
    let mut cells: Vec<CellSummary> = Vec::with_capacity(32);
    let mut total_ec_solves = 0usize;
    let mut total_ec_verified = 0usize;

    for (ci, cv) in CURVES.iter().enumerate() {
        let ec = Curve::new(cv.p, cv.a, cv.b);
        let g = (cv.gx, cv.gy);
        let mut c_chk = OpCounters::default();
        assert!(ec.is_on_curve(Some(g)));
        assert_eq!(cv.order, cv.cofactor * cv.r);
        assert!(ec.mul(cv.r, Some(g), &mut c_chk).is_none());
        assert_ne!(cv.j, 0);
        assert_ne!(cv.j, 1728 % cv.p);
        assert_ne!(cv.trace.rem_euclid(cv.p as i64), 0);

        for (si, &(s_name, seed_sec_base, seed_sol_base)) in streams.iter().enumerate() {
            let mut sec_rng =
                SplitMix64::new(seed_sec_base ^ ((ci as u64 + 1) * 0x10007 + si as u64));
            let mut targets = Vec::with_capacity(N_SOLVES_PER_CELL);
            for _ in 0..N_SOLVES_PER_CELL {
                let x_true = sec_rng.next_range(2, cv.r - 1);
                let q = ec.mul(x_true, Some(g), &mut c_chk).unwrap();
                targets.push((x_true, q));
            }

            for (ai, &arm) in ARMS.iter().enumerate() {
                let mut verified = 0usize;
                let mut sum_ops = 0u64;
                let mut sum_wall = 0u64;
                let mut sum_trials = 0u64;
                let mut sum_hits = 0u64;
                let mut sum_rels = 0u64;
                let mut fb_cols = 0usize;

                for (ti, &(x_true, q)) in targets.iter().enumerate() {
                    let solve_seed = seed_sol_base
                        ^ (((ci * 100 + ai * 10 + ti) as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                    let out: SolveOutcome = match arm {
                        "self_glued_g2" => solve_self_glued_g2(
                            ec,
                            g,
                            cv.r,
                            cv.cofactor,
                            q,
                            cv.palindromic_b,
                            cv.twist_d,
                            cv.t_shift,
                            cv.fb_k,
                            solve_seed,
                        ),
                        "twist_glued_g2" => solve_twist_glued_g2(
                            ec,
                            g,
                            cv.r,
                            cv.cofactor,
                            q,
                            cv.palindromic_b,
                            cv.twist_d,
                            cv.t_shift,
                            cv.fb_k,
                            solve_seed,
                        ),
                        "ec_m5_ic" => solve_ec_m5_ic(ec, g, cv.r, cv.cofactor, q, solve_seed),
                        "cyclefree_pollard_rho" => {
                            solve_cyclefree_pollard_rho(ec, g, cv.r, q, cv.rho_dp_bits, solve_seed)
                        }
                        _ => unreachable!(),
                    };

                    total_ec_solves += 1;
                    let q_check = ec.mul(out.x, Some(g), &mut c_chk);
                    assert_eq!(
                        q_check,
                        Some(q),
                        "Verification failed on {} {} {} target {}: expected x={}, got x={}",
                        cv.label,
                        arm,
                        s_name,
                        ti,
                        x_true,
                        out.x
                    );
                    verified += 1;
                    total_ec_verified += 1;
                    sum_ops += out.ops30;
                    sum_wall += out.wall_ns;
                    sum_trials += out.trials;
                    sum_hits += out.smooth_hits;
                    sum_rels += out.relations;
                    fb_cols = out.fb_cols;
                }

                let nf = N_SOLVES_PER_CELL as f64;
                let emp_prob = if sum_trials > 0 {
                    (sum_hits as f64) / (sum_trials as f64)
                } else {
                    0.0
                };
                let nx_glued = (2 * fb_cols) as f64;
                let rand_deg2 = if arm == "self_glued_g2" || arm == "twist_glued_g2" {
                    (nx_glued * (nx_glued + 1.0) * 0.5) / ((cv.p as f64) * (cv.p as f64))
                } else {
                    0.0
                };
                let boost = if rand_deg2 > 0.0 {
                    emp_prob / rand_deg2
                } else {
                    0.0
                };

                cells.push(CellSummary {
                    curve: cv.label.to_string(),
                    bits: cv.bits,
                    p: cv.p,
                    r: cv.r,
                    arm: arm.to_string(),
                    stream: s_name.to_string(),
                    n_solves: N_SOLVES_PER_CELL,
                    verified_solves: verified,
                    fb_cols,
                    pure_ic_fb_ratio: (fb_cols as f64) / (cv.r as f64).sqrt(),
                    mean_ops30: (sum_ops as f64) / nf,
                    mean_wall_ns: (sum_wall as f64) / nf,
                    mean_trials: (sum_trials as f64) / nf,
                    mean_smooth_hits: (sum_hits as f64) / nf,
                    mean_relations: (sum_rels as f64) / nf,
                    empirical_smooth_prob: emp_prob,
                    rand_deg2_theory_prob: rand_deg2,
                    solver_smooth_boost_vs_rand_deg2: boost,
                });
            }
        }
    }

    // Pool Stream A + Stream Ap per (curve, arm)
    let mut pooled: Vec<PooledRow> = Vec::with_capacity(16);
    for cv in &CURVES {
        let rho_ops = {
            let cs: Vec<&CellSummary> = cells
                .iter()
                .filter(|c| c.curve == cv.label && c.arm == "cyclefree_pollard_rho")
                .collect();
            cs.iter().map(|c| c.mean_ops30).sum::<f64>() / (cs.len() as f64)
        };
        let rho_wall = {
            let cs: Vec<&CellSummary> = cells
                .iter()
                .filter(|c| c.curve == cv.label && c.arm == "cyclefree_pollard_rho")
                .collect();
            cs.iter().map(|c| c.mean_wall_ns).sum::<f64>() / (cs.len() as f64)
        };
        let m5_ops = {
            let cs: Vec<&CellSummary> = cells
                .iter()
                .filter(|c| c.curve == cv.label && c.arm == "ec_m5_ic")
                .collect();
            cs.iter().map(|c| c.mean_ops30).sum::<f64>() / (cs.len() as f64)
        };

        for &arm in &ARMS {
            let cs: Vec<&CellSummary> = cells
                .iter()
                .filter(|c| c.curve == cv.label && c.arm == arm)
                .collect();
            let k_len = cs.len() as f64;
            let mean_ops30 = cs.iter().map(|c| c.mean_ops30).sum::<f64>() / k_len;
            let mean_wall_ns = cs.iter().map(|c| c.mean_wall_ns).sum::<f64>() / k_len;
            let mean_trials = cs.iter().map(|c| c.mean_trials).sum::<f64>() / k_len;
            let mean_hits = cs.iter().map(|c| c.mean_smooth_hits).sum::<f64>() / k_len;
            let mean_rels = cs.iter().map(|c| c.mean_relations).sum::<f64>() / k_len;
            let emp_prob = if mean_trials > 0.0 {
                mean_hits / mean_trials
            } else {
                0.0
            };
            let rand_deg2 = cs[0].rand_deg2_theory_prob;
            let boost = if rand_deg2 > 0.0 {
                emp_prob / rand_deg2
            } else {
                0.0
            };
            pooled.push(PooledRow {
                curve: cv.label.to_string(),
                bits: cv.bits,
                p: cv.p,
                r: cv.r,
                arm: arm.to_string(),
                n_solves: cs.iter().map(|c| c.n_solves).sum(),
                verified_solves: cs.iter().map(|c| c.verified_solves).sum(),
                fb_cols: cs[0].fb_cols,
                pure_ic_fb_ratio: cs[0].pure_ic_fb_ratio,
                mean_ops30,
                ops30_ratio_vs_rho: mean_ops30 / rho_ops,
                ops30_ratio_vs_m5: mean_ops30 / m5_ops,
                mean_wall_ns,
                wall_ratio_vs_rho: mean_wall_ns / rho_wall,
                mean_trials,
                mean_smooth_hits: mean_hits,
                mean_relations: mean_rels,
                empirical_smooth_prob: emp_prob,
                rand_deg2_theory_prob: rand_deg2,
                solver_smooth_boost_vs_rand_deg2: boost,
            });
        }
    }

    // 2. Planted Homomorphic Genus-2 Cantor Control (3 curves x 2 streams x 4 solves = 24 solves)
    let mut ctrl_cells: Vec<PlantedCtrlCell> = Vec::with_capacity(6);
    let mut total_ctrl_solves = 0usize;
    let mut total_ctrl_verified = 0usize;
    for (gi, gs) in PLANTED_G2.iter().enumerate() {
        let hyp = HyperellipticG2::new(gs.q, vec![gs.c0, gs.c1, 0, 0, 0, 1]);
        let fp_q = Fp::new(gs.q);
        let d0 = MumfordDivG2 {
            u: PolyFp::from_coeffs(&fp_q, vec![gs.d0_u0, gs.d0_u1, 1]),
            v: PolyFp::from_coeffs(&fp_q, vec![gs.d0_v0, gs.d0_v1]),
        };
        let mut c_chk = OpCounters::default();
        assert!(hyp.is_valid_divisor(&d0));
        assert!(hyp.mul(gs.jac_order_r, &d0, &mut c_chk).is_identity());

        for (si, &(s_name, seed_base)) in
            [("A", SEED_CTRL_A), ("Ap", SEED_CTRL_AA)].iter().enumerate()
        {
            let mut rng = SplitMix64::new(seed_base ^ ((gi as u64 + 1) * 0x20011 + si as u64));
            let mut sum_ops = 0u64;
            let mut sum_wall = 0u64;
            let mut sum_trials = 0u64;
            let mut sum_rels = 0u64;
            let mut verified = 0usize;

            for ti in 0..N_SOLVES_PER_CELL {
                let x_true = rng.next_range(2, gs.jac_order_r - 1);
                let d_target = hyp.mul(x_true, &d0, &mut c_chk);
                let solve_seed =
                    seed_base ^ (((gi * 50 + si * 10 + ti) as u64).wrapping_mul(0x94D0_49BB_1331_11EB));
                let out = solve_planted_g2_cantor_ctrl(
                    gs.q,
                    gs.c1,
                    gs.c0,
                    gs.jac_order_r,
                    gs.fb_b,
                    &d0,
                    &d_target,
                    solve_seed,
                );
                total_ctrl_solves += 1;
                let d_verify = hyp.mul(out.x, &d0, &mut c_chk);
                assert_eq!(d_verify, d_target);
                assert_eq!(out.x, x_true);
                verified += 1;
                total_ctrl_verified += 1;
                sum_ops += out.ops30;
                sum_wall += out.wall_ns;
                sum_trials += out.trials;
                sum_rels += out.relations;
            }
            let nf = N_SOLVES_PER_CELL as f64;
            ctrl_cells.push(PlantedCtrlCell {
                label: gs.label.to_string(),
                stream: s_name.to_string(),
                q: gs.q,
                jac_order_r: gs.jac_order_r,
                jac_bits: gs.jac_bits,
                fb_b: gs.fb_b,
                n_solves: N_SOLVES_PER_CELL,
                verified_solves: verified,
                mean_ops30: (sum_ops as f64) / nf,
                mean_wall_ns: (sum_wall as f64) / nf,
                mean_trials: (sum_trials as f64) / nf,
                mean_relations: (sum_rels as f64) / nf,
                empirical_smooth_prob: (sum_rels as f64) / (sum_trials as f64),
            });
        }
    }

    // 3. Non-Isogenous Joint-Pair Mumford Encoding Panel & Projected Smoothness Panel
    let mut noniso_rows: Vec<NonIsoMumfordPanelRow> = Vec::with_capacity(8);
    let mut smooth_rows: Vec<ProjectedSmoothnessRow> = Vec::with_capacity(8);

    for (ci, cv) in CURVES.iter().enumerate() {
        let ec = Curve::new(cv.p, cv.a, cv.b);
        let g = (cv.gx, cv.gy);
        for (si, &(s_name, p_seed)) in
            [("A", SEED_PANEL_A), ("Ap", SEED_PANEL_AA)].iter().enumerate()
        {
            let mix_s = (si as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let s1 = p_seed ^ ((ci as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9)) ^ mix_s;
            let s2 = p_seed ^ ((ci as u64 + 1).wrapping_mul(0x94D0_49BB_1331_11EB)) ^ mix_s;
            noniso_rows.push(run_noniso_joint_pair_panel(
                cv.label,
                s_name,
                ec,
                g,
                cv.r,
                cv.aux_c1,
                cv.aux_c0,
                N_MI_SAMPLES_PER_STREAM,
                s1,
            ));
            smooth_rows.push(run_projected_smoothness_panel(
                cv.label,
                s_name,
                ec,
                g,
                cv.r,
                cv.cofactor,
                cv.palindromic_b,
                cv.twist_d,
                cv.t_shift,
                cv.fb_k,
                N_SMOOTH_PROBES_PER_STREAM,
                s2,
            ));
        }
    }

    // 4. Scaling slopes (local 18 -> 20 bits + 4-point OLS 16..20 bits) & Falsifier evaluation
    let mut slope_json = Vec::new();
    let mut arm_slopes = Vec::new();
    for &arm in &ARMS {
        let rows: Vec<&PooledRow> = pooled.iter().filter(|r| r.arm == arm).collect();
        let ps: Vec<f64> = rows.iter().map(|r| r.p as f64).collect();
        let ops: Vec<f64> = rows.iter().map(|r| r.mean_ops30).collect();
        let r18 = rows.iter().find(|r| r.curve == "c18").unwrap();
        let r20 = rows.iter().find(|r| r.curve == "c20").unwrap();
        let local_18_20 =
            (r20.mean_ops30.ln() - r18.mean_ops30.ln()) / ((r20.p as f64).ln() - (r18.p as f64).ln());
        let ols_16_20 = ols_slope_log_log(&ps, &ops);
        arm_slopes.push((arm, local_18_20, ols_16_20));
        slope_json.push(format!(
            "    {{\"arm\": \"{}\", \"local_slope_18_20\": {:.6}, \"ols_slope_16_20\": {:.6}}}",
            arm, local_18_20, ols_16_20
        ));
    }

    let max_noniso_corr_sigma = noniso_rows
        .iter()
        .map(|r| r.max_abs_z_sigma)
        .fold(0.0_f64, f64::max);
    let max_noniso_excess_mi_bits = noniso_rows
        .iter()
        .map(|r| r.excess_mi_bits)
        .fold(f64::NEG_INFINITY, f64::max);
    let total_hom_probes: usize = noniso_rows.iter().map(|r| r.hom_probes).sum();
    let total_hom_matches: usize = noniso_rows.iter().map(|r| r.hom_matches).sum();
    let total_surviving_ec_rels: usize = noniso_rows.iter().map(|r| r.surviving_ec_relations).sum();

    let max_panel_boost = smooth_rows
        .iter()
        .map(|r| {
            r.diag_boost_vs_rand_deg2
                .max(r.asym_boost_vs_rand_deg2)
                .max(r.twist_boost_vs_rand_deg2)
        })
        .fold(0.0_f64, f64::max);
    let max_solver_boost = pooled
        .iter()
        .filter(|r| r.arm == "self_glued_g2" || r.arm == "twist_glued_g2")
        .map(|r| r.solver_smooth_boost_vs_rand_deg2)
        .fold(0.0_f64, f64::max);
    let max_smoothness_boost_vs_rand_deg2 = max_panel_boost.max(max_solver_boost);

    let f1_triggered = max_noniso_corr_sigma > 3.0 || total_surviving_ec_rels > 0;
    let glued_beats_rho_18_20 = ["self_glued_g2", "twist_glued_g2"].iter().any(|&arm| {
        ["c18", "c19", "c20"].iter().all(|&cv| {
            let row = pooled.iter().find(|r| r.curve == cv && r.arm == arm).unwrap();
            row.ops30_ratio_vs_rho < 1.0 && row.wall_ratio_vs_rho < 1.0
        })
    });
    let f2_triggered = max_smoothness_boost_vs_rand_deg2 >= 2.0 && glued_beats_rho_18_20;
    let falsifier_triggered = f1_triggered || f2_triggered;
    let total_wall_s = t_global.elapsed().as_secs_f64();

    // Serialize deterministic JSON
    let cells_json: Vec<String> = cells
        .iter()
        .map(|c| {
            format!(
                "    {{\"curve\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"arm\": \"{}\", \"stream\": \"{}\", \"n_solves\": {}, \"verified_solves\": {}, \"fb_cols\": {}, \"pure_ic_fb_ratio\": {:.6}, \"mean_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_trials\": {:.2}, \"mean_smooth_hits\": {:.2}, \"mean_relations\": {:.2}, \"empirical_smooth_prob\": {:.8e}, \"rand_deg2_theory_prob\": {:.8e}, \"solver_smooth_boost_vs_rand_deg2\": {:.4}}}",
                c.curve,
                c.bits,
                c.p,
                c.r,
                c.arm,
                c.stream,
                c.n_solves,
                c.verified_solves,
                c.fb_cols,
                c.pure_ic_fb_ratio,
                c.mean_ops30,
                c.mean_wall_ns,
                c.mean_trials,
                c.mean_smooth_hits,
                c.mean_relations,
                c.empirical_smooth_prob,
                c.rand_deg2_theory_prob,
                c.solver_smooth_boost_vs_rand_deg2
            )
        })
        .collect();

    let pooled_json: Vec<String> = pooled
        .iter()
        .map(|p| {
            format!(
                "    {{\"curve\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"arm\": \"{}\", \"n_solves\": {}, \"verified_solves\": {}, \"fb_cols\": {}, \"pure_ic_fb_ratio\": {:.6}, \"mean_ops30\": {:.2}, \"ops30_ratio_vs_rho\": {:.4}, \"ops30_ratio_vs_m5\": {:.4}, \"mean_wall_ns\": {:.2}, \"wall_ratio_vs_rho\": {:.4}, \"mean_trials\": {:.2}, \"mean_smooth_hits\": {:.2}, \"mean_relations\": {:.2}, \"empirical_smooth_prob\": {:.8e}, \"rand_deg2_theory_prob\": {:.8e}, \"solver_smooth_boost_vs_rand_deg2\": {:.4}}}",
                p.curve,
                p.bits,
                p.p,
                p.r,
                p.arm,
                p.n_solves,
                p.verified_solves,
                p.fb_cols,
                p.pure_ic_fb_ratio,
                p.mean_ops30,
                p.ops30_ratio_vs_rho,
                p.ops30_ratio_vs_m5,
                p.mean_wall_ns,
                p.wall_ratio_vs_rho,
                p.mean_trials,
                p.mean_smooth_hits,
                p.mean_relations,
                p.empirical_smooth_prob,
                p.rand_deg2_theory_prob,
                p.solver_smooth_boost_vs_rand_deg2
            )
        })
        .collect();

    let ctrl_json: Vec<String> = ctrl_cells
        .iter()
        .map(|cc| {
            format!(
                "    {{\"label\": \"{}\", \"stream\": \"{}\", \"q\": {}, \"jac_order_r\": {}, \"jac_bits\": {}, \"fb_b\": {}, \"n_solves\": {}, \"verified_solves\": {}, \"mean_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_trials\": {:.2}, \"mean_relations\": {:.2}, \"empirical_smooth_prob\": {:.8e}}}",
                cc.label,
                cc.stream,
                cc.q,
                cc.jac_order_r,
                cc.jac_bits,
                cc.fb_b,
                cc.n_solves,
                cc.verified_solves,
                cc.mean_ops30,
                cc.mean_wall_ns,
                cc.mean_trials,
                cc.mean_relations,
                cc.empirical_smooth_prob
            )
        })
        .collect();

    let noniso_json: Vec<String> = noniso_rows
        .iter()
        .map(|nr| {
            format!(
                "    {{\"curve\": \"{}\", \"stream\": \"{}\", \"p\": {}, \"r\": {}, \"n_samples\": {}, \"hom_probes\": {}, \"hom_matches\": {}, \"cantor_smooth_relations_tested\": {}, \"surviving_ec_relations\": {}, \"interp_u1_z_sigma\": {:.4}, \"interp_u0_z_sigma\": {:.4}, \"aux_u1_z_sigma\": {:.4}, \"aux_u0_z_sigma\": {:.4}, \"max_abs_z_sigma\": {:.4}, \"mi_plugin_bits\": {:.5}, \"mi_perm_null_bits\": {:.5}, \"excess_mi_bits\": {:.5}}}",
                nr.curve,
                nr.stream,
                nr.p,
                nr.r,
                nr.n_samples,
                nr.hom_probes,
                nr.hom_matches,
                nr.cantor_smooth_relations_tested,
                nr.surviving_ec_relations,
                nr.interp_u1_z_sigma,
                nr.interp_u0_z_sigma,
                nr.aux_u1_z_sigma,
                nr.aux_u0_z_sigma,
                nr.max_abs_z_sigma,
                nr.mi_plugin_bits,
                nr.mi_perm_null_bits,
                nr.excess_mi_bits
            )
        })
        .collect();

    let smooth_json: Vec<String> = smooth_rows
        .iter()
        .map(|sr| {
            format!(
                "    {{\"curve\": \"{}\", \"stream\": \"{}\", \"p\": {}, \"r\": {}, \"fb_k\": {}, \"num_x_coords\": {}, \"probes\": {}, \"diag_self_hits\": {}, \"asym_self_hits\": {}, \"twist_hits\": {}, \"rand_deg2_emp_hits\": {}, \"diag_self_prob\": {:.8e}, \"asym_self_prob\": {:.8e}, \"twist_prob\": {:.8e}, \"rand_deg2_theory_prob\": {:.8e}, \"indep_product_prob\": {:.8e}, \"diag_boost_vs_rand_deg2\": {:.4}, \"asym_boost_vs_rand_deg2\": {:.4}, \"twist_boost_vs_rand_deg2\": {:.4}}}",
                sr.curve,
                sr.stream,
                sr.p,
                sr.r,
                sr.fb_k,
                sr.num_x_coords,
                sr.probes,
                sr.diag_self_hits,
                sr.asym_self_hits,
                sr.twist_hits,
                sr.rand_deg2_emp_hits,
                sr.diag_self_prob,
                sr.asym_self_prob,
                sr.twist_prob,
                sr.rand_deg2_theory_prob,
                sr.indep_product_prob,
                sr.diag_boost_vs_rand_deg2,
                sr.asym_boost_vs_rand_deg2,
                sr.twist_boost_vs_rand_deg2
            )
        })
        .collect();

    format!(
        "{{\n  \"experiment\": \"JOINT-PAIR-MUMFORD-PROJECTION-20261222\",\n  \"atlas_lead\": \"LEAD-EXO-split-jacobian-projection\",\n  \"falsifier_triggered\": {},\n  \"f1_noniso_leakage_triggered\": {},\n  \"f2_glued_subrho_triggered\": {},\n  \"total_ec_solves\": {},\n  \"total_ec_verified\": {},\n  \"ec_exact_recovery_rate\": {:.6},\n  \"total_planted_g2_solves\": {},\n  \"total_planted_g2_verified\": {},\n  \"planted_g2_exact_recovery_rate\": {:.6},\n  \"total_blind_solves\": {},\n  \"total_blind_verified\": {},\n  \"total_wall_s\": {:.4},\n  \"noniso_summary\": {{\n    \"total_hom_probes\": {},\n    \"total_hom_matches\": {},\n    \"total_surviving_ec_relations\": {},\n    \"max_noniso_corr_sigma\": {:.4},\n    \"max_noniso_excess_mi_bits\": {:.5}\n  }},\n  \"smoothness_summary\": {{\n    \"max_panel_boost_vs_rand_deg2\": {:.4},\n    \"max_solver_boost_vs_rand_deg2\": {:.4},\n    \"max_smoothness_boost_vs_rand_deg2\": {:.4},\n    \"glued_beats_rho_18_20\": {}\n  }},\n  \"scaling_slopes\": [\n{}\n  ],\n  \"pooled\": [\n{}\n  ],\n  \"cells\": [\n{}\n  ],\n  \"planted_g2_control_cells\": [\n{}\n  ],\n  \"noniso_joint_pair_panel\": [\n{}\n  ],\n  \"projected_smoothness_panel\": [\n{}\n  ]\n}}\n",
        falsifier_triggered,
        f1_triggered,
        f2_triggered,
        total_ec_solves,
        total_ec_verified,
        (total_ec_verified as f64) / (total_ec_solves as f64),
        total_ctrl_solves,
        total_ctrl_verified,
        (total_ctrl_verified as f64) / (total_ctrl_solves as f64),
        total_ec_solves + total_ctrl_solves,
        total_ec_verified + total_ctrl_verified,
        total_wall_s,
        total_hom_probes,
        total_hom_matches,
        total_surviving_ec_rels,
        max_noniso_corr_sigma,
        max_noniso_excess_mi_bits,
        max_panel_boost,
        max_solver_boost,
        max_smoothness_boost_vs_rand_deg2,
        glued_beats_rho_18_20,
        slope_json.join(",\n"),
        pooled_json.join(",\n"),
        cells_json.join(",\n"),
        ctrl_json.join(",\n"),
        noniso_json.join(",\n"),
        smooth_json.join(",\n"),
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            panic!("Unknown argument: {}", args[i]);
        }
    }
    let json_text = run_all_measurements();
    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("create results dir");
        }
        fs::write(&p, &json_text).expect("write measurements.json");
        println!("Wrote {} bytes to {}", json_text.len(), p.display());
    } else {
        print!("{}", json_text);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp_ec::batch_inv_fp;
    use crate::glued_g2::PalindromicGluedG2;

    #[test]
    fn test_fp_and_batch_inversion() {
        let fp = Fp::new(65521);
        let mut c = OpCounters::default();
        let vals = vec![0, 3, 17, 65520, 0, 12345];
        let mut pref = Vec::new();
        let mut invs = Vec::new();
        batch_inv_fp(&fp, &vals, &mut pref, &mut invs, &mut c);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!(fp.mul(v, iv, &mut c), 1);
            }
        }
    }

    #[test]
    fn test_cantor_arithmetic_and_planted_control() {
        for gs in &PLANTED_G2 {
            let hyp = HyperellipticG2::new(gs.q, vec![gs.c0, gs.c1, 0, 0, 0, 1]);
            let fp = Fp::new(gs.q);
            let mut c = OpCounters::default();
            assert!(hyp.is_smooth(&mut c));
            let d0 = MumfordDivG2 {
                u: PolyFp::from_coeffs(&fp, vec![gs.d0_u0, gs.d0_u1, 1]),
                v: PolyFp::from_coeffs(&fp, vec![gs.d0_v0, gs.d0_v1]),
            };
            assert!(hyp.is_valid_divisor(&d0));
            assert!(hyp.mul(gs.jac_order_r, &d0, &mut c).is_identity());

            // Associativity & commutativity check
            let d2 = hyp.mul(7, &d0, &mut c);
            let d3 = hyp.mul(19, &d0, &mut c);
            assert!(hyp.is_valid_divisor(&d2));
            assert!(hyp.is_valid_divisor(&d3));
            assert_eq!(hyp.add(&d2, &d3, &mut c), hyp.add(&d3, &d2, &mut c));
            assert_eq!(hyp.add(&d2, &d3, &mut c), hyp.mul(26, &d0, &mut c));
        }

        // Full blind solve on g2_ctrl_16b
        let gs = PLANTED_G2[0];
        let hyp = HyperellipticG2::new(gs.q, vec![gs.c0, gs.c1, 0, 0, 0, 1]);
        let fp = Fp::new(gs.q);
        let mut c = OpCounters::default();
        let d0 = MumfordDivG2 {
            u: PolyFp::from_coeffs(&fp, vec![gs.d0_u0, gs.d0_u1, 1]),
            v: PolyFp::from_coeffs(&fp, vec![gs.d0_v0, gs.d0_v1]),
        };
        let x_true = 42424u64;
        let d_target = hyp.mul(x_true, &d0, &mut c);
        let out = solve_planted_g2_cantor_ctrl(
            gs.q,
            gs.c1,
            gs.c0,
            gs.jac_order_r,
            gs.fb_b,
            &d0,
            &d_target,
            1234567,
        );
        assert_eq!(out.x, x_true);
    }

    #[test]
    fn test_noniso_joint_pair_zero_homomorphism() {
        let cv = CURVES[0];
        let ec = Curve::new(cv.p, cv.a, cv.b);
        let row = run_noniso_joint_pair_panel(
            cv.label,
            "test",
            ec,
            (cv.gx, cv.gy),
            cv.r,
            cv.aux_c1,
            cv.aux_c0,
            64,
            987654321,
        );
        assert_eq!(row.hom_matches, 0);
        assert_eq!(row.surviving_ec_relations, 0);
    }

    #[test]
    fn test_self_and_twist_gluing_dual_pushforward_and_solvers() {
        let cv = CURVES[0];
        let ec = Curve::new(cv.p, cv.a, cv.b);
        let g = (cv.gx, cv.gy);
        let mut c = OpCounters::default();
        let cover = PalindromicGluedG2::new(ec, cv.palindromic_b, cv.twist_d, cv.t_shift);

        // Verify dual pushforward phi_{1,*}(W1 + W2) == [2]P1 AND phi_{2,*}(W1 + W2) == [2]P2
        let mut checked = 0usize;
        for a1 in 2..40 {
            let p1 = ec.mul(a1, Some(g), &mut c).unwrap();
            let q1 = cover.fp.sub(p1.0, cover.t_shift);
            if q1 == 0 {
                continue;
            }
            for a2 in 41..80 {
                let p2 = ec.mul(a2, Some(g), &mut c).unwrap();
                let t2 = cover.fp.sub(p2.0, cover.t_shift);
                if t2 == 0 {
                    continue;
                }
                let s2 = cover.fp.inv(t2, &mut c);
                let w2 = cover.fp.mul(p2.1, s2, &mut c);
                let Some((u2, u1, u0)) =
                    cover.reduce_pair_proj(1, cover.a4, q1, p1.1, s2, w2, &mut c)
                else {
                    continue;
                };
                let iu2 = cover.fp.inv(u2, &mut c);
                let bu1 = cover.fp.mul(u1, iu2, &mut c);
                let bu0 = cover.fp.mul(u0, iu2, &mut c);
                let disc = cover
                    .fp
                    .sub(cover.fp.sqr(bu1, &mut c), cover.fp.mul(4, bu0, &mut c));
                if disc == 0 {
                    continue;
                }
                let Some(sd) = cover.fp.sqrt(disc, &mut c) else {
                    continue;
                };
                let inv2 = cover.fp.inv(2, &mut c);
                let xr1 = cover.fp.mul(cover.fp.sub(sd, bu1), inv2, &mut c);
                let xr2 = cover.fp.mul(cover.fp.neg(cover.fp.add(sd, bu1)), inv2, &mut c);
                if xr1 == 0 || xr2 == 0 {
                    continue;
                }
                let inv_diff = cover.fp.inv(cover.fp.sub(q1, s2), &mut c);
                let yr1 = cover.eval_reduced_y(q1, p1.1, s2, w2, inv_diff, xr1, &mut c);
                let yr2 = cover.eval_reduced_y(q1, p1.1, s2, w2, inv_diff, xr2, &mut c);
                let sum1 = ec.add(
                    cover.phi1_self(xr1, yr1, &mut c),
                    cover.phi1_self(xr2, yr2, &mut c),
                    &mut c,
                );
                let sum2 = ec.add(
                    cover.phi2_self(xr1, yr1, &mut c),
                    cover.phi2_self(xr2, yr2, &mut c),
                    &mut c,
                );
                assert_eq!(sum1, ec.double(Some(p1), &mut c));
                assert_eq!(sum2, ec.double(Some(p2), &mut c));
                checked += 1;
                if checked >= 10 {
                    break;
                }
            }
            if checked >= 10 {
                break;
            }
        }
        assert!(checked >= 10);

        // Verify all 4 blind ECDLP arms recover exact x on c16
        let x_true = 19876u64;
        let q = ec.mul(x_true, Some(g), &mut c).unwrap();
        let o_self = solve_self_glued_g2(
            ec,
            g,
            cv.r,
            cv.cofactor,
            q,
            cv.palindromic_b,
            cv.twist_d,
            cv.t_shift,
            cv.fb_k,
            10101,
        );
        assert_eq!(o_self.x, x_true);

        let o_twist = solve_twist_glued_g2(
            ec,
            g,
            cv.r,
            cv.cofactor,
            q,
            cv.palindromic_b,
            cv.twist_d,
            cv.t_shift,
            cv.fb_k,
            20202,
        );
        assert_eq!(o_twist.x, x_true);

        let o_m5 = solve_ec_m5_ic(ec, g, cv.r, cv.cofactor, q, 30303);
        assert_eq!(o_m5.x, x_true);

        let o_rho = solve_cyclefree_pollard_rho(ec, g, cv.r, q, cv.rho_dp_bits, 40404);
        assert_eq!(o_rho.x, x_true);
    }
}
