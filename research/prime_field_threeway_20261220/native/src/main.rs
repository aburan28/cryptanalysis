#![forbid(unsafe_code)]

mod curve;
mod field;
mod ksum;
mod poly;
mod rho;
mod split_graph;
mod weak_class;

use std::env;
use std::fs::File;
use std::io::Write;
use std::time::Instant;

use curve::{select_frozen_curves, FrozenCurveInstance};
use field::{FieldCtx, FieldOps};
use ksum::{build_ksum_table, family3_decompose_m4};
use rho::solve_rho_plain_brent;
use split_graph::{build_pair_shifts, build_split_graph_base, family1_decompose_m4};
use weak_class::screen_weak_class;

const ROOT_SEED: u64 = 2026122003;
const SPLIT_GRAPH_D: usize = 6;
const TARGETS_PER_CURVE: usize = 10;
const MAX_TRIALS: u64 = 4096;
const EMBEDDING_MAX_K: u32 = 6;

#[derive(Clone, Debug)]
struct CurveArmStats {
    setup_ops: FieldOps,
    query_ops: FieldOps,
    verify_ops: FieldOps,
    solved_targets: usize,
    verified_witnesses: usize,
    mean_shift_t: f64,
    wall_ms: f64,
}

impl CurveArmStats {
    fn total_ops(&self) -> FieldOps {
        let mut s = self.setup_ops;
        s.add_assign(self.query_ops);
        s.add_assign(self.verify_ops);
        s
    }

    fn cold_ops_per_target(&self) -> f64 {
        self.total_ops().total() as f64 / self.solved_targets as f64
    }

    fn cold_weighted_per_target(&self) -> f64 {
        self.total_ops().weighted_inv10() as f64 / self.solved_targets as f64
    }

    fn amortized_ops_per_target(&self) -> f64 {
        (self.query_ops.total() + self.verify_ops.total()) as f64 / self.solved_targets as f64
    }

    fn ic_e2e_lower_bound(&self, fb_size: usize) -> f64 {
        self.setup_ops.total() as f64 + (fb_size as f64 + 1.0) * self.amortized_ops_per_target()
    }
}

#[derive(Clone, Debug)]
struct CurveRhoStats {
    total_ops: FieldOps,
    total_steps: u64,
    total_restarts: u64,
    solved_targets: usize,
    verified_recoveries: usize,
    wall_ms: f64,
}

impl CurveRhoStats {
    fn ops_per_target(&self) -> f64 {
        self.total_ops.total() as f64 / self.solved_targets as f64
    }

    fn weighted_per_target(&self) -> f64 {
        self.total_ops.weighted_inv10() as f64 / self.solved_targets as f64
    }

    fn steps_per_target(&self) -> f64 {
        self.total_steps as f64 / self.solved_targets as f64
    }
}

fn run_family1(inst: &FrozenCurveInstance, base_seed: u64) -> (CurveArmStats, Vec<(u64, u64)>, u64) {
    let t0 = Instant::now();
    let sg = build_split_graph_base(&inst.curve, SPLIT_GRAPH_D, base_seed);
    let mut setup_ctx = FieldCtx::new(inst.curve.p);
    let pair_shifts = build_pair_shifts(&mut setup_ctx, &inst.curve, &sg.points);
    let mut setup_ops = sg.setup_ops;
    setup_ops.add_assign(setup_ctx.snapshot());

    let mut q_ctx = FieldCtx::new(inst.curve.p);
    let mut query_ops = FieldOps::default();
    let mut verify_ops = FieldOps::default();
    let mut solved = 0usize;
    let mut verified = 0usize;
    let mut sum_t = 0u64;

    for &target_q in &inst.targets {
        if let Some(w) = family1_decompose_m4(
            &mut q_ctx,
            &inst.curve,
            &sg.h,
            &sg.points,
            &pair_shifts,
            inst.generator,
            target_q,
            MAX_TRIALS,
        ) {
            solved += 1;
            if w.verified {
                verified += 1;
            }
            sum_t += w.shift_t;
            query_ops.add_assign(w.query_ops);
            verify_ops.add_assign(w.verify_ops);
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    (
        CurveArmStats {
            setup_ops,
            query_ops,
            verify_ops,
            solved_targets: solved,
            verified_witnesses: verified,
            mean_shift_t: if solved > 0 {
                sum_t as f64 / solved as f64
            } else {
                0.0
            },
            wall_ms,
        },
        sg.points,
        sg.attempts,
    )
}

fn run_family3(inst: &FrozenCurveInstance, fb: &[(u64, u64)]) -> CurveArmStats {
    let t0 = Instant::now();
    let table = build_ksum_table(&inst.curve, fb);
    let setup_ops = table.setup_ops;

    let mut q_ctx = FieldCtx::new(inst.curve.p);
    let mut query_ops = FieldOps::default();
    let mut verify_ops = FieldOps::default();
    let mut solved = 0usize;
    let mut verified = 0usize;
    let mut sum_t = 0u64;

    for &target_q in &inst.targets {
        if let Some(w) = family3_decompose_m4(
            &mut q_ctx,
            &inst.curve,
            fb,
            &table,
            inst.generator,
            target_q,
            MAX_TRIALS,
        ) {
            solved += 1;
            if w.verified {
                verified += 1;
            }
            sum_t += w.shift_t;
            query_ops.add_assign(w.query_ops);
            verify_ops.add_assign(w.verify_ops);
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    CurveArmStats {
        setup_ops,
        query_ops,
        verify_ops,
        solved_targets: solved,
        verified_witnesses: verified,
        mean_shift_t: if solved > 0 {
            sum_t as f64 / solved as f64
        } else {
            0.0
        },
        wall_ms,
    }
}

fn run_rho(inst: &FrozenCurveInstance, curve_idx: usize) -> CurveRhoStats {
    let t0 = Instant::now();
    let mut total_ops = FieldOps::default();
    let mut total_steps = 0u64;
    let mut total_restarts = 0u64;
    let mut solved = 0usize;
    let mut verified = 0usize;

    for (ti, (&target_q, &expected_k)) in inst
        .targets
        .iter()
        .zip(inst.target_scalars.iter())
        .enumerate()
    {
        let seed = ROOT_SEED
            ^ ((curve_idx as u64 + 1) * 0x9e3779b97f4a7c15)
            ^ ((ti as u64 + 1) * 0xbf58476d1ce4e5b9);
        let res = solve_rho_plain_brent(&inst.curve, inst.generator, target_q, inst.order, seed);
        solved += 1;
        if res.verified && res.recovered_k == expected_k {
            verified += 1;
        }
        total_ops.add_assign(res.total_ops);
        total_steps += res.steps;
        total_restarts += res.restarts;
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    CurveRhoStats {
        total_ops,
        total_steps,
        total_restarts,
        solved_targets: solved,
        verified_recoveries: verified,
        wall_ms,
    }
}

fn ops_to_json(ops: &FieldOps) -> String {
    format!(
        "{{\"muls\": {}, \"adds\": {}, \"invs\": {}, \"total\": {}, \"weighted_inv10\": {}}}",
        ops.muls,
        ops.adds,
        ops.invs,
        ops.total(),
        ops.weighted_inv10()
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results-summary.json");
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<usize> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--output" => {
                i += 1;
                out_path = args[i].clone();
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args[i].clone());
            }
            "--seed" => {
                i += 1;
                otto_seed = Some(args[i].parse().expect("integer seed"));
            }
            _ => {}
        }
        i += 1;
    }

    let curves = select_frozen_curves(ROOT_SEED, TARGETS_PER_CURVE);
    assert_eq!(curves.len(), 10, "expected 10 frozen curves");

    // Optional single-arm Otto mode: prints single JSON line of integer metrics.
    if let (Some(arm), Some(seed_idx)) = (otto_arm, otto_seed) {
        let idx = seed_idx % curves.len();
        let inst = &curves[idx];
        let base_seed = ROOT_SEED ^ ((idx as u64 + 1) * 0x517cc1b727220a95);
        match arm.as_str() {
            "family1_structural" => {
                let (st, _, _) = run_family1(inst, base_seed);
                println!(
                    "{{\"cold_ops_per_target\": {}, \"amortized_ops_per_target\": {}, \"verified_witnesses\": {}}}",
                    st.cold_ops_per_target().round() as u64,
                    st.amortized_ops_per_target().round() as u64,
                    st.verified_witnesses
                );
            }
            "family3_ksum" | "family3_ksum_aa" => {
                let sg = build_split_graph_base(&inst.curve, SPLIT_GRAPH_D, base_seed);
                let st = run_family3(inst, &sg.points);
                println!(
                    "{{\"cold_ops_per_target\": {}, \"amortized_ops_per_target\": {}, \"verified_witnesses\": {}}}",
                    st.cold_ops_per_target().round() as u64,
                    st.amortized_ops_per_target().round() as u64,
                    st.verified_witnesses
                );
            }
            "rho_reference" => {
                let st = run_rho(inst, idx);
                println!(
                    "{{\"cold_ops_per_target\": {}, \"steps_per_target\": {}, \"verified_recoveries\": {}}}",
                    st.ops_per_target().round() as u64,
                    st.steps_per_target().round() as u64,
                    st.verified_recoveries
                );
            }
            other => panic!("unknown --otto-arm: {}", other),
        }
        return;
    }

    let total_t0 = Instant::now();
    let mut curve_jsons: Vec<String> = Vec::with_capacity(curves.len());

    let mut p1_wins = 0usize;
    let mut p1_weighted_wins = 0usize;
    let mut p2_eligible_count = 0usize;
    let mut p3_rho_vs_f1_wins = 0usize;
    let mut p3_rho_vs_f3_e2e_wins = 0usize;
    let mut total_witness_failures = 0usize;
    let mut total_rho_verified = 0usize;
    let mut aa_exact_matches = 0usize;

    let mut sum_f1_cold = 0.0f64;
    let mut sum_f1_amort = 0.0f64;
    let mut sum_f3_cold = 0.0f64;
    let mut sum_f3_amort = 0.0f64;
    let mut sum_f3_aa_cold = 0.0f64;
    let mut sum_f3_e2e = 0.0f64;
    let mut sum_f1_e2e = 0.0f64;
    let mut sum_rho_ops = 0.0f64;
    let mut sum_rho_steps = 0.0f64;

    println!(
        "{:<16} {:>7} {:>7} {:>12} {:>12} {:>10} {:>10} {:>8} {:>9}",
        "Curve", "p", "n", "F1_cold/t", "F3_cold/t", "F1/F3", "Rho/t", "F3e2e/Rh", "F2_elig"
    );

    for (idx, inst) in curves.iter().enumerate() {
        let base_seed = ROOT_SEED ^ ((idx as u64 + 1) * 0x517cc1b727220a95);
        let (f1, fb, sg_attempts) = run_family1(inst, base_seed);
        let f2 = screen_weak_class(&inst.curve, inst.order, EMBEDDING_MAX_K);
        let f3 = run_family3(inst, &fb);
        let f3_aa = run_family3(inst, &fb);
        let rho = run_rho(inst, idx);

        let fb_size = fb.len();
        let f1_cold = f1.cold_ops_per_target();
        let f3_cold = f3.cold_ops_per_target();
        let f3_aa_cold = f3_aa.cold_ops_per_target();
        let f1_amort = f1.amortized_ops_per_target();
        let f3_amort = f3.amortized_ops_per_target();
        let f1_e2e = f1.ic_e2e_lower_bound(fb_size);
        let f3_e2e = f3.ic_e2e_lower_bound(fb_size);
        let rho_ops = rho.ops_per_target();

        if f3_cold < f1_cold {
            p1_wins += 1;
        }
        if f3.cold_weighted_per_target() < f1.cold_weighted_per_target() {
            p1_weighted_wins += 1;
        }
        if f2.eligible {
            p2_eligible_count += 1;
        }
        if rho_ops < f1_e2e && rho_ops < f1_cold {
            p3_rho_vs_f1_wins += 1;
        }
        if rho_ops < f3_e2e {
            p3_rho_vs_f3_e2e_wins += 1;
        }
        total_witness_failures += (f1.solved_targets - f1.verified_witnesses)
            + (f3.solved_targets - f3.verified_witnesses)
            + (f3_aa.solved_targets - f3_aa.verified_witnesses);
        total_rho_verified += rho.verified_recoveries;
        if f3.total_ops() == f3_aa.total_ops() {
            aa_exact_matches += 1;
        }

        sum_f1_cold += f1_cold;
        sum_f1_amort += f1_amort;
        sum_f3_cold += f3_cold;
        sum_f3_amort += f3_amort;
        sum_f3_aa_cold += f3_aa_cold;
        sum_f1_e2e += f1_e2e;
        sum_f3_e2e += f3_e2e;
        sum_rho_ops += rho_ops;
        sum_rho_steps += rho.steps_per_target();

        println!(
            "{:<16} {:>7} {:>7} {:>12.1} {:>12.1} {:>9.2}x {:>10.1} {:>7.2}x {:>9}",
            inst.id,
            inst.curve.p,
            inst.order,
            f1_cold,
            f3_cold,
            f1_cold / f3_cold,
            rho_ops,
            f3_e2e / rho_ops,
            f2.eligible
        );

        let emb_str = match f2.small_embedding_degree {
            Some(k) => k.to_string(),
            None => "null".to_string(),
        };

        let cj = format!(
            concat!(
                "    {{\n",
                "      \"id\": \"{}\",\n",
                "      \"p\": {},\n",
                "      \"a\": {},\n",
                "      \"b\": {},\n",
                "      \"order\": {},\n",
                "      \"trace_t\": {},\n",
                "      \"j_invariant\": {},\n",
                "      \"generator\": [{}, {}],\n",
                "      \"factor_base_size\": {},\n",
                "      \"split_graph_attempts\": {},\n",
                "      \"family1_structural\": {{\n",
                "        \"setup_ops\": {},\n",
                "        \"query_ops\": {},\n",
                "        \"verify_ops\": {},\n",
                "        \"solved_targets\": {},\n",
                "        \"verified_witnesses\": {},\n",
                "        \"mean_shift_t\": {:.4},\n",
                "        \"cold_ops_per_target\": {:.2},\n",
                "        \"cold_weighted_per_target\": {:.2},\n",
                "        \"amortized_ops_per_target\": {:.2},\n",
                "        \"ic_e2e_lower_bound\": {:.2},\n",
                "        \"wall_ms\": {:.3}\n",
                "      }},\n",
                "      \"family2_descent_screen\": {{\n",
                "        \"eligible\": {},\n",
                "        \"is_anomalous\": {},\n",
                "        \"is_cm_j0\": {},\n",
                "        \"is_cm_j1728\": {},\n",
                "        \"has_rational_2_torsion\": {},\n",
                "        \"small_embedding_degree_le_6\": {},\n",
                "        \"is_supersingular\": {},\n",
                "        \"is_trace_2\": {},\n",
                "        \"has_subfield_weil_descent\": {}\n",
                "      }},\n",
                "      \"family3_generic_ksum_non_ic\": {{\n",
                "        \"setup_ops\": {},\n",
                "        \"query_ops\": {},\n",
                "        \"verify_ops\": {},\n",
                "        \"solved_targets\": {},\n",
                "        \"verified_witnesses\": {},\n",
                "        \"mean_shift_t\": {:.4},\n",
                "        \"cold_ops_per_target\": {:.2},\n",
                "        \"cold_weighted_per_target\": {:.2},\n",
                "        \"amortized_ops_per_target\": {:.2},\n",
                "        \"ic_e2e_lower_bound\": {:.2},\n",
                "        \"wall_ms\": {:.3}\n",
                "      }},\n",
                "      \"family3_generic_ksum_aa\": {{\n",
                "        \"cold_ops_per_target\": {:.2},\n",
                "        \"amortized_ops_per_target\": {:.2},\n",
                "        \"verified_witnesses\": {},\n",
                "        \"exact_parity_with_f3\": {}\n",
                "      }},\n",
                "      \"rho_plain_brent_reference\": {{\n",
                "        \"total_ops\": {},\n",
                "        \"ops_per_target\": {:.2},\n",
                "        \"weighted_per_target\": {:.2},\n",
                "        \"steps_per_target\": {:.2},\n",
                "        \"total_restarts\": {},\n",
                "        \"verified_recoveries\": {},\n",
                "        \"wall_ms\": {:.3}\n",
                "      }},\n",
                "      \"ratios\": {{\n",
                "        \"f1_over_f3_cold\": {:.4},\n",
                "        \"f1_over_f3_amortized\": {:.4},\n",
                "        \"f1_over_f3_weighted\": {:.4},\n",
                "        \"f1_e2e_over_rho\": {:.4},\n",
                "        \"f3_e2e_over_rho\": {:.4},\n",
                "        \"f3_aa_over_f3_cold\": {:.6}\n",
                "      }}\n",
                "    }}"
            ),
            inst.id,
            inst.curve.p,
            inst.curve.a,
            inst.curve.b,
            inst.order,
            f2.trace_t,
            inst.j_inv,
            inst.generator.0,
            inst.generator.1,
            fb_size,
            sg_attempts,
            ops_to_json(&f1.setup_ops),
            ops_to_json(&f1.query_ops),
            ops_to_json(&f1.verify_ops),
            f1.solved_targets,
            f1.verified_witnesses,
            f1.mean_shift_t,
            f1_cold,
            f1.cold_weighted_per_target(),
            f1_amort,
            f1_e2e,
            f1.wall_ms,
            f2.eligible,
            f2.is_anomalous,
            f2.is_cm_j0,
            f2.is_cm_j1728,
            f2.has_rational_2_torsion,
            emb_str,
            f2.is_supersingular,
            f2.is_trace_2,
            f2.has_subfield_weil_descent,
            ops_to_json(&f3.setup_ops),
            ops_to_json(&f3.query_ops),
            ops_to_json(&f3.verify_ops),
            f3.solved_targets,
            f3.verified_witnesses,
            f3.mean_shift_t,
            f3_cold,
            f3.cold_weighted_per_target(),
            f3_amort,
            f3_e2e,
            f3.wall_ms,
            f3_aa_cold,
            f3_aa.amortized_ops_per_target(),
            f3_aa.verified_witnesses,
            f3.total_ops() == f3_aa.total_ops(),
            ops_to_json(&rho.total_ops),
            rho_ops,
            rho.weighted_per_target(),
            rho.steps_per_target(),
            rho.total_restarts,
            rho.verified_recoveries,
            rho.wall_ms,
            f1_cold / f3_cold,
            f1_amort / f3_amort,
            f1.cold_weighted_per_target() / f3.cold_weighted_per_target(),
            f1_e2e / rho_ops,
            f3_e2e / rho_ops,
            f3_aa_cold / f3_cold,
        );
        curve_jsons.push(cj);
    }

    let total_wall_s = total_t0.elapsed().as_secs_f64();
    let n_curves = curves.len() as f64;
    let mean_f1_cold = sum_f1_cold / n_curves;
    let mean_f1_amort = sum_f1_amort / n_curves;
    let mean_f3_cold = sum_f3_cold / n_curves;
    let mean_f3_amort = sum_f3_amort / n_curves;
    let mean_f3_aa_cold = sum_f3_aa_cold / n_curves;
    let mean_f1_e2e = sum_f1_e2e / n_curves;
    let mean_f3_e2e = sum_f3_e2e / n_curves;
    let mean_rho_ops = sum_rho_ops / n_curves;
    let mean_rho_steps = sum_rho_steps / n_curves;
    let falsifier_fired = (10 - p1_wins) >= 2 || p2_eligible_count >= 2;

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"THREEWAY-20261220\",\n",
            "  \"pcc_status\": \"unverified\",\n",
            "  \"root_seed\": {},\n",
            "  \"split_graph_degree_d\": {},\n",
            "  \"factor_base_size_b\": {},\n",
            "  \"arity_m\": 4,\n",
            "  \"targets_per_curve\": {},\n",
            "  \"total_wall_seconds\": {:.3},\n",
            "  \"summary\": {{\n",
            "    \"curves_evaluated\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"mean_f1_cold_ops_per_target\": {:.2},\n",
            "    \"mean_f1_amortized_ops_per_target\": {:.2},\n",
            "    \"mean_f3_generic_ksum_cold_ops_per_target\": {:.2},\n",
            "    \"mean_f3_generic_ksum_amortized_ops_per_target\": {:.2},\n",
            "    \"mean_f3_aa_cold_ops_per_target\": {:.2},\n",
            "    \"mean_f1_over_f3_cold_ratio\": {:.4},\n",
            "    \"mean_f1_over_f3_amortized_ratio\": {:.4},\n",
            "    \"mean_f1_ic_e2e_lower_bound\": {:.2},\n",
            "    \"mean_f3_ic_e2e_lower_bound\": {:.2},\n",
            "    \"mean_rho_ops_per_target\": {:.2},\n",
            "    \"mean_rho_steps_per_target\": {:.2},\n",
            "    \"mean_f1_e2e_over_rho_ratio\": {:.4},\n",
            "    \"mean_f3_e2e_over_rho_ratio\": {:.4},\n",
            "    \"p1_ksum_cheaper_than_f1_count\": {},\n",
            "    \"p1_ksum_cheaper_weighted_count\": {},\n",
            "    \"p2_descent_eligible_count\": {},\n",
            "    \"p3_rho_cheaper_than_f1_count\": {},\n",
            "    \"p3_rho_cheaper_than_f3_e2e_count\": {},\n",
            "    \"total_witness_failures\": {},\n",
            "    \"total_rho_verified\": {},\n",
            "    \"aa_exact_parity_curves\": {},\n",
            "    \"falsifier_fired\": {}\n",
            "  }},\n",
            "  \"curves\": [\n{}\n  ]\n",
            "}}\n"
        ),
        ROOT_SEED,
        SPLIT_GRAPH_D,
        2 * SPLIT_GRAPH_D,
        TARGETS_PER_CURVE,
        total_wall_s,
        curves.len(),
        curves.len() * TARGETS_PER_CURVE,
        mean_f1_cold,
        mean_f1_amort,
        mean_f3_cold,
        mean_f3_amort,
        mean_f3_aa_cold,
        mean_f1_cold / mean_f3_cold,
        mean_f1_amort / mean_f3_amort,
        mean_f1_e2e,
        mean_f3_e2e,
        mean_rho_ops,
        mean_rho_steps,
        mean_f1_e2e / mean_rho_ops,
        mean_f3_e2e / mean_rho_ops,
        p1_wins,
        p1_weighted_wins,
        p2_eligible_count,
        p3_rho_vs_f1_wins,
        p3_rho_vs_f3_e2e_wins,
        total_witness_failures,
        total_rho_verified,
        aa_exact_matches,
        falsifier_fired,
        curve_jsons.join(",\n"),
    );

    let mut f = File::create(&out_path).expect("create output json");
    f.write_all(json.as_bytes()).expect("write output json");

    println!("\n--- THREEWAY Summary ({:.3} s) ---", total_wall_s);
    println!(
        "Mean F1 structural cold/target:  {:>12.2} ops (amort {:>12.2})",
        mean_f1_cold, mean_f1_amort
    );
    println!(
        "Mean F3 k-SUM (non-IC) cold/t:   {:>12.2} ops (amort {:>12.2})",
        mean_f3_cold, mean_f3_amort
    );
    println!(
        "Mean F1 / F3 cold ratio:         {:>11.2}x (P1 wins: {}/10, weighted: {}/10)",
        mean_f1_cold / mean_f3_cold,
        p1_wins,
        p1_weighted_wins
    );
    println!(
        "Family 2 weak-class eligible:    {}/10 (P2 predicts 0/10)",
        p2_eligible_count
    );
    println!(
        "Mean Rho (plain Brent) / target: {:>12.2} ops ({:.1} steps; F3_e2e/Rho = {:.2}x, F1_e2e/Rho = {:.2}x)",
        mean_rho_ops,
        mean_rho_steps,
        mean_f3_e2e / mean_rho_ops,
        mean_f1_e2e / mean_rho_ops
    );
    println!(
        "Controls: witness_failures={}, rho_verified={}/100, aa_exact={}/10, falsifier_fired={}",
        total_witness_failures, total_rho_verified, aa_exact_matches, falsifier_fired
    );
    println!("Wrote {}", out_path);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{compute_curve_order, count_points_naive, Curve};
    use crate::field::is_prime_u64;
    use crate::split_graph::qq_horner_pseudogcd_m2;
    use std::collections::HashMap;

    #[test]
    fn test_frozen_curves_prime_order_ordinary() {
        let curves = select_frozen_curves(ROOT_SEED, 2);
        assert_eq!(curves.len(), 10);
        for c in &curves {
            assert!(c.curve.is_nonsingular());
            assert!(is_prime_u64(c.order));
            assert_ne!(c.order, c.curve.p);
            assert_ne!(c.j_inv, 0);
            assert_ne!(c.j_inv, 1728 % c.curve.p);
            let mut ctx = FieldCtx::new(c.curve.p);
            assert!(c.curve.is_on_curve(&mut ctx, Some(c.generator)));
            assert!(c.curve.scalar_mul(&mut ctx, Some(c.generator), c.order).is_none());
            let wc = screen_weak_class(&c.curve, c.order, EMBEDDING_MAX_K);
            assert!(!wc.eligible, "curve {} unexpectedly eligible: {:?}", c.id, wc);
        }
    }

    #[test]
    fn test_qq_horner_exact_bijection_small_d() {
        // Test exact bijection between qq_horner_pseudogcd_m2 and exhaustive pair table on d = 3 and d = 4.
        for &(p, d) in &[(131u64, 3usize), (157u64, 4usize)] {
            let curve = Curve::new(p, 3, 1);
            assert!(curve.is_nonsingular());
            let sg = build_split_graph_base(&curve, d, 0x123456789abcdef0 ^ p);
            assert_eq!(sg.points.len(), 2 * d);

            let mut ctx = FieldCtx::new(p);
            // Exhaustive ground-truth map: target R -> sorted list of unordered pairs [(s1, i1), (s2, i2)]
            type PairList = Vec<[(i8, usize); 2]>;
            let mut truth: HashMap<(u64, u64), PairList> = HashMap::new();
            let shifts = build_pair_shifts(&mut ctx, &curve, &sg.points);
            for ps in &shifts {
                let mut pair = ps.terms;
                if pair[0] > pair[1] {
                    pair.swap(0, 1);
                }
                let entry = truth.entry(ps.point).or_default();
                if !entry.contains(&pair) {
                    entry.push(pair);
                }
            }
            for v in truth.values_mut() {
                v.sort_unstable();
            }

            // Check EVERY point in E(F_p) with y != 0 (exhaustive over the entire curve!).
            for x in 0..p {
                let rhs = curve.eval_rhs(&mut ctx, x);
                if rhs == 0 {
                    continue;
                }
                if let Some(y) = ctx.sqrt(rhs) {
                    for &yy in &[y, (p - y) % p] {
                        let r = (x, yy);
                        let alg = qq_horner_pseudogcd_m2(&mut ctx, &curve, &sg.h, &sg.points, r);
                        let expected = truth.get(&r).cloned().unwrap_or_default();
                        assert_eq!(
                            alg, expected,
                            "bijection mismatch at p={} d={} R={:?}: alg={:?} vs table={:?}",
                            p, d, r, alg, expected
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_weak_class_positive_controls() {
        // 1. CM j = 0 (a = 0)
        let c_j0 = Curve::new(1009, 0, 1);
        let n_j0 = count_points_naive(&c_j0);
        let r_j0 = screen_weak_class(&c_j0, n_j0, 6);
        assert!(r_j0.is_cm_j0 && r_j0.eligible);

        // 2. CM j = 1728 (b = 0)
        let c_j1728 = Curve::new(1009, 1, 0);
        let n_j1728 = count_points_naive(&c_j1728);
        let r_j1728 = screen_weak_class(&c_j1728, n_j1728, 6);
        assert!(r_j1728.is_cm_j1728 && r_j1728.eligible);

        // 3. Rational 2-torsion (2 | n)
        let mut found_even = false;
        for b in 1..100 {
            let c = Curve::new(1009, 3, b);
            if c.is_nonsingular() {
                let n = count_points_naive(&c);
                if n.is_multiple_of(2) {
                    let r = screen_weak_class(&c, n, 6);
                    assert!(r.has_rational_2_torsion && r.eligible);
                    found_even = true;
                    break;
                }
            }
        }
        assert!(found_even);

        // 4. Anomalous (n == p)
        let mut found_anom = false;
        for b in 1..500 {
            let c = Curve::new(1009, 3, b);
            if c.is_nonsingular() {
                let n = count_points_naive(&c);
                if n == 1009 {
                    let r = screen_weak_class(&c, n, 6);
                    assert!(r.is_anomalous && r.eligible);
                    found_anom = true;
                    break;
                }
            }
        }
        assert!(found_anom);

        // 5. Small embedding degree (p^k == 1 mod n for k <= 6)
        // Supersingular curve y^2 = x^3 + x over p = 1019 (3 mod 4) has n = p + 1 = 1020, p^2 == 1 mod 1020.
        let c_ss = Curve::new(1019, 1, 0);
        let n_ss = count_points_naive(&c_ss);
        assert_eq!(n_ss, 1020);
        let r_ss = screen_weak_class(&c_ss, n_ss, 6);
        assert!(r_ss.is_supersingular && r_ss.small_embedding_degree == Some(2) && r_ss.eligible);
    }

    #[test]
    fn test_rho_plain_brent_recovery() {
        let mut chosen = None;
        for b in 1..100 {
            let curve = Curve::new(10007, 3, b);
            if curve.is_nonsingular() {
                let n = compute_curve_order(&curve);
                assert_eq!(n, count_points_naive(&curve));
                if is_prime_u64(n) && n != curve.p {
                    chosen = Some((curve, n));
                    break;
                }
            }
        }
        let (curve, n) = chosen.expect("prime-order curve over p=10007");
        let g = curve.smallest_affine_point().unwrap();
        let mut ctx = FieldCtx::new(curve.p);
        for &k in &[7u64, 1234, 5678, n - 3] {
            let q = curve.scalar_mul(&mut ctx, Some(g), k).unwrap();
            let res = solve_rho_plain_brent(&curve, g, q, n, 0xdeadbeef ^ k);
            assert!(res.verified);
            assert_eq!(res.recovered_k, k);
            assert!(res.total_ops.total() > 0);
        }
    }

    #[test]
    fn test_m4_witness_verification_and_aa_parity() {
        let curves = select_frozen_curves(ROOT_SEED, 2);
        let inst = &curves[0];
        let base_seed = ROOT_SEED ^ 0x517cc1b727220a95;
        let (f1, fb, _) = run_family1(inst, base_seed);
        let f3 = run_family3(inst, &fb);
        let f3_aa = run_family3(inst, &fb);
        assert_eq!(f1.solved_targets, 2);
        assert_eq!(f1.verified_witnesses, 2);
        assert_eq!(f3.solved_targets, 2);
        assert_eq!(f3.verified_witnesses, 2);
        assert_eq!(f3.total_ops(), f3_aa.total_ops());
    }
}
