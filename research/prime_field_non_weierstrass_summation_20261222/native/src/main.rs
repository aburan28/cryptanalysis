//! Zero-dependency Rust harness for `NON-WEIERSTRASS-SUMMATION-MODELS-20261222`.
//! Runs Panels 1-4 deterministically from frozen `SEEDS.json` parameters and emits
//! structured JSON to `--out results/measurements.json`.

#![forbid(unsafe_code)]

mod bigint;
mod lll;
mod models;
mod poly3;
mod solvers;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use lll::{run_panel3a_form_lattice, run_panel3b_univariate_hg};
use models::{run_panel2_birational_checks, EdCurve, SplitMix64};
use poly3::run_panel1_census;
use solvers::{
    solve_cyclefree_pollard_rho, solve_edwards_coppersmith_s3, solve_edwards_m5_ic,
    solve_montgomery_m5_ic, solve_weierstrass_m5_ic, SingleSolveMetrics,
};

#[derive(Clone, Debug)]
struct DlpCurveSpec {
    id: &'static str,
    bits: u32,
    curve: EdCurve,
    fb_size: usize,
}

#[derive(Clone, Debug)]
struct DlpArmCellSummary {
    curve_id: &'static str,
    bits: u32,
    p: u64,
    r: u64,
    stream: &'static str,
    arm: &'static str,
    solves: usize,
    verified: usize,
    median_cold_ops30: u64,
    mean_cold_ops30: u64,
    median_cold_wall_ns: u64,
    mean_cold_wall_ns: u64,
    mean_probes_or_steps: u64,
    mean_relations: u64,
    fb_plus_t2_entries: usize,
    pure_ic_ratio: f64,
}

fn frozen_curves() -> Vec<DlpCurveSpec> {
    vec![
        DlpCurveSpec {
            id: "c16_ed4r",
            bits: 16,
            curve: EdCurve::new(65519, 1, 19, 16447, 4),
            fb_size: 6,
        },
        DlpCurveSpec {
            id: "c18_ed4r",
            bits: 18,
            curve: EdCurve::new(262139, 1, 262117, 65551, 5),
            fb_size: 8,
        },
        DlpCurveSpec {
            id: "c20_ed4r",
            bits: 20,
            curve: EdCurve::new(1048571, 1, 1048566, 261761, 6),
            fb_size: 11,
        },
        DlpCurveSpec {
            id: "c22_ed4r",
            bits: 22,
            curve: EdCurve::new(4194287, 1, 4194255, 1048897, 7),
            fb_size: 16,
        },
    ]
}

fn median_u64(mut xs: Vec<u64>) -> u64 {
    xs.sort_unstable();
    let n = xs.len();
    if n % 2 == 1 {
        xs[n / 2]
    } else {
        (xs[n / 2 - 1] + xs[n / 2]) / 2
    }
}

fn summarize_arm(
    spec: &DlpCurveSpec,
    stream: &'static str,
    arm: &'static str,
    runs: &[SingleSolveMetrics],
) -> DlpArmCellSummary {
    let n = runs.len();
    let verified = runs.iter().filter(|m| m.verified_all_models).count();
    let ops_vec: Vec<u64> = runs.iter().map(|m| m.cold_ops30).collect();
    let wall_vec: Vec<u64> = runs.iter().map(|m| m.cold_wall_ns).collect();
    let mean_ops = (ops_vec.iter().map(|&x| x as u128).sum::<u128>() / (n as u128)) as u64;
    let mean_wall = (wall_vec.iter().map(|&x| x as u128).sum::<u128>() / (n as u128)) as u64;
    let mean_steps = runs.iter().map(|m| m.probes_or_steps).sum::<u64>() / (n as u64);
    let mean_rels = runs.iter().map(|m| m.relations_collected).sum::<u64>() / (n as u64);

    DlpArmCellSummary {
        curve_id: spec.id,
        bits: spec.bits,
        p: spec.curve.p,
        r: spec.curve.r,
        stream,
        arm,
        solves: n,
        verified,
        median_cold_ops30: median_u64(ops_vec),
        mean_cold_ops30: mean_ops,
        median_cold_wall_ns: median_u64(wall_vec),
        mean_cold_wall_ns: mean_wall,
        mean_probes_or_steps: mean_steps,
        mean_relations: mean_rels,
        fb_plus_t2_entries: runs[0].fb_plus_t2_entries,
        pure_ic_ratio: runs[0].pure_ic_ratio,
    }
}

fn run_panel4_blind_dlp(specs: &[DlpCurveSpec], n_targets: usize) -> Vec<DlpArmCellSummary> {
    let streams: [(&'static str, u64); 2] = [
        ("A", 0x4E57_5355_4D32_3241),
        ("A_prime", 0x4E57_5355_4D32_3242),
    ];
    let arms = [
        "edwards_m5_ic",
        "montgomery_m5_ic",
        "weierstrass_m5_ic",
        "edwards_coppersmith_s3",
        "cyclefree_pollard_rho",
    ];

    let mut out = Vec::new();
    for &(stream_name, master_seed) in &streams {
        let mut target_rng = SplitMix64::new(master_seed);
        for spec in specs {
            let g = spec.curve.find_prime_order_generator();
            let mut targets = Vec::with_capacity(n_targets);
            for _ in 0..n_targets {
                let x_sec = target_rng.next_range(spec.curve.r - 2) + 1;
                let q = spec.curve.scalar_mul_raw(x_sec, g);
                targets.push((x_sec, q));
            }

            for &arm in &arms {
                let mut runs = Vec::with_capacity(n_targets);
                for (t_idx, &(x_sec, q)) in targets.iter().enumerate() {
                    let solver_seed = master_seed
                        ^ ((spec.bits as u64) << 32)
                        ^ ((t_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                    let m = match arm {
                        "edwards_m5_ic" => {
                            solve_edwards_m5_ic(&spec.curve, g, q, spec.fb_size, solver_seed)
                        }
                        "montgomery_m5_ic" => {
                            solve_montgomery_m5_ic(&spec.curve, g, q, spec.fb_size, solver_seed)
                        }
                        "weierstrass_m5_ic" => {
                            solve_weierstrass_m5_ic(&spec.curve, g, q, spec.fb_size, solver_seed)
                        }
                        "edwards_coppersmith_s3" => solve_edwards_coppersmith_s3(
                            &spec.curve,
                            g,
                            q,
                            spec.fb_size,
                            solver_seed,
                        ),
                        "cyclefree_pollard_rho" => {
                            solve_cyclefree_pollard_rho(&spec.curve, g, q, solver_seed)
                        }
                        _ => unreachable!(),
                    };
                    assert_eq!(m.recovered_x, x_sec, "blind DLP mismatch on {arm}");
                    assert!(m.verified_all_models, "birational DLP check failed on {arm}");
                    runs.push(m);
                }
                out.push(summarize_arm(spec, stream_name, arm, &runs));
            }
        }
    }
    out
}

fn main() {
    let mut out_path = PathBuf::from("results/measurements.json");
    let args: Vec<String> = env::args().collect();
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            idx += 1;
        }
    }

    let t0 = Instant::now();
    let specs = frozen_curves();
    let ed_curves: Vec<EdCurve> = specs.iter().map(|s| s.curve.clone()).collect();

    // Panel 1: 7-row coordinate summation polynomial census
    let census = run_panel1_census(0x4345_4E53_5553_364D);
    // A/A determinism control on Panel 1:
    let census_aa = run_panel1_census(0x4345_4E53_5553_364D);
    let aa_determinism_ok = census
        .iter()
        .zip(census_aa.iter())
        .all(|(a, b)| a.multidegree == b.multidegree && a.monomial_count == b.monomial_count && a.sa19_budget_w == b.sa19_budget_w);

    // Panel 2: Exact birational isomorphism verification
    let (birational_cells, birational_all_ok) =
        run_panel2_birational_checks(&ed_curves, 0x4E57_5355_4D32_3241);

    // Panel 3A: SA-19 4D form-lattice reach on p62
    let p62 = 4_611_686_018_427_387_847_u64;
    let form_betas = [0.095, 0.105, 0.110, 0.115, 0.120, 0.125, 0.130, 0.140];
    let form_summary = run_panel3a_form_lattice(p62, &form_betas, 32, 0x5341_3139_4544_5738);

    // Panel 3B: Univariate Howgrave-Graham shift-lattice reach across 16..22 bits
    let hg_cells = run_panel3b_univariate_hg(&ed_curves, 32, 0x4847_5333_4E57_3232);

    // Panel 4: End-to-end cold blind ECDLP across 16, 18, 20, 22 bits (Stream A + A', 8 targets/stream)
    let dlp_cells = run_panel4_blind_dlp(&specs, 8);

    let total_wall_s = t0.elapsed().as_secs_f64();

    // Evaluate frozen falsifier FALSIFIER-NON-WEIERSTRASS-SUB-RHO:
    let any_bidegree_below_222 = census
        .iter()
        .any(|r| r.multidegree[0] < 2 || r.multidegree[1] < 2 || r.multidegree[2] < 2);
    let any_form_reach_ge_half = form_summary.edwards_beta_star_50pct >= 0.50
        || form_summary.montgomery_beta_star_50pct >= 0.50
        || form_summary.weierstrass_beta_star_50pct >= 0.50;
    // Check univariate HG beta = 0.50 reach both pooled across 16..22b (128 trials/model) and at 20..22b:
    let hg_models = [
        "twisted_edwards_y",
        "montgomery_x",
        "weierstrass_x",
        "jacobi_quartic_u",
    ];
    let any_hg_beta05_ge_half = hg_models.iter().any(|&m_name| {
        let pooled_rec: usize = hg_cells
            .iter()
            .filter(|c| c.model == m_name && (c.beta - 0.50).abs() < 1e-9)
            .map(|c| c.recovered)
            .sum();
        let pooled_tot: usize = hg_cells
            .iter()
            .filter(|c| c.model == m_name && (c.beta - 0.50).abs() < 1e-9)
            .map(|c| c.trials)
            .sum();
        let high_bits_ge_half = hg_cells.iter().any(|c| {
            c.model == m_name
                && c.bits >= 20
                && (c.beta - 0.50).abs() < 1e-9
                && c.recovered * 2 >= c.trials
        });
        (pooled_tot > 0 && pooled_rec * 2 >= pooled_tot) || high_bits_ge_half
    });

    let mut any_non_weier_beats_rho_20_22 = false;
    for bits in [20u32, 22u32] {
        for stream in ["A", "A_prime"] {
            let rho = dlp_cells
                .iter()
                .find(|c| c.bits == bits && c.stream == stream && c.arm == "cyclefree_pollard_rho")
                .unwrap();
            for cand in [
                "edwards_m5_ic",
                "montgomery_m5_ic",
                "edwards_coppersmith_s3",
            ] {
                let c = dlp_cells
                    .iter()
                    .find(|x| x.bits == bits && x.stream == stream && x.arm == cand)
                    .unwrap();
                if c.median_cold_ops30 < rho.median_cold_ops30
                    && c.median_cold_wall_ns < rho.median_cold_wall_ns
                {
                    any_non_weier_beats_rho_20_22 = true;
                }
            }
        }
    }

    let falsifier_triggered = any_bidegree_below_222
        || any_form_reach_ge_half
        || any_hg_beta05_ge_half
        || any_non_weier_beats_rho_20_22;

    let total_blind_solves: usize = dlp_cells.iter().map(|c| c.solves).sum();
    let verified_blind_solves: usize = dlp_cells.iter().map(|c| c.verified).sum();
    let census_valid_ok = census
        .iter()
        .all(|r| r.valid_triples_vanished == r.valid_triples_tested && r.random_triples_nonzero > 0);
    let zero_false_roots = hg_cells.iter().all(|c| c.false_roots == 0);
    let pure_ic_all_ok = dlp_cells
        .iter()
        .filter(|c| c.arm != "cyclefree_pollard_rho")
        .all(|c| c.pure_ic_ratio < 0.45);

    let verdict = if !falsifier_triggered
        && verified_blind_solves == total_blind_solves
        && birational_all_ok
        && census_valid_ok
        && zero_false_roots
        && pure_ic_all_ok
        && aa_determinism_ok
    {
        "REFUTED"
    } else if falsifier_triggered {
        "FALSIFIER_TRIGGERED"
    } else {
        "INVALID_CONTROL"
    };

    // Serialize clean deterministic JSON without external crates:
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"NON-WEIERSTRASS-SUMMATION-MODELS-20261222\",\n");
    json.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str(&format!("  \"total_wall_seconds\": {total_wall_s:.4},\n"));
    json.push_str("  \"controls\": {\n");
    json.push_str(&format!("    \"aa_determinism_ok\": {aa_determinism_ok},\n"));
    json.push_str(&format!("    \"birational_all_ok\": {birational_all_ok},\n"));
    json.push_str(&format!("    \"census_valid_triples_all_vanish\": {census_valid_ok},\n"));
    json.push_str(&format!("    \"univariate_hg_zero_false_roots\": {zero_false_roots},\n"));
    json.push_str(&format!("    \"all_pure_ic_below_045_sqrt_r\": {pure_ic_all_ok},\n"));
    json.push_str(&format!("    \"total_blind_solves\": {total_blind_solves},\n"));
    json.push_str(&format!("    \"verified_blind_solves\": {verified_blind_solves},\n"));
    json.push_str(&format!(
        "    \"all_blind_solves_verified\": {}\n",
        verified_blind_solves == total_blind_solves
    ));
    json.push_str("  },\n");

    // Panel 1
    json.push_str("  \"panel1_summation_census\": [\n");
    for (i, r) in census.iter().enumerate() {
        let seq_str: Vec<String> = r.sa19_degree_sequence.iter().map(|d| d.to_string()).collect();
        let comma = if i + 1 < census.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"model_id\": \"{}\", \"coord_deg\": {}, \"parity_class\": \"{}\", \"multidegree\": [{}, {}, {}], \"total_degree\": {}, \"monomial_count\": {}, \"newton_2d_area\": {:.4}, \"newton_2d_norm_2fact\": {}, \"newton_3d_vol\": {:.4}, \"newton_3d_norm_3fact\": {}, \"sa19_degree_sequence\": [{}], \"sa19_budget_w\": {}, \"form_lattice_reach_theory\": {:.6}, \"univariate_hg_reach_theory\": {:.6}, \"valid_triples_tested\": {}, \"valid_triples_vanished\": {}, \"random_triples_tested\": {}, \"random_triples_nonzero\": {}}}{}\n",
            r.model_id,
            r.coord_deg,
            r.parity_class,
            r.multidegree[0],
            r.multidegree[1],
            r.multidegree[2],
            r.total_degree,
            r.monomial_count,
            r.newton_2d_area,
            r.newton_2d_norm_2fact,
            r.newton_3d_vol,
            r.newton_3d_norm_3fact,
            seq_str.join(", "),
            r.sa19_budget_w,
            r.form_lattice_reach_theory,
            r.univariate_hg_reach_theory,
            r.valid_triples_tested,
            r.valid_triples_vanished,
            r.random_triples_tested,
            r.random_triples_nonzero,
            comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2
    json.push_str("  \"panel2_birational_isomorphism\": [\n");
    for (i, b) in birational_cells.iter().enumerate() {
        let comma = if i + 1 < birational_cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"r\": {}, \"roundtrip_tested\": {}, \"roundtrip_passed\": {}, \"hom_tested\": {}, \"hom_passed\": {}, \"dlp_tested\": {}, \"dlp_passed\": {}}}{}\n",
            b.bits, b.p, b.r, b.roundtrip_tested, b.roundtrip_passed, b.hom_tested, b.hom_passed, b.dlp_tested, b.dlp_passed, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3A
    json.push_str("  \"panel3a_form_lattice_sa19\": {\n");
    json.push_str(&format!("    \"p62\": {},\n", form_summary.p62));
    json.push_str(&format!(
        "    \"edwards_beta_star_50pct\": {:.6},\n",
        form_summary.edwards_beta_star_50pct
    ));
    json.push_str(&format!(
        "    \"montgomery_beta_star_50pct\": {:.6},\n",
        form_summary.montgomery_beta_star_50pct
    ));
    json.push_str(&format!(
        "    \"weierstrass_beta_star_50pct\": {:.6},\n",
        form_summary.weierstrass_beta_star_50pct
    ));
    json.push_str("    \"cells\": [\n");
    for (i, c) in form_summary.cells.iter().enumerate() {
        let comma = if i + 1 < form_summary.cells.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"model\": \"{}\", \"budget_w\": {}, \"theory_reach\": {:.6}, \"beta\": {:.3}, \"bound_b\": {}, \"trials\": {}, \"vector_proportional\": {}, \"exact_pair_recovered\": {}}}{}\n",
            c.model, c.budget_w, c.theory_reach, c.beta, c.bound_b, c.trials, c.vector_proportional, c.exact_pair_recovered, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 3B
    json.push_str("  \"panel3b_univariate_howgrave_graham\": [\n");
    for (i, c) in hg_cells.iter().enumerate() {
        let comma = if i + 1 < hg_cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"model\": \"{}\", \"bits\": {}, \"p\": {}, \"deg_f\": {}, \"dim\": {}, \"beta\": {:.2}, \"x_bound\": {}, \"trials\": {}, \"recovered\": {}, \"hg_norm_passed\": {}, \"false_roots\": {}, \"mean_lll_ops\": {}}}{}\n",
            c.model, c.bits, c.p, c.deg_f, c.dim, c.beta, c.x_bound, c.trials, c.recovered, c.hg_norm_passed, c.false_roots, c.mean_lll_ops, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 4
    json.push_str("  \"panel4_cold_blind_dlp\": [\n");
    for (i, c) in dlp_cells.iter().enumerate() {
        let comma = if i + 1 < dlp_cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"stream\": \"{}\", \"arm\": \"{}\", \"solves\": {}, \"verified\": {}, \"median_cold_ops30\": {}, \"mean_cold_ops30\": {}, \"median_cold_wall_ns\": {}, \"mean_cold_wall_ns\": {}, \"mean_probes_or_steps\": {}, \"mean_relations\": {}, \"fb_plus_t2_entries\": {}, \"pure_ic_ratio\": {:.6}}}{}\n",
            c.curve_id, c.bits, c.p, c.r, c.stream, c.arm, c.solves, c.verified, c.median_cold_ops30, c.mean_cold_ops30, c.median_cold_wall_ns, c.mean_cold_wall_ns, c.mean_probes_or_steps, c.mean_relations, c.fb_plus_t2_entries, c.pure_ic_ratio, comma
        ));
    }
    json.push_str("  ]\n}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "NON-WEIERSTRASS-SUMMATION-MODELS-20261222 complete in {:.3}s -> {} (verdict={})",
        total_wall_s,
        out_path.display(),
        verdict
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lll::{fast_hg_3x3_quad_i128, howgrave_graham_solve_monic};
    use crate::models::{MontCurve, OpCounters, WeierCurve};

    #[test]
    fn test_panel1_exact_summation_census_invariants() {
        let rows = run_panel1_census(0x4345_4E53_5553_364D);
        assert_eq!(rows.len(), 7);
        let find = |id: &str| rows.iter().find(|r| r.model_id == id).unwrap();

        let w_gen = find("weierstrass_x");
        assert_eq!(w_gen.multidegree, [2, 2, 2]);
        assert_eq!(w_gen.total_degree, 4);
        assert_eq!(w_gen.monomial_count, 13);
        assert_eq!(w_gen.newton_3d_norm_3fact, 28);
        assert_eq!(w_gen.sa19_degree_sequence, vec![2, 3, 4]);
        assert_eq!(w_gen.sa19_budget_w, 9);
        assert_eq!(w_gen.valid_triples_vanished, w_gen.valid_triples_tested);

        let w_b0 = find("weierstrass_x_b0");
        assert_eq!(w_b0.monomial_count, 10);
        assert_eq!(w_b0.newton_3d_norm_3fact, 16);
        assert_eq!(w_b0.sa19_budget_w, 9);

        let mont = find("montgomery_x");
        assert_eq!(mont.multidegree, [2, 2, 2]);
        assert_eq!(mont.total_degree, 4);
        assert_eq!(mont.monomial_count, 11);
        assert_eq!(mont.newton_3d_norm_3fact, 16);
        assert_eq!(mont.sa19_budget_w, 9);
        assert_eq!(mont.valid_triples_vanished, mont.valid_triples_tested);

        let ed = find("twisted_edwards_y");
        assert_eq!(ed.multidegree, [2, 2, 2]);
        assert_eq!(ed.total_degree, 6);
        assert_eq!(ed.monomial_count, 9);
        assert_eq!(ed.newton_3d_norm_3fact, 48);
        assert_eq!(ed.sa19_degree_sequence, vec![2, 2, 4]);
        assert_eq!(ed.sa19_budget_w, 8);
        assert_eq!(ed.valid_triples_vanished, ed.valid_triples_tested);

        let jqu = find("jacobi_quartic_u");
        assert_eq!(jqu.multidegree, [4, 4, 4]);
        assert_eq!(jqu.total_degree, 12);
        assert_eq!(jqu.monomial_count, 11);
        assert_eq!(jqu.newton_3d_norm_3fact, 128);
        assert_eq!(jqu.sa19_budget_w, 18);
        assert_eq!(jqu.valid_triples_vanished, jqu.valid_triples_tested);

        let jqv = find("jacobi_quartic_v");
        assert_eq!(jqv.multidegree, [8, 8, 8]);
        assert_eq!(jqv.total_degree, 24);
        assert_eq!(jqv.monomial_count, 141);
        assert_eq!(jqv.newton_3d_norm_3fact, 2304);
        assert_eq!(jqv.sa19_budget_w, 110);
        assert_eq!(jqv.valid_triples_vanished, jqv.valid_triples_tested);

        let hesse = find("hesse_cubic_u");
        assert_eq!(hesse.multidegree, [9, 9, 9]);
        assert_eq!(hesse.total_degree, 18);
        assert_eq!(hesse.monomial_count, 88);
        assert_eq!(hesse.newton_3d_norm_3fact, 2916);
        assert_eq!(hesse.sa19_budget_w, 126);
        assert_eq!(hesse.valid_triples_vanished, hesse.valid_triples_tested);
    }

    #[test]
    fn test_birational_isomorphism_and_all_5_dlp_solvers_16bit() {
        let specs = frozen_curves();
        let ed = &specs[0].curve;
        let (_, all_ok) = run_panel2_birational_checks(std::slice::from_ref(ed), 12345);
        assert!(all_ok);

        let g = ed.find_prime_order_generator();
        let x_secret = 7331u64;
        let q = ed.scalar_mul_raw(x_secret, g);

        let r1 = solve_edwards_m5_ic(ed, g, q, 6, 101);
        let r2 = solve_montgomery_m5_ic(ed, g, q, 6, 101);
        let r3 = solve_weierstrass_m5_ic(ed, g, q, 6, 101);
        let r4 = solve_edwards_coppersmith_s3(ed, g, q, 6, 101);
        let r5 = solve_cyclefree_pollard_rho(ed, g, q, 101);

        for r in [r1, r2, r3, r4, r5] {
            assert_eq!(r.recovered_x, x_secret);
            assert!(r.verified_all_models);
        }

        // Cross-check fast i128 3x3 HG against BigInt 3x3 HG:
        let mont = MontCurve::from_edwards(ed);
        let _weier = WeierCurve::from_montgomery(&mont);
        let p1 = ed.scalar_mul_raw(19, g);
        let p2 = ed.scalar_mul_raw(42, g);
        let p3 = ed.neg(ed.add_raw(p1, p2));
        let t0 = -7i64;
        let y0 = ((p3.y as i64 - t0).rem_euclid(ed.p as i64)) as u64;
        let (u1, u0) = ed.s3_ed_monic_quad_in_t(p1.y, p2.y, y0).unwrap();
        let mut c = OpCounters::default();
        let fast_roots = fast_hg_3x3_quad_i128(ed.p, u1, u0, 20, &mut c);
        let big_roots = howgrave_graham_solve_monic(ed.p, &[u0, u1, 1], 20, 1, 1).roots;
        assert!(fast_roots.contains(&t0));
        assert_eq!(fast_roots, big_roots);
    }

    #[test]
    fn test_sa19_edwards_budget8_beats_weierstrass_budget9_at_beta_0120() {
        let p62 = 4_611_686_018_427_387_847_u64;
        let summary =
            run_panel3a_form_lattice(p62, &[0.105, 0.115, 0.120, 0.125, 0.135], 16, 0x5341_3139);
        assert!(
            summary.edwards_beta_star_50pct > summary.weierstrass_beta_star_50pct,
            "Edwards y reach {} must beat Weierstrass x reach {}",
            summary.edwards_beta_star_50pct,
            summary.weierstrass_beta_star_50pct
        );
    }
}
