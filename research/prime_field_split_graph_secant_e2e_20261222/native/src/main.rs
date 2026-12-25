#![forbid(unsafe_code)]
//! End-to-end operational benchmark suite for `SPLIT-GRAPH-SECANT-E2E-20261222`
//! (closing open atlas lead `LEAD-ICP-split-graph-secant-presentation`).

pub mod ec;
pub mod f4_fglm;
pub mod solvers;

use std::env;
use std::fs;
use std::time::Instant;

use ec::{AffinePoint, CurveConfig, SplitMix64};
use solvers::{
    SolveRow, TreeCensusRow, run_panel2_tree_census, solve_cyclefree_pollard_rho,
    solve_dense_semaev_elim, solve_engineered_mitm, solve_split_graph_secant_elim,
    solve_split_graph_secant_explicit5,
};

pub const FROZEN_DEGREES: [usize; 4] = [3, 4, 5, 8];

pub fn frozen_curves() -> Vec<CurveConfig> {
    vec![
        CurveConfig {
            id: "p101",
            bits: 7,
            p: 101,
            a: 1,
            b: 46,
            r: 109,
            g: AffinePoint { x: 2, y: 37 },
            dp_bits: 2,
        },
        CurveConfig {
            id: "p257",
            bits: 9,
            p: 257,
            a: 1,
            b: 7,
            r: 281,
            g: AffinePoint { x: 1, y: 254 },
            dp_bits: 2,
        },
        CurveConfig {
            id: "p641",
            bits: 10,
            p: 641,
            a: 1,
            b: 20,
            r: 661,
            g: AffinePoint { x: 0, y: 473 },
            dp_bits: 3,
        },
        CurveConfig {
            id: "p1601",
            bits: 11,
            p: 1601,
            a: 1,
            b: 48,
            r: 1553,
            g: AffinePoint { x: 1, y: 1213 },
            dp_bits: 3,
        },
        CurveConfig {
            id: "p4093",
            bits: 12,
            p: 4093,
            a: 1,
            b: 22,
            r: 4049,
            g: AffinePoint { x: 4, y: 1121 },
            dp_bits: 4,
        },
    ]
}

/// Blind coordinate-only ECDLP evaluator `eval_point(e, g, q)` recovering `x in [0, r)`
/// such that `[x]g == q` via the primary `split_graph_secant_elim` (`d = 3`) pipeline.
pub fn eval_point(e: &CurveConfig, g: AffinePoint, q: AffinePoint) -> u64 {
    let mut cfg = e.clone();
    cfg.g = g;
    if q == g {
        return 1;
    }
    let pool = cfg.non_two_torsion_pool();
    let seed = 0x5ECA_0001_A5A5_F0F0 ^ (cfg.p << 16) ^ (q.x << 8) ^ q.y;
    let (x, row) = solve_split_graph_secant_elim(
        &cfg,
        &pool,
        3,
        q,
        "eval",
        0,
        seed,
        seed ^ 0x3141_5926_5358_9793,
        seed ^ 0xC7A5_5E77_1234_5678,
        256,
        100_000,
    );
    assert!(row.verified, "eval_point verification failed");
    x
}

fn read_peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                let parts: Vec<&str> = rest.split_whitespace().collect();
                if let Some(first) = parts.first() {
                    if let Ok(v) = first.parse::<u64>() {
                        return v;
                    }
                }
            }
        }
    }
    0
}

fn write_json(
    path: &str,
    rows: &[SolveRow],
    tree_rows: &[TreeCensusRow],
    elapsed_s: f64,
    peak_rss_kb: u64,
) {
    let total_solves = rows.len();
    let verified_solves = rows.iter().filter(|r| r.verified).count();
    let mut out = String::with_capacity(total_solves * 280 + 8192);
    out.push_str("{\n");
    out.push_str("  \"experiment_id\": \"SPLIT-GRAPH-SECANT-E2E-20261222\",\n");
    out.push_str("  \"atlas_lead\": \"LEAD-ICP-split-graph-secant-presentation\",\n");
    out.push_str(&format!("  \"total_solves\": {total_solves},\n"));
    out.push_str(&format!("  \"verified_solves\": {verified_solves},\n"));
    out.push_str(&format!("  \"tree_census_cells\": {},\n", tree_rows.len()));
    out.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    out.push_str(&format!("  \"peak_rss_kb\": {peak_rss_kb},\n"));
    out.push_str("  \"rows\": [\n");
    for (idx, r) in rows.iter().enumerate() {
        let comma = if idx + 1 == rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"p\":{},\"bits\":{},\"r\":{},\"d\":{},\"fb_cols\":{},\"arm\":\"{}\",\"stream\":\"{}\",\"target_idx\":{},\"verified\":{},\"fb_attempts\":{},\"probes_or_steps\":{},\"verified_relations\":{},\"echelon_rank\":{},\"max_f4_deg\":{},\"max_f4_cols\":{},\"max_f4_rows\":{},\"reduced_pairs\":{},\"fb_ops30\":{},\"elim_ops30\":{},\"la_ops30\":{},\"total_ops30\":{},\"fb_ns\":{},\"search_ns\":{},\"total_ns\":{}}}{}\n",
            r.curve_id,
            r.p,
            r.bits,
            r.r,
            r.d,
            r.fb_cols,
            r.arm,
            r.stream,
            r.target_idx,
            r.verified,
            r.fb_attempts,
            r.probes_or_steps,
            r.verified_relations,
            r.echelon_rank,
            r.max_f4_deg,
            r.max_f4_cols,
            r.max_f4_rows,
            r.reduced_pairs,
            r.fb_ops30,
            r.elim_ops30,
            r.la_ops30,
            r.total_ops30,
            r.fb_ns,
            r.search_ns,
            r.total_ns,
            comma
        ));
    }
    out.push_str("  ],\n");
    out.push_str("  \"tree_census_rows\": [\n");
    for (idx, tr) in tree_rows.iter().enumerate() {
        let comma = if idx + 1 == tree_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"p\":{},\"d\":{},\"fb_cols\":{},\"presentation\":\"{}\",\"arity_m\":{},\"n_vars\":{},\"aux_vars_over_semaev\":{},\"hom_deg\":{},\"ambient_macaulay_binom\":{},\"observed_f4_deg\":{},\"peak_f4_cols\":{},\"peak_f4_rows\":{},\"mean_ops30_per_probe\":{},\"probes_checked\":{},\"roots_verified\":{}}}{}\n",
            tr.p,
            tr.d,
            tr.fb_cols,
            tr.presentation,
            tr.arity_m,
            tr.n_vars,
            tr.aux_vars_over_semaev,
            tr.hom_deg,
            tr.ambient_macaulay_binom,
            tr.observed_f4_deg,
            tr.peak_f4_cols,
            tr.peak_f4_rows,
            tr.mean_ops30_per_probe,
            tr.probes_checked,
            tr.roots_verified,
            comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = std::path::Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(path, out).expect("failed to write measurements JSON");
}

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

    let t0 = Instant::now();
    let curves = frozen_curves();
    let mut all_rows: Vec<SolveRow> = Vec::with_capacity(1200);

    // Frozen domain constants from SEEDS.json
    let dom_t_a: u64 = 0x1122_3344_5566_7788;
    let dom_t_ap: u64 = 0x99AA_BBCC_DDEE_FF00;
    let dom_fb_a: u64 = 0x5ECA_0001_A5A5_F0F0;
    let dom_fb_ap: u64 = 0x5ECA_0002_5A5A_0F0F;
    let dom_w_a: u64 = 0x3141_5926_5358_9793;
    let dom_w_ap: u64 = 0x2718_2818_2845_9045;
    let dom_cz: u64 = 0xC7A5_5E77_1234_5678;
    let dom_rho_a: u64 = 0xABAB_CDCD_1234_5678;
    let dom_rho_ap: u64 = 0xA1A1_B2B2_C3C3_D4D4;
    let dom_panel2: u64 = 0x77EE_2026_1222_CAFE;

    for curve in &curves {
        let pool = curve.non_two_torsion_pool();
        for (stream_lbl, n_targets, dom_t, dom_fb, dom_w, dom_rho) in [
            ("A", 8usize, dom_t_a, dom_fb_a, dom_w_a, dom_rho_a),
            ("A_prime", 4usize, dom_t_ap, dom_fb_ap, dom_w_ap, dom_rho_ap),
        ] {
            // Evaluator-custody blind challenge targets Q = [x]G (solvers never see x!)
            let mut t_rng = SplitMix64::new(dom_t ^ (curve.p << 24) ^ curve.r);
            let mut targets: Vec<(u64, AffinePoint)> = Vec::with_capacity(n_targets);
            for _ in 0..n_targets {
                let secret = 1 + (t_rng.next_u64() % (curve.r - 1));
                let q = curve
                    .scalar_mul_raw(curve.g, secret)
                    .expect("nonzero challenge point");
                targets.push((secret, q));
            }

            for &d in &FROZEN_DEGREES {
                for (t_idx, &(secret_x, q_pt)) in targets.iter().enumerate() {
                    let cell_key = (curve.p << 32) ^ ((d as u64) << 16) ^ (t_idx as u64);
                    let fb_seed = dom_fb ^ cell_key;
                    let w_seed = dom_w ^ cell_key;
                    let cz_seed = dom_cz ^ cell_key;
                    let rho_seed = dom_rho ^ cell_key;

                    // 1. split_graph_secant_elim (3-var, deg d+1)
                    let (x1, r1) = solve_split_graph_secant_elim(
                        curve, &pool, d, q_pt, stream_lbl, t_idx, fb_seed, w_seed, cz_seed, 256,
                        100_000,
                    );
                    assert_eq!(x1, secret_x, "secant_elim DLP mismatch");
                    assert!(r1.verified);
                    all_rows.push(r1);

                    // 2. split_graph_secant_explicit5 (5-var, +2 explicit ordinate vars)
                    let (x2, r2) = solve_split_graph_secant_explicit5(
                        curve, &pool, d, q_pt, stream_lbl, t_idx, fb_seed, w_seed, cz_seed, 256,
                        100_000,
                    );
                    assert_eq!(x2, secret_x, "secant_explicit5 DLP mismatch");
                    assert!(r2.verified);
                    all_rows.push(r2);

                    // 3. dense_semaev_elim (2-var, deg 2d+1 / F4 2d+2)
                    let (x3, r3) = solve_dense_semaev_elim(
                        curve, &pool, d, q_pt, stream_lbl, t_idx, fb_seed, w_seed, cz_seed, 256,
                        100_000,
                    );
                    assert_eq!(x3, secret_x, "dense_semaev DLP mismatch");
                    assert!(r3.verified);
                    all_rows.push(r3);

                    // 4. engineered_mitm (matched-FB x-addition chord table)
                    let (x4, r4) = solve_engineered_mitm(
                        curve, &pool, d, q_pt, stream_lbl, t_idx, fb_seed, w_seed, cz_seed, 256,
                        100_000,
                    );
                    assert_eq!(x4, secret_x, "engineered_mitm DLP mismatch");
                    assert!(r4.verified);
                    all_rows.push(r4);

                    // 5. cyclefree_pollard_rho (W = 16, r_steps = 32)
                    let (x5, r5) = solve_cyclefree_pollard_rho(
                        curve, d, q_pt, stream_lbl, t_idx, rho_seed, 16, 32, 100_000,
                    );
                    assert_eq!(x5, secret_x, "pollard_rho DLP mismatch");
                    assert!(r5.verified);
                    all_rows.push(r5);
                }
            }
        }
    }

    // Panel 2: Multi-gate binary tree (m = 2 vs m = 3) Macaulay width census on p = 257
    let p257_curve = &curves[1];
    let p257_pool = p257_curve.non_two_torsion_pool();
    let tree_rows =
        run_panel2_tree_census(p257_curve, &p257_pool, &FROZEN_DEGREES, 16, dom_panel2);

    let elapsed_s = t0.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();
    write_json(&out_path, &all_rows, &tree_rows, elapsed_s, peak_rss_kb);
    println!(
        "SPLIT-GRAPH-SECANT-E2E-20261222 complete: {}/{} verified solves + {} tree-census cells in {:.3}s (peak RSS {} KiB) -> {}",
        all_rows.iter().filter(|r| r.verified).count(),
        all_rows.len(),
        tree_rows.len(),
        elapsed_s,
        peak_rss_kb,
        out_path
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{OpCounter, SplitGraphBase};

    #[test]
    fn test_frozen_curves_generators_and_prime_orders() {
        for c in frozen_curves() {
            assert!(c.on_curve(c.g), "generator off curve for {}", c.id);
            assert!(
                c.scalar_mul_raw(c.g, c.r).is_none(),
                "[r]G != O for {}",
                c.id
            );
            assert!(
                c.scalar_mul_raw(c.g, c.r - 1).is_some(),
                "[r-1]G == O for {}",
                c.id
            );
        }
    }

    #[test]
    fn test_split_graph_construction_and_f4_degrees_d3_4_5_8() {
        let c = &frozen_curves()[1]; // p = 257
        let pool = c.non_two_torsion_pool();
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        let mut cz_rng = SplitMix64::new(0x0FED_CBA9_8765_4321);
        for &d in &FROZEN_DEGREES {
            let mut ops = OpCounter::default();
            let fb = SplitGraphBase::construct(c, &pool, d, &mut rng, &mut cz_rng, &mut ops);
            assert_eq!(fb.v_abscissae.len(), 2 * d);
            assert_eq!(fb.fv_poly.len(), 2 * d + 1);
            // Planted target P0 + P1: verify F4 handled degree == d + 1 for secant vs 2d + 2 for dense
            let p0 = AffinePoint {
                x: fb.v_abscissae[0],
                y: fb.h_vals[0],
            };
            let p1 = AffinePoint {
                x: fb.v_abscissae[1],
                y: fb.h_vals[1],
            };
            let target = c.add(Some(p0), Some(p1), &mut ops).unwrap();
            let gens_sec = solvers::build_secant_3var_system(
                &fb, c.a, target.x, target.y, 1, 1, c.p, &mut ops,
            );
            let (gb_sec, st_sec) = f4_fglm::run_f4_grevlex::<3>(gens_sec, c.p, &mut ops);
            assert_eq!(st_sec.max_handled_deg as usize, d + 1);
            let rts_sec = f4_fglm::extract_roots_fglm_cz::<3>(&gb_sec, c.p, &mut cz_rng, &mut ops);
            assert!(
                rts_sec
                    .iter()
                    .any(|&[_, x1, x2]| (x1 == p0.x && x2 == p1.x) || (x1 == p1.x && x2 == p0.x))
            );
        }
    }

    #[test]
    fn test_all_five_arms_and_eval_point_blind_parity() {
        let c = &frozen_curves()[0]; // p = 101, r = 109
        let pool = c.non_two_torsion_pool();
        for secret in [1u64, 7, 42, 73, 108] {
            let q = c.scalar_mul_raw(c.g, secret).unwrap();
            assert_eq!(eval_point(c, c.g, q), secret);
            let (x2, r2) = solve_split_graph_secant_explicit5(
                c, &pool, 3, q, "test", 0, 0x1111, 0x2222, 0x3333, 256, 50_000,
            );
            assert_eq!(x2, secret);
            assert!(r2.verified);
            let (x3, r3) = solve_dense_semaev_elim(
                c, &pool, 3, q, "test", 0, 0x1111, 0x2222, 0x3333, 256, 50_000,
            );
            assert_eq!(x3, secret);
            assert!(r3.verified);
            let (x4, r4) = solve_engineered_mitm(
                c, &pool, 3, q, "test", 0, 0x1111, 0x2222, 0x3333, 256, 50_000,
            );
            assert_eq!(x4, secret);
            assert!(r4.verified);
            let (x5, r5) =
                solve_cyclefree_pollard_rho(c, 3, q, "test", 0, 0x4444 ^ secret, 16, 32, 50_000);
            assert_eq!(x5, secret);
            assert!(r5.verified);
        }
    }
}
